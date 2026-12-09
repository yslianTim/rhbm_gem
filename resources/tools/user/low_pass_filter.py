#!/usr/bin/env python3
"""Apply the RHBM-GEM resolution-matched filter to a complete MRC volume."""

import argparse
import hashlib
import math
import os
from pathlib import Path
import sys
import tempfile

try:
    import mrcfile
    import numpy as np
except ImportError:
    mrcfile = np = None


AXES = (0, 1, 2)  # Array order is sections, rows, columns.
DC_RELATIVE_TOLERANCE = 2e-6


def read_geometry(volume):
    header = volume.header
    if int(header.mode) != 2:
        raise ValueError("only float32 MRC mode 2 is supported")
    if volume.data.dtype != np.dtype("<f4"):
        raise ValueError("only little-endian MRC volumes are supported")
    shape = tuple(int(header[field]) for field in ("nz", "ny", "nx"))
    sampling = tuple(int(header[field]) for field in ("mx", "my", "mz"))
    axes = tuple(int(header[field]) for field in ("maps", "mapr", "mapc"))
    if min(shape) <= 0 or min(sampling) <= 0 or sorted(axes) != [1, 2, 3]:
        raise ValueError("invalid grid dimensions, sampling or physical axis order")
    if int(header.ispg) not in (0, 1) or shape != tuple(sampling[axis - 1] for axis in axes):
        raise ValueError("a single full periodic volume is required; subvolumes and stacks are unsupported")
    if any(float(header.cellb[field]) != 90 for field in ("alpha", "beta", "gamma")):
        raise ValueError("non-orthogonal unit cells are unsupported")
    cell = tuple(float(header.cella[field]) for field in ("x", "y", "z"))
    origin = tuple(float(header.origin[field]) for field in ("x", "y", "z"))
    if any(not math.isfinite(x) or x <= 0 for x in cell) or not all(map(math.isfinite, origin)):
        raise ValueError("unit-cell lengths must be finite and positive and the origin finite")
    spacing_xyz = tuple(length / count for length, count in zip(cell, sampling))
    return shape, tuple(spacing_xyz[axis - 1] for axis in axes)


def volume_statistics(data):
    minimum, maximum = math.inf, -math.inf
    totals = []
    for plane in data:
        if not np.isfinite(plane).all():
            raise ValueError("map voxels must be finite")
        minimum = min(minimum, float(plane.min()))
        maximum = max(maximum, float(plane.max()))
        totals.append(float(plane.sum(dtype=np.float64)))
    mean = math.fsum(totals) / data.size
    centered = (float(np.square(plane.astype(np.float64) - mean).sum()) for plane in data)
    rms = math.sqrt(math.fsum(centered) / data.size)
    return minimum, maximum, mean, rms


def apply_filter(data, spacing, lower, upper):
    z, y, x = data.shape
    frequencies = (
        np.fft.fftfreq(z, d=spacing[0]),
        np.fft.fftfreq(y, d=spacing[1]),
        np.fft.rfftfreq(x, d=spacing[2]),
    )
    kz, ky, kx = frequencies
    plane_radius_squared = ky[:, None] ** 2 + kx ** 2
    spectrum = np.fft.rfftn(data, axes=AXES, norm="backward")
    # The non-self-conjugate columns represent two coefficients of a real FFT.
    weights = np.full(kx.size, 2.0)
    weights[0] = 1
    if x % 2 == 0:
        weights[-1] = 1
    original_energy = filtered_energy = 0.0
    for index, frequency in enumerate(kz):
        radius = np.sqrt(plane_radius_squared + frequency * frequency)
        phase = np.clip(radius - lower, 0, upper - lower) / (upper - lower)
        gain = (0.5 + 0.5 * np.cos(np.pi * phase)).astype(np.float32)
        plane = spectrum[index]
        power = (plane.real.astype(np.float64) ** 2 + plane.imag.astype(np.float64) ** 2) * weights
        if index == 0:
            power[0, 0] = 0
        original_energy += float(power.sum())
        filtered_energy += float((power * gain.astype(np.float64) ** 2).sum())
        plane *= gain
    result = np.fft.irfftn(spectrum, s=data.shape, axes=AXES, norm="backward")
    removed = 1 - filtered_energy / original_energy if original_energy else None
    largest_radius = math.hypot(*(float(np.abs(axis).max()) for axis in frequencies))
    return result, removed, largest_radius


def verify_output(path, header_bytes, extended_bytes, data):
    with mrcfile.mmap(path, mode="r") as reopened:
        shape, _ = read_geometry(reopened)
        if (shape != data.shape or reopened.header.tobytes() != header_bytes or
                reopened.extended_header.tobytes() != extended_bytes or
                path.stat().st_size != len(header_bytes) + len(extended_bytes) + data.nbytes):
            raise ValueError("output header or grid validation failed")
        for expected, actual in zip(data, reopened.data.reshape(shape)):
            if not np.array_equal(expected.view("<u4"), actual.view("<u4")):
                raise ValueError("output voxel verification failed")


def sha256(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def filter_map(source, resolution):
    if source.suffix.lower() not in {".map", ".mrc", ".ccp4"}:
        raise ValueError("expected an uncompressed .map, .mrc or .ccp4 file")
    if not source.is_file():
        raise ValueError(f"input must be a readable regular file: {source}")
    if source.stem.upper().endswith("_LPF"):
        raise ValueError("input already ends in _LPF; use the original map")
    if not math.isfinite(resolution) or resolution <= 0:
        raise ValueError("resolution must be a finite positive number in angstroms")
    cutoff = 1 / resolution
    lower, upper = 0.9 * cutoff, 1.1 * cutoff
    if not math.isfinite(upper) or not 0 < lower < upper:
        raise ValueError("resolution is outside the representable frequency range")
    output = source.with_name(source.stem + "_LPF" + source.suffix)
    if os.path.lexists(output):
        raise FileExistsError(f"output already exists: {output}")

    original_sha = sha256(source)
    with mrcfile.mmap(source, mode="r") as volume:
        shape, spacing = read_geometry(volume)
        data = volume.data.reshape(shape)
        header = volume.header.copy()
        extended = volume.extended_header.tobytes()
        if source.stat().st_size != header.nbytes + len(extended) + data.nbytes:
            raise ValueError("input file size does not match its MRC header and voxel count")
        _, _, raw_mean, raw_rms = volume_statistics(data)
        filtered, removed, largest_radius = apply_filter(data, spacing, lower, upper)
    minimum, maximum, mean, rms = volume_statistics(filtered)
    tolerable_drift = DC_RELATIVE_TOLERANCE * max(abs(raw_mean), raw_rms)
    if abs(mean - raw_mean) > tolerable_drift:
        raise ValueError("output DC component failed verification")
    header.dmin, header.dmax, header.dmean, header.rms = minimum, maximum, mean, rms
    header_bytes = header.tobytes()

    staging = None
    try:
        with tempfile.NamedTemporaryFile(
            dir=output.parent, prefix=f".{output.stem}.", suffix=output.suffix, delete=False
        ) as stream:
            staging = Path(stream.name)
            stream.write(header_bytes)
            stream.write(extended)
            filtered.tofile(stream)
        verify_output(staging, header_bytes, extended, filtered)
        filtered_sha = sha256(staging)
        # Publish only a validated file. A concurrent writer cannot be overwritten.
        os.link(staging, output)
    finally:
        if staging is not None:
            staging.unlink()

    print(f"Input: {source}\nResolution: {resolution:.8g} Å\nFilter: Radial raised-cosine")
    print(f"Passband / cutoff / stopband: {lower:.6f} / {cutoff:.6f} / {upper:.6f} Å⁻¹")
    print(f"Map geometry: Preserved\nDC component: Preserved (mean delta {mean-raw_mean:+.3g})")
    print(f"Original map: Preserved\nOriginal SHA-256: {original_sha}\nFiltered SHA-256: {filtered_sha}")
    print(f"Raw-to-filtered SD ratio (filtered / raw): {rms / raw_rms:.9g}" if raw_rms else "SD ratio: N/A (constant map)")
    print(f"Removed non-DC spectral energy fraction: {removed:.9g}" if removed is not None else "Removed non-DC spectral energy: N/A")
    if largest_radius <= lower:
        print("All sampled frequencies are in the passband.")
    elif upper > min(0.5 / step for step in spacing):
        print("The stopband starts beyond at least one axial Nyquist frequency.")
    print(f"Output: {output}\nCompleted successfully.")


def main():
    parser = argparse.ArgumentParser(
        description="Filter an EMDB VA Raw Map and write a sibling _LPF map.",
        epilog="Optional dependencies: Python 3.11+, NumPy 2+, and mrcfile. From the repository root, "
               "run this tool and supply the resulting map to potential_analysis.",
    )
    parser.add_argument("map_file", type=Path, help="uncompressed .map, .mrc or .ccp4 volume")
    parser.add_argument("resolution", type=float, help="EMDB nominal resolution in angstroms")
    args = parser.parse_args()
    if np is None or np.lib.NumpyVersion(np.__version__) < "2.0.0":
        parser.exit(1, "Error: install the optional dependencies with python3 -m pip install 'numpy>=2' mrcfile\n")
    try:
        filter_map(args.map_file, args.resolution)
    except MemoryError:
        parser.exit(1, "Error: insufficient memory for the full native-grid FFT.\n")
    except (OSError, ValueError, OverflowError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
