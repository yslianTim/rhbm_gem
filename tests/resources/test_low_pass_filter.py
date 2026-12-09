"""Optional NumPy and mrcfile regression suite for the user map tool."""

import importlib.util
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import mrcfile
import numpy as np


TOOL = Path(__file__).resolve().parents[2] / "resources/tools/user/low_pass_filter.py"
spec = importlib.util.spec_from_file_location("low_pass_filter", TOOL)
lpf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lpf)
ATOL = 2e-6


class LowPassFilterTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.source = self.root / "original map.mrc"
        self.output = self.root / "original map_LPF.mrc"

    def write_map(self, data, spacing=(1, 1, 1), axes=(1, 2, 3), extended=False):
        with mrcfile.new(self.source, overwrite=True) as volume:
            volume.set_data(data)
            nz, ny, nx = data.shape
            grid_xyz = tuple(dict(zip(axes, (nx, ny, nz)))[axis] for axis in (1, 2, 3))
            volume.header.mx, volume.header.my, volume.header.mz = grid_xyz
            volume.voxel_size = spacing
            volume.header.mapc, volume.header.mapr, volume.header.maps = axes
            volume.header.nxstart, volume.header.nystart, volume.header.nzstart = (3, -5, 7)
            volume.header.origin.x, volume.header.origin.y, volume.header.origin.z = (1.25, -2.5, 3.75)
            if extended:
                volume.header.exttyp = b"CCP4"
                volume.set_extended_header(np.arange(16, dtype=np.uint8))

    def cli(self, *args):
        return subprocess.run([sys.executable, "-B", str(TOOL), *map(str, args)],
                              text=True, capture_output=True, check=False)

    def check_error(self, resolution, message):
        before = lpf.sha256(self.source) if self.source.is_file() else None
        result = self.cli(self.source, resolution)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(message, result.stderr)
        self.assertFalse(self.output.exists())
        if before:
            self.assertEqual(lpf.sha256(self.source), before)

    def check_signal(self, name, measured, expected):
        error = float(np.max(np.abs(measured - expected)))
        print(f"{name}: max absolute error {error:.9g}")
        self.assertLessEqual(error, ATOL)

    def test_constant_dc_and_all_pass_round_trip(self):
        shape = (15, 16, 24)
        data = np.full(shape, 3.25, dtype=np.float32)
        measured, _, _ = lpf.apply_filter(data, (1, 1, 1), 0.45, 0.55)
        self.check_signal("constant DC", measured, data)
        data = np.random.default_rng(304).uniform(-1, 1, shape).astype(np.float32)
        measured, removed, _ = lpf.apply_filter(data, (1, 1, 1), 1.0, 1.2)
        self.check_signal("FFT all-pass round-trip", measured, data)
        self.assertEqual(removed, 0)
        self.assertEqual(measured.dtype, np.float32)

    def test_fourier_transfer_and_real_spectrum_weights(self):
        shape = (16, 16, 24)
        _, _, x = np.indices(shape)
        spacing = (0.5, 0.5, 0.5)
        raw_total = np.full(shape, 1.5)
        expected_total = raw_total.copy()
        for name, index, gain in (
            ("passband", 3, 1), ("transition (center)", 6, 0.5),
            ("stopband", 9, 0), ("even-axis Nyquist", 12, 0),
        ):
            with self.subTest(frequency=name):
                angle = 2 * np.pi * index * x / shape[-1]
                mode = np.cos(angle + 0.2) if index != 12 else (-1.0) ** x
                measured, _, _ = lpf.apply_filter(mode.astype(np.float32), spacing, 0.45, 0.55)
                self.check_signal(name, measured, gain * mode)
                raw_total += mode
                expected_total += gain * mode
        result, removed, _ = lpf.apply_filter(raw_total.astype(np.float32), spacing, 0.45, 0.55)
        self.check_signal("mixed modes and phase", result, expected_total)
        # Three interior cosine modes have variance 1/2 each. The Nyquist mode has variance 1.
        self.assertAlmostEqual(removed, 1 - (0.5 + 0.5 * 0.25) / 2.5, delta=ATOL)

    def test_cli_preserves_geometry_header_and_payload_precision(self):
        self.source = self.root / "original map.CCP4"
        self.output = self.root / "original map_LPF.CCP4"
        shape = (15, 16, 24)
        z, y, x = np.indices(shape)
        mode = np.cos(2 * np.pi * (x * 5 / 24 - y * 3 / 16) + 0.3)
        diagonal = math.hypot(5 / (24 * 0.5), 3 / (16 * 0.75))
        gain = 0.5 * (1 + math.cos(math.pi * (diagonal - 0.45) / 0.10))
        odd_high = np.sin(2 * np.pi * z * 7 / 15)
        data = (2 + mode + odd_high).astype(np.float32)
        self.write_map(data, (0.75, 0.8, 0.5), axes=(3, 1, 2), extended=True)
        before = lpf.sha256(self.source)
        result = self.cli(self.source, 2.0)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Completed successfully.", result.stdout)
        self.assertIn("Map geometry: Preserved", result.stdout)
        self.assertEqual(lpf.sha256(self.source), before)
        with mrcfile.open(self.source) as original, mrcfile.open(self.output) as filtered:
            self.assertEqual(filtered.data.dtype, np.float32)
            self.assertEqual(filtered.extended_header.tobytes(), original.extended_header.tobytes())
            self.check_signal("axis permutation / anisotropy / odd high mode", filtered.data, 2 + gain * mode)
            expected_stats = (filtered.data.min(), filtered.data.max(),
                              filtered.data.mean(dtype=np.float64), filtered.data.std(dtype=np.float64))
            for field, expected in zip(("dmin", "dmax", "dmean", "rms"), expected_stats):
                self.assertAlmostEqual(float(filtered.header[field]), expected, delta=ATOL)
            expected_header = original.header.copy()
            for field in ("dmin", "dmax", "dmean", "rms"):
                expected_header[field] = filtered.header[field]
            self.assertEqual(filtered.header.tobytes(), expected_header.tobytes())

    def test_stopband_past_axial_nyquist_still_filters_diagonal_modes(self):
        _, y, x = np.indices((4, 8, 8))
        data = (1 + (-1.0) ** (x + y)).astype(np.float32)
        self.write_map(data)
        result = self.cli(self.source, 1.7)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("axial Nyquist", result.stdout)
        with mrcfile.open(self.output) as filtered:
            self.check_signal("diagonal beyond axial Nyquist", filtered.data, 1.0)

    def test_missing_input_bad_header_and_extension(self):
        self.check_error(2, "readable regular file")
        self.source.write_bytes(b"invalid MRC header")
        self.check_error(2, "Error:")
        unsupported = self.root / "compressed.map.gz"
        result = self.cli(unsupported, 2)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("uncompressed", result.stderr)

    def test_invalid_resolutions_and_extra_arguments(self):
        self.write_map(np.ones((3, 4, 5), dtype=np.float32))
        for value in ("0", "-1", "nan", "inf"):
            with self.subTest(resolution=value):
                self.check_error(value, "finite positive")
        unexpected = self.cli(self.source, 2, "extra")
        self.assertNotEqual(unexpected.returncode, 0)
        self.assertFalse(self.output.exists())
        self.assertEqual(self.cli("--help").returncode, 0)

    def test_invalid_modes_values_and_geometry(self):
        self.write_map(np.ones((3, 4, 5), dtype=np.int16))
        self.check_error(2, "mode 2")
        for bad in (np.nan, np.inf):
            data = np.ones((3, 4, 5), dtype=np.float32)
            data[0, 0, 0] = bad
            self.write_map(data)
            self.check_error(2, "voxels must be finite")
        for field, value, error in (
            ("cell angle", 89, "non-orthogonal"),
            ("sampling", 7, "full periodic volume"),
            ("axis order", 3, "physical axis order"),
            ("spacing", 0, "unit-cell lengths"),
        ):
            with self.subTest(geometry=field):
                self.write_map(np.ones((3, 4, 5), dtype=np.float32))
                with mrcfile.open(self.source, mode="r+") as volume:
                    if field == "cell angle":
                        volume.header.cellb.gamma = value
                    elif field == "sampling":
                        volume.header.mx = value
                    elif field == "axis order":
                        volume.header.mapc = value
                    else:
                        volume.header.cella.x = value
                self.check_error(2, error)

    def test_refuses_existing_and_repeated_filtering(self):
        self.write_map(np.ones((3, 4, 5), dtype=np.float32))
        before = lpf.sha256(self.source)
        self.output.write_bytes(b"existing output")
        result = self.cli(self.source, 2)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("already exists", result.stderr)
        self.assertEqual(self.output.read_bytes(), b"existing output")
        result = self.cli(self.output, 2)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("already ends in _LPF", result.stderr)
        self.assertEqual(lpf.sha256(self.source), before)
        self.assertEqual(set(self.root.iterdir()), {self.source, self.output})

    def test_write_and_validation_failures_leave_only_the_input(self):
        self.write_map(np.ones((3, 4, 5), dtype=np.float32))
        before = lpf.sha256(self.source)
        with (
            patch.object(lpf.tempfile, "NamedTemporaryFile", side_effect=PermissionError("read-only")),
            self.assertRaisesRegex(PermissionError, "read-only"),
        ):
            lpf.filter_map(self.source, 2)
        with (
            patch.object(lpf, "verify_output", side_effect=ValueError("verification failed")),
            self.assertRaisesRegex(ValueError, "verification failed"),
        ):
            lpf.filter_map(self.source, 2)
        self.assertEqual(set(self.root.iterdir()), {self.source})
        self.assertEqual(lpf.sha256(self.source), before)

    def test_publication_never_replaces_a_concurrent_writer(self):
        self.write_map(np.ones((3, 4, 5), dtype=np.float32))
        before = lpf.sha256(self.source)
        link = lpf.os.link

        def publish(staging, output):
            output.write_bytes(b"concurrent writer")
            link(staging, output)

        with patch.object(lpf.os, "link", side_effect=publish), self.assertRaises(FileExistsError):
            lpf.filter_map(self.source, 2)
        self.assertEqual(set(self.root.iterdir()), {self.source, self.output})
        self.assertEqual(self.output.read_bytes(), b"concurrent writer")
        self.assertEqual(lpf.sha256(self.source), before)


if __name__ == "__main__":
    unittest.main(verbosity=2)
