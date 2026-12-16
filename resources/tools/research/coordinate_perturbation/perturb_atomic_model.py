"""Paired Cartesian perturbations of finite non-hydrogen atom_site rows."""
import argparse
import hashlib
import json
from pathlib import Path

import gemmi
import numpy as np


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def sites(doc):
    table = doc.sole_block().find('_atom_site.', ['type_symbol', 'Cartn_x', 'Cartn_y', 'Cartn_z'])
    if not table:
        raise ValueError('Missing atom_site elements or coordinates')
    return table


def perturb(source, output, sigma, seed):
    if not np.isfinite(sigma) or sigma < 0 or seed < 0:
        raise ValueError('Expected finite nonnegative sigma and nonnegative seed')
    vectors = output.with_suffix('.npy')
    report = output.with_suffix('.json')
    if output.suffix.lower() != '.cif' or any(p.exists() for p in (output, vectors, report)):
        raise ValueError('Use a fresh .cif destination')
    fingerprint = sha(source)
    doc = gemmi.cif.read_file(str(source))
    table = sites(doc)
    xyz = np.array([[gemmi.cif.as_number(row[j]) for j in (1, 2, 3)] for row in table])
    heavy = np.array([row.str(0).upper() not in ('H', 'D', 'T') for row in table])
    rows = np.flatnonzero(heavy & np.isfinite(xyz).all(axis=1))
    if not len(rows):
        raise ValueError('No finite non-hydrogen atoms')
    # Independent streams by source. Sigma never enters the seed.
    rng = np.random.Generator(np.random.PCG64([seed, int(fingerprint, 16)]))
    eps = rng.standard_normal((len(rows), 3))
    moved = xyz[rows] + sigma * eps
    if sigma:
        for i, point in zip(rows.tolist(), moved):
            for j, x in enumerate(point, 1):
                table[i][j] = format(x, '.17g')
        doc.write_file(str(output), gemmi.cif.Style.Pdbx)
    else:
        output.write_bytes(source.read_bytes())
    check = gemmi.cif.read_file(str(output))
    if check.as_string() != doc.as_string():
        raise ValueError('mmCIF round trip changed data')
    actual = sites(check)
    readback = np.array([[gemmi.cif.as_number(actual[i][j]) for j in (1, 2, 3)]
                         for i in rows.tolist()])
    np.testing.assert_allclose(readback, moved, atol=1e-12, rtol=0)
    displacement = np.linalg.norm(readback - xyz[rows], axis=1)
    np.save(vectors, eps)
    result = dict(source_sha256=fingerprint, output_sha256=sha(output), vectors_sha256=sha(vectors),
                  sigma=sigma, seed=seed, rng='PCG64([seed, int(source_sha256, 16)])',
                  numpy=np.__version__, gemmi=gemmi.__version__, total=len(table), eligible=len(rows),
                  hydrogen=int((~heavy).sum()), nonfinite=int(heavy.sum()-len(rows)),
                  mean=displacement.mean(), rms=np.sqrt(np.mean(displacement**2)),
                  p95=np.quantile(displacement, .95))
    report.write_text(json.dumps(result, indent=2) + '\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--sigma', type=float, required=True)
    parser.add_argument('--seed', type=int, required=True)
    args = parser.parse_args()
    print(json.dumps(perturb(args.input, args.output, args.sigma, args.seed), indent=2))
