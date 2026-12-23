#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
#
# Script:
#   00_quickstart.py
#
# Purpose:
#   Download one example model/map pair (PDB-6Z6U/EMD-11103),
#   run `potential_joint`, and publish QScores and RHBM results for qualified keys
#   through the Python bindings.
#
# Audience / Platform:
#   New RHBM-GEM Python users on macOS, Linux, or Windows after the bindings are installed.
#
# Prerequisites:
#   Import `rhbm_gem_module` successfully before running this script.
#   Use `--skip-download` for offline reruns after staging files under `<workdir>/data`.
#
# Inputs / Outputs:
#   Download and read inputs from `<workdir>/data`.
#   Write the SQLite databases under `<workdir>/data` and generated outputs under `<workdir>`.
#
# References:
#   docs/user/getting-started.md (Python Examples)
#   resources/README.md
#   resources/examples/cli/00_quickstart.sh
#   https://www.rcsb.org/structure/6Z6U
"""Run the Python quickstart on one example model/map pair."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from urllib import error, request

from potential import run_examples


DEFAULT_WORKDIR = Path("example_output/python_quickstart")
MODEL_URL = "https://files.rcsb.org/download/6Z6U.cif"
MAP_URL = (
    "https://drive.usercontent.google.com/download"
    "?id=1MA7jQRZAKc0hGMLom_I2RAPcEqDc6ZSh&confirm=xxx"
)
MODEL_NAME = "6Z6U.cif"
MAP_NAME = "emd_11103_additional.map"
KEY_TAG = "6z6u"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "work_dir",
        nargs="?",
        type=Path,
        help="Working directory for downloads and generated outputs.",
    )
    parser.add_argument(
        "--workdir",
        dest="workdir_option",
        type=Path,
        default=None,
        help="Working directory for downloads and generated outputs.",
    )
    parser.add_argument(
        "--skip-download",
        action="store_true",
        help="Reuse existing files under <workdir>/data instead of downloading them again.",
    )
    args = parser.parse_args()
    if args.work_dir is not None and args.workdir_option is not None:
        parser.error("provide either positional work_dir or --workdir, not both")
    return args


def resolve_workdir(args: argparse.Namespace) -> Path:
    selected = args.workdir_option or args.work_dir or DEFAULT_WORKDIR
    return selected.resolve()


def require_file(path: Path) -> None:
    if path.is_file():
        return
    raise FileNotFoundError(
        f"Required input file not found: {path}\n"
        "Prepare the file manually or rerun without --skip-download."
    )


def download_file(url: str, destination: Path) -> None:
    temp_path = destination.with_suffix(destination.suffix + ".tmp")
    req = request.Request(url, headers={"User-Agent": "RHBM-GEM Python quickstart"})
    try:
        with request.urlopen(req) as response, temp_path.open("wb") as handle:
            while True:
                chunk = response.read(1024 * 1024)
                if not chunk:
                    break
                handle.write(chunk)
        temp_path.replace(destination)
    except (error.URLError, error.HTTPError, OSError) as exc:
        if temp_path.exists():
            temp_path.unlink()
        raise RuntimeError(
            f"Failed to download {url} to {destination}: {exc}\n"
            "Place the file under <workdir>/data manually, then rerun with --skip-download."
        ) from exc


def prepare_inputs(data_dir: Path, skip_download: bool) -> tuple[Path, Path]:
    model_path = data_dir / MODEL_NAME
    map_path = data_dir / MAP_NAME

    if skip_download:
        print(f"Skipping downloads; expecting existing files under {data_dir}")
    else:
        print(f"Downloading data files under {data_dir}")
        download_file(MODEL_URL, model_path)
        download_file(MAP_URL, map_path)

    require_file(model_path)
    require_file(map_path)
    return model_path, map_path


def main() -> int:
    args = parse_args()
    workdir = resolve_workdir(args)
    data_dir = workdir / "data"

    workdir.mkdir(parents=True, exist_ok=True)
    data_dir.mkdir(parents=True, exist_ok=True)

    print(f"Working directory: {workdir}")
    print(f"Data directory:    {data_dir}")
    print("")

    print("Prepare data")
    model_path, map_path = prepare_inputs(data_dir, args.skip_download)
    print(f"  model: {model_path}")
    print(f"  map:   {map_path}")

    return run_examples(workdir, [(KEY_TAG, model_path, map_path)])


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:  # pragma: no cover - entrypoint UX
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(1)
