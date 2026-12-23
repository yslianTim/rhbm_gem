"""Private coordinate generation and rendering for element_prediction."""
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import sys
import textwrap


def standard_normals(count, seed, digest):
    import numpy as np

    rng = np.random.Generator(np.random.PCG64([seed, int(digest, 16)]))
    return rng.standard_normal((count, 3))


def prepare(work, source, digest, seed):
    import gemmi
    import numpy as np

    data = source.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("Atomic model SHA-256 changed before coordinate generation")
    pdb = source.suffix.lower() == ".pdb"
    if pdb:
        atoms = [line for line in data.splitlines() if line[:6] in (b"ATOM  ", b"HETATM")]
        elements = [line[76:78].strip().decode().upper() for line in atoms]
        xyz = [[float(line[i:i+8]) for i in (30, 38, 46)] for line in atoms]
    else:
        doc = gemmi.cif.read_string(data)
        sites = doc.sole_block().find("_atom_site.", ["type_symbol", "Cartn_x", "Cartn_y", "Cartn_z"])
        elements = [row.str(0).upper() for row in sites]
        xyz = [[gemmi.cif.as_number(row[j]) for j in (1, 2, 3)] for row in sites]

    rows = [i for i, e in enumerate(elements) if e not in ("H", "D", "T") and np.isfinite(xyz[i]).all()]
    if not rows:
        raise ValueError("No finite non-hydrogen coordinates in atomic model")
    eps = standard_normals(len(rows), seed, digest)
    files = {}
    if pdb:
        # Preserve ATOM/HETATM order, including skipped rows. Apply in double at import.
        vectors = np.zeros((len(elements), 3))
        vectors[rows] = eps
        path = work / "vectors.txt"
        np.savetxt(path, vectors, fmt="%.17g")
        files[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    else:
        original = np.array(xyz)[rows]
        for step in range(1, 11):
            moved = original + (step / 100) * eps
            for i, position in zip(rows, moved):
                for j, value in enumerate(position, 1):
                    sites[i][j] = format(value, ".17g")
            path = work / f"{step}.cif"
            doc.write_file(str(path), gemmi.cif.Style.Pdbx)
            saved = path.read_bytes()
            # PDBx writes single-row loops as individual tags. Compare in the same style.
            if gemmi.cif.read_string(saved).as_string(gemmi.cif.Style.Pdbx) != doc.as_string(gemmi.cif.Style.Pdbx):
                raise ValueError(f"mmCIF round trip changed data in {path.name}")
            files[path.name] = hashlib.sha256(saved).hexdigest()
    report = dict(seed=seed, source_sha256=digest, total=len(elements), eligible=len(rows), files=files,
                  vectors_sha256=hashlib.sha256(eps.astype("<f8", copy=False).tobytes()).hexdigest())
    (work / "seed.json").write_text(json.dumps(report), encoding="utf-8")


def plot(summary, description, output):
    import matplotlib.pyplot as plt
    import numpy as np

    info = json.loads(description.read_text(encoding="utf-8"))
    with summary.open(encoding="utf-8", newline="") as stream:
        data = {(row["scope"], float(row["sigma"])): row for row in csv.DictReader(stream)
                if row["chain"] == "All"}
    sigma = [step / 100 for step in range(11)]
    rows = [data["conditional", s] for s in sigma]
    metrics = [("kea", "Known effective accuracy (%)"), ("closed_accuracy", "Closed-set accuracy (%)"),
               ("n_recall", "Nitrogen recall (%)"), ("kea_loss_pp", "KEA loss from baseline (pp)")]
    if not rows[0]["kea_mean"]:
        metrics[2:] = [("other_unknown_recall", "Other · Unknown recall (%)"),
                       ("false_acceptance", "Other · False acceptance (%)")]

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
    fig.subplots_adjust(top=.76, bottom=.17, hspace=.34, wspace=.20, left=.08, right=.97)
    distinct = False
    for ax, (metric, label) in zip(axes.flat, metrics):
        def series(scope, stat):
            values = [float(data[scope, s][f"{metric}_{stat}"] or "nan") for s in sigma]
            return np.array(values) * (1 if metric == "kea_loss_pp" else 100)

        mean, sd = series("conditional", "mean"), series("conditional", "sd")
        end = series("end_to_end", "mean")
        if not np.isfinite(mean).any():
            ax.text(.5, .5, "N/A · no N labels" if metric == "n_recall" else "N/A · no C/N/O labels",
                    transform=ax.transAxes, ha="center", color="#45596d")
            ax.set_yticks([])
        ax.plot(sigma, mean, "o-", ms=5, color="#005c80", lw=2, label="Conditional mean")
        ax.fill_between(sigma, mean - sd, mean + sd, color="#005c80", alpha=.16,
                        label="±1 sample SD (n ≥ 2)")
        if not np.array_equal(mean, end, equal_nan=True):
            distinct = True
            ax.plot(sigma, end, "--", color="#c75117", lw=1.8, label="End-to-end mean")
        ax.set_title(label, loc="left", fontsize=12, weight="bold", pad=10)
        ax.grid(axis="y", color="#dae2e8")
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(length=0, pad=7)
        ax.set_xticks(sigma)
        ax.tick_params(axis="x", labelsize=9)
    for ax in axes[1]:
        ax.set_xlabel("Coordinate noise per axis σ (Å)", labelpad=9)

    fig.text(.05, .94, f"{info['key']}  /  {info['selection']}     •     Coordinate sensitivity",
             fontsize=16, weight="bold")
    fig.text(.05, .894, f"{info['classifier']}  ·  {info['source']}  ·  K = {info['k']}", color="#45596d")
    handles = dict((artist.get_label(), artist) for axis in axes.flat
                   for artist in axis.get_legend_handles_labels()[0])
    if not distinct:
        handles["Conditional mean"].set_label("Conditional and end-to-end mean")
    fig.legend(handles=handles.values(), loc="upper left", bbox_to_anchor=(.04, .88),
               ncols=3, frameon=False)
    counts = "    ".join(f"{r['available']}/{r['planned']}" for r in rows)
    fig.text(.05, .054, "Available runs per σ (0.00–0.10 Å)     " + counts, color="#45596d")
    warnings = info["warnings"]
    if warnings:
        note = next((w for w in warnings if "training" in w.lower()), warnings[0])
        if len(warnings) > 1:
            note += f"  (+{len(warnings) - 1} more in metadata)"
        fig.text(.05, .03, textwrap.fill(note, 132), fontsize=9, va="top", color="#8b471b")
    fig.savefig(output, dpi=170, bbox_inches="tight", pad_inches=.32)
    plt.close(fig)


def main(action, *args):
    if action == "prepare":
        work, source, digest, seed = args
        prepare(Path(work), Path(source), digest, int(seed))
        return
    missing = [name for name in ("numpy", "gemmi", "matplotlib") if importlib.util.find_spec(name) is None]
    if missing:
        sys.exit(f"Missing coordinate sensitivity packages: {', '.join(missing)}. "
                 f"Install with {sys.executable} -m pip install numpy gemmi matplotlib")
    cache = Path(args[0]) if action == "check" else Path(args[2]).parent
    os.environ["MPLCONFIGDIR"] = str(cache.resolve())
    os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
    import gemmi
    import numpy
    import matplotlib
    matplotlib.use("Agg")
    matplotlib.rcdefaults()
    matplotlib.rcParams["text.parse_math"] = False
    if action == "check":
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure
        FigureCanvasAgg(Figure(figsize=(1, 1))).draw()
        versions = dict(python=platform.python_version(), numpy=numpy.__version__,
                        gemmi=gemmi.__version__, matplotlib=matplotlib.__version__)
        (Path(args[0]) / "packages.json").write_text(json.dumps(versions), encoding="utf-8")
    elif action == "plot":
        plot(*map(Path, args))
    else:
        raise ValueError("Unsupported sensitivity helper action")


if __name__ == "__main__":
    main(*sys.argv[1:])
