#!/usr/bin/env python3
"""Publication figures and tables from robustness run files.

Reads run files written by `qca-sim robustness run`/`merge` or by the QCAForge
Robustness view (format `qcaforge-robustness-analysis`) and writes, for each
run, the figure that fits its sweep, plus one LaTeX table for all runs:

* two-parameter sweeps: an operating-region map (accuracy, or the accuracy
  in one logic modality, a margin or the numerical sensitivity), with
  physically invalid variants hatched and the nominal design marked;
* Monte Carlo sweeps (``defects.seed`` on the second axis): yield against
  the defect level with 95 % Wilson intervals, one curve per logic modality;
* defect enumerations (``defects.cell``): a criticality map of the layout
  (each cell coloured by the fraction of its defects that break the
  circuit);
* one-parameter sweeps: accuracy against the parameter.

    python scripts/publication.py runs/*.json -o figures/ [--metric ternary]
        [--table table.tex] [--format pdf] [--width 3.5]

Figures are PDF (or PGF/PNG/SVG) sized for a journal column (``--width`` in
inches); fonts are the LaTeX defaults when ``--usetex`` is given. The table
lists, per run: points, physically invalid points, fully correct points in
every logic modality, the yield, the smallest polarization and energy
margins and the numerically sensitive points.

Needs numpy and matplotlib.
"""

import argparse
import json
import math
import os
import sys

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

MODALITIES = ["binary", "ternary", "quaternary"]
METRICS = ["accuracy"] + MODALITIES + ["polarization", "energy", "sensitive"]
DEFECT_KINDS = ["missing", "stuck at A", "stuck at B", "stuck at C", "stuck at D"]


def load_run(path):
    with open(path) as f:
        run = json.load(f)
    if run.get("format") != "qcaforge-robustness-analysis":
        raise ValueError(f"{path} is not a robustness run file")
    return run


def axis_label(axis):
    name = axis.get("name") or axis["parameter"]
    unit = axis.get("unit")
    return f"{name} ({unit})" if unit else name


def correct(value):
    return value is not None and value >= 1.0 - 1e-9


def point_value(point, metric):
    """Value of a point for the metric (None: not available)."""
    if point.get("invalid") or point.get("error"):
        return None
    if metric == "accuracy":
        return point.get("accuracy")
    if metric in MODALITIES:
        return (point.get("modality_accuracy") or {}).get(metric)
    margins = point.get("margins") or {}
    if metric == "polarization":
        return margins.get("polarization_min")
    if metric == "energy":
        return margins.get("energy_min")
    if metric == "sensitive":
        sensitivity = point.get("sensitivity")
        return None if sensitivity is None else float(sensitivity.get("sensitive", False))
    raise ValueError(metric)


def wilson(successes, n, z=1.959963984540054):
    if n == 0:
        return (math.nan, math.nan)
    p = successes / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return (max(0.0, centre - half), min(1.0, centre + half))


def style(width, usetex):
    plt.rcParams.update(
        {
            "figure.figsize": (width, width * 0.75),
            "font.size": 8,
            "axes.labelsize": 8,
            "legend.fontsize": 7,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "axes.linewidth": 0.6,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.02,
            "text.usetex": usetex,
            "font.family": "serif",
        }
    )


def edges(values):
    v = np.asarray(values, dtype=float)
    if len(v) == 1:
        return np.array([v[0] - 0.5, v[0] + 0.5])
    mid = (v[:-1] + v[1:]) / 2
    return np.concatenate([[v[0] - (mid[0] - v[0])], mid, [v[-1] + (v[-1] - mid[-1])]])


def region_map(run, metric, path):
    xs, ys = run["x"]["values"], run["y"]["values"]
    grid = np.full((len(ys), len(xs)), np.nan)
    invalid = np.zeros_like(grid, dtype=bool)
    for p in run["points"]:
        if p.get("invalid"):
            invalid[p["iy"], p["ix"]] = True
        value = point_value(p, metric)
        if value is not None:
            grid[p["iy"], p["ix"]] = value
    fig, ax = plt.subplots()
    if metric in ("polarization", "energy"):
        cmap, vmin, vmax = "viridis", np.nanmin(grid), np.nanmax(grid)
        label = "smallest polarization margin" if metric == "polarization" else "smallest energy margin (meV)"
    elif metric == "sensitive":
        cmap, vmin, vmax = ListedColormap(["#4c9a2a", "#c23b22"]), 0, 1
        label = "numerically sensitive"
    else:
        cmap, vmin, vmax = "viridis", 0, 1
        label = "accuracy" if metric == "accuracy" else f"{metric} accuracy"
    mesh = ax.pcolormesh(edges(xs), edges(ys), np.ma.masked_invalid(grid), cmap=cmap,
                         vmin=vmin, vmax=vmax, shading="flat")
    xe, ye = edges(xs), edges(ys)
    for iy in range(len(ys)):
        for ix in range(len(xs)):
            if invalid[iy, ix]:
                ax.add_patch(Rectangle((xe[ix], ye[iy]), xe[ix + 1] - xe[ix], ye[iy + 1] - ye[iy],
                                       facecolor="0.85", edgecolor="0.55", hatch="////", linewidth=0))
            elif metric not in ("polarization", "energy", "sensitive") and correct(grid[iy, ix]):
                ax.plot(xs[ix], ys[iy], marker="o", ms=2.5, color="white", mec="black", mew=0.4, zorder=3)
    nx, ny = run["x"].get("nominal"), run["y"].get("nominal")
    if nx is not None and ny is not None:
        ax.plot(nx, ny, marker="*", ms=7, color="#f2c14e", mec="black", mew=0.5, label="nominal")
    ax.set_xlabel(axis_label(run["x"]))
    ax.set_ylabel(axis_label(run["y"]))
    bar = fig.colorbar(mesh, ax=ax)
    bar.set_label(label)
    if invalid.any():
        ax.add_patch(Rectangle((0, 0), 0, 0, facecolor="0.85", edgecolor="0.55", hatch="////",
                               label="overlapping dots"))
    if invalid.any() or (nx is not None and ny is not None):
        ax.legend(loc="upper right", frameon=True, framealpha=0.9)
    fig.savefig(path)
    plt.close(fig)


def yield_curves(run, path):
    xs = run["x"]["values"]
    fig, ax = plt.subplots()
    series = [("accuracy", run.get("logic_modality") or "native")]
    present = {m for p in run["points"] for m in (p.get("modality_accuracy") or {})}
    series += [(m, m) for m in MODALITIES if m in present and m != run.get("logic_modality")]
    for metric, label in series:
        rates, low, high = [], [], []
        for ix in range(len(xs)):
            values = [point_value(p, metric) for p in run["points"] if p["ix"] == ix]
            values = [v for v in values if v is not None]
            k = sum(correct(v) for v in values)
            rates.append(k / len(values) if values else math.nan)
            lo, hi = wilson(k, len(values))
            low.append(lo)
            high.append(hi)
        line, = ax.plot(xs, rates, marker="o", ms=3, lw=1, label=label)
        ax.fill_between(xs, low, high, color=line.get_color(), alpha=0.18, lw=0)
    ax.set_xlabel(axis_label(run["x"]))
    ax.set_ylabel("yield (fully correct layouts)")
    ax.set_ylim(-0.02, 1.02)
    ax.legend(loc="lower left")
    fig.savefig(path)
    plt.close(fig)


def criticality(run):
    on_x = run["x"]["parameter"] == "defects.cell"
    other = run.get("y") if on_x else run["x"]
    cells = {c["ordinal"]: dict(c, defects=0, failing=0, kinds=[]) for c in run["defect_cells"]}
    for p in run["points"]:
        cell = p["x"] if on_x else p.get("y")
        other_value = p.get("y") if on_x else p["x"]
        if cell is None or cell < -0.5 or p.get("accuracy") is None:
            continue
        entry = cells.get(int(round(cell)))
        if entry is None:
            continue
        entry["defects"] += 1
        if not correct(p["accuracy"]):
            entry["failing"] += 1
            if other and other["parameter"] == "defects.kind":
                entry["kinds"].append(DEFECT_KINDS[int(round(other_value))])
    return list(cells.values())


def criticality_map(run, design_cells, path):
    cells = criticality(run)
    defect_positions = {tuple(c["position"]) for c in cells}
    fig, ax = plt.subplots()
    cmap = plt.get_cmap("magma_r")
    size = min((math.hypot(a["position"][0] - b["position"][0], a["position"][1] - b["position"][1])
                for a in design_cells for b in design_cells if a is not b), default=60) * 0.8
    for c in design_cells:
        if tuple(c["position"]) in defect_positions:
            continue
        x, y = c["position"]
        ax.add_patch(Rectangle((x - size / 2, y - size / 2), size, size, facecolor="white",
                               edgecolor="0.4", linewidth=0.6))
        if c.get("label"):
            ax.text(x, y, c["label"], ha="center", va="center", fontsize=6)
    for c in cells:
        x, y = c["position"]
        value = c["failing"] / c["defects"] if c["defects"] else math.nan
        colour = "0.8" if math.isnan(value) else cmap(value)
        ax.add_patch(Rectangle((x - size / 2, y - size / 2), size, size, facecolor=colour,
                               edgecolor="black", linewidth=0.6))
        text = f"{c['failing']}/{c['defects']}"
        if c.get("label"):
            text = f"{c['label']}\n{text}"
        ax.text(x, y, text, ha="center", va="center", fontsize=6,
                color="white" if (not math.isnan(value) and value > 0.5) else "black")
    xs = [c["position"][0] for c in design_cells]
    ys = [c["position"][1] for c in design_cells]
    ax.set_xlim(min(xs) - size, max(xs) + size)
    ax.set_ylim(min(ys) - size, max(ys) + size)
    # Layout coordinates: y grows downwards, as in the QCAForge designer.
    ax.invert_yaxis()
    ax.set_aspect("equal")
    ax.set_xlabel("x (nm)")
    ax.set_ylabel("y (nm)")
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, 1))
    fig.colorbar(sm, ax=ax).set_label("criticality (failing defects / defects)")
    fig.savefig(path)
    plt.close(fig)


def line_plot(run, metric, path):
    xs = run["x"]["values"]
    fig, ax = plt.subplots()
    values = [math.nan] * len(xs)
    for p in run["points"]:
        v = point_value(p, metric)
        if v is not None:
            values[p["ix"]] = v
    ax.plot(xs, values, marker="o", ms=3, lw=1)
    for p in run["points"]:
        if p.get("invalid"):
            ax.axvspan(xs[p["ix"]] - 0.5, xs[p["ix"]] + 0.5, color="0.85", hatch="////", lw=0)
    ax.set_xlabel(axis_label(run["x"]))
    ax.set_ylabel(metric)
    fig.savefig(path)
    plt.close(fig)


def tex_escape(text):
    return "".join({"_": r"\_", "%": r"\%", "&": r"\&", "#": r"\#"}.get(c, c) for c in text)


def table_row(run):
    points = run["points"]
    simulated = [p for p in points if p.get("accuracy") is not None]
    invalid = sum(1 for p in points if p.get("invalid"))
    cells = []
    for m in MODALITIES:
        scored = [p["modality_accuracy"][m] for p in simulated if m in (p.get("modality_accuracy") or {})]
        cells.append(f"{sum(correct(v) for v in scored)}" if scored else "--")
    ok = sum(correct(p["accuracy"]) for p in simulated)
    margins = [p["margins"] for p in simulated if p.get("margins")]
    pol = min((m["polarization_min"] for m in margins), default=None)
    energy = [m["energy_min"] for m in margins if m.get("energy_min") is not None]
    sensitive = [p for p in simulated if p.get("sensitivity")]
    fmt = lambda v, f: "--" if v is None else format(v, f)  # noqa: E731
    return [
        tex_escape(run["name"]),
        str(len(points)),
        str(invalid),
        *cells,
        f"{100 * ok / len(simulated):.1f}" if simulated else "--",
        fmt(pol, ".3f"),
        fmt(min(energy) if energy else None, ".4f"),
        (str(sum(1 for p in sensitive if p["sensitivity"]["sensitive"])) if sensitive else "--"),
    ]


def write_table(runs, path):
    header = ["Sweep", "Points", "Invalid", "Binary", "Ternary", "Quaternary", "Correct (\\%)",
              "$\\min m_P$", "$\\min m_E$ (meV)", "Sensitive"]
    lines = [
        "% Generated by QCASim scripts/publication.py",
        "\\begin{tabular}{l" + "r" * (len(header) - 1) + "}",
        "\\toprule",
        " & ".join(header) + " \\\\",
        "\\midrule",
    ]
    lines += [" & ".join(table_row(run)) + " \\\\" for run in runs]
    lines += ["\\bottomrule", "\\end{tabular}", ""]
    with open(path, "w") as f:
        f.write("\n".join(lines))


def design_cells(path):
    with open(path) as f:
        design = json.load(f)["design"]
    cells = []
    for layer in design["layers"]:
        for cell in layer["cells"]:
            cells.append({"position": cell["position"], "label": cell.get("label")})
    return cells


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("runs", nargs="+", help="run files (.json)")
    parser.add_argument("-o", "--output", default="figures", help="output folder")
    parser.add_argument("--metric", choices=METRICS, default="accuracy",
                        help="value shown in operating-region maps")
    parser.add_argument("--table", help="LaTeX table of all runs (default: <output>/summary.tex)")
    parser.add_argument("--format", default="pdf", choices=["pdf", "pgf", "png", "svg"])
    parser.add_argument("--width", type=float, default=3.5, help="figure width in inches")
    parser.add_argument("--design", help="design (.qcd) to draw the whole layout under criticality maps")
    parser.add_argument("--usetex", action="store_true", help="typeset text with LaTeX")
    args = parser.parse_args(argv)

    style(args.width, args.usetex)
    os.makedirs(args.output, exist_ok=True)
    runs = []
    for path in args.runs:
        run = load_run(path)
        runs.append(run)
        stem = os.path.join(args.output, os.path.splitext(os.path.basename(path))[0])
        y = run.get("y")
        if run["x"]["parameter"] == "defects.cell" or (y and y["parameter"] == "defects.cell"):
            if not run.get("defect_cells"):
                print(f"{path}: no defect cell list (QCASim < 1.5); skipped", file=sys.stderr)
                continue
            cells = design_cells(args.design) if args.design else run["defect_cells"]
            out = f"{stem}_criticality.{args.format}"
            criticality_map(run, cells, out)
        elif y and y["parameter"] == "defects.seed":
            out = f"{stem}_yield.{args.format}"
            yield_curves(run, out)
        elif y:
            out = f"{stem}_{args.metric}.{args.format}"
            region_map(run, args.metric, out)
        else:
            out = f"{stem}_{args.metric}.{args.format}"
            line_plot(run, args.metric, out)
        print(out)
    table = args.table or os.path.join(args.output, "summary.tex")
    write_table(runs, table)
    print(table)


if __name__ == "__main__":
    main()
