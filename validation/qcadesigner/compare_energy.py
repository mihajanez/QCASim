#!/usr/bin/env python3
"""Compare the energy dissipation of QCAForge's coherence vector model with QCADesigner-E.

For every circuit, QCADesigner-E's coherence vector energy engine is run with energy_sim on a
sequence of input vectors (every input combination, in binary counting order, repeated until
the sequence has at least MIN_VECTORS vectors; one vector per clock period of 4 ps, Gaussian
clock with 1 ps flanks, 1 K, relaxation time 1 fs, time step 0.1 fs). QCAForge simulates the
same circuit (converted with `qca-sim convert`) with the same vectors and settings and the
"QCADesigner-E" clock waveform, and writes its energy report (ENERGY.json in the .qcs file).

Both tools split the energy of a cell into clock cycles that start when the clock of the next
zone rises through the middle of the clock range. QCADesigner-E reports, for a cell of clock
zone 0, all complete cycles but the last one, for the cells of zones 1 and 2 all complete cycles
(it starts their first cycle at time 0, where the clock of the next zone is high and its
previous value is initialised to 0), and for the cells of zone 3 all complete cycles but the
first one; the same cycles are taken from QCAForge's report. The script compares
the energy dissipated to the bath (and the energies given to the clock and to the neighbours)
per circuit, per cell and per cycle, and writes results_energy.tsv.
"""
import argparse, json, os, subprocess, sys, tarfile

HERE = os.path.dirname(os.path.abspath(__file__))
QCASIM = os.environ.get("QCASIM", os.path.join(HERE, "..", "..", "target", "release", "qca-sim"))
ENERGY = os.environ.get("ENERGY_SIM", os.path.join(HERE, "energy_sim"))
CIRCUITS = os.environ.get("CIRCUITS", os.path.join(HERE, "QCADesigner-E", "circuits"))
CONV = os.environ.get("CONV", os.path.join(HERE, "work", "designs"))
OUT = os.environ.get("OUT", os.path.join(HERE, "work", "energy"))
MIN_VECTORS = 8
PERIOD_PS = 4.0
SAMPLES_PER_PERIOD = 400
TIME_STEP = [0.1]  # [fs], set from the command line


def vectors_for(n):
    combos = [format(k, f"0{n}b")[::-1] if n else "" for k in range(2 ** n)]
    seq = []
    while len(seq) < MIN_VECTORS:
        seq += combos
    return seq


def qcad_run(name, vectors, seed):
    path = os.path.join(OUT, f"{name}__qcade_dt{TIME_STEP[0]:g}.tsv")
    if not os.path.exists(path):
        with open(path, "w") as f:
            subprocess.run([ENERGY, "-f", os.path.join(CIRCUITS, name + ".qca"), "-v", ",".join(vectors),
                            "-T", str(PERIOD_PS), "-t", str(TIME_STEP[0]), "-S", str(seed)],
                           stdout=f, stderr=subprocess.DEVNULL, check=True)
    inputs, cells, total = [], {}, None
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if f[0] == "input":
            inputs.append({"index": int(f[1]), "label": f[2], "x": float(f[3]), "y": float(f[4])})
        elif f[0] == "cell":
            layer, x, y, zone = int(f[1]), float(f[2]), float(f[3]), int(f[4])
            b, c, i = f.index("bath"), f.index("clk"), f.index("io")
            cells[(layer, round(x, 1), round(-y, 1))] = {
                "zone": zone,
                "bath": [float(v) for v in f[b + 1:c]],
                "clock": [float(v) for v in f[c + 1:i]],
                "neighbours": [float(v) for v in f[i + 1:]],
            }
        elif f[0] == "total":
            total = {"bath": float(f[2]), "clock": float(f[4]), "neighbours": float(f[6])}
    return inputs, cells, total


def forge_run(name, sequence, settings):
    qcd = json.load(open(os.path.join(CONV, name + ".qcd")))
    ss = qcd["design"]["simulation_settings"]
    model = "coherence_vector"
    ss["selected_simulation_model_id"] = model
    ss["use_custom_input_sequence"] = True
    ss["custom_input_sequence"] = sequence
    m = ss["simulation_model_settings"][model]
    m["clock_generator_settings"].update({"num_cycles": 1, "extra_periods": 0, "waveform": 2,
                                          "clock_period": PERIOD_PS,
                                          "samples_per_input": SAMPLES_PER_PERIOD})
    m["model_settings"].update({"temperature": 1.0, "relaxation_time": 1.0, "time_step": TIME_STEP[0],
                                "integration_method": 0, "neighborhood_radius": 80.0,
                                "relative_permitivity": 12.9})
    for k, v in settings.items():
        (m["clock_generator_settings"] if k in m["clock_generator_settings"] else m["model_settings"])[k] = v
    tag = "".join(f"_{k}{v}" for k, v in sorted(settings.items()))
    base = os.path.join(OUT, f"{name}__forge_dt{TIME_STEP[0]:g}{tag}")
    json.dump(qcd, open(base + ".qcd", "w"))
    r = subprocess.run([QCASIM, "sim", "-o", base + ".qcs", base + ".qcd"], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[-500:])
    with tarfile.open(base + ".qcs") as t:
        energy = json.load(t.extractfile("ENERGY.json"))
    return qcd, energy


def compare(name, settings, seed, verbose):
    qcd = json.load(open(os.path.join(CONV, name + ".qcd")))
    layers = qcd["design"]["layers"]
    forge_inputs = [(li, ci, c) for li, layer in enumerate(layers) for ci, c in enumerate(layer["cells"])
                    if c["typ"] == 1]
    n = len(forge_inputs)
    # QCADesigner-E's bus-layout input order, matched to QCAForge's by position (y mirrored).
    probe = vectors_for(n)
    qin, _, _ = qcad_run(name, probe, seed)
    order = []
    for li, ci, c in forge_inputs:
        best = min(qin, key=lambda t: (t["x"] - c["position"][0]) ** 2 + (t["y"] + c["position"][1]) ** 2)
        order.append(best["index"])
    # The vectors are given in QCADesigner-E's input order; QCAForge gets them in its own.
    sequence = [[int(v[order[k]]) for k in range(n)] for v in probe]
    _, qcells, qtotal = qcad_run(name, probe, seed)
    _, energy = forge_run(name, sequence, settings)

    # QCADesigner lists the cell layers in another order than QCAForge: match every
    # QCAForge layer to the QCADesigner-E cell layer that shares most cell positions.
    layer_map = {}
    for li, layer in enumerate(layers):
        pos = {(round(c["position"][0], 1), round(c["position"][1], 1)) for c in layer["cells"]}
        best = max({k[0] for k in qcells}, key=lambda ql: sum((ql, x, y) in qcells for x, y in pos))
        layer_map[li] = best
    sums = {"q": {"bath": 0.0, "clock": 0.0, "neighbours": 0.0}, "f": {"bath": 0.0, "clock": 0.0, "neighbours": 0.0}}
    per_cell = []
    mismatched = 0
    for cell in energy["cells"]:
        li, ci = cell["index"]["layer"], cell["index"]["cell"]
        c = layers[li]["cells"][ci]
        key = (layer_map[li], round(c["position"][0], 1), round(c["position"][1], 1))
        q = qcells.get(key)
        if q is None:
            raise ValueError(f"no QCADesigner-E cell at {key}")
        cyc = cell["cycles"]
        cyc = cyc[:-1] if cell["clock_zone"] == 0 else cyc[1:] if cell["clock_zone"] == 3 else cyc
        if len(cyc) != len(q["bath"]):
            mismatched += 1
        k = min(len(cyc), len(q["bath"]))
        fb = sum(x["bath"] for x in cyc[:k]) / 1000.0
        qb = sum(q["bath"][:k])
        for ch in ("bath", "clock", "neighbours"):
            sums["f"][ch] += sum(x[ch] for x in cyc[:k]) / 1000.0
            sums["q"][ch] += sum(q[ch][:k])
        per_cell.append((key, cell["clock_zone"], qb, fb))
    rel = (sums["f"]["bath"] - sums["q"]["bath"]) / sums["q"]["bath"] if sums["q"]["bath"] else float("nan")
    cell_errs = sorted(abs(fb - qb) / qb for _, _, qb, fb in per_cell if qb > 0)
    median_cell = cell_errs[len(cell_errs) // 2] if cell_errs else float("nan")
    if verbose:
        for key, zone, qb, fb in sorted(per_cell):
            print(f"   {key} zone {zone}: QCADesigner-E {qb:.4e} eV, QCAForge {fb:.4e} eV")
    return {
        "cells": len(per_cell), "vectors": len(probe), "mismatched": mismatched,
        "q": sums["q"], "f": sums["f"], "rel": rel, "median_cell": median_cell,
        "q_reported": qtotal, "f_avg": energy["average_per_cycle"],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", action="append", default=[], help="key=value model or clock setting")
    ap.add_argument("--seed", type=int, default=1, help="seed of QCADesigner-E's random cell order")
    ap.add_argument("--dt", type=float, default=0.1, help="time step [fs] of both tools")
    ap.add_argument("--results", default="results_energy.tsv", help="output table (in this directory)")
    ap.add_argument("-v", "--verbose", action="store_true")
    ap.add_argument("names", nargs="*")
    a = ap.parse_args()
    TIME_STEP[0] = a.dt
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(CONV, exist_ok=True)
    for f in sorted(os.listdir(CIRCUITS)):
        if f.endswith(".qca") and not os.path.exists(os.path.join(CONV, f[:-4] + ".qcd")):
            subprocess.run([QCASIM, "convert", os.path.join(CIRCUITS, f), "-o",
                            os.path.join(CONV, f[:-4] + ".qcd")], capture_output=True, check=True)
    settings = {}
    for kv in a.set:
        k, v = kv.split("=", 1)
        settings[k] = json.loads(v)
    names = a.names or sorted(f[:-4] for f in os.listdir(CIRCUITS) if f.endswith(".qca"))
    rows = []
    print(f"{'circuit':28s} {'cells':>5s} {'QCADesigner-E':>14s} {'QCAForge':>12s} {'diff':>7s} {'cell med':>8s}"
          f" {'clock Q/F':>21s} {'neighb. Q/F':>21s}")
    for name in names:
        try:
            r = compare(name, settings, a.seed, a.verbose)
        except Exception as e:
            print(f"{name:28s} ERROR {e}")
            continue
        q, f = r["q"], r["f"]
        print(f"{name:28s} {r['cells']:5d} {q['bath']:14.4e} {f['bath']:12.4e} {100 * r['rel']:+6.1f}% "
              f"{100 * r['median_cell']:7.1f}% {q['clock']:10.3e}/{f['clock']:10.3e} "
              f"{q['neighbours']:10.3e}/{f['neighbours']:10.3e}" + (f"  ({r['mismatched']} cells with other cycle counts)" if r["mismatched"] else ""))
        rows.append((name, r))
    with open(os.path.join(HERE, a.results), "w") as out:
        out.write("circuit\tcells\tvectors\tqcadesigner_e_bath_eV\tqcaforge_bath_eV\trelative_difference\t"
                  "median_cell_difference\tqcadesigner_e_clock_eV\tqcaforge_clock_eV\t"
                  "qcadesigner_e_neighbours_eV\tqcaforge_neighbours_eV\n")
        for name, r in rows:
            out.write(f"{name}\t{r['cells']}\t{r['vectors']}\t{r['q']['bath']:.6e}\t{r['f']['bath']:.6e}\t"
                      f"{r['rel']:.4f}\t{r['median_cell']:.4f}\t{r['q']['clock']:.6e}\t{r['f']['clock']:.6e}\t"
                      f"{r['q']['neighbours']:.6e}\t{r['f']['neighbours']:.6e}\n")


if __name__ == "__main__":
    main()
