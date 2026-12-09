#!/usr/bin/env python3
"""Compare QCAForge (qca-sim) with QCADesigner(-E) on the QCADesigner-E benchmark circuits.

For every circuit, QCADesigner's exhaustive simulation (bistable or coherence vector) is
dumped with dump_sim; the per-clock-cycle input vectors are read from it and replayed in
QCAForge as a custom input sequence (one vector per clock cycle, the same as QCADesigner).
Each output is decoded once per clock cycle in the middle of its hold phase, in both tools,
and the decoded logic values are compared cycle by cycle, over all cycles and over the second
pass of the exhaustive sequence (every input vector is applied twice; in the second pass the
clocked pipeline holds only values computed from applied inputs).

The QCAForge designs are converted from the .qca files with `qca-sim convert` (see README.md);
--set key=value overrides a model or clock setting of the selected model.
"""
import argparse, io, json, os, struct, subprocess, sys, tarfile

HERE = os.path.dirname(os.path.abspath(__file__))
QCASIM = os.environ.get("QCASIM", os.path.join(HERE, "..", "..", "target", "release", "qca-sim"))
DUMP = os.environ.get("DUMP_SIM", os.path.join(HERE, "dump_sim"))
CIRCUITS = os.environ.get("CIRCUITS", os.path.join(HERE, "QCADesigner-E", "circuits"))
CONV = os.environ.get("CONV", os.path.join(HERE, "work", "designs"))
OUT = os.environ.get("OUT", os.path.join(HERE, "work", "runs"))

# Fractions of a clock period, relative to the start of the cycle, inside the hold phase of
# zone 0 in both tools (QCADesigner: about 0.29-0.71, QCAForge: 0.25-0.50); zone z adds z/4.
HOLD_FROM, HOLD_TO = 0.30, 0.45
THRESHOLD = 0.5


def logic(p):
    if p is None:
        return None
    return "1" if p > THRESHOLD else "0" if p < -THRESHOLD else "X"


QCAD_ARGS = []


def qcad_run(name, engine, extra_args=None):
    extra_args = QCAD_ARGS if extra_args is None else extra_args
    suffix = "".join(a.replace("-", "_") for a in extra_args)
    path = os.path.join(OUT, f"{name}__qcad_{engine.lower()}{suffix}.tsv")
    if not os.path.exists(path):
        with open(path, "w") as f:
            subprocess.run([DUMP, "-f", os.path.join(CIRCUITS, name + ".qca"), "-e", engine, *extra_args],
                           stdout=f, stderr=subprocess.DEVNULL, check=True)
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    header, data = rows[0], rows[1:]
    cols = list(zip(*[[float(v) for v in r] for r in data]))
    traces = []
    for k, h in enumerate(header[1:], start=1):
        if h.startswith("clock"):
            continue
        kind, rest = h.split(":", 1)
        label, xy = rest.rsplit("@", 1)
        x, y = (float(v) for v in xy.split(","))
        traces.append({"kind": kind, "label": label, "x": x, "y": y, "data": cols[k]})
    clocks = [cols[header.index(f"clock{i}")] for i in range(4)]
    return traces, clocks


def decode(data, zone, period, n_cycles):
    out = []
    for c in range(n_cycles):
        a = int(round(c * period + (HOLD_FROM + 0.25 * zone) * period))
        b = int(round(c * period + (HOLD_TO + 0.25 * zone) * period))
        if b >= len(data) or b <= a:
            out.append(None)
            continue
        seg = data[a:b]
        out.append(sum(seg) / len(seg))
    return out


def design_io(qcd):
    cells = []
    for li, layer in enumerate(qcd["design"]["layers"]):
        for ci, c in enumerate(layer["cells"]):
            if c["typ"] in (1, 2):
                cells.append({"layer": li, "cell": ci, "typ": c["typ"], "label": c.get("label"),
                              "x": c["position"][0], "y": c["position"][1],
                              "zone": int(round(c["clock_phase_shift"] % 360 / 90)) % 4})
    return cells


def match(trace, cells):
    # QCAForge positions are QCADesigner's with y mirrored.
    best = min(cells, key=lambda c: (c["x"] - trace["x"]) ** 2 + (c["y"] + trace["y"]) ** 2)
    d = ((best["x"] - trace["x"]) ** 2 + (best["y"] + trace["y"]) ** 2) ** 0.5
    if d > 0.5:
        raise ValueError(f"no cell at {trace['x']},{trace['y']}")
    return best


def read_qcs(path):
    with tarfile.open(path) as t:
        meta = json.load(t.extractfile("METADATA.json"))
        design = json.load(t.extractfile("DESIGN.json"))
        raw = t.extractfile("DATA.bin").read()
    n = meta["num_samples"]
    vals = struct.unpack(f"<{len(raw) // 8}d", raw)
    clocks = [vals[i * n:(i + 1) * n] for i in range(4)]
    off = 4 * n
    data = {}
    for idx in meta["stored_cells"]:
        arch = design["layers"][idx["layer"]]["cell_architecture_id"]
        k = design["cell_architectures"][arch]["dot_count"] // 4
        data[(idx["layer"], idx["cell"])] = vals[off:off + n * k:k]
        off += n * k
    return n, clocks, data


def forge_run(name, model, sequence, settings, tag):
    qcd = json.load(open(os.path.join(CONV, name + ".qcd")))
    ss = qcd["design"]["simulation_settings"]
    ss["selected_simulation_model_id"] = model
    ss["use_custom_input_sequence"] = True
    ss["custom_input_sequence"] = sequence
    m = ss["simulation_model_settings"][model]
    m["clock_generator_settings"].update({"num_cycles": 1, "extra_periods": 0})
    for k, v in settings.items():
        if k in ("samples_per_input", "amplitude_min", "amplitude_max", "waveform", "num_cycles", "extra_periods",
                 "clock_period"):
            m["clock_generator_settings"][k] = v
        else:
            m["model_settings"][k] = v
    base = os.path.join(OUT, f"{name}__{tag}")
    json.dump(qcd, open(base + ".qcd", "w"))
    r = subprocess.run([QCASIM, "sim", "-o", base + ".qcs", base + ".qcd"], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[-500:])
    return read_qcs(base + ".qcs")


def compare(name, engine, model, settings, tag, verbose=False):
    qcd = json.load(open(os.path.join(CONV, name + ".qcd")))
    cells = design_io(qcd)
    traces, _ = qcad_run(name, engine)
    ins = [t for t in traces if t["kind"] == "in"]
    outs = [t for t in traces if t["kind"] == "out"]
    n_samples = len(traces[0]["data"])
    n_cycles = 2 ** (len(ins) + 1)
    period = n_samples / n_cycles
    # Input vector of every cycle, in QCAForge's input order (layer, cell order).
    forge_inputs = [c for c in cells if c["typ"] == 1]
    in_map = {(match(t, cells)["layer"], match(t, cells)["cell"]): t for t in ins}
    sequence = []
    for c in range(n_cycles):
        s = int(c * period + period / 2)
        sequence.append([1 if in_map[(fi["layer"], fi["cell"])]["data"][s] > 0 else 0 for fi in forge_inputs])
    n_f, _, fdata = forge_run(name, model, sequence, settings, tag)
    f_period = n_f / n_cycles
    report = {}
    for t in outs:
        cell = match(t, cells)
        q = [logic(v) for v in decode(t["data"], cell["zone"], period, n_cycles)]
        f = [logic(v) for v in decode(fdata[(cell["layer"], cell["cell"])], cell["zone"], f_period, n_cycles)]
        pairs = [(a, b) for a, b in zip(q, f) if a is not None and b is not None]
        same = sum(a == b for a, b in pairs)
        # Second pass of the exhaustive sequence (every vector is applied twice):
        # the pipeline then holds only values computed from applied inputs.
        half = n_cycles // 2
        steady = [(a, b) for a, b in zip(q[half:], f[half:]) if a is not None and b is not None]
        label = t["label"] or f"{cell['layer']}-{cell['cell']}"
        report[label] = (same, len(pairs), "".join(a or "-" for a in q), "".join(b or "-" for b in f),
                         sum(a == b for a, b in steady), len(steady))
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", default="BISTABLE", choices=["BISTABLE", "COHERENCE_VECTOR"])
    ap.add_argument("--model", default="bistable")
    ap.add_argument("--tag", default="forge")
    ap.add_argument("--set", action="append", default=[], help="key=value model or clock setting")
    ap.add_argument("--qcad-args", default="", help="extra dump_sim arguments, e.g. '-r 0'")
    ap.add_argument("names", nargs="*")
    a = ap.parse_args()
    QCAD_ARGS[:] = a.qcad_args.split()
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
    tot_same = tot = st_same = st_tot = 0
    for name in names:
        try:
            rep = compare(name, a.engine, a.model, settings, a.tag)
        except Exception as e:
            print(f"{name:28s} ERROR {e}")
            continue
        for label, (same, n, q, f, ss, sn) in rep.items():
            tot_same += same; tot += n; st_same += ss; st_tot += sn
            flag = "OK " if same == n else "DIFF"
            print(f"{name:28s} {label:6s} {flag} all {same:3d}/{n:<3d} 2nd pass {ss:3d}/{sn:<3d} qcad={q} forge={f}", flush=True)
    print(f"TOTAL all cycles {tot_same}/{tot}, second pass {st_same}/{st_tot}")


if __name__ == "__main__":
    main()
