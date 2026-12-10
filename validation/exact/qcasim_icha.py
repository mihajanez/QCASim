"""Runs QCASim's ICHA model on the driver-A-B line and returns the hold-phase polarizations."""
import copy, json, os, struct, subprocess, tarfile, tempfile
import numpy as np
from exact import driver_charges

HERE = os.path.dirname(os.path.abspath(__file__))
QCASIM = os.environ.get("QCASIM", os.path.join(HERE, "..", "..", "target", "release", "qca-sim"))
TEMPLATE = json.load(open(os.path.join(HERE, "line.qcd")))  # the ternary wire of QCAForge's robustness studies

def run(arch_id, positions, Pd, t, t_max, samples=40, order=0):
    d = copy.deepcopy(TEMPLATE)
    arch = d["design"]["cell_architectures"][arch_id]
    n = arch["dot_count"]
    layer = d["design"]["layers"][0]
    layer["cell_architecture_id"] = arch_id
    base = dict(layer["cells"][1])
    cells = []
    for k, p in enumerate(positions):
        c = copy.deepcopy(base); c["position"] = list(p); c["rotation"] = 0; c["clock_phase_shift"] = 0
        c.pop("label", None)
        if k == 0:
            c["typ"] = 3; c["dot_probability_distribution"] = list(driver_charges(n, Pd))
        else:
            c["typ"] = 2; c["label"] = "AB"[k - 1]; c["dot_probability_distribution"] = [2.0 / n] * n
        cells.append(c)
    layer["cells"] = cells
    d["design"]["layers"] = [layer]
    s = d["design"]["simulation_settings"]
    s["selected_simulation_model_id"] = "icha_model"
    s["logic_modality"] = "binary" if n == 4 else s.get("logic_modality", "ternary")
    s["use_custom_input_sequence"] = False
    m = s["simulation_model_settings"]["icha_model"]
    m["model_settings"].update({"max_iterations": 10000, "convergence_tolerance": 1e-9, "update_order": order})
    m["clock_generator_settings"].update({"amplitude_min": t, "amplitude_max": t_max, "samples_per_input": samples,
                                          "num_cycles": 1, "extra_periods": 0, "waveform": 0})
    with tempfile.TemporaryDirectory() as tmp:
        qcd, qcs = os.path.join(tmp, "x.qcd"), os.path.join(tmp, "x.qcs")
        json.dump(d, open(qcd, "w"))
        r = subprocess.run([QCASIM, "sim", "-o", qcs, qcd], capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError(r.stderr[-800:])
        with tarfile.open(qcs) as tf:
            meta = json.load(tf.extractfile("METADATA.json"))
            raw = tf.extractfile("DATA.bin").read()
    ns = meta["num_samples"]
    vals = np.frombuffer(raw, dtype="<f8")
    clocks = vals[:4 * ns].reshape(4, ns)
    k = 1 if n == 4 else 2
    off = 4 * ns
    out = []
    for _ in meta["stored_cells"]:
        out.append(vals[off:off + ns * k].reshape(ns, k)); off += ns * k
    hold = [i for i in range(ns) if abs(abs(clocks[0][i]) - t) < 1e-9]
    i = hold[len(hold) // 2] if hold else int(np.argmin(clocks[0]))
    return [list(o[i]) for o in out], meta.get("convergence")
