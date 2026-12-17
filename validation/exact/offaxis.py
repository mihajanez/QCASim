#!/usr/bin/env python3
"""Off-axis and weakly driven couplings: exact two-cell ground state versus ICHA.

A fixed eight-dot driver cell in state A, B, C or D (or a weakly polarized one)
drives two quantum cells placed on a straight line that leaves the driver at the
angle theta (0 deg: in line along x, 45 deg: diagonal), at the distance r between
neighbouring cells. Off-axis placements couple the polarization axes of the cells
differently (classes S0, S1, S1' and S2 of the coupling map); large distances and
weakly polarized drivers drive the cells weakly. For every placement, the state of
the two cells in the exact ground state of the coupled cells (n^4 = 4,096 states)
is compared with the Hartree reimplementation (exact.py) and QCASim's ICHA model.

    ./offaxis.py                 # writes offaxis.tsv (about ten minutes)
    ./offaxis.py --summary       # prints the agreement per class from offaxis.tsv
"""
import copy, json, math, os, subprocess, sys, tarfile, tempfile
import numpy as np
import scipy.sparse as sp
from exact import vq, dots, cell_terms, occupancy, coupling, single_hamiltonian, ground, polarization

HERE = os.path.dirname(os.path.abspath(__file__))
QCASIM = os.environ.get("QCASIM", os.path.join(HERE, "..", "..", "target", "release", "qca-sim"))
TEMPLATE = json.load(open(os.path.join(HERE, "line.qcd")))
ARCH = TEMPLATE["design"]["cell_architectures"]["tri_state_60"]
STATES = {"A": (-1.0, 0.0), "B": (1.0, 0.0), "C": (0.0, 1.0), "D": (0.0, -1.0)}
ANGLES = [0, 5, 10, 14, 17, 20, 22.5, 25, 30, 35, 40, 45]
DISTANCES = [60, 75, 90, 120]
TUNNELLING = [0.02, 0.1]


def coupling_class(theta):
    a = abs(theta)
    if a <= 5:
        return "S0"
    if 14 <= a <= 30:
        return "S1" if theta > 0 else "S1'"
    if a >= 40:
        return "S2"
    return "transition"


def charges(polarization):
    """QCASim's polarization_to_dot_probability_distribution for eight dots."""
    p1, p2 = polarization
    off = (1 - abs(p1) - abs(p2)) / 4
    a, b = max(0, p1) + off, max(0, -p1) + off
    c, d = max(0, p2) + off, max(0, -p2) + off
    return np.array([c, a, d, b, c, a, d, b])


def state_of(p):
    p1, p2 = p
    if max(abs(p1), abs(p2)) < 0.5:
        return "0"
    if abs(p1) >= abs(p2):
        return "B" if p1 > 0 else "A"
    return "C" if p2 > 0 else "D"


def exact_pair(positions, qd, t, eps_r=12.9):
    n = ARCH["dot_count"]; V = vq(eps_r); bg = 2.0 / n
    D, A, B = (dots(ARCH, p) for p in positions)
    diag, hops = cell_terms(ARCH, eps_r); occ = occupancy(n)
    q = qd - bg
    HA = single_hamiltonian(diag, hops, occ, coupling(A, D, V) @ q, t)
    HB = single_hamiltonian(diag, hops, occ, coupling(B, D, V) @ q, t)
    I = sp.identity(n * n, format="csr")
    oa = occ - bg
    W = oa @ coupling(A, B, V) @ oa.T
    H = sp.kron(HA, I) + sp.kron(I, HB) + sp.diags(W.reshape(-1))
    _, psi = ground(H.tocsr())
    p = (psi ** 2).reshape(n * n, n * n)
    return polarization(occ.T @ p.sum(axis=1)), polarization(occ.T @ p.sum(axis=0))


def hartree_pair(positions, qd, t, eps_r=12.9, iters=500):
    n = ARCH["dot_count"]; V = vq(eps_r); bg = 2.0 / n
    D, A, B = (dots(ARCH, p) for p in positions)
    diag, hops = cell_terms(ARCH, eps_r); occ = occupancy(n)
    q = qd - bg
    qa = np.full(n, bg); qb = np.full(n, bg)
    cAD, cBD, cAB = coupling(A, D, V), coupling(B, D, V), coupling(A, B, V)
    for _ in range(iters):
        _, pa = ground(single_hamiltonian(diag, hops, occ, cAD @ q + cAB @ (qb - bg), t))
        qa_new = occ.T @ pa ** 2
        _, pb = ground(single_hamiltonian(diag, hops, occ, cBD @ q + cAB.T @ (qa_new - bg), t))
        qb_new = occ.T @ pb ** 2
        done = max(abs(qa_new - qa).max(), abs(qb_new - qb).max()) < 1e-10
        qa, qb = qa_new, qb_new
        if done:
            break
    return polarization(qa), polarization(qb)


def qcasim_pair(positions, qd, t, t_max=2.0, samples=40, substeps=4):
    d = copy.deepcopy(TEMPLATE)
    layer = d["design"]["layers"][0]
    layer["cell_architecture_id"] = "tri_state_60"
    base = dict(layer["cells"][1])
    cells = []
    for k, p in enumerate(positions):
        c = copy.deepcopy(base); c["position"] = list(p); c["rotation"] = 0; c["clock_phase_shift"] = 0
        c.pop("label", None)
        if k == 0:
            c["typ"] = 3; c["dot_probability_distribution"] = list(qd)
        else:
            c["typ"] = 2; c["label"] = "AB"[k - 1]; c["dot_probability_distribution"] = [0.25] * 8
        cells.append(c)
    layer["cells"] = cells
    d["design"]["layers"] = [layer]
    s = d["design"]["simulation_settings"]
    s["selected_simulation_model_id"] = "icha_model"
    s["logic_modality"] = "quaternary"
    s["use_custom_input_sequence"] = False
    m = s["simulation_model_settings"]["icha_model"]
    m["model_settings"].update({"max_iterations": 10000, "convergence_tolerance": 1e-9, "update_order": 0,
                                "time_substeps": substeps, "hold_latch_energy": -1.0})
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
    out, off = [], 4 * ns
    for _ in meta["stored_cells"]:
        out.append(vals[off:off + ns * 2].reshape(ns, 2)); off += ns * 2
    hold = [i for i in range(ns) if abs(abs(clocks[0][i]) - t) < 1e-9]
    i = hold[len(hold) // 2] if hold else int(np.argmin(np.abs(clocks[0])))
    return [list(o[i]) for o in out]


def cases():
    for theta in ANGLES + [-a for a in ANGLES if 14 <= a <= 30]:
        for r in DISTANCES:
            for t in TUNNELLING:
                for name in STATES:
                    yield theta, r, t, name, 1.0
        # Weakly polarized drivers at the nominal pitch.
        for t in TUNNELLING:
            for name in STATES:
                for scale in (0.5, 0.25):
                    yield theta, 60, t, name, scale


def sweep(path):
    with open(path, "w") as out:
        out.write("theta_deg\tclass\tr_nm\tt_meV\tdriver\tdriver_scale\tcell\texact_P1\texact_P2\texact_state"
                  "\thartree_P1\thartree_P2\tqcasim_P1\tqcasim_P2\tqcasim_state\tagree\n")
        for theta, r, t, name, scale in cases():
            ux, uy = math.cos(math.radians(theta)), math.sin(math.radians(theta))
            positions = [(0.0, 0.0), (r * ux, r * uy), (2 * r * ux, 2 * r * uy)]
            p = tuple(scale * v for v in STATES[name])
            qd = charges(p)
            e = exact_pair(positions, qd, t)
            h = hartree_pair(positions, qd, t)
            q = qcasim_pair(positions, qd, t)
            for k, cell in enumerate("AB"):
                se, sq = state_of(e[k]), state_of(q[k])
                out.write(f"{theta}\t{coupling_class(theta)}\t{r}\t{t}\t{name}\t{scale}\t{cell}"
                          f"\t{e[k][0]:.6f}\t{e[k][1]:.6f}\t{se}\t{h[k][0]:.6f}\t{h[k][1]:.6f}"
                          f"\t{q[k][0]:.6f}\t{q[k][1]:.6f}\t{sq}\t{int(se == sq)}\n")
            out.flush()


def direction(p1, p2):
    """Dominant polarization component and its sign; '0' below 0.1."""
    if max(abs(p1), abs(p2)) < 0.1:
        return "0"
    if abs(p1) >= abs(p2):
        return "B" if p1 > 0 else "A"
    return "C" if p2 > 0 else "D"


def summary(path):
    """Agreement per tunnelling energy, driver polarization, distance and |angle|:
    cells whose dominant polarization component and sign agree (exact vs ICHA),
    the largest polarization difference, and the largest difference between the
    Hartree reimplementation and QCASim (several self-consistent solutions)."""
    rows = [dict(zip(HEADER, line.rstrip("\n").split("\t"))) for line in open(path)][1:]
    stats = {}
    for r in rows:
        e = (float(r["exact_P1"]), float(r["exact_P2"]))
        q = (float(r["qcasim_P1"]), float(r["qcasim_P2"]))
        h = (float(r["hartree_P1"]), float(r["hartree_P2"]))
        key = (float(r["t_meV"]), -float(r["driver_scale"]), float(r["r_nm"]), abs(float(r["theta_deg"])))
        s = stats.setdefault(key, [0, 0, 0.0, 0.0])
        s[0] += 1
        s[1] += direction(*e) == direction(*q)
        s[2] = max(s[2], math.hypot(e[0] - q[0], e[1] - q[1]))
        s[3] = max(s[3], math.hypot(h[0] - q[0], h[1] - q[1]))
    print("t_meV\tdriver_P\tr_nm\t|theta|\tclass\tcells\tsame_direction\tmax_|dP|\tmax_|hartree-qcasim|")
    for (t, scale, r, theta), (n, same, dp, hq) in sorted(stats.items()):
        print(f"{t:g}\t{-scale:g}\t{r:g}\t{theta:g}\t{coupling_class(theta)}\t{n}\t{same}\t{dp:.3f}\t{hq:.3f}")


HEADER = ["theta_deg", "class", "r_nm", "t_meV", "driver", "driver_scale", "cell", "exact_P1", "exact_P2",
          "exact_state", "hartree_P1", "hartree_P2", "qcasim_P1", "qcasim_P2", "qcasim_state", "agree"]


if __name__ == "__main__":
    if "--summary" in sys.argv:
        summary(os.path.join(HERE, "offaxis.tsv"))
    else:
        sweep(os.path.join(HERE, "offaxis.tsv"))
