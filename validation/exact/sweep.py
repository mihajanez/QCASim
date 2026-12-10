#!/usr/bin/env python3
"""Cell-cell response of a driver-A-B line: exact two-cell ground state, an independent
Hartree reimplementation, and QCASim's ICHA model, for four- and eight-dot cells."""
import json, os, sys
import numpy as np
from exact import exact, hartree
from qcasim_icha import run

ARCH = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "line.qcd")))["design"]["cell_architectures"]
CASES = [("two_state", 20.0, [0.2, 0.5, 1.0, 2.0], 20.0), ("tri_state_60", 60.0, [0.02, 0.05, 0.1, 0.2], 2.0)]
out = open("response.tsv", "w")
out.write("arch\tt_meV\tPd\tcell\tcomponent\texact\thartree_py\tqcasim\n")
for arch_id, pitch, ts, tmax in CASES:
    a = ARCH[arch_id]; pos = [(-pitch, 0), (0, 0), (pitch, 0)]
    for t in ts:
        for Pd in np.round(np.linspace(-1, 1, 21), 3):
            e = exact(a, pos, Pd, t); h = hartree(a, pos, Pd, t); q, _ = run(arch_id, pos, Pd, t, tmax)
            for c, name in enumerate("AB"):
                for k in range(len(e[c])):
                    out.write(f"{arch_id}\t{t}\t{Pd}\t{name}\tP{k+1}\t{e[c][k]:.6f}\t{h[c][k]:.6f}\t{q[c][k]:.6f}\n")
            out.flush()
        print(arch_id, t, "done", flush=True)
