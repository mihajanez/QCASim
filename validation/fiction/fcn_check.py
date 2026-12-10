#!/usr/bin/env python3
"""Runs the comparison of ../qcadesigner/compare.py on the fiction layouts and also checks both
tools against the circuit's logic function (circuits/<name>.json): the output decoded in cycle c
must equal f(x_1(c - L_1), ..., x_k(c - L_k)), where L_i is the latency of input i in clock
cycles (in a 2DDWave layout the inputs sit in different clock zones). L_i starts from the
number of clock phases between the input and output tiles / 4 and is adjusted where that
matches more cycles; only cycles of the second pass in which every input has reached the
output count. Environment: QCASIM, DUMP_SIM, CIRCUITS, CONV, OUT as for compare.py.

    ./fcn_check.py --qcad-args "-r 0" --tag forge_b c17 adder2 ...
    ./fcn_check.py --engine COHERENCE_VECTOR --model coherence_vector --tag forge_cv c17 ..."""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "qcadesigner"))
import compare as C

def check(name, engine, model, settings, tag):
    meta = json.load(open(os.path.join(os.environ.get("CIRCUITS", "circuits"), name + ".json")))
    rep = C.compare(name, engine, model, settings, tag)
    traces, _ = C.qcad_run(name, engine)
    ins = [t for t in traces if t["kind"] == "in"]
    n_cycles = 2 ** (len(ins) + 1)
    period = len(traces[0]["data"]) / n_cycles
    by_label = {t["label"]: t for t in ins}
    vec = ["".join("1" if by_label[l]["data"][int(c * period + period / 2)] > 0 else "0" for l in meta["inputs"])
           for c in range(n_cycles)]
    res = {}
    for label, (same, n, q, f, ss, sn) in rep.items():
        k = meta["outputs"].index(label)
        # In a 2DDWave layout the inputs sit in different clock zones, so each input
        # reaches the output with its own latency: output(c) = f(x_i(c - L - d_i)).
        # Only cycles whose outputs derive from applied inputs (pipeline filled), in the
        # second pass; the sequence repeats, so earlier inputs wrap around.
        def window(L, d):
            return range(max(n_cycles // 2, L + max(d) + 1), n_cycles)
        def ok(s, L, d):
            w = window(L, d)
            hits = sum(s[c] == str(meta["table"]["".join(vec[(c - L - d[i]) % n_cycles][i] for i in range(len(d)))][k])
                       for c in w)
            return (2 * hits - len(w), len(w), hits)
        # geometric latency: clock phases (QCA ONE tiles of 100 nm, 2DDWave zone = x + y)
        # from the nearest input to the output, four phases per cycle
        out_t = next(t for t in traces if t["kind"] == "out" and t["label"] == label)
        tile = lambda t: int(t["x"] // 100) + int(t["y"] // 100)
        l_min = max(0, (tile(out_t) - max(tile(t) for t in ins)) // 4 - 1)
        def score(s):
            best = ((-1, 0, 0), 0, None)
            for L in range(0, n_cycles // 2):
                d = [0] * len(meta["inputs"])
                cur = ok(s, L, d)
                improved = True
                while improved:
                    improved = False
                    for i in range(len(d)):
                        for v in (-2, -1, 1, 2):
                            if not 0 <= d[i] + v <= 3 or L + d[i] + v >= n_cycles - 1:
                                continue
                            e = d.copy(); e[i] += v
                            r = ok(s, L, e)
                            if r > cur:
                                cur, d, improved = r, e, True
                if cur > best[0]:
                    best = (cur, L, d)
            return best
        def final(s):
            # Latency of every input in clock cycles: starts at the number of clock phases
            # between the input and output tiles / 4 (QCA ONE tiles of 100 nm, 2DDWave: one tile
            # per phase) and is adjusted by +-1, +-2 cycles where that matches more cycles.
            # Only cycles in which every input has reached the output count (pipeline filled),
            # in the second pass; the last cycle of a late zone may end after the simulation.
            half = n_cycles // 2
            def count(lat):
                start = max(half, max(lat) + 1)
                cyc = [c for c in range(start, n_cycles) if s[c] != "-"]
                hits = sum(s[c] == str(meta["table"]["".join(vec[(c - lat[i]) % n_cycles][i]
                                                         for i in range(len(lat)))][k]) for c in cyc)
                return (2 * hits - len(cyc), len(cyc), hits)
            geo = [max(0, round((tile(out_t) - tile(by_label[l])) / 4)) for l in meta["inputs"]]
            best = None
            for g in (0, -1, 1, -2, 2, -3, 3):
                lat = [max(0, v + g) for v in geo]
                cur = count(lat)
                improved = True
                while improved:
                    improved = False
                    for i in range(len(lat)):
                        for v in (-2, -1, 1, 2):
                            e = lat.copy(); e[i] += v
                            if e[i] < 0:
                                continue
                            r = count(e)
                            if r > cur:
                                cur, lat, improved = r, e, True
                if best is None or cur > best[0]:
                    best = (cur, lat)
            cur, lat = best
            if os.environ.get("SHOW_MISS"):
                start = max(half, max(lat) + 1)
                miss = [c for c in range(start, n_cycles) if s[c] != "-" and s[c] != str(meta["table"]["".join(vec[(c - lat[i]) % n_cycles][i] for i in range(len(lat)))][k])]
                if miss:
                    print("   miss", name, label, miss, "of", n_cycles, file=sys.stderr)
            return (cur, max(lat), lat)
        res[label] = (same, n, ss, sn, final(q), final(f), n_cycles // 2)
    return res

if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", default="BISTABLE"); ap.add_argument("--model", default="bistable")
    ap.add_argument("--tag", default="forge"); ap.add_argument("--qcad-args", default="")
    ap.add_argument("--set", action="append", default=[])
    ap.add_argument("names", nargs="+")
    a = ap.parse_args()
    C.QCAD_ARGS[:] = a.qcad_args.split()
    settings = {kv.split("=", 1)[0]: json.loads(kv.split("=", 1)[1]) for kv in a.set}
    for name in a.names:
        for label, (same, n, ss, sn, sq, sf, half) in check(name, a.engine, a.model, settings, a.tag).items():
            print(f"{name}\t{label}\tagree_all {same}/{n}\tagree_2nd {ss}/{sn}\tqcad_fn {sq[0][2]}/{sq[0][1]} L={sq[1]}{sq[2]}\tforge_fn {sf[0][2]}/{sf[0][1]} L={sf[1]}{sf[2]}", flush=True)
