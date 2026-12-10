#!/usr/bin/env python3
"""Writes nine benchmark functions as Verilog (AND/OR/NOT only, as the QCA ONE gate library
requires), places and routes them with fiction (pyfiction 0.8.0: orthogonal physical design,
2DDWave clocking, QCA ONE gate library) and writes QCADesigner .qca files, together with
<name>.json (inputs, outputs, truth table, gates, tiles, cells). Run it in circuits/:

    pip install mnt.pyfiction==0.8.0
    cd circuits && ../make_circuits.py

pyfiction reads a Verilog module only if it is named "top"."""
import itertools, json, sys
from mnt import pyfiction as p

class V:
    def __init__(s, name, ins, outs):
        s.name, s.ins, s.outs, s.lines, s.n = name, ins, outs, [], 0
    def w(s, expr):
        s.n += 1; n = f"n{s.n}"; s.lines.append(f"  assign {n} = {expr} ;"); return n
    def AND(s, a, b): return s.w(f"{a} & {b}")
    def OR(s, a, b): return s.w(f"{a} | {b}")
    def NOT(s, a): return s.w(f"~{a}")
    def XOR(s, a, b): return s.OR(s.AND(a, s.NOT(b)), s.AND(s.NOT(a), b))
    def NAND(s, a, b): return s.NOT(s.AND(a, b))
    def MAJ(s, a, b, c): return s.OR(s.OR(s.AND(a, b), s.AND(a, c)), s.AND(b, c))
    def out(s, o, n): s.lines.append(f"  assign {o} = {n} ;")
    def text(s):
        wires = [f"n{i}" for i in range(1, s.n + 1)]
        return (f"module top( {' , '.join(s.ins + s.outs)} );\n  input {' , '.join(s.ins)} ;\n"
                f"  output {' , '.join(s.outs)} ;\n" + (f"  wire {' , '.join(wires)} ;\n" if wires else "")
                + "\n".join(s.lines) + "\nendmodule\n")

def c17():
    v = V("c17", ["a", "b", "c", "d", "e"], ["y", "z"])
    n10 = v.NAND("a", "c"); n11 = v.NAND("c", "d"); n16 = v.NAND("b", n11); n19 = v.NAND(n11, "e")
    v.out("y", v.NAND(n10, n16)); v.out("z", v.NAND(n16, n19))
    f = lambda a, b, c, d, e: (lambda n10, n11: (lambda n16, n19: (int(not (n10 and n16)), int(not (n16 and n19))))(
        int(not (b and n11)), int(not (n11 and e))))(int(not (a and c)), int(not (c and d)))
    return v, f

def adder(bits):
    ins = [f"a{i}" for i in range(bits)] + [f"b{i}" for i in range(bits)] + ["ci"]
    v = V(f"adder{bits}", ins, [f"s{i}" for i in range(bits)] + ["co"])
    c = "ci"
    for i in range(bits):
        x = v.XOR(f"a{i}", f"b{i}"); v.out(f"s{i}", v.XOR(x, c)); c = v.MAJ(f"a{i}", f"b{i}", c)
    v.out("co", c)
    def f(*x):
        a = sum(x[i] << i for i in range(bits)); b = sum(x[bits + i] << i for i in range(bits)); s = a + b + x[-1]
        return tuple((s >> i) & 1 for i in range(bits + 1))
    return v, f

def mux4():
    v = V("mux4", ["s0", "s1", "d0", "d1", "d2", "d3"], ["y"])
    n0, n1 = v.NOT("s0"), v.NOT("s1")
    t = [v.AND(v.AND(a, b), d) for a, b, d in ((n1, n0, "d0"), (n1, "s0", "d1"), ("s1", n0, "d2"), ("s1", "s0", "d3"))]
    v.out("y", v.OR(v.OR(t[0], t[1]), v.OR(t[2], t[3])))
    return v, lambda s0, s1, *d: (d[s1 * 2 + s0],)

def parity(k):
    ins = [f"x{i}" for i in range(k)]
    v = V(f"parity{k}", ins, ["y"])
    layer = ins
    while len(layer) > 1:
        layer = [v.XOR(layer[i], layer[i + 1]) for i in range(0, len(layer) - 1, 2)] + (layer[-1:] if len(layer) % 2 else [])
    v.out("y", layer[0])
    return v, lambda *x: (sum(x) % 2,)

def mult2():
    v = V("mult2", ["a0", "a1", "b0", "b1"], ["p0", "p1", "p2", "p3"])
    p00, p01, p10, p11 = v.AND("a0", "b0"), v.AND("a0", "b1"), v.AND("a1", "b0"), v.AND("a1", "b1")
    v.out("p0", p00); v.out("p1", v.XOR(p01, p10)); c1 = v.AND(p01, p10)
    v.out("p2", v.XOR(p11, c1)); v.out("p3", v.AND(p11, c1))
    def f(a0, a1, b0, b1):
        r = (a0 + 2 * a1) * (b0 + 2 * b1); return tuple((r >> i) & 1 for i in range(4))
    return v, f

circuits = [c17(), adder(1), adder(2), adder(3), adder(4), mux4(), parity(4), parity(6), mult2()]
for v, f in circuits:
    open(v.name + ".v", "w").write(v.text())
    net = p.read_technology_network(v.name + ".v")
    assert net.num_pis() == len(v.ins), v.name
    gate = p.orthogonal(net)
    cell = p.apply_qca_one_library(gate)
    p.write_qca_layout(cell, v.name + ".qca")
    table = {"".join(map(str, x)): f(*x) for x in itertools.product((0, 1), repeat=len(v.ins))}
    json.dump({"inputs": v.ins, "outputs": v.outs, "table": table, "gates": net.num_gates(),
               "tiles": [gate.x() + 1, gate.y() + 1], "cells": cell.num_cells()}, open(v.name + ".json", "w"))
    print(f"{v.name}: {len(v.ins)} in, {net.num_gates()} gates, {gate.x()+1}x{gate.y()+1} tiles, {cell.num_cells()} cells", flush=True)
