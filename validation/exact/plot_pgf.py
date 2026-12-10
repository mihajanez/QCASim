#!/usr/bin/env python3
"""Writes Figure_exact.tex (pgfplots) from response.tsv: polarization of cell B against the
driver polarization, exact two-cell ground state (solid) and QCASim's ICHA model (dashed)."""
import csv
rows = list(csv.DictReader(open("response.tsv"), delimiter="\t"))
cols, hexes = ["c1", "c2", "c3", "c4"], ["6AABF1", "257DE0", "1B64BE", "0E3D7E"]
out = ["% Cell-cell response: exact two-cell ground state vs. ICHA (QCASim 1.4.0); written by validation/exact/plot_pgf.py",
       *[f"\\definecolor{{{c}}}{{HTML}}{{{h}}}" for c, h in zip(cols, hexes)],
       "\\begin{tikzpicture}",
       "\\begin{groupplot}[group style={group size=2 by 1, horizontal sep=0.9cm, y descriptions at=edge left},",
       "  width=0.52\\textwidth, height=6cm, xmin=-1.02, xmax=1.02, ymin=-1.05, ymax=1.05,",
       "  xlabel={Driver polarization $P_d$}, tick label style={font=\\scriptsize}, label style={font=\\small},",
       "  title style={font=\\small}, legend style={font=\\scriptsize, draw=none, fill=none, at={(0.98,0.03)}, anchor=south east},",
       "  axis lines*=left, extra x ticks={0}, extra y ticks={0}, extra tick style={grid=major, grid style={gray!30}, tick label style={opacity=0}}]"]
for i, (arch, title) in enumerate([("two_state", "(a) Four-dot cells, 20\\,nm pitch"),
                                   ("tri_state_60", "(b) Eight-dot cells, 60\\,nm pitch")]):
    opt = f"title={{{title}}}" + (", ylabel={Polarization $P_1$ of cell B}" if i == 0 else "")
    out.append(f"\\nextgroupplot[{opt}]")
    ts = sorted({r["t_meV"] for r in rows if r["arch"] == arch}, key=float)
    for c, t in zip(cols, ts):
        sel = sorted([r for r in rows if r["arch"] == arch and r["t_meV"] == t and r["cell"] == "B"
                      and r["component"] == "P1"], key=lambda r: float(r["Pd"]))
        ex = " ".join(f"({float(r['Pd']):g},{float(r['exact']):.3f})" for r in sel)
        ic = " ".join(f"({float(r['Pd']):g},{float(r['qcasim']):.3f})" for r in sel)
        out += [f"\\addplot[{c}, line width=1.1pt] coordinates {{{ex}}};", f"\\addlegendentry{{{float(t):g}\\,meV}}",
                f"\\addplot[{c}, dashed, line width=0.6pt, mark=*, mark size=0.9pt, forget plot] coordinates {{{ic}}};"]
out += ["\\end{groupplot}", "\\end{tikzpicture}"]
open("Figure_exact.tex", "w").write("\n".join(out) + "\n")
