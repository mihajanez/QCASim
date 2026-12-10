#!/usr/bin/env python3
"""Exact two-cell ground state versus the ICHA (Hartree) approximation of QCASim.

A fixed driver cell polarizes two quantum cells A and B in a line. Every cell holds one
spin-up and one spin-down electron on its n dots (n^2 basis states, as in QCASim's ICHA
model), with the same Hamiltonian: tunnelling between the connected dots (the clock value),
on-site Coulomb repulsion vq/(d/3), intra-cell Coulomb repulsion vq/r, and the Coulomb
interaction with the dots of the other cells, neutralized with a background charge of 2/n
per dot. The exact calculation diagonalizes the coupled A-B system (n^4 states); QCASim
replaces the A-B interaction by the mean field of the other cell's dot occupancies."""
import json, math, os, struct, subprocess, sys, tarfile
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

E, EPS0 = 1.602176634e-19, 8.8541878128e-12
def vq(eps_r):  # meV nm
    return E**2 / (4 * math.pi * EPS0 * eps_r) / E * 1000 / 1e-9

def dots(arch, pos, z=0.0):
    return np.array([[pos[0] + x, pos[1] + y, z] for x, y in arch["dot_positions"]])

def cell_terms(arch, eps_r):
    """Diagonal (n^2) and tunnelling pairs of one cell, basis index = up * n + down."""
    n = arch["dot_count"]; V = vq(eps_r); d = dots(arch, (0, 0))
    eq = V / (arch["dot_diameter"] / 3.0)
    diag = np.zeros(n * n)
    for u in range(n):
        for w in range(n):
            diag[u * n + w] = eq if u == w else V / np.linalg.norm(d[u] - d[w])
    hops = []  # (state, state') pairs connected by one tunnelling event
    for a, b in arch["dot_tunnels"]:
        for u in range(n):
            for w in range(n):
                s = u * n + w
                if u == a: hops.append((s, b * n + w))
                if u == b: hops.append((s, a * n + w))
                if w == a: hops.append((s, u * n + b))
                if w == b: hops.append((s, u * n + a))
    hops = sorted(set((min(i, j), max(i, j)) for i, j in hops))
    return diag, hops

def occupancy(n):
    """occ[s, i] = electrons on dot i in basis state s."""
    o = np.zeros((n * n, n))
    for u in range(n):
        for w in range(n):
            o[u * n + w, u] += 1; o[u * n + w, w] += 1
    return o

def coupling(da, db, V):
    return V / np.linalg.norm(da[:, None, :] - db[None, :, :], axis=2)

def polarization(q):
    if len(q) == 4:
        return [((q[0] + q[2]) - (q[1] + q[3])) / 2]
    return [((q[1] + q[5]) - (q[3] + q[7])) / 2, ((q[0] + q[4]) - (q[2] + q[6])) / 2]

def driver_charges(n, P):
    # QCASim's polarization_to_dot_probability_distribution
    if n == 4:
        off = (1 - abs(P)) / 2; p1, m1 = max(0, P) + off, max(0, -P) + off
        return np.array([p1, m1, p1, m1])
    off = (1 - abs(P)) / 4; p1, m1 = max(0, P) + off, max(0, -P) + off; p2 = m2 = off
    return np.array([p2, p1, m2, m1, p2, p1, m2, m1])

def single_hamiltonian(diag, hops, occ, potential, t):
    n2 = len(diag)
    H = sp.lil_matrix((n2, n2))
    H.setdiag(diag + occ @ potential)
    for i, j in hops:
        H[i, j] = t; H[j, i] = t
    return H.tocsr()

def ground(H, k=1):
    if H.shape[0] <= 300:
        w, v = np.linalg.eigh(H.toarray()); return w[0], v[:, 0]
    w, v = sla.eigsh(H, k=k, which="SA", tol=1e-12)
    return w[0], v[:, 0]

def exact(arch, positions, Pd, t, eps_r=12.9):
    """Exact ground state of cells A, B (positions[1], [2]) driven by positions[0]."""
    n = arch["dot_count"]; V = vq(eps_r); bg = 2.0 / n
    D, A, B = (dots(arch, p) for p in positions)
    diag, hops = cell_terms(arch, eps_r); occ = occupancy(n)
    qd = driver_charges(n, Pd) - bg
    potA = coupling(A, D, V) @ qd; potB = coupling(B, D, V) @ qd
    HA = single_hamiltonian(diag, hops, occ, potA, t); HB = single_hamiltonian(diag, hops, occ, potB, t)
    I = sp.identity(n * n, format="csr")
    # A-B interaction: sum_ij vq/r_ij (n_i - bg)(n_j - bg), diagonal in the product basis
    oa = occ - bg
    W = oa @ coupling(A, B, V) @ oa.T          # (n^2, n^2): state of A x state of B
    H = sp.kron(HA, I) + sp.kron(I, HB) + sp.diags(W.reshape(-1))
    _, psi = ground(H.tocsr())
    p = (psi**2).reshape(n * n, n * n)
    qa = occ.T @ p.sum(axis=1); qb = occ.T @ p.sum(axis=0)
    return polarization(qa), polarization(qb)

def hartree(arch, positions, Pd, t, eps_r=12.9, iters=500, mix=1.0):
    """The same system in the Hartree approximation (sequential A, B updates), for checking
    this reimplementation against QCASim."""
    n = arch["dot_count"]; V = vq(eps_r); bg = 2.0 / n
    D, A, B = (dots(arch, p) for p in positions)
    diag, hops = cell_terms(arch, eps_r); occ = occupancy(n)
    qd = driver_charges(n, Pd) - bg
    qa = np.full(n, bg); qb = np.full(n, bg)
    cAD, cBD, cAB = coupling(A, D, V), coupling(B, D, V), coupling(A, B, V)
    for _ in range(iters):
        _, pa = ground(single_hamiltonian(diag, hops, occ, cAD @ qd + cAB @ (qb - bg), t))
        qa_new = occ.T @ pa**2
        _, pb = ground(single_hamiltonian(diag, hops, occ, cBD @ qd + cAB.T @ (qa_new - bg), t))
        qb_new = occ.T @ pb**2
        if max(abs(qa_new - qa).max(), abs(qb_new - qb).max()) < 1e-10:
            qa, qb = qa_new, qb_new; break
        qa, qb = qa_new, qb_new
    return polarization(qa), polarization(qb)
