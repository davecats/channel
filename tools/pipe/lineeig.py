#!/usr/bin/env python3
"""Eigenvalues of the pipe's semi-discrete linear (Stokes) operator, one line (ix, m).

  lineeig.py nx ny nz alpha0 htcoef Re [--ix I] [--m M] [--axis ref|limit] [--scan]

Rebuilds the rows of pipe_linsolve's factorise_lines (dns-pipe's Step1,
applybc0, applybcn) for a wall at rest: unknowns p, u, iv, w on rows iy0..ny-1
plus p(ny); equations: the axis closure at iy0 (4 rows), continuity and the
three momentum equations (weighted by r and d0) on iy0+1..ny-1, the v equation
at ny-1 kept with p(ny), and continuity at the wall (d1n).  The momentum rows
read B dx/dt = A x (B = d0 r, A = the lambda part); generalised eigenvalues
A x = s B x, finite ones only (|beta| > 1e-10 |alpha|).  Prints the largest
real parts.  --scan: the largest growth rate over all (ix, m) of the grid.
"""
import argparse

import numpy as np
import scipy.linalg as sl

NV = 4
P, U, V, W = 0, 1, 2, 3


def grid(ny, nz, h):
    i = np.arange(ny + 1)
    y = np.tanh(h * i / ny) / np.tanh(h) if abs(h) > 1e-10 else i / ny
    iy0 = np.zeros(nz + 1, int)
    for m in range(nz + 1):
        k = 0
        while not (y[k + 3] * (nz - 0.5) >= m - 1):
            k += 1
        iy0[m] = k
    return y, iy0


def derivs(y, ny, nz, iy0):
    pder = np.zeros((ny, 3, 3))
    for iy in range(1, ny):
        M = np.array([[(y[iy - 1 + j] - y[iy])**(2 - i) for j in range(3)] for i in range(3)])
        d1 = np.linalg.solve(M, [0, 1, 0])
        M2 = np.array([[(3 - i) * (y[iy - 1 + j] - y[iy])**(2 - i) for j in range(3)] for i in range(3)])
        t = [sum(d1[j + 1] * (y[iy + j] - y[iy])**(3 - i) for j in (-1, 0, 1)) for i in range(3)]
        d0 = np.linalg.solve(M2, t)
        tt = np.zeros(3)
        for j in (-1, 0, 1):
            hh = y[iy + j] - y[iy]
            tt[0] += d0[j + 1] * (2 * hh + 2 * y[iy + j]); tt[1] += d0[j + 1]
        pder[iy, 0], pder[iy, 1], pder[iy, 2] = d0, d1, np.linalg.solve(M, tt)
    M = np.array([[(y[ny - 2 + j] - y[ny])**(2 - i) for j in range(3)] for i in range(3)])
    d1n = np.linalg.solve(M, [0, 1, 0])
    dc4 = np.zeros((nz + 1, 2, 3))
    for k in (0, 1):
        for iz in range(k, nz + 1):
            M = np.zeros((3, 3)); M[0] = [1, 0, 0]
            for i in range(2):
                for j in range(3):
                    M[1 + i, j] = y[j + iy0[iz]]**(iz - k + 2 * i)
            dc4[iz, k] = np.linalg.solve(M, [1, 0, 0])
    if nz >= 2:
        dc4[0, 1] = dc4[2, 1]
    dc = np.zeros((nz + 1, 4, 3))
    dc[:, 0] = dc4[:, 0]; dc[:, 1] = dc4[:, 0]; dc[:, 2] = dc4[:, 1]; dc[:, 3] = dc4[:, 1]
    return pder, d1n, dc


def line_eigs(y, iy0, pder, d1n, dc, ny, alpha, m, nu, axis='ref'):
    am = abs(m); n0 = iy0[am]
    nrow = ny - n0                       # rows n0..ny-1
    N = NV * nrow + 1                    # + p(ny)

    def idx(iy, k):
        if iy == ny:
            return N - 1 if k == P else None   # wall: u, v, w = 0
        return NV * (iy - n0) + k

    A = np.zeros((N, N)); B = np.zeros((N, N))
    e = 0
    for k in range(NV):                  # closure
        for j in range(3):
            A[e, idx(n0 + j, k)] += dc[am, k, j]
        e += 1
    rm = float(m)
    q = None
    if axis == 'limit' and y[0] == 0:
        dd = y[1] * y[2]**3 - y[2] * y[1]**3
        q = (y[2]**3 / dd, -y[1]**3 / dd)
    for ia in range(n0 + 1, ny):
        rows = {}
        for k in range(NV):
            rows[k] = ({}, {})            # A-coefficients, B-coefficients: (iy, var) -> value
        for j in (-1, 0, 1):
            d0, d1, drd = pder[ia, 0, j + 1], pder[ia, 1, j + 1], pder[ia, 2, j + 1]
            r = y[ia + j]; ri = 1 / r if ia + j > 0 else 0.0
            lapl = drd - d0 * (alpha**2 * r + rm**2 * ri)
            c = ia + j

            def add(eq, var, a=0.0, b=0.0):
                Ad, Bd = rows[eq]
                Ad[(c, var)] = Ad.get((c, var), 0) + a
                Bd[(c, var)] = Bd.get((c, var), 0) + b
            add(P, U, a=d0 * alpha * r); add(P, V, a=-(d1 * r)); add(P, W, a=d0 * rm)
            add(U, P, a=-(alpha * d0 * r)); add(U, U, a=nu * lapl, b=d0 * r)
            add(V, P, a=-(d1 * r - d0)); add(V, V, a=nu * (lapl - d0 * ri), b=d0 * r)
            add(V, W, a=nu * 2 * rm * d0 * ri)
            add(W, P, a=-(rm * d0)); add(W, V, a=nu * 2 * rm * d0 * ri)
            add(W, W, a=nu * (lapl - d0 * ri), b=d0 * r)
        if q is not None and ia == 1 and n0 == 0:
            d0 = pder[1, 0, 0]
            for jj, qq in ((1, q[0]), (2, q[1])):
                if am == 1:
                    rows[U][0][(jj, U)] = rows[U][0].get((jj, U), 0) - nu * d0 * rm**2 * qq
                elif am in (0, 2):
                    for eq, ot in ((V, W), (W, V)):
                        rows[eq][0][(jj, eq)] = rows[eq][0].get((jj, eq), 0) - nu * d0 * (rm**2 + 1) * qq
                        rows[eq][0][(jj, ot)] = rows[eq][0].get((jj, ot), 0) + nu * 2 * rm * d0 * qq
        for k in range(NV):
            Ad, Bd = rows[k]
            for (c, var), a in Ad.items():
                i = idx(c, var)
                if i is not None:
                    A[e, i] += a
            for (c, var), b in Bd.items():
                i = idx(c, var)
                if i is not None:
                    B[e, i] += b
            e += 1
    # wall continuity d1n . v (v(ny) = 0)
    A[e, idx(ny - 2, V)] = d1n[0]; A[e, idx(ny - 1, V)] = d1n[1]
    e += 1
    assert e == N, (e, N)
    # B is singular (constraint rows): drop the infinite eigenvalues, which
    # eig can return as huge finite numbers (beta ~ round-off, |s| ~ 1e13)
    al, be = sl.eig(A, B, right=False, homogeneous_eigvals=True)
    fin = np.abs(be) > 1e-10 * np.abs(al)
    return al[fin] / be[fin]


def main():
    ap = argparse.ArgumentParser()
    for a in ('nx', 'ny', 'nz'):
        ap.add_argument(a, type=int)
    ap.add_argument('alpha0', type=float); ap.add_argument('htcoef', type=float); ap.add_argument('Re', type=float)
    ap.add_argument('--ix', type=int, default=None); ap.add_argument('--m', type=int, default=None)
    ap.add_argument('--axis', default='ref'); ap.add_argument('--scan', action='store_true')
    a = ap.parse_args()
    y, iy0 = grid(a.ny, a.nz, a.htcoef)
    pder, d1n, dc = derivs(y, a.ny, a.nz, iy0)
    nu = 1 / a.Re
    if a.scan:
        worst = []
        for m in range(0, a.nz + 1):
            for ix in range(0, a.nx + 1):
                if ix == 0 and m == 0:
                    continue
                w = line_eigs(y, iy0, pder, d1n, dc, a.ny, ix * a.alpha0, m, nu, a.axis)
                worst.append((w.real.max(), ix, m, iy0[m]))
        worst.sort(reverse=True)
        print('largest growth rates (Re s, ix, m, iy0):')
        for t in worst[:10]:
            print('  %+.4e  ix %3d  m %3d  iy0 %3d (rows %d)' % (t[0], t[1], t[2], t[3], a.ny - t[3]))
        print('unstable lines: %d of %d' % (sum(t[0] > 0 for t in worst), len(worst)))
    else:
        w = line_eigs(y, iy0, pder, d1n, dc, a.ny, a.ix * a.alpha0, a.m, nu, a.axis)
        w = w[np.argsort(-w.real)]
        print('ix %d m %d iy0 %d: largest eigenvalues' % (a.ix, a.m, iy0[abs(a.m)]))
        for s in w[:6]:
            print('  %+.6e %+.6ei' % (s.real, s.imag))


if __name__ == '__main__':
    main()
