#!/usr/bin/env python3
"""Perturbed laminar start field for the pipe, as a dns-pipe field file.

  initfield.py deck.in out.dat [--amp 0.03] [--seed 1] [--lam 1.0]

Grid as pipe_default_grid (tanh stretching, iy0(m) rule); mean axial velocity
lam * 4 meanflowx (1 - r^2) (Poiseuille with the deck's flow rate
meanflowx = int u r dr), plus random (u, v, w) in modes ix = 1..4,
|m| = 1..6 with radial shape r^|m| (1 - r^2), amplitude amp each, and noise
of amplitude --noise (default 1e-4) in every other stored mode with ix >= 1
or m != 0 (shape r^min(|m|, 2) (1 - r^2)), so that no mode starts at zero.
The solver's first step makes it solenoidal.
"""
import argparse
import re

import numpy as np

HEADER = 1024


def read_deck(path):
    d = {}
    for line in open(path):
        for k, v in re.findall(r'(\w+)\s*=\s*([^\s]*)', line):
            d[k] = v
    return d


def g6(x):
    return '%g' % x


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('deck')
    ap.add_argument('out')
    ap.add_argument('--amp', type=float, default=0.03)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--lam', type=float, default=1.0)
    ap.add_argument('--noise', type=float, default=1e-4)
    ap.add_argument('--noise-pow', type=int, default=2,
                    help='noise shape r^min(|m|, p) (1 - r^2); p >= nz gives the regular r^|m|')
    a = ap.parse_args()
    d = read_deck(a.deck)
    nx, ny, nz = int(d['nx']), int(d['ny']), int(d['nz'])
    alpha0, h, Re = float(d['alpha0']), float(d['htcoef']), float(d['Re'])
    q = float(d.get('meanflowx', 0))
    i = np.arange(ny + 1)
    if abs(h) < 1e-10:
        y = i / ny
        y[ny] = 1 - h
    else:
        y = np.tanh(h * i / ny) / np.tanh(h)
    iy0 = np.zeros(nz + 1, dtype=np.int32)
    for m in range(nz + 1):
        k = 0
        while not (y[k + 3] * (nz - 0.5) >= (m - 1)):
            k += 1
        iy0[m] = k
    rng = np.random.default_rng(a.seed)
    # V[iy, ix, iz + nz, comp]
    V = np.zeros((ny + 1, nx + 1, 2 * nz + 1, 3), complex)
    mabs = np.abs(np.arange(-nz, nz + 1))
    shape = (y[:, None, None]**np.minimum(mabs, a.noise_pow)[None, None, :]) * (1 - y**2)[:, None, None]
    for c in range(3):
        nse = rng.normal(size=(ny + 1, nx + 1, 2 * nz + 1)) + 1j * rng.normal(size=(ny + 1, nx + 1, 2 * nz + 1))
        V[:, :, :, c] = a.noise * shape * nse
    # ix = 0: real in physical space, V(-m) = conj V(m); the mean mode stays clean
    V[:, 0, :nz, :] = np.conj(V[:, 0, :nz:-1, :])
    V[:, 0, nz, :] = 0
    for ix in range(1, min(4, nx) + 1):
        for m in range(-min(6, nz), min(6, nz) + 1):
            if m == 0:
                continue
            shape = y**abs(m) * (1 - y**2)
            c = rng.normal(size=3) + 1j * rng.normal(size=3)
            V[:, ix, m + nz, :] = a.amp * shape[:, None] * c[None, :]
    V[:, 0, nz, 0] = a.lam * 4 * q * (1 - y**2)
    V[ny] = 0
    head = 'nx=%d\tny=%d\tnz=%d\n' % (nx, ny, nz)
    head += 'alpha0=%s\thtcoef=%s\tRe=%s\n' % (g6(alpha0), g6(h), g6(Re))
    head += 'meanflowx=%s\nu_conv=0\ntime=0\n' % g6(q)
    head = head.ljust(HEADER, '\n').encode()
    with open(a.out, 'wb') as f:
        f.write(head)
        f.write(y.astype('<f8').tobytes())
        f.write(iy0.astype('<i4').tobytes())
        for iy in range(1, ny + 1):
            for ix in range(nx + 1):
                for iz in range(-nz, nz + 1):
                    if iy < iy0[abs(iz)]:
                        continue
                    f.write(V[iy, ix, iz + nz, :].astype('<c16').tobytes())


if __name__ == '__main__':
    main()
