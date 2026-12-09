#!/usr/bin/env python3
"""Interpolate a pipe field file onto the grid of another deck.

  interpfield.py src.dat deck.in out.dat [--noise 1e-5] [--seed 1]

The target grid is the deck's (pipe_default_grid: tanh stretching, iy0 rule).
Fourier modes are copied (ix <= min(nx), |m| <= min(nz)), each mode is
interpolated linearly in r between the source rows (the source's axis row 0:
the mean axial velocity of row 1, other components and modes 0; rows below a
mode's iy0 are 0).  Modes the source does not have (ix > nx_src or
|m| > nz_src) get radially smooth noise c(ix, m) r^min(|m|, 2) (1 - r^2) of
amplitude --noise (one random coefficient per mode and component, ix = 0
conjugate-symmetric).  The header takes Re, alpha0, htcoef, meanflowx from the
deck, time 0.  The first time step makes the field solenoidal.
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from initfield import read_deck, g6, HEADER  # noqa: E402
from pipestats import read_field  # noqa: E402


def target_grid(ny, nz, h):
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
    return y, iy0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('src'); ap.add_argument('deck'); ap.add_argument('out')
    ap.add_argument('--noise', type=float, default=1e-5)
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    ds, sx, sy, sz, ys, iys, data = read_field(a.src)
    # source: V[iy, ix, iz + sz, c]
    ms = np.arange(-sz, sz + 1)
    S = np.zeros((sy + 1, sx + 1, 2 * sz + 1, 3), complex)
    p = 0
    for iy in range(1, sy + 1):
        keep = iy >= iys[np.abs(ms)]
        nm = int(keep.sum())
        S[iy][:, keep, :] = data[p:p + 3 * nm * (sx + 1)].reshape(sx + 1, nm, 3)
        p += 3 * nm * (sx + 1)
    S[0, 0, sz, 0] = S[1, 0, sz, 0]
    d = read_deck(a.deck)
    nx, ny, nz = int(d['nx']), int(d['ny']), int(d['nz'])
    h = float(d['htcoef'])
    y, iy0 = target_grid(ny, nz, h)
    cx, cz = min(nx, sx), min(nz, sz)
    rng = np.random.default_rng(a.seed)
    C = a.noise * (rng.normal(size=(nx + 1, 2 * nz + 1, 3)) + 1j * rng.normal(size=(nx + 1, 2 * nz + 1, 3)))
    C[0, :nz, :] = np.conj(C[0, :nz:-1, :])
    C[0, nz, :] = 0
    C[:cx + 1, nz - cz:nz + cz + 1, :] = 0          # modes the source has
    m = np.arange(-nz, nz + 1)
    mpow = np.minimum(np.abs(m), 2)
    head = 'nx=%d\tny=%d\tnz=%d\n' % (nx, ny, nz)
    head += 'alpha0=%s\thtcoef=%s\tRe=%s\n' % (g6(float(d['alpha0'])), g6(h), g6(float(d['Re'])))
    head += 'meanflowx=%s\nu_conv=0\ntime=0\n' % g6(float(d.get('meanflowx', 0)))
    with open(a.out, 'wb') as f:
        f.write(head.ljust(HEADER, '\n').encode())
        f.write(y.astype('<f8').tobytes())
        f.write(iy0.astype('<i4').tobytes())
        for iy in range(1, ny + 1):
            row = np.zeros((nx + 1, 2 * nz + 1, 3), complex)
            if iy < ny:
                r = y[iy]
                k = int(np.clip(np.searchsorted(ys, r) - 1, 0, sy - 1))
                t = (r - ys[k]) / (ys[k + 1] - ys[k])
                src = (1 - t) * S[k] + t * S[k + 1]
                row[:cx + 1, nz - cz:nz + cz + 1, :] = src[:cx + 1, sz - cz:sz + cz + 1, :]
                row += C * (r**mpow * (1 - r**2))[None, :, None]
            keep = iy >= iy0[np.abs(m)]
            f.write(np.ascontiguousarray(row[:, keep, :]).astype('<c16').tobytes())
    print('wrote %s: %dx%dx%d from %dx%dx%d, noise %g in the new modes' % (a.out, nx, ny, nz, sx, sy, sz, a.noise))


if __name__ == '__main__':
    main()
