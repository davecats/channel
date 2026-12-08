#!/usr/bin/env python3
"""Which (row, ix, |m|) grow between pipe field files.

  fieldgrowth.py vfieldA.dat vfieldB.dat [...]

For consecutive files: the 12 (iy, ix, |m|) with the largest growth of the
energy E = |u|^2+|v|^2+|w|^2 (only cells with E_B above 1e-6 of the max),
and the growth of E summed per row and per |m|.
"""
import sys

import numpy as np

sys.path.insert(0, __import__('os').path.dirname(__file__))
from pipestats import read_field  # noqa: E402


def energy(path):
    d, nx, ny, nz, y, iy0, data = read_field(path)
    m = np.arange(-nz, nz + 1)
    E = np.zeros((ny + 1, nx + 1, nz + 1))
    p = 0
    for iy in range(1, ny + 1):
        keep = iy >= iy0[np.abs(m)]
        nm = int(keep.sum())
        blk = data[p:p + 3 * nm * (nx + 1)].reshape(nx + 1, nm, 3)
        p += 3 * nm * (nx + 1)
        e = (np.abs(blk)**2).sum(2)
        mm = m[keep]
        e[0, mm == 0] = 0
        np.add.at(E[iy], (slice(None), np.abs(mm)), e)
    return float(d['time']), y, iy0, E


def main():
    prev = None
    for f in sys.argv[1:]:
        t, y, iy0, E = energy(f)
        print('== %s t %.3f  E_total %.4e  max cell %.3e' % (f, t, E.sum(), E.max()))
        if prev is not None:
            t0, E0 = prev
            with np.errstate(divide='ignore', invalid='ignore'):
                g = E / E0
            g[~np.isfinite(g)] = 0
            g[E < 1e-6 * E.max()] = 0
            idx = np.argsort(g, axis=None)[::-1][:12]
            for k in idx:
                iy, ix, m = np.unravel_index(k, g.shape)
                print('   growth %9.3e  iy %3d r %.4f (iy0(m) %d)  ix %3d  |m| %3d  E %.3e'
                      % (g[iy, ix, m], iy, y[iy], iy0[m], ix, m, E[iy, ix, m]))
            er, er0 = E.sum((1, 2)), E0.sum((1, 2))
            em, em0 = E.sum((0, 1)), E0.sum((0, 1))
            with np.errstate(divide='ignore', invalid='ignore'):
                print('   row growth (iy 1..12):', ' '.join('%.2f' % v for v in (er / er0)[1:13]))
                print('   |m| growth (0..15):', ' '.join('%.2f' % v for v in (em / em0)[:16]))
                print('   |m| growth (top 8):', ' '.join('%.2f' % v for v in (em / em0)[-8:]))
        prev = (t, E)


if __name__ == '__main__':
    main()
