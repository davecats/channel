#!/usr/bin/env python3
"""Where the energy of a pipe field file sits: per radius, over ix and |m|.

  fieldspec.py vfield.dat

Prints the largest |V| (iy, r, ix, m, component), and per radius row group
the energy in the upper third of the ix and |m| ranges relative to the total
(a resolution / instability check), plus the energy per ix and per |m| bands.
"""
import sys

import numpy as np

sys.path.insert(0, __import__('os').path.dirname(__file__))
from pipestats import read_field  # noqa: E402


def main():
    d, nx, ny, nz, y, iy0, data = read_field(sys.argv[1])
    m = np.arange(-nz, nz + 1)
    E = np.zeros((ny + 1, nx + 1, nz + 1))
    big = (0, None)
    p = 0
    for iy in range(1, ny + 1):
        keep = iy >= iy0[np.abs(m)]
        nm = int(keep.sum())
        blk = data[p:p + 3 * nm * (nx + 1)].reshape(nx + 1, nm, 3)
        p += 3 * nm * (nx + 1)
        a = np.abs(blk)
        mm = m[keep]
        e = (a**2).sum(2)
        e[0, mm == 0] = 0
        np.add.at(E[iy], (slice(None), np.abs(mm)), e)
        k = np.unravel_index(np.argmax(np.where(np.isfinite(a), a, np.inf)), a.shape)
        if a[k] > big[0] or not np.isfinite(a[k]):
            big = (a[k], (iy, y[iy], k[0], mm[k[1]], 'uvw'[k[2]]))
            if not np.isfinite(a[k]):
                break
    print('time', d.get('time'), ' max |V| %.3g at iy %d r %.4f ix %d m %d comp %s' % ((big[0],) + big[1]))
    print('  iy      r      E_tot   ix>2nx/3   |m|>2nz/3  ix-peak  m-peak  (fractions of row energy)')
    for iy in list(range(1, 12)) + list(range(12, ny + 1, 6)):
        t = E[iy].sum()
        if t == 0:
            continue
        fx = E[iy, 2 * nx // 3:, :].sum() / t
        fm = E[iy, :, 2 * nz // 3:].sum() / t
        print('%4d %7.4f %10.3e %10.3e %10.3e %7d %7d' % (
            iy, y[iy], t, fx, fm, np.argmax(E[iy].sum(1)), np.argmax(E[iy].sum(0))))
    ex = E.sum((0, 2)); em = E.sum((0, 1))
    print('energy per ix band (of 8):', ' '.join('%.1e' % b.sum() for b in np.array_split(ex, 8)))
    print('energy per |m| band (of 8):', ' '.join('%.1e' % b.sum() for b in np.array_split(em, 8)))


if __name__ == '__main__':
    main()
