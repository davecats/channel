#!/usr/bin/env python3
"""Checks on pipe field files (dns-pipe format).

  pipecheck.py diff A.dat B.dat
      max |A - B| per component relative to max |A|, and where.
  pipecheck.py energy f1.dat f2.dat ...
      time and total kinetic energy 1/2 int |V|^2 r dr (per unit 2 pi L,
      mean mode included), the fluctuation part, and the ratio to the previous
      file; flags any increase.
  pipecheck.py bessel deck.in out.dat [--swirl A] [--axial B] [--noise e]
      start field u = B J0(j01 r), w = A J1(j11 r) (mode ix = 0, m = 0),
      optional noise in all other modes (as initfield.py).
  pipecheck.py besselcheck --swirl A --axial B f1.dat ...
      error of u and w against B J0(j01 r) e^{-nu j01^2 t}, A J1(j11 r) e^{-nu j11^2 t}.
Both Bessel profiles are exact Navier-Stokes solutions without forcing
(meanflowx = 0): the swirl's w^2/r is balanced by the radial pressure gradient.
"""
import sys

import numpy as np

sys.path.insert(0, __import__('os').path.dirname(__file__))
from pipestats import read_field  # noqa: E402

J01 = 2.404825557695773
J11 = 3.831705970207512


def besselj(n, x):
    tau = np.linspace(0, np.pi, 2001)
    f = np.cos(n * tau[None, :] - np.asarray(x)[:, None] * np.sin(tau)[None, :])
    tz = getattr(np, "trapezoid", None) or np.trapz
    return tz(f, tau, axis=1) / np.pi


def unpack(path):
    d, nx, ny, nz, y, iy0, data = read_field(path)
    m = np.arange(-nz, nz + 1)
    V = np.zeros((ny + 1, nx + 1, 2 * nz + 1, 3), complex)
    p = 0
    for iy in range(1, ny + 1):
        keep = iy >= iy0[np.abs(m)]
        nm = int(keep.sum())
        V[iy][:, keep, :] = data[p:p + 3 * nm * (nx + 1)].reshape(nx + 1, nm, 3)
        p += 3 * nm * (nx + 1)
    return d, y, V


def diff(a, b):
    da, y, A = unpack(a)
    db, _, B = unpack(b)
    print('times', da.get('time'), db.get('time'))
    for c, nm in enumerate('uvw'):
        D = np.abs(A[..., c] - B[..., c])
        k = np.unravel_index(np.argmax(D), D.shape)
        ref = np.abs(A[..., c]).max()
        print('  %s: max|A-B| %.3e  rel %.3e  at iy %d ix %d m %d' % (
            nm, D[k], D[k] / ref, k[0], k[1], k[2] - (A.shape[2] - 1) // 2))


def energy(files):
    prev = None
    for f in files:
        d, y, V = unpack(f)
        nz = (V.shape[2] - 1) // 2
        w = np.full(V.shape[1:3], 2.0)
        w[0, :] = 1.0
        e = (np.abs(V)**2).sum(3)
        row = (e * w[None]).sum((1, 2))
        mean = e[:, 0, nz]
        tz = getattr(np, "trapezoid", None) or np.trapz
        tot = 0.5 * tz(row * y, y)
        fl = 0.5 * tz((row - mean) * y, y)
        flag = ''
        r = ''
        if prev is not None:
            r = '%.6f' % (tot / prev)
            if tot > prev * (1 + 1e-12):
                flag = '  <-- INCREASE'
        print('t %10.5f  E %.10e  E_fluct %.6e  ratio %s%s' % (float(d['time']), tot, fl, r, flag))
        prev = tot


def bessel_init(deck, out, A, B, noise):
    import subprocess
    import os
    here = os.path.dirname(os.path.abspath(__file__))
    subprocess.run([sys.executable, os.path.join(here, 'initfield.py'), deck, out, '--amp', '0',
                    '--noise', str(noise)], check=True)
    d, nx, ny, nz, y, iy0, data = read_field(out)
    data = data.copy()
    # mode (ix 0, m 0) of each row: rows store ix-major, m inner; find offsets
    m = np.arange(-nz, nz + 1)
    p = 0
    u = B * besselj(0, J01 * y)
    w = A * besselj(1, J11 * y)
    for iy in range(1, ny + 1):
        keep = iy >= iy0[np.abs(m)]
        nm = int(keep.sum())
        z = int(np.flatnonzero(m[keep] == 0)[0])
        o = p + 3 * z
        data[o] = u[iy] if iy < ny else 0
        data[o + 1] = 0
        data[o + 2] = w[iy] if iy < ny else 0
        p += 3 * nm * (nx + 1)
    with open(out, 'r+b') as f:
        f.seek(1024 + 8 * (ny + 1) + 4 * (nz + 1))
        f.write(data.astype('<c16').tobytes())


def bessel_check(files, A, B):
    for f in files:
        d, y, V = unpack(f)
        nz = (V.shape[2] - 1) // 2
        t, nu = float(d['time']), 1.0 / float(d['Re'])
        u = B * besselj(0, J01 * y) * np.exp(-nu * J01**2 * t)
        w = A * besselj(1, J11 * y) * np.exp(-nu * J11**2 * t)
        su, sw = V[1:, 0, nz, 0], V[1:, 0, nz, 2]
        eu = np.abs(su - u[1:]).max() / max(abs(B), 1e-300)
        ew = np.abs(sw - w[1:]).max() / max(abs(A), 1e-300)
        print('t %8.4f  max err u %.3e  w %.3e  (amplitudes now u %.6f w %.6f; |v| max %.2e)' % (
            t, eu, ew, np.exp(-nu * J01**2 * t), np.exp(-nu * J11**2 * t), np.abs(V[1:, 0, nz, 1]).max()))


def main():
    a = sys.argv[1:]
    if a[0] == 'diff':
        diff(a[1], a[2])
    elif a[0] == 'energy':
        energy(a[1:])
    elif a[0] in ('bessel', 'besselcheck'):
        A = B = 0.0
        noise = 0.0
        rest = []
        i = 1
        while i < len(a):
            if a[i] == '--swirl':
                A = float(a[i + 1]); i += 2
            elif a[i] == '--axial':
                B = float(a[i + 1]); i += 2
            elif a[i] == '--noise':
                noise = float(a[i + 1]); i += 2
            else:
                rest.append(a[i]); i += 1
        if a[0] == 'bessel':
            bessel_init(rest[0], rest[1], A, B, noise)
        else:
            bessel_check(rest, A, B)
    else:
        print(__doc__)


if __name__ == '__main__':
    main()
