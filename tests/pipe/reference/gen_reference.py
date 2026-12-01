#!/usr/bin/env python3
"""Regenerate tests/pipe/data from the dns-pipe executable.

    python3 -I gen_reference.py <dns-pipe checkout> <CPL 2015 directory> [x6]

dns-pipe (Luchini/Quadrio, commit 602c394) is compiled unmodified with CPL 2015-Sep, the last CPL that
ships oldsymbolic.cpl (see README.md for the three adaptations a current gcc/glibc needs).  The script

  1. builds pipe (pipe.cpl) and dump (dump.cpl, which USEs the dns-pipe modules unchanged),
  2. writes init.dat (perturbed Poiseuille flow, regular at the axis) and runs it for SPINUP steps
     with pipe; the result is S0.dat, the start field of every test,
  3. runs dump from S0: setup.bin and the state after every call of one time step,
  4. runs pipe from S0 for 1 and 10 steps: step1.dat, step10.dat (+ their Runtime.dat).

With the argument x6 it writes the second, smaller set ../data_x6 instead: nx = 5 (6 axial modes,
so the pipe can split them over 2 or 3 ranks), the start field and steps 4 only (no dumps).
"""
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import vfield  # noqa: E402

NX, NY, NZ = 4, 24, 8
ALPHA0, HTCOEF, RE = 0.5, 1.2, 3000.0
FLOW = 0.25          # meanflowx: integral of u r dr for u = 1 - r^2
DT = 0.002
SPINUP = 100
SEED = 20261201
CC = 'gcc -m64 -O3 -fcommon -fpermissive'


def deck(t_max, dt_field, restart):
    return (f'nx={NX}\tny={NY}\tnz={NZ}\nalpha0={ALPHA0}\nhtcoef = {HTCOEF}\nRe={RE:g}\n'
            f'meanflowx={FLOW}\nu_conv=0.0\ndeltat={DT}\tt_max={t_max:.10g}\n'
            f'dt_field={dt_field:.10g}\ttime_from_restart=no\nrestart_file={restart}\n')


def grid():
    """y and iy0 as primcylsync.cpl computes them (htcoef > 0)."""
    i = np.arange(NY + 1)
    y = np.tanh(HTCOEF * (i / NY)) / np.tanh(HTCOEF)
    iy0 = np.zeros(NZ + 1, np.int32)
    for m in range(NZ + 1):
        k = 0
        while not (y[k + 3] * (NZ - 0.5) >= (m - 1) * 1.0):
            k += 1
        iy0[m] = k
    return y, iy0


def initial_field():
    y, iy0 = grid()
    rng = np.random.default_rng(SEED)
    V = np.zeros((NY + 1, NX + 1, 2 * NZ + 1, 3), complex)
    V[:, 0, NZ, 0] = 1 - y**2
    for ix in range(0, 3):
        for m in range(-4, 5):
            if ix == 0 and m <= 0:
                continue
            am = abs(m)
            shape_s = y**am * (1 - y**2)
            shape_v = y**(1 if am == 0 else am - 1) * (1 - y**2)
            c = 0.05 * (rng.standard_normal(3) + 1j * rng.standard_normal(3))
            V[:, ix, m + NZ] = np.stack([c[0] * shape_s, c[1] * shape_v, c[2] * shape_v], -1)
    for m in range(1, 5):
        V[:, 0, NZ - m] = np.conj(V[:, 0, NZ + m])
    for m in range(-NZ, NZ + 1):
        V[:iy0[abs(m)], :, m + NZ] = 0
    V[0] = 0
    hdr = vfield.make_header(NX, NY, NZ, ALPHA0, HTCOEF, RE, 'meanflowx', FLOW, 0.0, 0.0)
    return dict(header_text=hdr, nx=NX, ny=NY, nz=NZ, y=y, iy0=iy0, V=V)


def run(exe, workdir, nsteps, restart):
    """nsteps steps from restart; the loop writes at the start of a step, hence t_max = (n+1) dt."""
    os.makedirs(workdir)
    shutil.copy(restart, os.path.join(workdir, 'start.dat'))
    with open(os.path.join(workdir, 'cyl.in'), 'w') as f:
        f.write(deck((nsteps + 1) * DT, max(nsteps, 1) * DT, 'start.dat'))
    with open(os.path.join(workdir, 'stdout.txt'), 'w') as out:
        subprocess.run([exe], cwd=workdir, stdout=out, stderr=subprocess.STDOUT, check=True, timeout=1800)


def main():
    global NX
    dnspipe, cpl = map(os.path.abspath, sys.argv[1:3])
    x6 = len(sys.argv) > 3 and sys.argv[3] == 'x6'
    if x6:
        NX = 5
    data = os.path.join(os.path.dirname(HERE), 'data_x6' if x6 else 'data')
    os.makedirs(data, exist_ok=True)
    env = dict(os.environ, CC=CC, PATH=cpl + ':' + os.environ['PATH'])
    with tempfile.TemporaryDirectory() as tmp:
        b = os.path.join(tmp, 'build')
        os.makedirs(b)
        for f in ('pipe.cpl', 'pipedata.cpl', 'parbmat.cpl', 'parallel.cpl', 'primcylsync.cpl'):
            shutil.copy(os.path.join(dnspipe, f), b)
        shutil.copy(os.path.join(HERE, 'dump.cpl'), b)
        for prog in ('pipe', 'dump'):
            subprocess.run(['makecpl', prog], cwd=b, env=env, check=True,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        init = os.path.join(data, 'init.dat')
        vfield.write(init, initial_field())
        run(os.path.join(b, 'pipe'), os.path.join(tmp, 'spinup'), SPINUP, init)
        s0 = os.path.join(data, 'S0.dat')
        shutil.copy(os.path.join(tmp, 'spinup', 'vfield1.dat'), s0)
        if not x6:
            d = os.path.join(tmp, 'dump')
            run(os.path.join(b, 'dump'), d, 1, s0)
            for f in sorted(os.listdir(d)):
                if f.endswith('.bin'):
                    shutil.copy(os.path.join(d, f), data)
        for n in (1, 10):
            w = os.path.join(tmp, f'step{n}')
            run(os.path.join(b, 'pipe'), w, n, s0)
            shutil.copy(os.path.join(w, 'vfield1.dat'), os.path.join(data, f'step{n}.dat'))
            shutil.copy(os.path.join(w, 'Runtime.dat'), os.path.join(data, f'step{n}.runtime'))
        if not x6:
            with open(os.path.join(data, 'cyl.in'), 'w') as f:
                f.write(deck(2 * DT, DT, 'S0.dat'))
        # the pipe executable's end-to-end test: 10 steps (and one more that
        # is never written), a field after every step
        with open(os.path.join(data, 'steps.in'), 'w') as f:
            f.write(deck(11 * DT, DT, 'S0.dat'))
    print('reference data written to', data)


if __name__ == '__main__':
    main()
