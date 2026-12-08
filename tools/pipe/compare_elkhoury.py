#!/usr/bin/env python3
"""Compare pipestats.py profiles with El Khoury et al. (2013), 180_Re_1.dat.

  compare_elkhoury.py stats.txt ElKhoury/180_Re_1.dat [plot.png]

Prints Re_tau, U_c/U_b, peak values and their y+, and U+, rms+ and uv+ at a
few y+ (the reference interpolated to ours); with plot.png draws both.
Columns of 180_Re_1: (1-r) y+ Uz+ Uz/Ub ur_rms+ ut_rms+ uz_rms+ uzur+ dUz/dr+.
pipestats: y+ r U+ u_rms+ (axial) v_rms+ (radial) w_rms+ (azimuthal) uv+ ...
"""
import sys

import numpy as np


def load_ref(path):
    hdr = {}
    rows = []
    for line in open(path):
        if line.startswith('%'):
            continue
        if '=' in line:
            k, v = line.split('=')
            hdr[k.strip()] = float(v)
            continue
        if line.strip():
            rows.append([float(x) for x in line.split()])
    return hdr, np.array(rows)


def main():
    ours = np.loadtxt(sys.argv[1])
    head = open(sys.argv[1]).readline().split()
    retau = float(head[head.index('Re_tau') + 1])
    ub = float(head[head.index('U_b') + 1])
    ut = float(head[head.index('u_tau') + 1])
    hdr, ref = load_ref(sys.argv[2])
    o = {'y+': ours[:, 0], 'U+': ours[:, 2], 'uz': ours[:, 3], 'ur': ours[:, 4], 'ut': ours[:, 5],
         'uv': ours[:, 6]}
    o = {k: v[::-1] for k, v in o.items()}       # increasing y+
    r = {'y+': ref[:, 1], 'U+': ref[:, 2], 'ur': ref[:, 4], 'ut': ref[:, 5], 'uz': ref[:, 6],
         'uv': ref[:, 7]}
    r = {k: v[::-1] for k, v in r.items()}
    uc_ours = o['U+'][-1] * ut / ub
    print('Re_tau  ours %.2f  ref %.2f' % (retau, hdr['Re_tau']))
    print('u_tau/U_b ours %.5f  ref %.5f' % (ut / ub, hdr['u_tau/U_b']))
    print('U_c/U_b ours %.4f  ref %.4f' % (uc_ours, ref[0, 3]))
    for k in ('uz', 'ur', 'ut'):
        io, ir = np.argmax(o[k]), np.argmax(r[k])
        print('peak %s_rms+  ours %.4f at y+ %.1f   ref %.4f at y+ %.1f'
              % (k, o[k][io], o['y+'][io], r[k][ir], r['y+'][ir]))
    io, ir = np.argmax(np.abs(o['uv'])), np.argmax(np.abs(r['uv']))
    print('peak |uv+|   ours %.4f at y+ %.1f   ref %.4f at y+ %.1f'
          % (abs(o['uv'][io]), o['y+'][io], abs(r['uv'][ir]), r['y+'][ir]))
    print('%7s ' % 'y+' + ' '.join('%15s' % k for k in ('U+', 'uz_rms+', 'ur_rms+', 'ut_rms+', '|uv+|')))
    for yp in (1, 5, 10, 15, 30, 50, 100, 150, 180):
        if yp > o['y+'][-1]:
            continue
        vals = []
        for k in ('U+', 'uz', 'ur', 'ut', 'uv'):
            a = np.interp(yp, o['y+'], o[k])
            b = np.interp(yp, r['y+'], r[k])
            if k == 'uv':
                a, b = abs(a), abs(b)
            vals.append('%6.3f/%6.3f' % (a, b))
        print('%7.1f ' % yp + ' '.join('%15s' % v for v in vals))
    print('(ours/ref)')
    if len(sys.argv) > 3:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        ax[0].semilogx(r['y+'], r['U+'], 'k-', label='El Khoury et al. 2013')
        ax[0].semilogx(o['y+'], o['U+'], 'C0--', label='pipe (this run)')
        ax[0].set_xlabel('$(1-r)^+$'); ax[0].set_ylabel('$U_z^+$'); ax[0].legend()
        for k, lab, c in (('uz', '$u_{z,rms}^+$', 'C0'), ('ur', '$u_{r,rms}^+$', 'C1'),
                          ('ut', '$u_{\\theta,rms}^+$', 'C2')):
            ax[1].plot(r['y+'], r[k], 'k-', lw=1)
            ax[1].plot(o['y+'], o[k], '--', color=c, label=lab)
        ax[1].plot(r['y+'], np.abs(r['uv']), 'k-', lw=1)
        ax[1].plot(o['y+'], np.abs(o['uv']), '--', color='C3', label="$|\\langle u_z u_r\\rangle^+|$")
        ax[1].set_xlabel('$(1-r)^+$'); ax[1].set_xlim(0, 181); ax[1].legend()
        ax[1].set_title('black: El Khoury et al. 2013')
        fig.tight_layout()
        fig.savefig(sys.argv[3], dpi=120)


if __name__ == '__main__':
    main()
