# Pipe flow

The pipe geometry of F&F (`ff` with a `cyl.in` deck) is a port of dns-pipe (Luchini & Quadrio, CPL) to this code base: the same
discretisation (Fourier in the axial and azimuthal directions, three-point compact finite
differences in r, p, u, v, w solved together as 4x4 block-tridiagonal lines, azimuthal modes
truncated near the axis by iy0(m)), with F&F's transposes, FFTs and GPU kernels. Sources in
`src/pipe`; tests in `tests/pipe` (bit-for-bit against dns-pipe data, `ctest -R pipe`).

## Build and run

    cmake -B build -DCHANNEL_BUILD_PIPE=ON ...     # default ON with GNU Fortran (CPU) and nvfortran (NVIDIA)
    cmake --build build              # ff, and the links channel and pipe to it

The run directory needs `cyl.in` (one of the decks here, renamed) and the start field named by
`restart_file`. Output: `Runtime.dat` (one line per step: time, wall shear -dU/dr, centreline
velocity, flow rate, fluctuation energy, CFL*deltat, deltat) and `vfield<n>.dat` every
`dt_field` (dns-pipe's field format; the counter restarts at 1 on every run).

    cp examples/pipe/retau180.in run/cyl.in
    python3 tools/pipe/initfield.py run/cyl.in run/init.dat --amp 0.05 --noise 1e-4
    cd run && CHANNEL_NPY=4 mpiexec -n 4 ../build/ff

Units: radius 1, `Re` = 1/nu, `meanflowx` = int u r dr = U_b/2, so `Re=5300`, `meanflowx=0.25`
is Re_b = U_b D/nu = 5300. `cflmax` > 0 adapts deltat; `time_from_restart=yes` continues the
time of the start field.

## Decks

| deck | grid nx x ny x nz | Re_b | Re_tau | use |
|---|---|---|---|---|
| `retau180.in` | 128 x 80 x 128, L = 4 pi R, htcoef 1.2 | 5300 | 180 | validation (El Khoury et al. 2013) |
| `retau550.in` | 384 x 224 x 384, L = 4 pi R, htcoef 1.5 | 19000 | 550 | dy+ 0.74 (wall) .. 4.1 (axis), dx+ 9, r dtheta+ 4.5 |
| `retau500.in` | 512 x 160 x 256, L = 8 pi R | 8500 | ~300 | benchmark (short) |
| `small.in`, `medium.in`, `big.in` | 32..256 | 5300 | 180 | benchmarks (fixed deltat, 10 steps) |

Re_tau 180 (`retau180.in`, averaged over t = 800..1800 = 34 R/u_tau): Re_tau 180.8 (El Khoury
181.1), U_c/U_b 1.309 (1.307), peak rms+ axial 2.668 (2.671), radial 0.863 (0.862), azimuthal
1.065 (1.064), uv+ 0.716 (0.716).

## Environment

| variable | meaning |
|---|---|
| `CHANNEL_NPY` | ranks in r (the others split x and z) |
| `CHANNEL_PIPE_YSPLIT` | rows per r rank: `cost[:f]` (default, f = 0.58: solve cost by lines per row, rhs uniform), `uniform`, `fft`, or a list of first rows |
| `CHANNEL_PIPE_AXIS` | `limit` (default): row 1 uses the r -> 0 limits of the viscous 1/r terms (second order at the axis); `ref`: dns-pipe's rows (first order there; the tests use it) |
| `CHANNEL_PIPE_CFL` | `ref` (default, dns-pipe): maxima of \|u\|/dx, \|v\|/dr, \|w\|/(r dtheta) per radius taken separately and added; `point`: added at each point, as F&F's channel solver does. `point` with `cflmax=1.0` gives ~1.5x larger steps and ran stably at Re_tau 180 |
| `CHANNEL_PIPE_CFL_DIAG=1` | print the CFL terms of the limiting rows (every 200 steps) |
| `CHANNEL_PIPE_TIMING=1` | mean wall time per step of each stage at the end |
| `CHANNEL_PIPE_SOLVE_BATCHES`, `CHANNEL_PIPE_SOLVE_TIMING=1` | batches of the pipelined r solve; its timing |

Performance (MI300A, amdflang): Re_tau 550 deck 657 ms/step on 1 GPU, 197 ms/step on 4 GPUs of
one node (3.3x).

## Tools (`tools/pipe`, Python 3 + numpy; scipy for lineeig, matplotlib for plots)

| script | does |
|---|---|
| `initfield.py deck out.dat` | Poiseuille + perturbations in the low modes + noise in all modes |
| `interpfield.py src.dat deck out.dat` | a field onto another grid (modes copied, linear in r), noise in the new modes |
| `pipestats.py out.txt vfield*.dat --tmin T --runtime Runtime.dat` | mean and rms profiles in wall units |
| `compare_elkhoury.py stats.txt 180_Re_1.dat [plot.png]` | against El Khoury et al. (2013) data |
| `pipecheck.py diff\|energy\|bessel\|besselcheck` | field differences, energy, exact Bessel-profile decay test |
| `fieldspec.py`, `fieldgrowth.py` | energy per (radius, ix, \|m\|); growing modes between fields |
| `lineeig.py nx ny nz alpha0 htcoef Re [--scan]` | eigenvalues of one line's linear operator (spurious growing modes) |
