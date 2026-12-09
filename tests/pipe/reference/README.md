# Reference data of the pipe target

`../data` is produced by dns-pipe (P. Luchini, M. Quadrio; CPL code, commit 602c394), the code
whose discretisation the pipe target ports, compiled **unmodified**:

```bash
python3 -I gen_reference.py <dns-pipe checkout> <CPL 2015 directory>
```

## CPL

dns-pipe needs `oldsymbolic.cpl`, which only pre-2018 CPL versions ship (none of the public
archive at cplcode.net, which starts in 2020-12).  CPL 2015-Sep works with three adaptations to a
current gcc/glibc, none of which changes the numerics:

1. a plain `math.h` with the prototypes of the double math functions in the CPL directory (CPL's
   header parser searches there first and cannot read glibc's `math.h`; gcc uses the system one);
2. `-fcommon` (gcc >= 10 defaults to `-fno-common`);
3. `-fpermissive` (gcc >= 14 turns implicit declarations and pointer mismatches into errors).

Library objects: `CC="gcc -m64 -O3 -fcommon" sh ./setup -s 'CC="gcc -m64 -O3 -fcommon"'` in the CPL
directory.  The generator compiles with `CC="gcc -m64 -O3 -fcommon -fpermissive" makecpl`.

## Case

nx, ny, nz = 4, 24, 8; alpha0 = 0.5, htcoef = 1.2, Re = 3000, meanflowx = 0.25 (flow-rate
correction active), deltat = 0.002, serial.  iy0 = 0 0 0 2 4 7 10 14 18: modes 0..2 reach the
axis, the others start off it.  nxd = 8; the azimuthal transform size nzd(iy) varies with radius.

## Files

| File | Content |
|---|---|
| `cyl.in` | the deck (restart_file = S0.dat) |
| `steps.in` | the same deck for 11 steps with a field after every step (the pipe executable's end-to-end test) |
| `init.dat` | perturbed Poiseuille flow (seed 20261201), ix <= 2, abs(m) <= 4, shapes regular at the axis |
| `S0.dat` | init.dat after 100 steps: the start field of every test (dns-pipe vfield format) |
| `setup.bin` | int32 nx, ny, nz, nxd; float64 y(0:ny); int32 iy0(0:nz), nzd(0:ny); float64 (d0, d1, drd) for iy = 1..ny-1, j = -1..1; d10(-1:1), d1n(-1:1); dc(iz, ieq, j) for iz = 0..nz, ieq = 0..3, j = 0..2 (last index fastest) |
| `V0.bin` | V after start-up (S0 plus row 0 from the axis closure) |
| `rhsK.bin`, `oldK.bin` | V and oldrhs after buildrhs of substep K = 1, 2, 3 |
| `solK.bin` | V after linsolve of substep K |
| `VK.bin` | V after computeflowrate of substep K (V3 = one full step) |
| `flowx.bin` | flowx after the step |
| `step1.dat`, `step10.dat` | fields after 1 and 10 steps of the pipe executable, `*.runtime` its Runtime.dat |

## Second set: `../data_x6`

`gen_reference.py ... x6`: the same case with nx = 5, so that the 6 axial modes divide over 2 and 3
ranks (tests of the x/z split): `init.dat`, `S0.dat`, `steps.in`, `step1.dat`, `step10.dat` and their
`.runtime`, no dumps.

Dumps of V (`dumpV` in `dump.cpl`): complex128 (u, v, w) for iy = 0..ny, ix = 0..nx,
iz = -nz..nz where iy >= iy0(abs(iz)), last index fastest.  oldrhs dumps: iy = 1..ny-1 and
iy >= iy0 + 1.  `../vfield.py` reads both formats.
