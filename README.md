# Fast&Fourier (F&F)

<img align="left" src=".cover_title.png" width="400"> <br/><br/><br/><br/><br/><br/><br/><br/><br/><br/><br/>

Fast&Fourier (F&F) is a DNS code for the incompressible Navier-Stokes
equations in two wall-bounded geometries:

- **plane channel**: Fourier expansions in the
  periodic streamwise and spanwise directions, compact wall-normal operators;
- **circular pipe**: a port of dns-pipe (Luchini &
  Quadrio) with Fourier expansions in the axial and azimuthal directions and
  three-point compact finite differences in the radius; see
  [Pipe Flow](#pipe-flow).

Both share MPI decomposition in the wall-parallel and wall-normal directions,
the transposes, the FFT backends and optional GPU acceleration on NVIDIA and AMD.
One executable, `ff`, runs either geometry; see [Running](#running).

<img align="left" src=".cover_pic.png">
<p>
<br/><br/><br/><br/><br/>
Turbulent Couette flow<br/>
at a friction Reynolds number of Re_tau = 500<br/>
3 752 787 600 DoF
</p>
<br clear="left"/>

## Current Features

- Plane channel flow and pipe flow on the same machinery, from one executable (`ff`).
- CPU builds with GNU or Intel-like Fortran compilers, MPI, and FFTW.
- GPU builds for NVIDIA/NVHPC with cuFFT, cuSPARSE, CUDA runtime, and optional NCCL.
- GPU builds for AMD/Cray or LLVM Flang with hipfort, hipFFT, hipSPARSE, and optional RCCL.
- MPI x/z decomposition for Fourier transposes.
- Distributed wall-normal solves using a hierarchical y-Schur solver.
- Optional autotuning of MPI decomposition, y-Schur pass hierarchy, and y-solve batch sizes.
- Constant streamwise/spanwise flow-rate correction or prescribed mean pressure gradients.
- Optional passive scalar fields, or one active scalar (Boussinesq buoyancy along x).
- Optional pressure and `dpdy` post-processing.
- Optional raw convection-velocity/statistics output through the `[convvelo]` input section.

## Repository Layout

The two geometries are siblings: `src/channel/` holds what only the plane
channel uses, `src/pipe/` what only the pipe uses, and `src/common/` the
machinery both share. Inside `src/channel/` the files are split by *who owns a
file*: `src/channel/physics/` is the layer a user changes to solve a different
problem; everything else is machinery that a normal case never needs to touch.
See [`src/channel/README.md`](src/channel/README.md) for which file to edit for
which change.

```text
src/ff.f90                   The executable `ff`: picks the geometry, runs it
src/common/                  Shared by both geometries
  numerics/                  Grid and decomposition, run state, the spectral <->
                             physical round trip and its products, banded LU
  fft/                       FFT backends (FFTW, cuFFT, hipFFT)
  mpi/                       Transposes
  gpu/                       NCCL/RCCL C bridge and Fortran communication wrapper
  util/                      Environment options, scratch workspace, profiler
                             markers, build-time switches (build_options.h)
src/channel/                 Plane channel
  physics/                   The equations, their operators, the boundary
                             conditions, the start field -- what you edit
  numerics/                  Compact stencils and the wall-normal component
                             solve every channel problem goes through
  linsolve/                  Compact and wall-normal line solvers
  io/                        Input deck, restart files, diagnostics, pressure
                             and convvelo output
  run/                       Case setup, time-stepping driver, MPI autotune
  post/                      post_pressure and post_convvelo executables
  test/                      Fortran test programs
src/pipe/                    Circular pipe: grid, right-hand side, coupled
                             radial solve, I/O, driver; test/
cmake/                       CMake helper modules; channel_tests.cmake,
                             pipe_tests.cmake and ff_tests.cmake define the tests
tests/channel/, tests/pipe/  Test input and reference data
examples/channel/, examples/pipe/   Example input decks
tools/channel/, tools/pipe/  Python tools of each geometry
tools/hunter/                Build/job scripts for Hunter (HLRS)
postpro/                     Python post-processing of channel output
```

Two file extensions are used beyond `.f90`: `.fypp` is a source expanded by
[fypp](https://github.com/aradi/fypp) before compilation, and `.fypph` is a
shared definition file included by them. Expansion happens into the build tree;
the generated `.f90` is never committed.

## Dependencies

Required for the standard CPU build:

- CMake 3.16 or newer
- Fortran 2008 compiler
- C compiler
- MPI with the Fortran `mpi_f08` interface
- FFTW 3 double-precision library
- Python 3, used by CTest helper scripts

Additional NVIDIA GPU build requirements:

- NVHPC Fortran compiler
- CUDA Toolkit
- cuFFT, cuSPARSE, CUDA runtime
- Optional NCCL for `CHANNEL_COMM=nccl`

Additional AMD GPU build requirements:

- Cray Fortran or LLVM Flang configured for AMD offload
- hipfort with hip, hipFFT, and hipSPARSE
- Optional RCCL for `CHANNEL_COMM=nccl`

## Build

### CPU With MPI And FFTW

```bash
cmake -S . -B build -DCMAKE_Fortran_COMPILER=mpifort
cmake --build build -j
ctest --test-dir build --output-on-failure
```

If CMake finds plain `f95` before your MPI wrapper, set
`-DCMAKE_Fortran_COMPILER=mpifort` explicitly.

MPI is required. Single-rank runs are just `-np 1`.

### NVIDIA GPU

Load the NVHPC and CUDA environment first, then configure with `nvfortran`:

```bash
cmake -S . -B build-nvhpc \
  -DCMAKE_Fortran_COMPILER=nvfortran \
  -DCMAKE_C_COMPILER=nvc \
  -DCMAKE_CUDA_ARCHITECTURES=90
cmake --build build-nvhpc -j
```

Set `NCCL_ROOT_DIR` or the usual `NCCL_HOME`/`LD_LIBRARY_PATH` hints if NCCL is
not in a standard location.

### AMD GPU

On Cray systems, load the PrgEnv/ROCm/hipfort modules and configure with the
compiler wrapper:

```bash
cmake -S . -B build-amd -DCMAKE_Fortran_COMPILER=ftn
cmake --build build-amd -j
```

For LLVM Flang, the current CMake path is configured for AMD offload and uses
`gfx942` in the compiler flags. Adjust `CMakeLists.txt` if your target GPU differs.

On HLRS Hunter, `tools/hunter/build_hunter_amd.sh` (LLVM Flang) and
`tools/hunter/build_hunter_cray.sh` (CCE) load the modules, build hipfort when
needed, and configure and build; `tools/hunter/hunter_job.pbs` is a job script
and `tools/hunter/hunter_mpiexec.sh` the launcher that binds each rank to its APU.

### The Pipe Target

The pipe is built into `ff` by default with GNU Fortran (CPU) and nvfortran
(NVIDIA GPU); with the other compilers, add `-DCHANNEL_BUILD_PIPE=ON` to the
configure line above, e.g. `tools/hunter/build_hunter_amd.sh -DCHANNEL_BUILD_PIPE=ON`:

```bash
cmake -S . -B build -DCHANNEL_BUILD_PIPE=ON ...   # compiler options as above
cmake --build build -j
```

Without it, `ff pipe` stops with a message saying so.

It runs on the FFTW (CPU), CUDA (NVIDIA) and HIP (AMD, tested with LLVM Flang)
backends. `ctest -R pipe` runs its tests, which compare against dns-pipe's
reference data (`tests/pipe`).

### Physics Options

One choice about the problem is made at build time rather than in `dns.in`,
because it selects which stencil rows close the wall and how the mesh is
stretched:

```bash
cmake -S . -B build -DCHANNEL_HALF_CHANNEL=ON   # half channel
```

It defaults to `OFF`. The `physics_options_compile` test keeps the guarded code
building, but nothing checks that the numbers it produces are correct; validate
against a known case before relying on it.

The scalar wall condition used to be a second such option,
`CHANNEL_PHI_NEUMANN`. It is `[scalars] bc` in the deck now, per scalar — see
*Input File* below.

## Running

The build produces one executable, `ff`, and next to it the links `channel`
and `pipe` to it. `ff` decides which geometry to run, in this order:

1. from its argument: `ff channel` or `ff pipe`;
2. from the name it was started under: `channel` or `pipe`;
3. from the deck in the working directory: `dns.in` runs the channel, `cyl.in`
   the pipe. With both, or neither, it stops and says so.

So `mpirun -np 4 /path/to/build/ff` in a case directory does the right thing,
and scripts that start `build/channel` or `build/pipe` keep working.

### Channel

Run from a case directory containing `dns.in`. If `Dati.cart.out` is absent and
`time_from_restart = false`, the code generates a parabolic initial mean profile plus
small random perturbations.

```bash
mpirun -np 4 /path/to/build/ff
```

For example:

```bash
mkdir -p runs/kmm1987
cp examples/channel/kmm1987/dns.in runs/kmm1987/
cd runs/kmm1987
mpirun -np 4 /path/to/build/ff
```

The code writes output in the current working directory.

## Pipe Flow

The pipe (`ff` with `cyl.in`) solves the flow in a circular pipe of radius 1 with
dns-pipe's discretisation: Fourier in the axial (`x`) and azimuthal (`z`, integer
wavenumber `m`) directions, three-point compact finite differences in the radius
(`y`), and `p`, `u`, `v`, `w` solved together as 4x4 block-tridiagonal lines.
Azimuthal modes are truncated towards the axis. It reuses F&F's transposes,
FFTs, MPI decomposition and GPU kernels, so it runs on CPUs and on NVIDIA and
AMD GPUs.

A run directory needs `cyl.in` (one of the decks in `examples/pipe`, renamed) and
the start field named by its `restart_file`:

```bash
mkdir -p runs/pipe180
cp examples/pipe/retau180.in runs/pipe180/cyl.in
python3 tools/pipe/initfield.py runs/pipe180/cyl.in runs/pipe180/init.dat --amp 0.05 --noise 1e-4
cd runs/pipe180
CHANNEL_NPY=4 mpirun -np 4 /path/to/build/ff
```

Units: radius 1, `Re` = 1/nu, `meanflowx` = int u r dr = U_b/2, so `Re = 5300`
with `meanflowx = 0.25` is a bulk Reynolds number U_b D/nu = 5300 (Re_tau 180).
Output: `Runtime.dat`, one line per step (time, wall shear, centreline velocity,
flow rate, fluctuation energy, CFL*deltat, deltat), and `vfield<n>.dat` every
`dt_field`, in dns-pipe's field format.

The `retau180.in` deck reproduces the El Khoury et al. (2013) Re_tau 180 pipe
statistics. [`examples/pipe/README.md`](examples/pipe/README.md) describes the
decks, the `CHANNEL_PIPE_*` environment variables and the Python tools in
`tools/pipe` (start fields, interpolation, statistics, comparison with reference
data).

## Input File

The input file is INI-like. Comments may start with `#`, `!`, or `;`.

```ini
[mesh]
nx = 95
ny = 128
nz = 80
alfa0 = 0.5
beta0 = 1.0
stretching = 1.5
ymin = 0.0
ymax = 2.0

[velocity]
ni = 2800.0
meanpx = 0.0
meanpz = 0.0
meanflowx = 2.0
meanflowz = 0.0
u0 = 0.0
uN = 0.0
perturbation_amplitude = 1.0e-3

[scalars]
nPhi = 0
meantx = 0.0
meantb = 0.0
t0 = 0.0
tN = 0.0
bc = dirichlet

[timestepping]
deltat = 0.0
cflmax = 0.6
time = 0.0
dt_field = 25.0
dt_save = 25.0
t_max = 1000.0
time_from_restart = false
nstep = 200000
```

Important fields:

- `nx`, `nz`: maximum stored Fourier mode indices in the homogeneous directions.
  The arrays store `nx + 1` streamwise modes and `2*nz + 1` spanwise modes.
- `ny`: wall-normal interval count. The physical walls are at `0` and `ny`; ghost
  rows extend storage to `-1:ny+1`.
- `alfa0`, `beta0`: fundamental wavenumbers. The physical periods are
  `Lx = 2*pi/alfa0` and `Lz = 2*pi/beta0`.
- `stretching`: hyperbolic-tangent wall-normal clustering parameter.
- `ni`: Reynolds number in the code's chosen velocity and half-height scaling.
  Internally the solver uses `1/ni` as the viscous coefficient.
- `meanflowx`, `meanflowz`: target integrated flow rates across the full channel.
  With `ymin = 0`, `ymax = 2`, `meanflowx = 2` gives unit bulk velocity.
- `meanpx`, `meanpz`: imposed mean pressure-gradient terms. Leave them zero when
  enforcing constant flow rate.
- `u0`, `uN`: streamwise wall velocities at the lower and upper walls.
- `perturbation_amplitude`: size of the random perturbation added to the generated
  start field when no restart file is present. Ignored when restarting.
- `seed`: optional, zero or positive. Makes that generated start field
  reproducible: for a given build, the same seed gives a bit-for-bit identical
  field on any number of ranks and under any `CHANNEL_NPY`. Between different
  compilers the field agrees to a few ULP rather than exactly, because the
  complex exponential and the `tanh` mesh stretching come from each compiler's
  own math library. Omit `seed` and the field is drawn from the unseeded
  generator, so every restartless run starts differently and cannot be compared
  with any other.
- `deltat = 0`: let the code choose the time step from `cflmax`.
- `dt_field`: interval for `Dati.cart.<i>.out` field snapshots.
- `dt_save`: interval for overwriting `Dati.cart.out`; use a negative value to
  disable periodic restart saves.
- `time_from_restart`: if `true`, the starting time is read from `Dati.cart.out`;
  if `false`, the input `time` is used.

For passive scalars, set `nPhi > 0` and add `pr = ...` with one Prandtl number per
scalar.

- `bc`: the wall condition on each scalar, `dirichlet` (equivalently
  `isothermal`) or `neumann` (`isoflux`). Optional; `dirichlet` if absent.
- `t0`, `tN`: what the wall rows are set to at the lower and upper wall. Under
  `dirichlet` that is the wall value of the scalar; under `neumann` it is
  `dphi/dy` there, in the global `+y` sense at both walls — so uniformly cooled
  walls with a volumetric source are `t0 = +g`, `tN = -g`. Either way the row
  constrains the total instantaneous field, uniformly in `x`, `z` and `t`.
- `bc`, `t0` and `tN` take **either one value, meaning the same for every
  scalar, or one per scalar**. Any other count is an error rather than a
  silently truncated list:

  ```ini
  [scalars]
  nPhi = 6
  pr   = 0.025 0.4 1 0.025 0.4 1
  bc   = dirichlet dirichlet dirichlet neumann neumann neumann
  t0   = 0 0 0   25  400  1000
  tN   = 0 0 0  -25 -400 -1000
  ```

  which carries both conditions over the same velocity field, so the two can be
  compared without also comparing two samples.
- `meantb`: if nonzero, the bulk `INT(phi) dy` of every scalar is held at this
  value by a uniform volumetric source. The correction field solves the same
  Helmholtz problem with *homogeneous* rows, which under `neumann` means
  zero-gradient, so it adds no wall flux and the imposed `t0`/`tN` stay exact.
- `sink`: what balances the wall heat flux. `uniform` (default) is the `meantb`
  correction above. `velocity` adds `-gamma*u` (fully developed flow heated
  along x), `gamma = (1/(Re*Pr))*(tN - t0)/meanflowx`, which balances the wall
  fluxes exactly; needs `bc = neumann` and `meanflowx /= 0`.
- `ri`: makes the scalar active (needs `nPhi = 1`): the explicit Boussinesq
  force `ri*phi` along `+x`, i.e. `ri = Gr/Re^2` with gravity along `-x`.

## Optional Convvelo Output

Add a `[convvelo]` section to compute raw velocity/scalar correlation fields during
the run:

```ini
[convvelo]
output_mode = minimal
direct = false
t_start = 100.0
dt_compute = 1.0
dt_write = 50.0
```

`output_mode` may be `full`, `minimal` or `none`. The output files are
`convvelo.bin` or `convvelo.<i>.bin`, with a companion `*.fields` layout file.

`direct = true` additionally accumulates the convection velocity numerator
`<u* du/dt>` online, with `du/dt` from a three-point centred difference over
consecutive timesteps. Each `dt_compute` trigger becomes a three-step burst
(the trigger step is taken as `n-1`, so the sample centres one timestep later),
and the reconstruction statistics move to the centre step so both estimates
share a time and a denominator. It adds `u_cross_dtu`, `v_cross_dtv`,
`w_cross_dtw` and `t_cross_dtt` to the field set, unions in the energies they
are divided by, and writes a `<name>.timing` text sidecar with the step sizes
the triplets saw. `output_mode = none` with `direct = true` gives a direct-only
run, which is roughly three times cheaper in memory than `full`.

Only the imaginary part of `<u* du/dt>` is kept -- it is the whole numerator --
so the dt fields go to disk as purely imaginary complex numbers. Note the
estimator is band limited: for a mode travelling at `c`, the difference returns
`c*sinc(kx*c*deltat)`, so it underestimates the small scales.
`postpro/evaluate_convvelo.py` inverts that in closed form and masks the modes
where `kx*c*deltat` exceeds `pi/2`, which cannot be corrected. `post_convvelo`
refuses `direct = true`: saved fields are `dt_field` apart, not one timestep.

## Runtime Environment

Common controls:

| Variable | Meaning |
| --- | --- |
| `CHANNEL_NPY` | Number of wall-normal MPI slabs. |
| `CHANNEL_NPXZ` | Number of wall-parallel MPI groups. |
| `CHANNEL_MPI_AUTOTUNE` | `off`, `false`, or `0` disables autotuning; `report` prints a recommendation without applying it. |
| `CHANNEL_MPI_AUTOTUNE_REPEATS` | Timed repeats per autotune candidate. |
| `CHANNEL_Y_SOLVER` | Select y solver path, if manually overriding autotuning. |
| `CHANNEL_Y_PIPELINE_BATCHES` | Force the pipelined LU y-solver batch count; must be at least `1`. |
| `CHANNEL_Y_PIPELINE_TIMING` | Print detailed pipelined LU timing when set. |
| `CHANNEL_Y_SCHUR_PASSES` | Manual y-Schur hierarchy, e.g. `2x4`; product must equal `CHANNEL_NPY`. |
| `CHANNEL_Y_SCHUR_EXCHANGE` | `auto`, `alltoall`, or `allgather`. |
| `CHANNEL_OVERLAPPING` | Enable overlap of communication and computation where supported. |
| `CHANNEL_COMM` | `mpi`, `auto`, or `nccl`; `nccl` also selects RCCL on AMD builds. |
| `CHANNEL_DISABLE_RESTART_WRITE` | Skip final `Dati.cart.out` write, useful for profiling. |
| `CHANNEL_EXIT_AFTER_MPI_AUTOTUNE` | Exit after input parsing and decomposition/autotune setup. Useful for validating case files cheaply. |
| `CHANNEL_YS_BATCH_MAX_COMPLEX` | Cap y-solve complex workspace. |
| `CHANNEL_YS_CHUNK_NX` | Cap local x columns per y-line chunk. |
| `CHANNEL_YS_FORCE_CUSTOM_GPSV` | Force the built-in pentadiagonal solver instead of vendor sparse batched solve. |

Manual decomposition must satisfy:

```text
nproc = CHANNEL_NPXZ * CHANNEL_NPY
CHANNEL_NPXZ divides nx + 1
CHANNEL_NPXZ divides nzd
```

where `nzd = 3*nz`, possibly adjusted by the FFT-fit logic.

## Output Files

- `Runtimedata`: time, wall gradients, flow rates, pressure-gradient correction,
  runtime proxy, time step, then the skin friction `Cf = 2 tau_w/u_b^2` at the
  lower and at the upper wall (`u_b` = flow rate/(`ymax - ymin`)). The terminal
  line carries the same columns followed by `Nu` at the lower and upper wall of
  each scalar.
- `Runtimedata.phi`: `nPhi` columns per group, in order — time, `dphi/dy` at the
  lower wall, `dphi/dy` at the upper wall, `INT(phi) dy`, the bulk-pinning
  correction, the mean scalar value at the lower and at the upper wall, then its
  plane variance `<phi'^2>` at the lower and at the upper wall, then the Nusselt
  number at the lower and at the upper wall and the mixing-cup bulk value
  `phi_m = INT <u phi> dy / INT <u> dy`. `Nu = q_w D_h/(phi_w - phi_m)` with
  `D_h = 2 (ymax - ymin)` and `q_w` the flux into the fluid (`-dphi/dy` at the
  lower wall, `+dphi/dy` at the upper one); an insulated wall has `Nu = 0`. Under
  `bc = neumann` the gradient groups are constants, equal to `t0`/`tN`, and the
  wall value and variance are what move; under `bc = dirichlet` the wall value is
  `t0`/`tN` and the variance is identically zero, since a value row holds every
  mode but the mean at zero.
- `Dati.cart.out`: restart file.
- `Dati.cart.<i>.out`: field snapshots at `dt_field`.
- `pField<i>.dat`, `dpdyField<i>.dat`: generated by `post_pressure`.
- `convvelo*.bin`, `convvelo*.bin.fields`: generated by `[convvelo]` or
  `post_convvelo`.

Restart files are binary stream files containing a small metadata header followed by
the complex spectral field. The metadata must match `dns.in`; the code stops on
mismatch.

The header records the mesh but **not** `nPhi`, so the reader checks the file's
size instead: the components are whole `(ny+3, 2*nz+1, nx+1)` blocks, and the
size says how many of them there are. Raising `nPhi` against an older file used
to read past the end of it silently. To grow (or shrink, or reorder) the scalars
of an existing restart without touching the mesh:

```bash
postpro/add_restart_scalars.py Dati.cart.out Dati.cart.6phi.out --scalars 1 2 3 1 2 3
```

which here gives six scalars, the new three starting from copies of the old
three — near equilibrium rather than from a profile that has to relax. `0` in
place of an index gives a zero-filled scalar. Use `postpro/interpolate_restart.py`
instead when the mesh changes.

## Post-Processing Executables

`post_pressure` scans the current directory for `Dati.cart.*.out`, computes pressure
and `dpdy`, and writes one file pair per snapshot:

```bash
mpirun -np 4 /path/to/build/post_pressure
```

`post_convvelo` scans `Dati.cart.*.out`, accumulates convvelo statistics according
to the `[convvelo]` section in `dns.in`, and writes a raw statistics file:

```bash
mpirun -np 4 /path/to/build/post_convvelo
```

The Python scripts in `postpro/` and `tools/channel/export_scalar_raw_statistics.py` are utilities
for converting or deriving statistics from the binary output. They require the
Python scientific stack used by the local scripts (`numpy`, `xarray`, `dask`, `xrft`,
and related dependencies).

## Examples

Two paper-inspired input decks are included:

- `examples/channel/kmm1987/dns.in`: full channel-flow case based on
  Kim, Moin & Moser (1987), with `Lx = 4*pi`, `Lz = 2*pi`, and parameters chosen
  for the code's constant-bulk-flow convention.
- `examples/channel/mfu_jm1991/dns.in`: minimal-flow-unit case based on
  Jimenez & Moin (1991), using `Re = 3000`, `Lx = pi`, and `Lz = 0.30*pi`.

`examples/pipe/` holds the pipe decks (`cyl.in` format), from small benchmark
cases to Re_tau 180 and 550; see [`examples/pipe/README.md`](examples/pipe/README.md).

The channel examples reproduce the intended physical boxes and forcing style, not the
exact numerical discretization of the papers. The papers used Chebyshev wall-normal
expansions; F&F uses compact wall-normal operators. A random start also needs
a long transient before meaningful statistics can be compared.

References:

- Kim, Moin & Moser (1987), `https://chaosbook.org/library/KimJFM87.pdf`
- Jimenez & Moin (1991), `https://torroja.dmt.upm.es/pubs/1990s/jim_moin_91.pdf`

## Authors

- Dr.-Ing. Davide Gatti
- Dr.-Ing. Jonathan Neuhauser

The code has been developed using Claude Code with the Opus and Fable models.

## Known Limitations

- Geometries are the plane channel and the circular pipe, both periodic in the
  homogeneous directions.
- No immersed-boundary or arbitrary geometry support.
- Runtime input is INI-based only; old positional `dns.in` files are obsolete.
- Restart metadata must exactly match the case file; the code does not interpolate
  or resize a restart itself. Use `postpro/interpolate_restart.py` (mesh) or
  `postpro/add_restart_scalars.py` (scalars) first.
- The CPU build uses FFTW; GPU builds use vendor FFT/sparse libraries and depend
  strongly on the compiler environment.
- `CHANNEL_COMM=nccl` requires NCCL/RCCL discovery at CMake configure time.
- The example cases are starting points. Reproducing paper-quality statistics needs
  equilibrated restart fields, sufficient averaging time, and a resolution study.
