# `src/channel` — the plane channel

`src/channel` holds everything only the plane channel uses; `src/common` is the
machinery it shares with the pipe (`src/pipe`): grid and decomposition, run
state, transforms, transposes, FFTs. Inside, the files are split by who owns
them:

```text
physics/    the equations, their operators, the wall conditions, the start field
numerics/   compact stencils and the wall-normal component solve
linsolve/   compact, y-line and y-Schur solvers
io/         the deck, restart files, diagnostics, pressure, convvelo
run/        case setup, the time loop, the MPI autotune
post/       post_pressure and post_convvelo
test/       the Fortran test programs
```

## `physics/` — the layer you change

Everything else is machinery. `physics/` is the problem being solved. If you
are adapting Fast&Fourier (F&F) to a different flow, these are the files, and
for most changes there is exactly one.

| I want to change… | Edit |
| --- | --- |
| Reynolds number, box size, mesh, scalars, flow rate, wall velocities | nothing here — `dns.in`, see the README's *Input File* section |
| what the wall condition **is** (values), including in time | `physics/channel_bcs.f90` → `apply_wall_values` |
| which nodes a wall condition **constrains** (rows) | `physics/channel_bcs.f90` → `setup_boundary_conditions` |
| the field a restartless run starts from | `physics/initial_condition.f90` |
| make that field reproducible | nothing here — `[velocity] seed` in `dns.in` |
| the viscous operators | `physics/channel_operators.fypph` |
| the nonlinear terms, the right-hand side, the mean-flow correction | `physics/channel_equations.fypp` |
| the wall condition on a scalar — isothermal or isoflux | nothing here — `[scalars] bc`, see the README's *Input File* section |
| make a scalar active (Boussinesq buoyancy, gravity along x) | nothing here — `[scalars] ri`; the terms are `rhs_buoyancy_real` in `physics/channel_equations.fypp` |
| half channel | neither — a CMake option, see below |

`src/common/numerics/channel_state.f90` is the run state itself (fields,
physical parameters, clock), shared with the pipe. You read it constantly; you
rarely change it.

## The equations

Incompressible Navier–Stokes in velocity–vorticity form. Wall-parallel
derivatives are algebraic in each Fourier mode, so each mode is a pair of
wall-normal problems,

```
v   :  lambda*(D^2 - k^2) v  -  ni*(D^2 - k^2)^2 v  =  explicit terms
eta :  lambda*eta           -  ni*(D^2 - k^2) eta   =  explicit terms
```

plus one Helmholtz problem per scalar. Each operator is written **once**
in `channel_operators.fypph` and used by both halves of its equation — the
implicit half assembled into the banded matrix as a slice `j = -2:2`, the
explicit half applied at a single offset. That is the point of the file: these
expressions were once written twice, hundreds of lines apart and in different
notations, so a change to the viscous model could be applied to one half and
silently not the other. **Change the operator there and both halves follow.**

## Compile-time options

One choice is made at build time, not in the deck:

```bash
cmake -S . -B build -DCHANNEL_HALF_CHANNEL=ON   # half channel
```

It stays compile-time because it selects which stencil rows close the wall and
how the mesh is stretched; making it runtime would put a branch in kernels that
execute for every mode on every substep. The `physics_options_compile` test
keeps the guarded branches building, but **nothing checks that their numbers are
right** — if you rely on it, validate it against a case you know.

The scalar wall condition was a second such option, `CHANNEL_PHI_NEUMANN`. It is
now `[scalars] bc` in the deck, chosen per scalar, because the rows are
assembled on the host once per run and no kernel ever branches on them — so
there was nothing to pay for it. `scalar_wall_closure` and
`scalar_isoflux_balance` check that both conditions produce the right numbers,
which the compile-only check never did.

## Two rules that are not style

Both come from how this code reaches the GPU, and breaking either produces a
build failure or a dead kernel rather than a warning.

1. **Shared code that runs inside `!$omp target` must be a fypp macro, not a
   procedure.** A `declare target` procedure called across a module boundary
   does not survive `nvlink`. This is why `channel_operators.fypph` and
   `stencil_macros.fypph` are macro files rather than modules of functions.

2. **A module that declares `declare target` variables must not `use` anything.**
   `nvfortran` fails to resolve such variables inside downstream target regions
   when the declaring module also has `use` statements. `channel_state.f90`,
   `channel_grid.f90` and `stencil_coefficients.f90` are use-free for this
   reason (the first two are in `src/common/numerics`). If you add state, add
   it to one of those, not to a module that
   computes something.

A corollary worth knowing when you change a hot path: a macro should take *the
text of each call site's own expressions* rather than fixed variable names. Then
neither call site changes its storage, the generated Fortran for the kernel is
unchanged, and you can prove it by diffing the expanded output instead of
having to benchmark.

## After you change something

Almost every test drives its own `test_*` program rather than the `channel`
binary — `seeded_start_field` and `scalar_isoflux_balance` are the exceptions —
so a green `ctest` is necessary and not sufficient. Run the binary on your own case and check its exit
status too:

```bash
ctest --test-dir build -j8
mpirun -np 2 build/channel        # from a directory holding dns.in
```

If the change is meant to preserve behaviour, the cheap proof is to compare
output against the parent commit with both trees built using `FFTW_ESTIMATE`
instead of `FFTW_PATIENT` (`src/common/fft/ffts.fypp`) — `FFTW_PATIENT` re-plans per
run, so CPU output is not otherwise reproducible at ULP level.

A run with **no** restart file can only be compared with another if the deck
sets `[velocity] seed`. With a seed the start field is a pure function of the
deck — bit-for-bit identical at any rank count and any `CHANNEL_NPY` for a given
build, which is what `ctest -R seeded_start_field` checks. Across compilers it
agrees only to a few ULP: the mixer returns identical bits, but the complex
exponential and the `tanh` mesh come from each compiler's math library. Without
a seed the field comes from the unseeded intrinsic generator and differs every
run.

`seeded_start_field` fails on this GPU box, along with every other multi-rank
GPU test, for the environmental reason documented in the build notes — not
because of the seed.
