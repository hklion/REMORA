# REMORA and Oceananigans on the DoubleGyre problem

`run_bench.py` times the wind-driven double gyre of `Exec/DoubleGyre` in REMORA and in
[Oceananigans](https://github.com/CliMA/Oceananigans.jl) on the same machine, at the same
grid and time step, and prints the wall time per step and per cell per step.

- `inputs_doublegyre.in`: the REMORA inputs, with `@...@` fields the script fills.
- `double_gyre.jl`: the same problem as an Oceananigans `HydrostaticFreeSurfaceModel`.

## Set-up

Install Julia with [juliaup](https://github.com/JuliaLang/juliaup), then the packages into
this directory's project (`CUDA` only for GPU runs):

```
curl -fsSL https://install.julialang.org | sh
cd Tests/perf/oceananigans
julia --project=. -e 'using Pkg; Pkg.add(["Oceananigans", "CUDA"]); Pkg.precompile()'
```

Build REMORA in Release, with MPI for CPU runs and with CUDA (without MPI) for GPU runs:

```
cmake -S . -B build_cpu -DCMAKE_BUILD_TYPE=Release -DREMORA_ENABLE_MPI=ON
cmake --build build_cpu -j 4 --target remora_exec
cmake -S . -B build_cuda -DCMAKE_BUILD_TYPE=Release -DREMORA_ENABLE_CUDA=ON \
      -DAMReX_CUDA_ARCH=<arch> -DREMORA_ENABLE_MPI=OFF
cmake --build build_cuda -j 4 --target remora_exec
```

## Running

```
python3 Tests/perf/oceananigans/run_bench.py \
    --remora build_cpu/Exec/remora_exec --remora-gpu build_cuda/Exec/remora_exec \
    --sizes 64x128x32 128x256x32 256x512x32 --configs cpu:1 cpu:4 gpu --work bench
```

- `cpu:N` runs REMORA on N MPI ranks, one thread each, and Oceananigans on N Julia
  threads. REMORA's domain is cut into at least N boxes along y first (`boxes` column).
- `gpu` runs both on one GPU.
- Each run takes `--warmup` untimed steps (default 10) and then `--steps` timed ones
  (default 50). The warm-up covers Julia's compilation and the first steps of both models.
  REMORA's time is the sum of its `Timestep time` lines (`remora.v = 1`); Oceananigans' is
  the wall time of the `time_step!` loop, with a device synchronisation at the end on GPU.
- `dt` defaults to the largest whole second that keeps the barotropic Courant number per
  substep at 0.5 and the horizontal-diffusion number `nu dt / dx^2` at 0.05 (3600 s at
  most); `--dt` overrides it. Both models use the same `dt`.
- The table also gives the volume-mean kinetic energy and the largest |u| (cell-centred)
  at the last step. They should agree to within a few per cent; a large difference means
  the two set-ups have drifted apart. Results go to `<work>/results.csv`, logs to
  `<work>/<model>_<config>_<size>/`.

## What is matched and what is not

Matched:

- Domain 1000 km x 2000 km x 500 m, flat bottom, uniform levels, slip walls.
- Wind stress `-0.05 cos(2 pi y / Ly)` N/m2 on u, linear bottom drag `rdrag = 8e-7` m/s.
- Beta plane `f = 7.3e-5 + 2e-11 (y - Ly/2)`.
- Linear EOS with REMORA's `R0 / rho0` factor folded into the expansion coefficients,
  `g = 9.81` in both.
- Laplacian viscosity and diffusivity 1280 m2/s; vertical viscosity and diffusivity
  1 m2/s, implicit in both.
- Third-order upwind horizontal advection of momentum and tracers; temperature and
  salinity, initial profiles from `REMORA_InitAnalyticProb_DoubleGyre.H`.
- No output during the timed steps.

Not matched, because the models differ:

- Time stepping: REMORA uses the ROMS scheme (AB3 momentum, leapfrog-trapezoidal
  tracers). Oceananigans uses quasi-second-order Adams-Bashforth.
- Barotropic mode: REMORA takes `nfast + 1` LF-AM3 predictor-corrector substeps of
  `dt / ndtfast` (30 for `ndtfast = 20`), each with two right-hand-side evaluations.
  Oceananigans takes `--substeps` forward-backward substeps (default `ndtfast`) with its
  own averaging filter. `--substeps 30` matches the substep count rather than `ndtfast`.
- Vertical advection: REMORA is fourth-order centred; Oceananigans uses the
  third-order upwind scheme in all three directions.
- Free surface: REMORA's layers follow the free surface (terrain-following
  coordinates); Oceananigans runs on a static z grid here.
- Momentum mixing: REMORA uses the ROMS stress-tensor form, Oceananigans `nu lap u`.

These change both the work per step and the stable time step. Comparing the time per simulated day at each model's own largest
stable `dt` is a separate measurement that this script does not make.
