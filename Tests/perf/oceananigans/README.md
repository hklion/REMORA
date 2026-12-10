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
- `--compare` also compares the final u, v, T and S cell by cell: the root-mean-square
  difference divided by REMORA's root-mean-square variation about its mean, and the
  correlation. After 610 steps (11 days) at 64x128x16 these were 0.3 % for u and v and
  below 0.02 % for T and S, with correlations of 1.00000, on CPU and GPU alike.
- `--launcher`, `--gpu-launcher` and `--julia-launcher` set the launch commands (default
  `mpirun -np {n}` for REMORA on CPU, none for the others); `{n}` is the rank or thread
  count.

## Perlmutter

Build both REMORA binaries with GNU make from a login node, as
`Tests/perf/perlmutter_phase1.sh` does; a CMake build with the Cray compiler wrappers stopped
there with `mpi.h: No such file or directory`. From the source tree:

```
source Build/saul-env.sh
cd Exec
make -j 16 COMP=gnu DEBUG=FALSE TEST=FALSE USE_ASSERTION=FALSE USE_MPI=TRUE USE_OMP=FALSE \
     USE_CUDA=FALSE USE_PNETCDF=FALSE
module load cudatoolkit
make -j 16 COMP=gnu DEBUG=FALSE TEST=FALSE USE_ASSERTION=FALSE USE_MPI=TRUE USE_OMP=FALSE \
     USE_CUDA=TRUE USE_PNETCDF=FALSE
ls REMORA3d.gnu.*.ex
```

The two configurations keep their objects apart, so one tree builds both. `TEST=FALSE` and
`USE_ASSERTION=FALSE` turn off the signalling-NaN fill and the assertions that
`Exec/GNUmakefile` turns on, which a timing should not include. The GPU binary is an MPI
build, run on one rank.

Install Julia with juliaup in your home directory and the packages from a login node, which
has internet access (compute nodes download nothing at run time once this is done):

```
curl -fsSL https://install.julialang.org | sh -s -- -y
cd Tests/perf/oceananigans
~/.juliaup/bin/julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
```

`Pkg.instantiate` installs the versions in `Manifest.toml` (Oceananigans 0.119.0 and
CUDA.jl 6.4.2, the ones checked here). CUDA.jl uses its own CUDA runtime, so no
`cudatoolkit` setting is needed on the Julia side. The first GPU run compiles its kernels,
which the warm-up steps absorb.

CPU node, 1 to 128 cores (REMORA as N MPI ranks, Oceananigans as N threads in one process,
each pinned to physical cores):

```
#!/bin/bash
#SBATCH -A m4304 -C cpu -q regular -N 1 -t 01:00:00 -J dg_cpu -o dg_cpu_%j.out
cd $HOME/REMORA      # the source tree
source Build/saul-env.sh
python3 Tests/perf/oceananigans/run_bench.py \
    --remora $(ls Exec/REMORA3d.gnu*.MPI.ex) \
    --launcher "srun -n {n} -c 2 --cpu-bind=cores" \
    --julia-launcher "srun -n 1 -c 256 --cpu-bind=cores" \
    --sizes 128x256x32 256x512x32 512x1024x32 \
    --configs cpu:1 cpu:16 cpu:64 cpu:128 --work $SCRATCH/dg_bench/cpu_$SLURM_JOB_ID
```

GPU node, one A100 each:

```
#!/bin/bash
#SBATCH -A m4304_g -C gpu -q regular -N 1 --gpus-per-node=4 -t 00:30:00 -J dg_gpu -o dg_gpu_%j.out
cd $HOME/REMORA
source Build/saul-env.sh
module load cudatoolkit
python3 Tests/perf/oceananigans/run_bench.py \
    --remora-gpu $(ls Exec/REMORA3d.gnu*.MPI.CUDA.ex) \
    --gpu-launcher "srun -n 1 -c 32 --gpus-per-task=1 --cpu-bind=cores" \
    --julia-launcher "srun -n 1 -c 32 --gpus-per-task=1 --cpu-bind=cores" \
    --sizes 256x512x32 512x1024x32 1024x2048x32 \
    --configs gpu --work $SCRATCH/dg_bench/gpu_$SLURM_JOB_ID
```

Add `--compare --steps 600` to a job (at a small size such as `64x128x16`) to repeat the
field comparison there. A size that does not fit in the 40 GB of an A100 fails for that
model only; the table keeps the others. Multi-GPU and multi-node runs need Oceananigans'
`Distributed` architecture, which `double_gyre.jl` does not set up.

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
