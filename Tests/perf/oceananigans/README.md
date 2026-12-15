# REMORA and Oceananigans on the DoubleGyre problem

`run_bench.py` times the wind-driven double gyre of `Exec/DoubleGyre` in REMORA and in
[Oceananigans](https://github.com/CliMA/Oceananigans.jl) on the same machine, at the same
grid and time step, and prints the wall time per step and per cell per step.

- `inputs_doublegyre.in`: the REMORA inputs, with `@...@` fields the script fills.
- `double_gyre.jl`: the same problem as an Oceananigans `HydrostaticFreeSurfaceModel`.

## Set-up

Install Julia with [juliaup](https://github.com/JuliaLang/juliaup), then the packages pinned
in this directory's `Manifest.toml` (Oceananigans 0.119.0, CUDA.jl 6.4.2, MPI.jl 0.20.29):

```
curl -fsSL https://install.julialang.org | sh -s -- -y
cd Tests/perf/oceananigans
~/.juliaup/bin/julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
```

Build REMORA in Release with MPI and OpenMP for CPU runs, and with CUDA for GPU runs:

```
cmake -S . -B build_cpu_omp -DCMAKE_BUILD_TYPE=Release -DREMORA_ENABLE_MPI=ON \
      -DREMORA_ENABLE_OPENMP=ON
cmake --build build_cpu_omp -j 4 --target remora_exec
cmake -S . -B build_cuda -DCMAKE_BUILD_TYPE=Release -DREMORA_ENABLE_CUDA=ON \
      -DAMReX_CUDA_ARCH=<arch> -DREMORA_ENABLE_MPI=OFF
cmake --build build_cuda -j 4 --target remora_exec
```

A CUDA build without MPI runs only on one GPU; build it with MPI for `gpu:N` with N > 1.

## Running

```
python3 Tests/perf/oceananigans/run_bench.py \
    --remora build_cpu_omp/Exec/remora_exec --remora-gpu build_cuda/Exec/remora_exec \
    --sizes 64x128x32 128x256x32 256x512x32 --configs cpu:1 cpu:4x1 cpu:2x2 cpu:1x4 gpu \
    --work bench
```

- `cpu:RxT` runs both models on R MPI ranks with T threads per rank: OpenMP threads in
  REMORA (`OMP_NUM_THREADS`), Julia threads in Oceananigans (`julia -t`). `cpu:N` is
  `cpu:Nx1`. REMORA needs an OpenMP build for T > 1; the script stops a run that did not
  start OpenMP.
- `gpu:N` runs both on N MPI ranks with one GPU each; `gpu` is `gpu:1`.
- Both models split the domain among the ranks along y: REMORA into at least R boxes
  (`boxes` column), Oceananigans into R slabs (`Partition(1, R)`), so NY must be a multiple
  of R. Oceananigans runs on its `Distributed` architecture whenever R > 1.
- Each run takes `--warmup` untimed steps (default 10) and then `--steps` timed ones
  (default 50). The warm-up covers Julia's compilation and the first steps of both models.
  REMORA's time is the sum of its `Timestep time` lines (`remora.v = 1`, the slowest rank
  of each step); Oceananigans' is the wall time of the `time_step!` loop on the slowest
  rank, with a device synchronisation at the end on GPU.
- `dt` defaults to the largest whole second that keeps the barotropic Courant number per
  substep at 0.5 and the horizontal-diffusion number `nu dt / dx^2` at 0.05 (3600 s at
  most); `--dt` overrides it. Both models use the same `dt`.
- The table also gives the volume-mean kinetic energy and the largest |u| (cell-centred)
  at the last step. They should agree to within a few per cent; a large difference means
  the two set-ups have drifted apart. Each model's values do not depend on the
  configuration. Results go to `<work>/results.csv`, logs to
  `<work>/<model>_<config>_<size>/`.
- `--compare` also compares the final u, v, T and S cell by cell: the root-mean-square
  difference divided by REMORA's root-mean-square variation about its mean, and the
  correlation. After 610 steps (11 days) at 64x128x16 these were 0.3 % for u and v and
  below 0.02 % for T and S, with correlations of 1.00000, on CPU and GPU alike.
- `--launcher` (REMORA on CPU, default `mpirun -np {n} --bind-to none`), `--gpu-launcher`
  (REMORA on GPU, default none) and `--julia-launcher` (Oceananigans, default none on one
  rank and MPI.jl's own `mpiexec` on more) set the launch commands. In them `{n}` is the
  rank count, `{t}` the threads per rank and `{c}` the logical CPUs per rank, `t` times
  `--smt`.

## Perlmutter

Build the REMORA binaries with GNU make from a login node, as
`Tests/perf/perlmutter_phase1.sh` does; a CMake build with the Cray compiler wrappers stopped
there with `mpi.h: No such file or directory`. From the source tree:

```
source Build/saul-env.sh
cd Exec
make -j 16 COMP=gnu DEBUG=FALSE TEST=FALSE USE_ASSERTION=FALSE USE_MPI=TRUE USE_OMP=TRUE \
     USE_CUDA=FALSE USE_PNETCDF=FALSE
module load cudatoolkit
make -j 16 COMP=gnu DEBUG=FALSE TEST=FALSE USE_ASSERTION=FALSE USE_MPI=TRUE USE_OMP=FALSE \
     USE_CUDA=TRUE USE_PNETCDF=FALSE
ls REMORA3d.gnu.*.ex
```

The two configurations keep their objects apart, so one tree builds both. `TEST=FALSE` and
`USE_ASSERTION=FALSE` turn off the signalling-NaN fill and the assertions that
`Exec/GNUmakefile` turns on, which a timing should not include.

Install Julia with juliaup in your home directory and the packages from a login node, which
has internet access, then point MPI.jl at Cray MPICH so that Oceananigans can run on several
ranks and pass GPU buffers to MPI directly:

```
curl -fsSL https://install.julialang.org | sh -s -- -y
cd Tests/perf/oceananigans
~/.juliaup/bin/julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
module load cray-mpich
~/.juliaup/bin/julia --project=. -e 'using MPIPreferences; MPIPreferences.use_system_binary(vendor="cray")'
```

The last command writes `LocalPreferences.toml` here, which applies only on Perlmutter; do
not commit it. CUDA.jl uses its own CUDA runtime. The first GPU run compiles its kernels,
which the warm-up steps absorb.

Slurm writes the `-o` file in the directory `sbatch` was run from. CPU node, with every
rank-by-thread split of the 128 cores (`-c` counts hardware threads, two per core):

```
#!/bin/bash
#SBATCH -A m4304 -C cpu -q regular -N 1 -t 01:00:00 -J dg_cpu -o dg_cpu_%j.out
cd $HOME/src/REMORA      # the source tree
source Build/saul-env.sh
export OMP_PROC_BIND=spread OMP_PLACES=threads
python3 Tests/perf/oceananigans/run_bench.py \
    --remora $(ls Exec/REMORA3d.gnu*.MPI.OMP.ex) --smt 2 \
    --launcher "srun -n {n} -c {c} --cpu-bind=cores" \
    --julia-launcher "srun -n {n} -c {c} --cpu-bind=cores" \
    --sizes 256x512x32 512x1024x32 \
    --configs cpu:1 cpu:128x1 cpu:32x4 cpu:16x8 cpu:8x16 cpu:1x128 \
    --work $SCRATCH/dg_bench/cpu_$SLURM_JOB_ID
```

GPU node, one A100 per rank:

```
#!/bin/bash
#SBATCH -A m4304_g -C gpu -q regular -N 1 --gpus-per-node=4 -t 00:30:00 -J dg_gpu -o dg_gpu_%j.out
cd $HOME/src/REMORA
source Build/saul-env.sh
module load cudatoolkit
export MPICH_GPU_SUPPORT_ENABLED=1      # GPU buffers through MPI
export JULIA_CUDA_MEMORY_POOL=none      # lets MPI move GPU buffers between ranks directly
unset MPICH_GPU_IPC_ENABLED

WORK=$SCRATCH/dg_bench/gpu_$SLURM_JOB_ID
mkdir -p $WORK
cat > $WORK/gpu_wrap.sh <<'EOF'
#!/bin/bash
export CUDA_VISIBLE_DEVICES=$((3-SLURM_LOCALID))
exec "$@"
EOF
chmod +x $WORK/gpu_wrap.sh

LAUNCH="srun -n {n} -c 32 --gpu-bind=none --cpu-bind=cores $WORK/gpu_wrap.sh"

python3 Tests/perf/oceananigans/run_bench.py \
    --remora-gpu $(ls Exec/REMORA3d.gnu*.MPI.CUDA.ex) \
    --remora-extra "amrex.use_gpu_aware_mpi = 1" \
    --gpu-launcher "$LAUNCH" \
    --julia-launcher "$LAUNCH" \
    --sizes 256x512x32 512x1024x32 1024x2048x32 \
    --configs gpu gpu:2 gpu:4 --work $WORK
```

`gpu_wrap.sh` gives each rank one GPU, as `Tests/perf/perlmutter_phase1.sh` does. Use it with
`--gpu-bind=none` rather than `--gpus-per-task=1`, which can stop ranks on a node from copying
directly between their GPUs.

For more than one node, raise `-N` and use `gpu:8`, `cpu:256x1` and so on. If REMORA
hangs in its first GPU-to-GPU exchange on one node, replace the `unset` line with
`export MPICH_GPU_IPC_ENABLED=0`; exchanges between GPUs on a node are then slower.
Oceananigans warns at start-up if MPI is not GPU-aware or several ranks share a GPU.

Add `--compare --steps 600 --sizes 64x128x16` to a job to repeat the field comparison
there. A size that does not fit in GPU memory fails for that model only; the table keeps
the others. REMORA needs about 71 doubles per cell (#952), so 1024x2048x32 needs about
38 GB on one A100 and runs only on two or more.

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

These change both the work per step and the stable time step. Comparing the time per
simulated day at each model's own largest stable `dt` is a separate measurement that this
script does not make.
