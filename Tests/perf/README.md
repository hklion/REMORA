# Performance comparison on Perlmutter

`perlmutter_phase1.sh` builds two revisions of REMORA with GNU make (MPI + OpenMP for CPU
nodes, MPI + CUDA for GPU nodes, PnetCDF and TinyProfiler on), generates the timing inputs
and submits one CPU job and one GPU job. Each job runs the baseline and the new binary back
to back on the same node for every configuration and compares their last plotfiles with
`fcompare`, so the pair always shares hardware and the answers are checked bitwise.

```
source Build/saul-env.sh                                    # modules
Tests/perf/perlmutter_phase1.sh -A m1234 -g $SCRATCH/REMORA-data/GulfRefinementTest
...
python3 Tests/perf/summarize.py $SCRATCH/remora_perf/<date>/runs
```

Cases:

- `upwelling`: `inputs/upwelling_perf.in`, the Upwelling problem at `-s "NX NY NZ"`
  (default 512 x 1024 x 40, 21 M cells, 10 steps) with 128x128 boxes on CPU and 256x256 on GPU and a
  time step that keeps the barotropic Courant number near 0.5. CPU jobs sweep 128x1, 64x2 and 32x4 ranks x threads on one
  node by default (`-c "128x1 64x2 32x4 16x8"` to change it); the GPU job uses four GPUs.
- `upwnest` (with `-m "NX NY NZ"`): the Upwelling case on that coarse grid with a static
  level 1 at ratio 2 over the middle half in x and y (`inputs/upwelling_ml.in`), two-way
  coupled and substepped, with the same rank configurations as `upwelling` and 64x64 boxes
  on CPU (256x256 on GPU). Level 1 has as many cells as the coarse level and takes two
  substeps. With `-m "512 1024 40"` each level has 128 boxes on CPU and 8 on GPU, so they
  split evenly over 64 or 128 ranks and over four GPUs: the case measures the cost of the
  refined step rather than of boxes that do not divide among the ranks (with ratio 3 the
  fine box count is a multiple of 9). With `-N` it is also profiled
  (`runs/gpu_upwnest_4gpu_<label>_nsys`).
- `upw<NX>x<NY>x<NZ>` (with `-z`): a size scan, one Upwelling case per size, each with the
  boxes and time-step rule of `upwelling` and the same CPU configurations and GPU node;
  see [Size scan](#size-scan).
- `gulf` (with `-g`): `inputs/gulf_perf.in`, the nested Gulf Stream toy case of
  `Exec/GulfRefinementTest` with level 1 active, two-way coupling and NetCDF grid and
  initial data; it needs the `GS_toy*.nc` files from the REMORA-data repository.

None of the cases has land. For the land-layout options (`remora.drop_dry_boxes`,
`remora.load_balance`), `make_masked_grid.py <REMORA-data>/IdealMiniGrid <dir> <factor>`
writes a staircase-coastline grid and initial file (36 % land, reaching the domain edges)
that `inputs/masked_grid_perf.in` runs from `<dir>`; it is not yet wired into the script.
Run it with and without the options and compare the outputs with `remora_subset_compare`
(built with the tests), since the BoxArrays differ.

For NetCDF reading, `make_read_scaling_data.py --dir <dir> --n-cell 1536 1536 32` writes a
grid, initial and wind-forcing file of any size (add `--format NETCDF4 --suffix _nc4z` for
compressed NetCDF-4), which `inputs/netcdf_read_perf.in` reads from `<dir>` and stops
(`remora.max_step = 0`). Build with `REMORA_ENABLE_TINY_PROFILE` for the per-reader times,
set `remora.v = 1` for the read-region ratio, and run each case in its own job: a job that
reads files another just read can be served from the file system's cache. It is not wired
into the script either.

The CPU job also runs the baseline with `remora.omp_tile_size=1024000 16 1024000`
(`<baseline>_j16`, the 16-row strips that were an earlier default; the current CPU default is
16x16 columns), so the effect of the tile shape and of the threading can be told
apart, and `-T "8x8 16x16 j8 none"` adds runs of every revision at those tile sizes
(`AxB` columns, `jN` rows, `iN` columns, `none` untiled) for a tile-size scan. The summary
prints `IDENTICAL` or the largest relative difference `fcompare` reported.
`-x "k=v ..."` adds inputs to every run; `-x "$(cat Tests/perf/inputs/gls.in)"` turns on GLS
vertical mixing (the settings of `Exec/Upwelling/inputs_gls`), the costliest kernel, and
use a separate `-w` directory so those runs do not mix with the default ones.
`-B dir` keeps the source trees and built binaries in a build directory shared between
work directories. A revision is rebuilt only when it resolves to a different commit or the
make command changes (a branch name follows its remote tip; a commit SHA never moves), so
one build directory with a fresh `-w` per comparison reuses old builds and keeps each
summary table to the runs of that comparison. Each work directory gets its own copy of the
binaries it runs, so rebuilding for a later comparison cannot change a queued job; two
invocations sharing a build directory must not build at the same time. Without `-B`, the
work directory holds the builds too.
`-N` adds one Nsight Systems run of each revision to the GPU job, after the timed runs, with
rank 0 under `nsys profile`, tracing CUDA calls and NVTX ranges (TinyProfiler regions show
up as NVTX ranges in CUDA builds). `NSYS_TRACE=cuda,nvtx,mpi,osrt` in the environment also
traces MPI (as Cray MPICH) and OS-runtime calls, at a large cost in run time; each profiled
run is stopped after `NSYS_TIMEOUT` seconds (default 600) so one slow profile cannot use up
the job. Each writes `runs/gpu_upwelling_4gpu_<label>_nsys/profile.nsys-rep` for the
Nsight Systems timeline and `stats_*.csv` summaries of GPU kernels, CUDA API calls and NVTX
ranges, and the job output lists the ten costliest kernels and the launch count. These runs
are slowed by the profiler and are left out of the `summarize.py` table.
Builds use `TEST=FALSE USE_ASSERTION=FALSE` whatever `Exec/GNUmakefile` says: its `TEST = TRUE` turns
on AMReX's signalling-NaN fill of every new array (`amrex.init_snan`), which a profile showed as
the costliest GPU kernel, so timings made before this change include that fill.
Every CPU build, the baseline included, is compiled with `-ffp-contract=off` (`-F fast` to
allow FMA fusion in all of them instead), so a baseline that predates REMORA's default does
not differ at roundoff for that reason alone. A source tree that is reused for another
revision or another build command is cleaned first, since GNU make does not rebuild
objects when only flags or makefiles change.
Any number of revisions can be compared: `-r "base:c8bc0b8 p1:perf-phase1-omp p2:perf-phase2"`
builds each (the first is the baseline the others are compared with) and
runs them back to back in every configuration; `-b`/`-n` are the two-revision shorthand,
defaulting to the merge base with `upstream/development` and `HEAD`. `-S` builds without
submitting; the job scripts are left in the work directory. `-D` writes the inputs and job
scripts and prints the estimates and warnings, to check what a set of options would run. It
does not build, submit, load modules or fetch: revisions are resolved from local refs
(branch names from local branches, the default baseline from the local
`upstream/development` or `origin/development`), which may be older than the remotes, so
the revisions it prints can differ from those a real run would build.

## Named cases

`-C "case ..."` runs cases of `cases.py` in place of the ones above;
`python3 Tests/perf/cases.py list` describes them. They cover Upwelling with GLS at two sizes,
a 168 x 336 x 20 grid, a small ratio-4 patch, a masked Gulf Stream-like nest with NetCDF
forcing, boundary and climatology data (`make_jet_data.py` writes the files), and one option
or feature at a time against a base case. For example, on 1 and 4 GPUs with a run for the
routine shares and an Nsight Systems profile of each:

```
Tests/perf/perlmutter_phase1.sh -A m1234 -a gpu -r "new:HEAD" -G "1 4" -y -N -C "upwsmallnest dgyre"
```

- A run is timed from the start of step 11 to the end of the last step, by when its "Coarse
  STEP" lines arrive, so revisions of any age compare, and start-up and the last plotfile are
  left out. `-R` repeats (default 3) alternate the revisions; the table gives their median and
  range.
- Routine shares come from the TinyProfiler table of the steps after the first ten, or of the
  whole run for a revision without that table, leaving out plotfile writes. With `-y` they come
  from an extra GPU run with synchronized timers: without synchronization a GPU kernel's time
  shows up wherever the code next waits.
- With `-N`, `gpu_counts.txt` in the profiled run's directory holds kernel launches, API calls
  (synchronizations among them) and copies per step.
- `-P file` patches AMReX in every source tree before building, and turns on
  `tiny_profiler.per_rank_file`, which the patch has to provide. `tiny_profiler_per_rank.patch`
  does: each run writes `per_rank.csv` with every rank's calls and seconds in every routine,
  which tells a rank that works from one that waits.
- The `ccs` cases give every rank one box of the same size, so they run on CPU rank counts that
  divide 168 x 336 into boxes of even size, such as `-c "16x1 32x4 126x1"`, and stop on others,
  64 and 128 among them.
- `particles` needs `-p`. A revision that predates an option ignores it and runs the base case,
  so compare old revisions only on cases whose options they have.

The same cases run on a workstation without the script:

```
python3 Tests/perf/cases.py run --work runs/ccs --arch cpu --cfg 4x1 --exe new=<remora_exec> \
    --launch "mpirun -n {R}" --case ccs ccsfennel
python3 Tests/perf/cases.py table runs/ccs --top 20
```

## Size scan

`-z "NXxNYxNZ ..."` adds one Upwelling case per grid size to both jobs, named
`upw<NX>x<NY>x<NZ>`, so one job pair compares a CPU node with a GPU node over a range of
sizes, for instance to find where four A100s are fully loaded:

```
Tests/perf/perlmutter_phase1.sh -A m1234 -q regular -c "128x1 64x2" \
    -z "1024x2048x40 2048x2048x40 2048x3072x40"
```

Every size runs every revision in every CPU configuration (`-c`) and on the GPU node, with
128x128 boxes on CPU, 256x256 on GPU and the time step of `upwelling` for its `NX`, and is
checked with `fcompare` like the other cases. The scan adds to the other cases (`-s`, `-m`,
`-g`), which run as before. Sizes are positive integers of at most six digits without
leading zeros, and NX and NY must be multiples of 8 (`amr.blocking_factor`); any bad size
stops the script before it writes anything. The script warns when a size:

- gives a GPU box count that is not a multiple of 4, so the GPUs carry unequal loads;
- needs more than 32 GB on the GPU with the most boxes, at about 450 bytes per cell (the
  growth of a CPU run's resident memory with the grid): Perlmutter's standard A100s have
  40 GB, its 80 GB nodes (`-C gpu&hbm80g`, not set by the script) twice that.
  4096x4096x40 needs about 75 GB per GPU and 2048x4096x40 about 38 GB;
- has `80000/NY` well below `41000/NX`, since the time step is set from the x spacing alone.

A scan case's plotfiles are deleted once `fcompare` has compared them (at the end of each
case and configuration); the other cases keep theirs. Every run writes two plotfiles,
`plt00000` at initialization and the last one, each of 65 bytes per cell (five
cell-centred fields and a three-component nodal displacement): 16 GB per run at
2048x3072x40.

Before building, the script prints a rough time for each job, the plotfile volume it
writes, the most it holds on disk at once and what it keeps, and warns above 1 TB on
disk. The estimate assumes:

- a run costs a fixed 15 s (CPU) or 30 s plus 0.15 s per step (GPU), plus 3e-8 s (CPU node)
  or 8e-9 s (GPU node) per cell and step, plus writing its two plotfiles at 2 GB/s. The
  per-cell rates are about 1.6 times those measured with this script (10 steps of
  1024x2048x40 with GLS: 1.9e-8 s on a CPU node, 4.8e-9 s on four A100s);
- a CPU configuration that leaves cores idle is slower in proportion: ranks without a box,
  fewer than 128 cores in use (`-c "8x1"`), or more threads than a rank has boxes when
  untiled (`-T none`). A GPU run is set by the GPU with the most boxes;
- every CPU variant (each revision, the baseline's `_j16`, each `-T` tile size) runs in
  every configuration, and each run but the baseline's is compared by `fcompare`, which
  reads two plotfiles at 1 GB/s;
- the Gulf case and the `-N` profiles are not counted.

In the debug queue an estimate above 25 minutes (the queue allows 30) is an error, since
the job would be killed part way; `-f` submits it anyway. With another QOS (`-q regular`)
the job's time limit is twice the estimate, at least 30 minutes and at most the 48 hours
of Perlmutter's regular queue, with a warning when the estimate itself exceeds 48 hours.

`REMORA::Evolve()` includes the last plotfile write, which takes seconds at these sizes
and does not scale like the time step. With scan runs present, `summarize.py` therefore
takes it out of its per-cell figures: it subtracts one call's share of the inclusive
`REMORA::WritePlotFile()` time (its total divided by its call count). That region covers
both plotfiles, the one at initialization outside `Evolve` and the last one inside, which
have the same size, so one call's share approximates the write inside `Evolve`. The
main table keeps its `Evolve` columns as they are, since every revision writes the same
plotfile, and adds a column per revision, `s/cs-plt`, the seconds per cell and step less
that write (cells from `remora.n_cell` in the case's inputs, steps from the `Coarse STEP
n ends.` lines of the log; `--` for the multilevel `upwnest` and `gulf`). It then prints
one table per revision (tile variants are left out) for the single-level cases
(`upwelling` and the scan sizes), in order of size. The numbers below are illustrative:

```
size scan, revision base: Evolve s less the last plotfile write; CPU = fastest of the CPU configurations
case              Mcells steps   CPU-plt  config   GPU-plt CPU/GPU GPU s/cs-plt  GPU MiB
upwelling           21.0    10      4.32   128x1      2.04    2.12     9.72e-09     1800
upw1024x2048x40     83.9    10     17.27  128x1!      4.55    3.79     5.43e-09     7200
! cpu upw1024x2048x40 64x2 base: stopped after 5 of 10 steps
```

`CPU-plt` is the fastest complete CPU configuration of that revision (named under
`config`), `GPU-plt` the GPU node's time and `CPU/GPU` their ratio, the node-for-node
speed-up. A run that failed (no TinyProfiler table) or stopped before `remora.max_step` is
left out of the choice; a `!` after the configuration and a note under the table name it,
and a failed GPU run shows `failed`. The GPU is loaded once `GPU s/cs-plt` stops falling as
the size grows. `GPU MiB` is the peak device memory in use on the busiest rank: the `[The
Arena] max space (MB) used` line AMReX prints at the end of a GPU run (the `allocated` line
shows the arena's preallocated pool, three quarters of the device, and is not a measure of
use). The table gives the memory that a size needs, so it tells how much further a scan can
grow on 40 GB A100s.
