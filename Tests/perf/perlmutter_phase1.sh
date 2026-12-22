#!/bin/bash
# Build several REMORA revisions on Perlmutter and time them against each other on CPU and
# GPU nodes, checking that their answers agree bitwise.
#
#   Tests/perf/perlmutter_phase1.sh -A m1234 [options]
#
#   -A account     NERSC allocation (the _g suffix is added for GPU jobs)
#   -a arch        cpu | gpu | both                         [both]
#   -r "L:ref ..." revisions to compare as label:ref pairs; the first is the baseline
#                  that the others are compared with, e.g. "base:c8bc0b8 p1:perf-phase1-omp
#                  p2:perf-phase2"                          ["base:<merge-base> new:HEAD"]
#   -b ref         baseline ref (shorthand for the first pair, label "base")
#   -n ref         new ref (shorthand for a second pair, label "new")
#   -w dir         work directory for job scripts, binaries and runs
#   -B dir         build directory for the source trees and the built binaries, shared
#                  between work directories so a revision built once is reused  [= -w]
#                                                           [$SCRATCH/remora_perf/<date>]
#   -g dir         directory holding the GS_toy*.nc Gulf Stream files; the nested case is
#                  skipped when not given
#   -s "NX NY NZ"  Upwelling grid                           ["512 1024 40"]
#   -m "NX NY NZ"  also run Upwelling with a refined level (case upwnest): this coarse grid
#                  plus a static level 1 at ratio 2 over the middle half in x and y,
#                  two-way coupled (inputs/upwelling_ml.in); level 1 has as many cells
#                  as the coarse level and takes 2 substeps; with "512 1024 40" every
#                  level has 2 boxes per rank on 64 CPU ranks and 2 per GPU
#   -C "case ..."  run these named cases instead of the default ones; "python3
#                  Tests/perf/cases.py list" describes them. Each run is timed from step 11
#                  to the last step (60 steps unless -t is given), in every -c or -G
#                  configuration
#   -R n           with -C: repeats of every run, alternating the revisions           [3]
#   -G "1 4"       with -C: GPU counts to run on                                      [4]
#   -y             with -C: one more GPU run with synchronized timers, for the routine shares
#   -P file        patch applied to the AMReX of every revision before building; with -C the
#                  runs then also set tiny_profiler.per_rank_file, which the patch must add
#   -p             build with particles
#   -z "NXxNYxNZ ..." also run Upwelling at each of these grid sizes (a size scan), one case
#                  per size named upw<NX>x<NY>x<NZ>, with the boxes and time step of the
#                  upwelling case; the summary adds a CPU-versus-GPU table by size, e.g.
#                  -z "1024x2048x40 2048x2048x40 2048x3072x40"            []
#                  The script estimates each job's time and plotfile volume first: in the
#                  debug queue a job estimated over 25 minutes is an error (-f overrides),
#                  with another QOS the time limit is twice the estimate (at most 48 h).
#                  A scan case's plotfiles are deleted once fcompare has read them.
#   -t steps       steps per run                            [10]
#   -c "RxT ..."   CPU ranks x threads configurations        ["128x1 64x2 32x4"]
#   -T "spec ..."  extra CPU tile sizes for every revision      []
#   -F mode        -ffp-contract for every CPU build (off|on|fast) [off]
#   -x "k=v ..."   extra inputs added to every run, e.g. a mixing scheme  []
#   -N             also profile each GPU revision with Nsight Systems (one extra run each)
#                  (-x "$(cat Tests/perf/inputs/gls.in)" turns GLS on)
#   -q qos         Slurm QOS                                [debug]
#   -j n           make -j                                  [16]
#   -S             build only, do not submit
#   -D             write the inputs and job scripts only: no build, no submit, no fetch
#                  (revisions are resolved from local refs, which may be stale)
#   -f             submit a scan whose estimate exceeds the debug queue's limit
#
# Each job runs every revision back to back on the same node(s), one configuration at a
# time, so they always share hardware. CPU jobs sweep ranks x threads on one 128-core node;
# the baseline is also run with 16-row tiles (`<base>_j16`), so the tiling and
# the threading effects separate; use -T "16x16" to run every revision at the current
# CPU default (16x16 columns). GPU jobs use one node with four GPUs. After the runs the
# job compares every revision's last plotfile with the baseline's using amrex fcompare.
# Summarise with
#   python3 Tests/perf/summarize.py <workdir>/runs
set -euo pipefail

ACCOUNT=""; ARCH=both; REVS=""; BASE=""; NEW=""; WORK=""; GULF=""; SIZE="512 1024 40"
NSTEP=10; QOS=debug; JOBS=16; SUBMIT=1; CPU_CFGS="128x1 64x2 32x4"; TILES=""; FPCONTRACT=off
XINPUTS=""; NSYS=0; BUILD=""; NEST=""; SCAN=""; DRYRUN=0; FORCE=0
CASES=""; REPEATS=3; GPU_CFGS="4"; PATCH=""; PARTICLES=FALSE; SYNC=0; NSTEP_SET=0
while getopts "A:a:r:b:n:w:g:s:m:z:t:q:j:SDfc:T:F:x:NB:C:R:G:P:py" opt; do
    case $opt in
        A) ACCOUNT=$OPTARG;; a) ARCH=$OPTARG;; r) REVS=$OPTARG;; b) BASE=$OPTARG;; n) NEW=$OPTARG;;
        w) WORK=$OPTARG;; g) GULF=$OPTARG;; s) SIZE=$OPTARG;; m) NEST=$OPTARG;; t) NSTEP=$OPTARG; NSTEP_SET=1;;
        q) QOS=$OPTARG;; j) JOBS=$OPTARG;; S) SUBMIT=0;; c) CPU_CFGS=$OPTARG;; T) TILES=$OPTARG;;
        F) FPCONTRACT=$OPTARG;; x) XINPUTS=$OPTARG;; N) NSYS=1;; B) BUILD=$OPTARG;;
        z) SCAN=$OPTARG;; D) DRYRUN=1; SUBMIT=0;; f) FORCE=1;;
        C) CASES=$OPTARG;; R) REPEATS=$OPTARG;; G) GPU_CFGS=$OPTARG;; P) PATCH=$OPTARG;;
        p) PARTICLES=TRUE;; y) SYNC=1;;
        *) echo "unknown option"; exit 1;;
    esac
done
case $FPCONTRACT in off|on|fast) ;; *) echo "-F takes off, on or fast"; exit 1;; esac
# -T "8x8 16x16 j8 none": extra CPU runs of every revision with these tile sizes
# (AxB = A by B columns, jN = N rows, iN = N columns, none = untiled), each checked
# bitwise against the baseline. The baseline is always also run with 16-row tiles.
tile_string () {   # tile_string <spec>  -> the remora.omp_tile_size value, spaces as _
    case $1 in
        none)  echo "1024000_1024000_1024000";;
        j[0-9]*) echo "1024000_${1#j}_1024000";;
        i[0-9]*) echo "${1#i}_1024000_1024000";;
        [0-9]*x[0-9]*) echo "${1%x*}_${1#*x}_1024000";;
        *) echo "bad tile spec $1" >&2; exit 1;;
    esac
}
[ -n "$ACCOUNT" ] || { echo "-A account is required"; exit 1; }

HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(git -C "$HERE" rev-parse --show-toplevel)
if [ -n "$PATCH" ]; then
    [ -f "$PATCH" ] || { echo "-P: no such file: $PATCH"; exit 1; }
    PATCH=$(cd "$(dirname "$PATCH")" && pwd)/$(basename "$PATCH")
fi
resolve_ref () {   # resolve_ref <ref> -> commit SHA
    # A commit SHA or a tag is taken as given. A branch name is fetched fresh from upstream,
    # then origin, so a cluster checkout follows what was pushed; a local branch of the same
    # name that points elsewhere is reported, since a stale one would otherwise be built in
    # silence. A name on no remote (a local-only branch, origin/xyz) is resolved locally.
    # HEAD and revision expressions that are not branch names (HEAD~1, <sha>^, @{u}) name
    # commits of this checkout and are resolved locally only: fetching HEAD from a remote
    # would return the remote's default branch.
    local ref=$1 sha remote local_sha
    if [[ $ref =~ ^[0-9a-f]{7,40}$ ]] || git -C "$REPO" rev-parse --verify -q "refs/tags/$ref" > /dev/null 2>&1; then
        git -C "$REPO" rev-parse --verify -q "$ref^{commit}" && return
    fi
    if [ "$ref" = HEAD ] || [ "$ref" = @ ] || ! git check-ref-format "refs/heads/$ref"; then
        git -C "$REPO" rev-parse --verify -q "$ref^{commit}" && return
        echo "cannot resolve revision '$ref' in $REPO" >&2
        return 1
    fi
    # -D resolves every revision locally, without fetching
    [ $DRYRUN = 1 ] || for remote in upstream origin; do
        git -C "$REPO" remote get-url $remote > /dev/null 2>&1 || continue
        git -C "$REPO" fetch -q $remote "$ref" 2>/dev/null || continue
        sha=$(git -C "$REPO" rev-parse --verify -q 'FETCH_HEAD^{commit}') || continue
        local_sha=$(git -C "$REPO" rev-parse --verify -q "refs/heads/$ref" 2>/dev/null)
        if [ -n "$local_sha" ] && [ "$local_sha" != "$sha" ]; then
            echo "note: $ref is taken from $remote ($(git -C "$REPO" rev-parse --short "$sha")); the local branch is at $(git -C "$REPO" rev-parse --short "$local_sha")" >&2
        fi
        echo "$sha"; return
    done
    sha=$(git -C "$REPO" rev-parse --verify -q "$ref^{commit}") && { echo "$sha"; return; }
    echo "cannot resolve revision '$ref': not a commit, tag, local branch or a branch on upstream/origin" >&2
    return 1
}
if [ -z "$REVS" ]; then
    if [ -z "$BASE" ]; then
        # The merge base with development, from a fresh fetch: a stale remote-tracking
        # branch would silently pick a months-old baseline.
        for remote in upstream origin; do
            if [ $DRYRUN = 1 ]; then   # the local remote-tracking branch, which may be stale
                BASE=$(git -C "$REPO" merge-base HEAD "$remote/development" 2>/dev/null) && break
            elif git -C "$REPO" remote get-url $remote > /dev/null 2>&1; then
                git -C "$REPO" fetch -q $remote development 2>/dev/null \
                    && BASE=$(git -C "$REPO" merge-base HEAD FETCH_HEAD) && break
            fi
        done
        [ -n "$BASE" ] || { echo "could not determine the baseline; pass -b <ref>"; exit 1; }
    fi
    REVS="base:$BASE new:${NEW:-HEAD}"
fi
LABELS=(); REFS=()
for pair in $REVS; do LABELS+=("${pair%%:*}"); REFS+=("${pair#*:}"); done
BASE_LABEL=${LABELS[0]}
# The runs of a configuration, as tag:label:tile triples (tile empty = the binary's default)
GPU_VARIANTS=""; CPU_VARIANTS="$BASE_LABEL:$BASE_LABEL: ${BASE_LABEL}_j16:$BASE_LABEL:1024000_16_1024000"
for l in "${LABELS[@]}"; do
    GPU_VARIANTS="$GPU_VARIANTS $l:$l:"
    [ "$l" = "$BASE_LABEL" ] || CPU_VARIANTS="$CPU_VARIANTS $l:$l:"
done
for spec in $TILES; do
    for l in "${LABELS[@]}"; do
        [ "$l" = "$BASE_LABEL" ] && [ "$spec" = j16 ] && continue   # already in the list
        CPU_VARIANTS="$CPU_VARIANTS ${l}_$spec:$l:$(tile_string $spec)"
    done
done
if [ -n "$GULF" ]; then
    GULF=$(cd "$GULF" 2>/dev/null && pwd) || { echo "-g: no such directory"; exit 1; }
    ls "$GULF"/GS_toyGrd_lev0_v1.3.nc "$GULF"/GS_toyIni_lev0_v1.3.nc > /dev/null \
        || { echo "-g: $GULF has no GS_toy*.nc files"; exit 1; }
fi
# -z: one case upw<NX>x<NY>x<NZ> per size. Every size is checked here, before anything is
# written or built. The sizes are split with read, so a * in -z is not expanded as a glob.
SCAN_CASES=""; SCAN_SIZES=()
read -ra SCAN_SIZES <<< "$SCAN"
for size in "${SCAN_SIZES[@]}"; do
    [[ $size =~ ^([1-9][0-9]{0,5})x([1-9][0-9]{0,5})x([1-9][0-9]{0,5})$ ]] \
        || { echo "-z: bad size '$size': want NXxNYxNZ, positive integers of at most 6 digits without leading zeros"; exit 1; }
    nx=$((10#${BASH_REMATCH[1]})); ny=$((10#${BASH_REMATCH[2]})); nz=$((10#${BASH_REMATCH[3]}))
    { [ $((nx % 8)) = 0 ] && [ $((ny % 8)) = 0 ]; } \
        || { echo "-z: $size: NX and NY must be multiples of amr.blocking_factor = 8"; exit 1; }
    case " $SCAN_CASES " in *" upw$size "*) echo "-z: $size is listed twice"; exit 1;; esac
    SCAN_CASES="${SCAN_CASES:+$SCAN_CASES }upw$size"
    # AMReX cuts each direction into ceil(N/256) boxes of near-equal size
    nbox=$(( ((nx + 255) / 256) * ((ny + 255) / 256) ))
    [ $((nbox % 4)) = 0 ] \
        || echo "warning: -z $size makes $nbox GPU boxes, which do not divide evenly over 4 GPUs"
    # Upwelling holds about 450 bytes per cell (the growth of a CPU run's resident memory with
    # the grid). The busiest GPU holds ceil(nbox/4) boxes. Perlmutter's standard A100s have
    # 40 GB, of which 32 GB is taken as a safe working limit; its 80 GB nodes double that.
    awk -v c=$((nx * ny * nz)) -v nb=$nbox -v sz=$size 'BEGIN {
        mb = int((nb + 3) / 4); gb = 450 * c / nb * mb / 1e9
        if (gb > 32) printf "warning: -z %s needs about %.0f GB on the busiest GPU (%d of %d boxes), more than the 32 GB that fit safely on a 40 GB A100%s\n", sz, gb, mb, nb, (gb <= 64 ? "; the 80 GB A100 nodes (-C gpu&hbm80g) would hold it" : "")
    }'
    # fill sets dt from dx = 41000/NX alone, assuming dy = 80000/NY is about as large
    [ $((800000 * nx)) -ge $((9 * 41000 * ny)) ] \
        || echo "warning: -z $size has dy = 80000/$ny m well below dx = 41000/$nx m, so the time step set from dx may be unstable"
done

# A rough job time and plotfile volume for a scan, so a scan that cannot finish in its queue
# is caught before it is built. Assumed costs:
# - a run: a fixed 15 s (CPU) or 30 s plus 0.15 s per step (GPU) for launch and set-up, plus
#   3e-8 s (CPU node) or 8e-9 s (GPU node) per cell and step, plus writing two plotfiles
#   (plt00000 at initialization and the last one) at 2 GB/s. The per-cell rates are about
#   1.6 times those measured: 10 steps of 1024x2048x40 with GLS took 16 s of Evolve on a CPU
#   node (1.9e-8 s) and 4 s on four A100s (4.8e-9 s).
# - a CPU run whose configuration leaves cores idle is slower in proportion: ranks with no
#   box, fewer than 128 cores in use, or threads beyond a rank's box count when untiled (-T
#   none). A GPU run is set by the busiest GPU's box count.
# - every CPU variant (each revision, the baseline's _j16, each -T tile size) runs in every
#   -c configuration; each run but the baseline's is compared with fcompare, which reads two
#   plotfiles at 1 GB/s.
# - a plotfile holds 65 bytes per cell (5 cell-centred fields and a 3-component nodal
#   displacement, 8 bytes each). A scan case's plotfiles are deleted once compared; the other
#   cases' are kept.
# The Gulf case and the -N profiles are not counted.
est_job () {   # est_job <cpu|gpu> -> "<minutes> <GB written> <GB at most on disk> <GB kept>"
    local arch=$1 specs="" tiles="" cfgs="1x1" t c nx ny nz
    # cases as cells:cell-steps per cell and step:CPU boxes:GPU boxes:kept
    read -r nx ny nz <<< "$SIZE"
    specs="$((nx * ny * nz)):1:$(( ((nx+127)/128) * ((ny+127)/128) )):$(( ((nx+255)/256) * ((ny+255)/256) )):1"
    if [ -n "$NEST" ]; then   # level 1 has as many cells and boxes as level 0 and 2 substeps
        read -r nx ny nz <<< "$NEST"
        specs="$specs $((2 * nx * ny * nz)):1.5:$(( 2 * ((nx+63)/64) * ((ny+63)/64) )):$(( 2 * ((nx+255)/256) * ((ny+255)/256) )):1"
    fi
    for c in $SCAN_CASES; do
        read -r nx ny nz <<< "${c//[upwx]/ }"
        specs="$specs $((nx * ny * nz)):1:$(( ((nx+127)/128) * ((ny+127)/128) )):$(( ((nx+255)/256) * ((ny+255)/256) )):0"
    done
    if [ $arch = cpu ]; then
        cfgs=${CPU_CFGS//x/:}
        for t in $CPU_VARIANTS; do
            case ${t##*:} in 1024000_1024000_1024000) tiles="$tiles 0";; *) tiles="$tiles 1";; esac
        done
    else
        for t in $GPU_VARIANTS; do tiles="$tiles 1"; done
    fi
    awk -v arch=$arch -v nstep=$NSTEP -v specs="$specs" -v cfgs="$cfgs" -v tiles="$tiles" 'BEGIN {
        ns = split(specs, s, " "); nc = split(cfgs, cf, " "); nv = split(tiles, tl, " ")
        for (i = 1; i <= ns; i++) {
            split(s[i], f, ":"); cs = f[1] * f[2] * nstep; plot = 65 * f[1]
            for (j = 1; j <= nc; j++) {
                split(cf[j], rt, ":"); R = rt[1]; T = rt[2]; disk = 0
                for (k = 1; k <= nv; k++) {
                    if (arch == "cpu") {
                        teff = T
                        if (!tl[k]) { bpr = int(f[3] / R); teff = (bpr < 1) ? 1 : (bpr < T ? bpr : T) }
                        busy = (f[3] < R ? f[3] : R) * teff
                        run = 15 + 3e-8 * cs * (busy < 128 ? 128 / busy : 1)
                    } else {
                        run = 30 + 0.15 * nstep + 8e-9 * cs * int((f[4] + 3) / 4) * 4 / f[4]
                    }
                    t += run + 2 * plot / 2e9 + (k > 1 ? 2 * plot / 1e9 : 0)
                    gb += 2 * plot / 1e9; disk += 2 * plot / 1e9
                }
                if (f[5]) kept += disk
                else if (disk > peak) peak = disk
            }
        }
        printf "%d %d %d %d\n", t / 60 + 1, gb + 0.5, kept + peak + 0.5, kept + 0.5
    }'
}
CPU_TIME=00:30:00; GPU_TIME=00:30:00
if [ -n "$CASES" ]; then
    [ -z "$SCAN$NEST$GULF$TILES" ] || { echo "-C takes the place of -z, -m, -g and -T"; exit 1; }
    [ $NSTEP_SET = 1 ] || NSTEP=60
    for arch in cpu gpu; do
        { [ $ARCH = both ] || [ $ARCH = $arch ]; } || continue
        cfgs=$CPU_CFGS; extra=0
        [ $arch = cpu ] || { cfgs=$GPU_CFGS; extra=$((SYNC + NSYS)); }
        mins=$(python3 "$HERE/cases.py" estimate --arch $arch --cfg $cfgs --case $CASES \
            --steps "$NSTEP" --repeats "$REPEATS" --nexe ${#LABELS[@]} --extra-runs $extra) || exit 1
        echo "estimated $arch job: about $mins min (rough, from the cell counts)"
        if [ $mins -gt 25 ] && [ "$QOS" = debug ]; then
            msg="the $arch job may not finish within the debug queue's 30 minutes; use fewer cases, configurations, repeats (-R) or steps (-t), or -q regular"
            [ $FORCE = 1 ] || { echo "error: $msg, or -f to submit anyway"; exit 1; }
            echo "warning: $msg"
        elif [ "$QOS" != debug ]; then
            lim=$(( mins * 2 > 30 ? mins * 2 : 30 )); lim=$(( lim > 2880 ? 2880 : lim ))
            printf -v lim '%02d:%02d:00' $((lim / 60)) $((lim % 60))
            if [ $arch = cpu ]; then CPU_TIME=$lim; else GPU_TIME=$lim; fi
        fi
    done
fi
if [ -n "$SCAN_CASES" ] && [ -z "$CASES" ]; then
    for arch in cpu gpu; do
        { [ $ARCH = both ] || [ $ARCH = $arch ]; } || continue
        read -r mins gb peak kept <<< "$(est_job $arch)"
        echo "estimated $arch job: about $mins min; writes $gb GB of plotfiles, at most $peak GB on disk at once, $kept GB kept (rough, from the cell counts)"
        [ $peak -le 1000 ] \
            || echo "warning: the $arch job may hold $peak GB of plotfiles in the work directory at once"
        if [ "$QOS" = debug ]; then
            if [ $mins -gt 25 ]; then
                msg="the $arch job may not finish within the debug queue's 30 minutes; use -q regular, fewer sizes, -c configurations or -t steps"
                [ $FORCE = 1 ] || { echo "error: $msg, or -f to submit anyway"; exit 1; }
                echo "warning: $msg"
            fi
        else
            # twice the estimate, at least 30 minutes, at most the 48 hours of Perlmutter's
            # regular queue
            lim=$(( mins * 2 > 30 ? mins * 2 : 30 )); lim=$(( lim > 2880 ? 2880 : lim ))
            [ $mins -le 2880 ] \
                || echo "warning: the $arch job may not finish within the 48-hour limit; use fewer sizes, -c configurations or -t steps"
            printf -v lim '%02d:%02d:00' $((lim / 60)) $((lim % 60))
            if [ $arch = cpu ]; then CPU_TIME=$lim; else GPU_TIME=$lim; fi
            echo "   $arch job time limit $lim"
        fi
    done
fi

[ -n "$WORK" ] || WORK=${SCRATCH:-$HOME}/remora_perf/$(date +%Y%m%d_%H%M)
mkdir -p "$WORK/bin" "$WORK/runs" && WORK=$(cd "$WORK" && pwd)
# Source trees and built binaries live in the build directory; each work directory keeps a
# copy of the binaries it runs, so a later build cannot change a job that is still queued.
# Two invocations sharing a build directory must not build at the same time.
[ -n "$BUILD" ] || BUILD=$WORK
mkdir -p "$BUILD/bin" && BUILD=$(cd "$BUILD" && pwd)
for i in "${!LABELS[@]}"; do
    sha=$(resolve_ref "${REFS[$i]}") || exit 1
    printf '%-8s %s\n' "${LABELS[$i]}" "$(git -C "$REPO" log -1 --format='%h %ad %s' --date=short "$sha")"
done
echo "revisions: $REVS  (baseline $BASE_LABEL)  work $WORK  builds ${BUILD:-$WORK}"
[ $DRYRUN = 0 ] || echo "note: -D resolved the revisions from local refs without fetching; a branch name may be stale"

# ---------------------------------------------------------------- environment and builds
if [ $DRYRUN = 0 ] && [ -f "$REPO/Build/saul-env.sh" ] && command -v module > /dev/null; then
    source "$REPO/Build/saul-env.sh"
fi
build_one () {   # build_one <label> <ref> <cpu|gpu>
    # One source tree per revision and architecture: `make clean` empties the whole
    # tmp_build_dir, so a shared tree would lose the other architecture's objects.
    local tag=$1 ref=$2 arch=$3 src=$BUILD/src_${1}_$3 flags sha
    sha=$(resolve_ref "$ref") || exit 1
    if [ ! -d "$src" ]; then
        git -C "$REPO" worktree add --detach "$src" "$sha"
    elif [ "$(git -C "$src" rev-parse HEAD)" != "$sha" ]; then
        echo "$src is at $(git -C "$src" rev-parse --short HEAD); moving it to $(git -C "$REPO" rev-parse --short "$sha")"
        git -C "$src" checkout -q --detach "$sha"
    fi
    # --force drops the -P patch of an earlier build before this one's is applied
    git -C "$src" submodule update --init --force Submodules/AMReX
    [ -z "$PATCH" ] || git -C "$src/Submodules/AMReX" apply "$PATCH" \
        || { echo "$PATCH does not apply to the AMReX of $tag"; exit 1; }
    if [ $arch = gpu ]; then
        module load cudatoolkit 2>/dev/null || true
        flags="USE_OMP=FALSE USE_CUDA=TRUE"
    else
        # Every CPU build, the baseline included, gets the same contraction setting, so the
        # bitwise comparison is not confused by a baseline that predates the default of
        # -ffp-contract=off (Docs: Performance tuning). -F fast allows FMA fusion everywhere.
        flags="USE_OMP=TRUE USE_CUDA=FALSE XTRA_CXXFLAGS=-ffp-contract=$FPCONTRACT"
    fi
    # Build as a production run would: Exec/GNUmakefile sets TEST = TRUE, which defines
    # AMREX_TESTING and so fills every new array with signalling NaNs (amrex.init_snan), and
    # USE_ASSERTION = TRUE; both cost time that a timing should not include.
    local cmd="make COMP=gnu DEBUG=FALSE TEST=FALSE USE_ASSERTION=FALSE USE_MPI=TRUE USE_PNETCDF=TRUE"
    cmd="$cmd TINY_PROFILE=TRUE USE_PARTICLES=$PARTICLES $flags"
    # GNU make rebuilds an object when its sources change, not when its flags or the
    # makefiles do, so a tree reused for another revision or another command line would
    # keep stale objects. Start that configuration over when either differs from the
    # record of the last build here.
    local record="$sha $cmd${PATCH:+ patch $(cksum < "$PATCH")}" recfile=$BUILD/bin/remora_${tag}_${arch}.build
    if [ ! -f "$recfile" ] || [ "$(cat "$recfile")" != "$record" ]; then
        (cd "$src/Exec" && $cmd clean > /dev/null 2>&1) || true
    fi
    (cd "$src/Exec" && $cmd -j "$JOBS" > "$BUILD/build_${tag}_${arch}.log" 2>&1) \
        || { echo "build of $tag ($arch) failed, see $BUILD/build_${tag}_${arch}.log"; exit 1; }
    echo "$record" > "$recfile"
    local exe
    exe=$(ls -t "$src"/Exec/REMORA3d.gnu.*.ex | head -1)
    cp "$exe" "$BUILD/bin/remora_${tag}_${arch}"
    [ "$BUILD" = "$WORK" ] || cp "$BUILD/bin/remora_${tag}_${arch}" "$WORK/bin/remora_${tag}_${arch}"
    echo "built $WORK/bin/remora_${tag}_${arch} from $(git -C "$src" rev-parse --short HEAD)"
}
build_fcompare () {
    if [ ! -x "$BUILD/bin/fcompare" ]; then
        local src   # any source tree built in this run has the AMReX submodule
        src=$(ls -d "$BUILD"/src_${LABELS[-1]}_* 2>/dev/null | head -1)
        [ -n "$src" ] || { echo "no source tree to build fcompare from"; exit 1; }
        (cd "$src/Submodules/AMReX/Tools/Plotfile" && make -j "$JOBS" programs=fcompare \
            > "$BUILD/build_fcompare.log" 2>&1) \
            || { echo "fcompare build failed, see $BUILD/build_fcompare.log"; exit 1; }
        cp "$src"/Submodules/AMReX/Tools/Plotfile/fcompare*.ex "$BUILD/bin/fcompare"
    fi
    [ "$BUILD" = "$WORK" ] || cp "$BUILD/bin/fcompare" "$WORK/bin/fcompare"
}
if [ $DRYRUN = 0 ]; then
    for arch in cpu gpu; do
        if [ $ARCH = both ] || [ $ARCH = $arch ]; then
            for i in "${!LABELS[@]}"; do build_one "${LABELS[$i]}" "${REFS[$i]}" $arch; done
        fi
    done
    build_fcompare
fi

# one rank per GPU; CUDA_VISIBLE_DEVICES inverse to the local task id for GPU-aware MPI
# With NSYS_OUT set, rank 0 runs under Nsight Systems: one rank keeps the report small, and the
# ranks do the same work. TinyProfiler regions appear as NVTX ranges in CUDA builds.
cat > "$WORK/gpu_wrap.sh" <<'EOF'
#!/bin/bash
export CUDA_VISIBLE_DEVICES=$((3-SLURM_LOCALID))
if [ -n "${NSYS_OUT:-}" ] && [ "$SLURM_PROCID" = 0 ]; then
    # CUDA and NVTX only by default: MPI and OS-runtime tracing (NSYS_TRACE=cuda,nvtx,mpi,osrt)
    # made the profiled run too slow to finish in a debug-queue job. No CPU sampling.
    trace=${NSYS_TRACE:-cuda,nvtx}
    mpi=""; case $trace in *mpi*) mpi="--mpi-impl=mpich";; esac
    exec nsys profile --trace=$trace $mpi --sample=none --cpuctxsw=none \
        --force-overwrite true -o "$NSYS_OUT" "$@"
fi
exec "$@"
EOF
chmod +x "$WORK/gpu_wrap.sh"

# ---------------------------------------------------------------- named cases (-C)
if [ -n "$CASES" ]; then
    case " $CASES " in *" jet "*)
        DATA=$BUILD/jet_512x384x40
        if [ $DRYRUN = 0 ] && [ ! -f "$DATA/jet_frc.nc" ]; then
            python3 -c "import netCDF4" 2> /dev/null || module load python
            python3 "$HERE/make_jet_data.py" --dir "$DATA.tmp" --n-cell 512 384 40 || exit 1
            mv "$DATA.tmp" "$DATA"
        fi;; *) DATA=.;; esac
    cp "$HERE/cases.py" "$WORK/" && cp -r "$HERE/inputs" "$WORK/"
    for arch in cpu gpu; do
        { [ $ARCH = both ] || [ $ARCH = $arch ]; } || continue
        exes=""; for l in "${LABELS[@]}"; do exes="$exes $l=$WORK/bin/remora_${l}_$arch"; done
        opts="--steps $NSTEP --repeats $REPEATS --fcompare $WORK/bin/fcompare --data $DATA"
        [ -z "$PATCH" ] || opts="$opts --per-rank"
        job=$WORK/$arch.sbatch
        if [ $arch = cpu ]; then
            cat > "$job" <<EOF
#!/bin/bash
#SBATCH -A $ACCOUNT
#SBATCH -C cpu
#SBATCH -q $QOS
#SBATCH -N 1
#SBATCH -t $CPU_TIME
#SBATCH -J remora_cases_cpu
#SBATCH -o $WORK/runs/cpu_%j.out
export OMP_PLACES=cores
export OMP_PROC_BIND=spread
EOF
            launch="srun -n {R} -c {C} --cpu-bind=cores"; cfgs=$CPU_CFGS; more=$XINPUTS
        else
            cat > "$job" <<EOF
#!/bin/bash
#SBATCH -A ${ACCOUNT}_g
#SBATCH -C gpu
#SBATCH -q $QOS
#SBATCH -N 1
#SBATCH --ntasks-per-node=4
#SBATCH --gpus-per-node=4
#SBATCH --gpu-bind=none
#SBATCH -t $GPU_TIME
#SBATCH -J remora_cases_gpu
#SBATCH -o $WORK/runs/gpu_%j.out
export MPICH_OFI_NIC_POLICY=GPU
EOF
            launch="srun -n {R} --cpus-per-task=32 --cpu-bind=cores $WORK/gpu_wrap.sh"
            cfgs=$GPU_CFGS; more="amrex.use_gpu_aware_mpi=1 $XINPUTS"
            [ $SYNC = 0 ] || opts="$opts --sync"
            if [ $NSYS = 1 ]; then
                opts="$opts --nsys"; echo "module load cudatoolkit 2>/dev/null || true" >> "$job"
            fi
        fi
        cat >> "$job" <<EOF
python3 $WORK/cases.py run --work $WORK/runs --arch $arch --cfg $cfgs --case $CASES \\
    --exe$exes $opts \\
    --launch "$launch" --extra $more
python3 $WORK/cases.py table $WORK/runs --top 25
EOF
        echo "job script: $job"
        [ $SUBMIT = 0 ] || sbatch "$job"
    done
    echo "when the jobs finish: python3 $HERE/cases.py table $WORK/runs --top 25"
    exit 0
fi

# ---------------------------------------------------------------- inputs
# Upwelling's domain is 41 km wide and 150 m deep. The barotropic step dtfast = dt/30 is
# limited by the fast wave c = sqrt(g*150 m) across the cell diagonal: keep its Courant
# number dtfast*c*sqrt(2)/dx near 0.5 (ROMS blows up above about 0.8), so dtfast = 0.35 dx/c.
# A refined level substeps at its ratio, so its Courant number is the coarse one.
fill () {   # fill <template> <out> MGX MGY "NX NY NZ"
    local nx ny nz dt; read -r nx ny nz <<< "$5"
    dt=$(python3 -c "import math; dx=41000.0/$nx; print(round(min(50.0, 30*0.35*dx/math.sqrt(9.81*150)), 2))")
    sed -e "s/@NSTEP@/$NSTEP/g" -e "s/@NX@/$nx/g" -e "s/@NY@/$ny/g" -e "s/@NZ@/$nz/g" \
        -e "s/@MGX@/$3/g" -e "s/@MGY@/$4/g" -e "s/@DT@/$dt/g" "$1" > "$2"
}
fill "$HERE/inputs/upwelling_perf.in" "$WORK/runs/upwelling_cpu.in" 128 128 "$SIZE"
fill "$HERE/inputs/upwelling_perf.in" "$WORK/runs/upwelling_gpu.in" 256 256 "$SIZE"
if [ -n "$NEST" ]; then
    # 64x64 on CPU: with 128x128 the coarse level of "512 1024 40" has 32 boxes, so most
    # ranks of a CPU node would own none and wait in its exchanges
    for a in cpu:64 gpu:256; do
        f=$WORK/runs/upwnest_${a%%:*}.in
        fill "$HERE/inputs/upwelling_perf.in" "$f" ${a#*:} ${a#*:} "$NEST"
        cat "$HERE/inputs/upwelling_ml.in" >> "$f"
    done
fi
for c in $SCAN_CASES; do
    fill "$HERE/inputs/upwelling_perf.in" "$WORK/runs/${c}_cpu.in" 128 128 "${c//[upwx]/ }"
    fill "$HERE/inputs/upwelling_perf.in" "$WORK/runs/${c}_gpu.in" 256 256 "${c//[upwx]/ }"
done
if [ -n "$GULF" ]; then
    sed -e "s/@NSTEP@/$((NSTEP*5))/g" "$HERE/inputs/gulf_perf.in" > "$WORK/runs/gulf.in"
fi

# ---------------------------------------------------------------- job scripts
# run_set <arch> <case> <inputs> <config tag> <srun prefix> [extra inputs args] is defined
# inside the job scripts: it runs every revision (and, on CPU, the baseline with the current
# tile default), then compares each revision's last plotfile with the baseline's.
# A scan case's plotfiles are deleted once compared: at the larger sizes each is tens of GB.
CLEAN=""
if [ -n "$SCAN_CASES" ]; then
    CLEAN=$'\n    # a -z scan case keeps no plotfiles once they are compared'
    CLEAN="$CLEAN"$'\n    case $case in '"${SCAN_CASES// /|}"') rm -rf '"$WORK"'/runs/${arch}_${case}_${cfg}_*/plt*;; esac'
fi
common_body () {
cat <<EOF
FC=$WORK/bin/fcompare
BASE_LABEL=$BASE_LABEL
XINPUTS="$XINPUTS"
CPU_VARIANTS="$CPU_VARIANTS"
GPU_VARIANTS="$GPU_VARIANTS"
run_set () {
    local arch=\$1 case=\$2 inp=\$3 cfg=\$4 srun_prefix=\$5; shift 5
    local triples="\$GPU_VARIANTS"; [ \$arch = cpu ] && triples="\$CPU_VARIANTS"
    local variants=""
    for t in \$triples; do
        local v=\${t%%:*} rest=\${t#*:}; local label=\${rest%%:*} tile=\${rest#*:}
        variants="\$variants \$v"
        local bin=$WORK/bin/remora_\${label}_\$arch
        local extra=""; [ -n "\$tile" ] && extra="remora.omp_tile_size=\${tile//_/ }"
        local out=$WORK/runs/\${arch}_\${case}_\${cfg}_\$v; mkdir -p \$out
        echo "=== \$arch \$case \$cfg \$v  \$(date +%T)"
        \$srun_prefix \$bin \$inp remora.plot_file=\$out/plt \$XINPUTS \$extra "\$@" > \$out/log 2>&1 \\
            || echo "RUN FAILED: \$out"
        grep -m1 "TinyProfiler total time" \$out/log | sed "s/^/   /"
        awk '/Incl\\. Min/ {incl=1} incl && v == "" && /^REMORA::Evolve\\(\\)/ {v=\$(NF-1)}
             /TinyProfiler total time/ {t=\$NF}
             END {if (v != "") print "   Evolve " v " s"; else print "   Evolve n/a (no inclusive table); TinyProfiler total " t " s"}' \$out/log
    done
    local a=\$(ls -d $WORK/runs/\${arch}_\${case}_\${cfg}_\$BASE_LABEL/plt* 2>/dev/null | tail -1)
    for v in \$variants; do
        [ \$v = \$BASE_LABEL ] && continue
        local b=\$(ls -d $WORK/runs/\${arch}_\${case}_\${cfg}_\$v/plt* 2>/dev/null | tail -1)
        [ -n "\$a" ] && [ -n "\$b" ] || continue
        local log=$WORK/runs/\${arch}_\${case}_\${cfg}_fcompare_\$v.log
        if \$FC \$a \$b > \$log 2>&1 && grep -q AGREE \$log; then
            echo "   \$BASE_LABEL vs \$v: IDENTICAL"
        else
            echo "   \$BASE_LABEL vs \$v: DIFFER (see \$log)"
        fi
    done$CLEAN
}
EOF
}

cpu_job=$WORK/cpu.sbatch
cat > "$cpu_job" <<EOF
#!/bin/bash
#SBATCH -A $ACCOUNT
#SBATCH -C cpu
#SBATCH -q $QOS
#SBATCH -N 1
#SBATCH -t $CPU_TIME
#SBATCH -J remora_perf_cpu
#SBATCH -o $WORK/runs/cpu_%j.out
export OMP_PLACES=cores
export OMP_PROC_BIND=spread
cd $WORK/runs
$(common_body)
# ranks x threads on one 128-core node; the few-rank configurations take hours for a
# revision whose threads idle, so they are opt-in through -c
for cfg in $CPU_CFGS; do
    R=\${cfg%x*}; T=\${cfg#*x}
    export OMP_NUM_THREADS=\$T
    run_set cpu upwelling $WORK/runs/upwelling_cpu.in \$cfg "srun -n \$R -c \$((256/R)) --cpu-bind=cores"
done
EOF
if [ -n "$NEST" ]; then
cat >> "$cpu_job" <<EOF
for cfg in $CPU_CFGS; do
    R=\${cfg%x*}; T=\${cfg#*x}
    export OMP_NUM_THREADS=\$T
    run_set cpu upwnest $WORK/runs/upwnest_cpu.in \$cfg "srun -n \$R -c \$((256/R)) --cpu-bind=cores"
done
EOF
fi
if [ -n "$SCAN_CASES" ]; then
cat >> "$cpu_job" <<EOF
# the -z size scan: every configuration at one size, then the next size
for case in $SCAN_CASES; do
    for cfg in $CPU_CFGS; do
        R=\${cfg%x*}; T=\${cfg#*x}
        export OMP_NUM_THREADS=\$T
        run_set cpu \$case $WORK/runs/\${case}_cpu.in \$cfg "srun -n \$R -c \$((256/R)) --cpu-bind=cores"
    done
done
EOF
fi
if [ -n "$GULF" ]; then
cat >> "$cpu_job" <<EOF
cd $GULF
for cfg in 8x1 8x4; do
    R=\${cfg%x*}; T=\${cfg#*x}
    export OMP_NUM_THREADS=\$T
    run_set cpu gulf $WORK/runs/gulf.in \$cfg "srun -n \$R -c \$((256/R)) --cpu-bind=cores"
done
EOF
fi

gpu_job=$WORK/gpu.sbatch
cat > "$gpu_job" <<EOF
#!/bin/bash
#SBATCH -A ${ACCOUNT}_g
#SBATCH -C gpu
#SBATCH -q $QOS
#SBATCH -N 1
#SBATCH --ntasks-per-node=4
#SBATCH --gpus-per-node=4
#SBATCH --gpu-bind=none
#SBATCH -t $GPU_TIME
#SBATCH -J remora_perf_gpu
#SBATCH -o $WORK/runs/gpu_%j.out
export MPICH_OFI_NIC_POLICY=GPU
cd $WORK/runs
$(common_body)
SRUN="srun -n 4 --cpus-per-task=32 --cpu-bind=cores $WORK/gpu_wrap.sh"
run_set gpu upwelling $WORK/runs/upwelling_gpu.in 4gpu "\$SRUN" amrex.use_gpu_aware_mpi=1
EOF
if [ -n "$NEST" ]; then
cat >> "$gpu_job" <<EOF
run_set gpu upwnest $WORK/runs/upwnest_gpu.in 4gpu "\$SRUN" amrex.use_gpu_aware_mpi=1
EOF
fi
if [ -n "$SCAN_CASES" ]; then
cat >> "$gpu_job" <<EOF
for case in $SCAN_CASES; do
    run_set gpu \$case $WORK/runs/\${case}_gpu.in 4gpu "\$SRUN" amrex.use_gpu_aware_mpi=1
done
EOF
fi
if [ -n "$GULF" ]; then
cat >> "$gpu_job" <<EOF
cd $GULF
run_set gpu gulf $WORK/runs/gulf.in 4gpu "\$SRUN" amrex.use_gpu_aware_mpi=1
EOF
fi

# -N: one more Upwelling run of each revision under Nsight Systems, after the timed runs and
# kept out of the timings (the run directories end in _nsys, which summarize.py skips).
if [ $NSYS = 1 ]; then
cat > "$WORK/nsys_runs.sh" <<'NSYS_EOF'
#!/bin/bash
# nsys_runs.sh <work dir> <inputs> "<revision labels>" "<extra inputs>" [case]
# Writes runs/gpu_<case>_4gpu_<label>_nsys/profile.nsys-rep (case defaults to upwelling) (open it in the Nsight Systems
# GUI for the timeline), CSV summaries of GPU kernels, CUDA API calls and NVTX ranges
# (stats_*.csv), and prints the ten costliest kernels of each revision.
W=$1 inp=$2 labels=$3 xin=$4 case=${5:-upwelling}
SRUN="srun -n 4 --cpus-per-task=32 --cpu-bind=cores $W/gpu_wrap.sh"
module load cudatoolkit 2>/dev/null || true
command -v nsys > /dev/null || { echo "nsys not found; load the cudatoolkit module"; exit 1; }
for v in $labels; do
    out=$W/runs/gpu_${case}_4gpu_${v}_nsys; mkdir -p "$out"
    echo "=== nsys $v  $(date +%T)"
    # bounded, so one slow profile cannot use up the job: NSYS_TIMEOUT seconds per revision
    NSYS_OUT=$out/profile timeout ${NSYS_TIMEOUT:-600} $SRUN "$W/bin/remora_${v}_gpu" "$inp" remora.plot_int=-1 \
        remora.check_int=-1 $xin amrex.use_gpu_aware_mpi=1 > "$out/log" 2>&1 \
        || echo "   NSYS RUN FAILED: $out/log"
    [ -f "$out/profile.nsys-rep" ] || { echo "   no report written"; continue; }
    nsys stats --report cuda_gpu_kern_sum,cuda_api_sum,nvtx_sum --format csv \
        --force-export true --force-overwrite true -o "$out/stats" "$out/profile.nsys-rep" \
        > "$out/stats.log" 2>&1
    k=$(ls "$out"/stats*cuda_gpu_kern_sum*.csv 2>/dev/null | head -1)
    [ -n "$k" ] || { echo "   no kernel summary, see $out/stats.log"; continue; }
    echo "   top GPU kernels: % of GPU kernel time, calls, name"
    python3 - "$k" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1])))
# the column is "Time (%)" in recent nsys and "Time(%)" in older ones
pct = next((c for c in (rows[0].keys() if rows else []) if c.replace(" ", "") == "Time(%)"), None)
for r in rows[:10]:
    p = f"{float(r[pct]):6.1f}" if pct else "     ?"
    print(f"   {p} %  {int(r['Instances']):8d}  {r['Name'][:90]}")
total = sum(int(r['Instances']) for r in rows)
print(f"   {len(rows)} distinct kernels, {total} launches")
PY
done
NSYS_EOF
chmod +x "$WORK/nsys_runs.sh"
labels=""; for t in $GPU_VARIANTS; do labels="$labels ${t%%:*}"; done
printf 'bash %s/nsys_runs.sh %s %s/runs/upwelling_gpu.in "%s" "%s"\n' \
    "$WORK" "$WORK" "$WORK" "$labels" "$XINPUTS" >> "$gpu_job"
if [ -n "$NEST" ]; then
    printf 'bash %s/nsys_runs.sh %s %s/runs/upwnest_gpu.in "%s" "%s" upwnest\n' \
        "$WORK" "$WORK" "$WORK" "$labels" "$XINPUTS" >> "$gpu_job"
fi
fi

echo "job scripts: $cpu_job $gpu_job"
if [ $SUBMIT = 1 ]; then
    { [ $ARCH = both ] || [ $ARCH = cpu ]; } && sbatch "$cpu_job"
    { [ $ARCH = both ] || [ $ARCH = gpu ]; } && sbatch "$gpu_job"
    echo "when the jobs finish: python3 $HERE/summarize.py $WORK/runs"
fi
