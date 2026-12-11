# The REMORA DoubleGyre problem (Exec/DoubleGyre, inputs_doublegyre.in) in Oceananigans,
# timed the same way run_bench.py times REMORA.
#
#   julia --project=. -t 1 double_gyre.jl --arch CPU --size 128 256 32 --dt 900 \
#         --ndtfast 20 --warmup 10 --steps 50
#
# With --partition Rx Ry (Rx * Ry > 1) the domain is split over Rx * Ry MPI ranks, one GPU
# each on GPU, and the script must be started with that many ranks:
#
#   srun -n 4 julia --project=. double_gyre.jl --arch GPU --partition 1 4 ...
#
# Rank 0 prints one line starting with RESULT that run_bench.py reads.

using Oceananigans
using Oceananigans.Architectures: on_architecture
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Printf

function parse_args(args)
    opts = Dict{String,Any}("arch" => "CPU", "size" => (54, 108, 16), "dt" => 3600.0,
                            "ndtfast" => 20, "substeps" => 0, "warmup" => 10,
                            "steps" => 50, "float" => "Float64", "diag_every" => 0,
                            "dump" => "", "partition" => (1, 1))
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--size"
            opts["size"] = (parse(Int, args[i+1]), parse(Int, args[i+2]), parse(Int, args[i+3]))
            i += 4
            continue
        elseif a == "--partition"
            opts["partition"] = (parse(Int, args[i+1]), parse(Int, args[i+2]))
            i += 3
            continue
        elseif a == "--arch";       opts["arch"] = args[i+1]
        elseif a == "--dt";         opts["dt"] = parse(Float64, args[i+1])
        elseif a == "--ndtfast";    opts["ndtfast"] = parse(Int, args[i+1])
        elseif a == "--substeps";   opts["substeps"] = parse(Int, args[i+1])
        elseif a == "--warmup";     opts["warmup"] = parse(Int, args[i+1])
        elseif a == "--steps";      opts["steps"] = parse(Int, args[i+1])
        elseif a == "--float";      opts["float"] = args[i+1]
        elseif a == "--diag-every"; opts["diag_every"] = parse(Int, args[i+1])
        elseif a == "--dump";       opts["dump"] = args[i+1]
        else error("unknown argument $a")
        end
        i += 2
    end
    return opts
end

opts = parse_args(ARGS)
FT = opts["float"] == "Float32" ? Float32 : Float64

if opts["arch"] == "GPU"
    using CUDA
    child_arch = GPU()
    device_sync() = CUDA.synchronize()
else
    child_arch = CPU()
    device_sync() = nothing
end

Rx, Ry = opts["partition"]
const distributed = Rx * Ry > 1
if distributed
    using MPI
    using Oceananigans.DistributedComputations: reconstruct_global_field
    MPI.Init()
    const comm = MPI.COMM_WORLD
    arch = Distributed(child_arch; partition = Partition(Rx, Ry))
    const rank = MPI.Comm_rank(comm)
    const nranks = MPI.Comm_size(comm)
    allsum(x) = MPI.Allreduce(x, +, comm)
    allmax(x) = MPI.Allreduce(x, max, comm)
    barrier() = MPI.Barrier(comm)
else
    arch = child_arch
    const rank = 0
    const nranks = 1
    allsum(x) = x
    allmax(x) = x
    barrier() = nothing
end

Nx, Ny, Nz = opts["size"]
Lx, Ly, H = 1000e3, 2000e3, 500.0

# REMORA parameters (inputs_doublegyre.in and Source/Prob/*DoubleGyre*)
const ρ₀    = 1025.0     # remora.rho0
const R0    = 1028.0     # remora.R0
const T0    = 5.0        # remora.T0
const Tcoef = 1.0e-4
const Scoef = 7.6e-4
const g     = 9.81       # remora.g
const f0    = 7.3e-5     # f at mid-basin
const β     = 2.0e-11
const ν_h   = 1280.0     # analytic hmix, momentum and tracers
const ν_z   = 1.0        # analytic vmix, Akv = Akt
const rdrag = 8.0e-7     # linear bottom drag (m/s)
const τ₀    = 0.05       # wind stress amplitude (N/m2)

# size is the global grid; a distributed grid holds this rank's part of it
grid = RectilinearGrid(arch, FT; size = (Nx, Ny, Nz), halo = (3, 3, 3),
                       x = (0, Lx), y = (0, Ly), z = (-H, 0),
                       topology = (Bounded, Bounded, Bounded))

# REMORA: f = f0 + beta (y - Ly/2); Oceananigans: f = f0 + beta y
coriolis = BetaPlane(f₀ = f0 - β * Ly / 2, β = β)

# REMORA: rho = R0 (1 - Tcoef (T - T0) + Scoef (S - S0)), pressure gradient g rho / rho0
eos = LinearEquationOfState(thermal_expansion = R0 * Tcoef / ρ₀,
                            haline_contraction = R0 * Scoef / ρ₀)
buoyancy = SeawaterBuoyancy(gravitational_acceleration = g, equation_of_state = eos)

closure = (HorizontalScalarDiffusivity(ν = ν_h, κ = ν_h),
           VerticalScalarDiffusivity(VerticallyImplicitTimeDiscretization(), ν = ν_z, κ = ν_z))

# Oceananigans fluxes are positive upward: a surface stress tau gives J = -tau / rho0.
# REMORA: sustr = -0.05 / rho0 cos(2 pi y / Ly).
@inline wind_flux(x, y, t, p) = p.τ * cos(2π * y / p.Ly)
@inline drag_u(i, j, grid, clock, fields, r) = @inbounds -r * fields.u[i, j, 1]
@inline drag_v(i, j, grid, clock, fields, r) = @inbounds -r * fields.v[i, j, 1]

u_bcs = FieldBoundaryConditions(
    top = FluxBoundaryCondition(wind_flux, parameters = (τ = τ₀ / ρ₀, Ly = Ly)),
    bottom = FluxBoundaryCondition(drag_u, discrete_form = true, parameters = rdrag))
v_bcs = FieldBoundaryConditions(
    bottom = FluxBoundaryCondition(drag_v, discrete_form = true, parameters = rdrag))

# REMORA takes nfast+1 LF-AM3 barotropic steps of dt/ndtfast (nfast = 29 for ndtfast = 20,
# from the power-law filter). --substeps overrides the Oceananigans count.
substeps = opts["substeps"] > 0 ? opts["substeps"] : opts["ndtfast"]
free_surface = SplitExplicitFreeSurface(grid; substeps, gravitational_acceleration = g)

model_kw = (; coriolis, buoyancy, closure, free_surface,
            tracers = (:T, :S),
            momentum_advection = UpwindBiased(order = 3),
            tracer_advection = UpwindBiased(order = 3),
            boundary_conditions = (u = u_bcs, v = v_bcs))

# The grid argument moved from a keyword to a positional argument between releases.
model = try
    HydrostaticFreeSurfaceModel(grid; model_kw...)
catch e
    e isa MethodError || rethrow()
    HydrostaticFreeSurfaceModel(; grid, model_kw...)
end

# Source/Prob/REMORA_InitAnalyticProb_DoubleGyre.H
val1 = (44.69 / 39.382)^2
val2 = val1 * (ρ₀ * 100 / g) * (5.0e-5 / (42.689 / 44.69)^2)
Tᵢ(x, y, z) = T0 + val2 * exp(z / 100) * (10 - 0.4 * tanh(z / 100)) - 3 * y / Ly
Sᵢ(x, y, z) = 34.5 - 0.001 * z - y / Ly
set!(model, T = Tᵢ, S = Sᵢ)

# Cell-centred u and v of this rank's cells, as in REMORA's x_velocity / y_velocity. The
# face past the last cell is a halo face on a rank with a neighbour there.
function centred_velocities(model)
    u, v = model.velocities.u, model.velocities.v
    fill_halo_regions!((u, v))
    nx, ny, nz = size(model.tracers.T)
    # Copy whole arrays to the host first: GPU arrays cannot be indexed element by element
    uh = on_architecture(CPU(), u.data)
    vh = on_architecture(CPU(), v.data)
    uf = uh[1:nx+1, 1:ny, 1:nz]
    vf = vh[1:nx, 1:ny+1, 1:nz]
    return 0.5 .* (uf[1:end-1, :, :] .+ uf[2:end, :, :]), 0.5 .* (vf[:, 1:end-1, :] .+ vf[:, 2:end, :])
end

function diagnostics(model)
    uc, vc = centred_velocities(model)
    fs = model.free_surface
    η = Array(interior(hasproperty(fs, :displacement) ? fs.displacement : fs.η))
    T = Array(interior(model.tracers.T))
    ncell = allsum(length(T))
    return (; ke = 0.5 * allsum(sum(uc .^ 2 .+ vc .^ 2)) / ncell,
            umax = allmax(maximum(abs, uc)), vmax = allmax(maximum(abs, vc)),
            etamax = allmax(maximum(abs, η)), tmean = allsum(sum(T)) / ncell)
end

Δt = FT(opts["dt"])
nwarm, nsteps = opts["warmup"], opts["steps"]
diag_every = opts["diag_every"]

# Warm-up steps compile the kernels and leave the first-step start-up behind.
twarm = @elapsed begin
    for _ in 1:nwarm
        time_step!(model, Δt)
    end
    device_sync()
    barrier()
end

# The time of a step is that of the slowest rank.
elapsed = 0.0
if diag_every == 0
    # One synchronisation for the whole loop, so GPU launches can overlap
    t0 = time_ns()
    for _ in 1:nsteps
        time_step!(model, Δt)
    end
    device_sync()
    elapsed = allmax((time_ns() - t0) / 1e9)
else
    for n in 1:nsteps
        global elapsed
        local t0 = time_ns()
        time_step!(model, Δt)
        device_sync()
        elapsed += allmax((time_ns() - t0) / 1e9)
        if (nwarm + n) % diag_every == 0
            d = diagnostics(model)
            rank == 0 && @printf("DIAG step=%d ke=%.10e umax=%.6e vmax=%.6e etamax=%.6e tmean=%.10e\n",
                                 nwarm + n, d.ke, d.umax, d.vmax, d.etamax, d.tmean)
        end
    end
end

d = diagnostics(model)
ncell = Nx * Ny * Nz

# Final cell-centred u, v, T, S of the whole domain as raw Float64, each (Nx, Ny, Nz) in
# column-major order, for run_bench.py --compare. Every rank takes part in gathering the
# global fields; rank 0 writes them.
if !isempty(opts["dump"])
    gather(f) = distributed ? reconstruct_global_field(f) : f
    u, v = gather(model.velocities.u), gather(model.velocities.v)
    T, S = gather(model.tracers.T), gather(model.tracers.S)
    if rank == 0
        ui, vi = Array(interior(u)), Array(interior(v))
        open(opts["dump"], "w") do io
            write(io, Float64.(0.5 .* (ui[1:end-1, :, :] .+ ui[2:end, :, :])))
            write(io, Float64.(0.5 .* (vi[:, 1:end-1, :] .+ vi[:, 2:end, :])))
            write(io, Float64.(Array(interior(T))))
            write(io, Float64.(Array(interior(S))))
        end
    end
end
rank == 0 && @printf("RESULT model=oceananigans arch=%s ranks=%d threads=%d float=%s nx=%d ny=%d nz=%d dt=%g substeps=%d warmup=%d steps=%d warmup_s=%.3f time_s=%.4f s_per_step=%.6e ns_per_cell_step=%.3f ke=%.10e umax=%.6e etamax=%.6e\n",
                     opts["arch"], nranks, Threads.nthreads(), FT, Nx, Ny, Nz, Δt, substeps,
                     nwarm, nsteps, twarm, elapsed, elapsed / nsteps,
                     1e9 * elapsed / (nsteps * ncell), d.ke, d.umax, d.etamax)
