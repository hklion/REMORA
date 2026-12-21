#include <REMORA.H>
#include <AMReX_MultiFabUtil.H>

using namespace amrex;

namespace {
void test_defaults ()
{
    ParmParse amr("amr"), remora("remora"), geometry("geometry");
    Vector<int> cells, periodic;
    Vector<Real> lo, hi;
    remora.getarr("n_cell", cells);
    remora.getarr("is_periodic", periodic);
    remora.getarr("prob_lo", lo);
    remora.getarr("prob_hi", hi);
    amr.addarr("n_cell", cells);
    // Keep the initial patch in a single box and allow the small hand-built layouts below;
    // main.cpp's production defaults would round or split these test boxes.
    amr.add("max_grid_size", 2048);
    amr.add("max_grid_size_z", cells[2]);
    amr.add("blocking_factor", 1);
    amr.add("n_error_buf", 0);
    amr.add("n_proper", 2);
    amr.add("refine_grid_layout_x", 1);
    amr.add("refine_grid_layout_y", 1);
    amr.add("refine_grid_layout_z", 0);
    geometry.addarr("prob_lo", lo);
    geometry.addarr("prob_hi", hi);
    geometry.addarr("is_periodic", periodic);
#ifdef REMORA_USE_GPU
    Vector<int> tile_size = {1024000, 1024000, 1024000};
#else
    Vector<int> tile_size = {16, 16, 1024000};
#endif
    ParmParse("fabarray").addarr("mfiter_tile_size", tile_size);
}

Vector<MultiFab*> fields (REMORA& model, int lev)
{
    Vector<MultiFab*> result;
    for (const auto& field : model.gls_fields()) {
        result.push_back((*field.levels)[lev].get());
    }
    return result;
}

void check_periodic_ghosts (const MultiFab& mf, const Geometry& geom)
{
    AMREX_ALWAYS_ASSERT(!mf.contains_nan(0, mf.nComp(), mf.nGrowVect()));
    AMREX_ALWAYS_ASSERT(!mf.contains_inf(0, mf.nComp(), mf.nGrowVect()));
    MultiFab exchanged(mf.boxArray(), mf.DistributionMap(), mf.nComp(), mf.nGrowVect());
    MultiFab::Copy(exchanged, mf, 0, 0, mf.nComp(), mf.nGrowVect());
    exchanged.FillBoundary(geom.periodicity());
    MultiFab::Subtract(exchanged, mf, 0, 0, mf.nComp(), mf.nGrowVect());
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        exchanged.norm0(0, mf.nComp(), mf.nGrowVect()) == Real(0),
        "Regridded level has ghost cells that differ from their periodic images");
}

// The fields besides the GLS state that a regrid interpolates from the coarse level.
Vector<MultiFab*> state_fields (REMORA& model, int lev)
{
    return {model.cons_new[lev], model.xvel_new[lev], model.yvel_new[lev],
            model.vec_ubar[lev].get(), model.vec_vbar[lev].get(),
            model.vec_ru[lev].get(), model.vec_rv[lev].get(),
            model.vec_ru2d[lev].get(), model.vec_rv2d[lev].get()};
}

void check_level_periodic_ghosts (REMORA& model, int lev)
{
    for (auto* mf : fields(model, lev)) { check_periodic_ghosts(*mf, model.Geom(lev)); }
    for (auto* mf : state_fields(model, lev)) { check_periodic_ghosts(*mf, model.Geom(lev)); }
}

// Every ghost cell of the two history slots that lies in the domain (or its periodic images)
// and is not covered by the level's own grids must hold the value interpolated from the
// level above.
void check_coarse_fine_ghosts (const MultiFab& mf, const Geometry& geom, Real expected)
{
    MultiFab covered(mf.boxArray(), mf.DistributionMap(), 1, mf.nGrowVect());
    covered.setVal(Real(0));
    covered.setVal(Real(1), 0, 1, 0);
    covered.FillBoundary(geom.periodicity());
    Box domain = convert(geom.Domain(), mf.ixType());
    for (int dir = 0; dir < 2; ++dir) {
        if (geom.isPeriodic(dir)) { domain.grow(dir, mf.nGrowVect()[dir]); }
    }
    const auto values = mf.const_arrays();
    const auto mask = covered.const_arrays();
    auto result = ParReduce(TypeList<ReduceOpSum, ReduceOpMax>{}, TypeList<Long, Real>{},
                            mf, mf.nGrowVect(), 2,
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k, int n) noexcept -> GpuTuple<Long, Real>
    {
        if (!domain.contains(i,j,k) || mask[b](i,j,k) != Real(0)) { return {0, Real(0)}; }
        return {1, std::abs(values[b](i,j,k,n) - expected)};
    });
    Long count = amrex::get<0>(result);
    Real error = amrex::get<1>(result);
    ParallelDescriptor::ReduceLongSum(count);
    ParallelDescriptor::ReduceRealMax(error);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(count > 0, "No coarse-fine ghost cells to check");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(error <= Real(10)*std::numeric_limits<Real>::epsilon()*expected,
        "Fine GLS ghost cells do not hold the coarse state at the fine time");
}

// Predictor endpoints enter vertical advection without being rebuilt by gls_prestep.
void set_predictor_endpoints (MultiFab& mf, const Geometry& geom,
                             Real bottom_value, Real surface_value)
{
    const int bottom = geom.Domain().smallEnd(2);
    const int surface = geom.Domain().bigEnd(2) + 1;
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        auto values = mf.array(mfi);
        ParallelFor(mfi.growntilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            if (k == bottom) { values(i,j,k,2) = bottom_value; }
            if (k == surface) { values(i,j,k,2) = surface_value; }
        });
    }
}

void check_equal (const MultiFab& actual, const MultiFab& expected, int ncomp)
{
    AMREX_ALWAYS_ASSERT(!actual.contains_nan(0, actual.nComp(), 0));
    AMREX_ALWAYS_ASSERT(!actual.contains_inf(0, actual.nComp(), 0));
    MultiFab difference(actual.boxArray(), actual.DistributionMap(), ncomp, 0);
    MultiFab::Copy(difference, actual, 0, 0, ncomp, 0);
    MultiFab::Subtract(difference, expected, 0, 0, ncomp, 0);
    for (int comp = 0; comp < ncomp; ++comp) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(difference.norm0(comp) == Real(0),
                                        "GLS regrid changed retained state or coarse slot mapping");
    }
}

void check_history_floor (const MultiFab& mf, Real floor, const char* message)
{
    const auto values = mf.const_arrays();
    Real minimum = ParReduce(TypeList<ReduceOpMin>{}, TypeList<Real>{}, mf, mf.nGrowVect(), 2,
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k, int n) noexcept
    {
        return values[b](i,j,k,n);
    });
    ParallelDescriptor::ReduceRealMin(minimum);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(minimum >= floor, message);
}

void test_regrid_floors (REMORA& model)
{
    BL_PROFILE("test_regrid_floors()");
    const IntVect ratio = model.refRatio(0);
    AMREX_ALWAYS_ASSERT(ratio == IntVect(5,5,1));
    constexpr int corner = 7;

    ParmParse remora("remora");
    Real kmin, pmin;
    remora.get("gls_Kmin", kmin);
    remora.get("gls_Pmin", pmin);

    auto seed_history = [=] (MultiFab& mf, Real floor) {
        const auto values = mf.arrays();
        ParallelFor(mf, mf.nGrowVect(), 2,
            [=] AMREX_GPU_DEVICE (int b, int i, int j, int k, int n) noexcept
        {
            // Each limited slope at the corner is twice the floor. At the lower
            // fine corner their combined decrease is 1.6 times the floor.
            Real factor = Real(1);
            if (i >= corner && j >= corner) {
                factor = (i == corner && j == corner) ? Real(2) : Real(6);
            }
            values[b](i,j,k,n) = factor * floor;
        });
    };
    seed_history(*model.vec_tke[0], kmin);
    seed_history(*model.vec_gls[0], pmin);
    Gpu::streamSynchronize();

    // Split the newly refined coarse corner so its low-x fine cells are valid in one
    // box and ghosts in the other. The old channel patch ends before this corner.
    AMREX_ALWAYS_ASSERT(!model.boxArray(1).contains(IntVect(corner,corner,0) * ratio));
    Box patch = model.Geom(0).Domain();
    patch.setRange(0, corner-3, 6);
    patch.setRange(1, corner-3, 6);
    patch.refine(ratio);
    BoxArray changed(patch);
    changed.maxSize(IntVect(3*ratio[0], patch.length(1), patch.length(2)));
    DistributionMapping mapping(changed);

    model.RemakeLevel(1, Real(0), changed, mapping);
    check_history_floor(*model.vec_tke[1], kmin, "Remade level has TKE below its floor");
    check_history_floor(*model.vec_gls[1], pmin, "Remade level has GLS below its floor");
    model.SetBoxArray(1, changed);
    model.SetDistributionMap(1, mapping);

    model.ClearLevel(1);
    model.MakeNewLevelFromCoarse(1, Real(0), changed, mapping);
    check_history_floor(*model.vec_tke[1], kmin, "New level has TKE below its floor");
    check_history_floor(*model.vec_gls[1], pmin, "New level has GLS below its floor");
}
}

int main (int argc, char* argv[])
{
#ifdef AMREX_USE_MPI
    MPI_Init(&argc, &argv);
#endif
    amrex::Initialize(argc, argv, true, MPI_COMM_WORLD, test_defaults);
    {
        REMORA model;
        model.InitData();
        bool regrid_floors = false;
        ParmParse("test").query("regrid_floors", regrid_floors);
        if (regrid_floors) {
            test_regrid_floors(model);
        } else {
            const auto descriptors = model.gls_fields();
            Real time = model.EvolveOneStep(Real(0), Real(1));
            auto coarse = fields(model, 0);
            auto fine = fields(model, 1);
            Vector<std::unique_ptr<MultiFab>> saved(descriptors.size());
            for (int f = 0; f < descriptors.size(); ++f) {
                // After one coarse step, coarse slot 1 is latest. Subcycling has fine parity 0.
                for (int n = 0; n < coarse[f]->nComp(); ++n) {
                    coarse[f]->setVal(Real(0.02)*(n+1), n, 1, coarse[f]->nGrowVect());
                    fine[f]->setVal(Real(0.003)*(n+1), n, 1, fine[f]->nGrowVect());
                }
                if (descriptors[f].has_history) {
                    set_predictor_endpoints(*coarse[f], model.Geom(0), Real(0.07), Real(0.08));
                    set_predictor_endpoints(*fine[f], model.Geom(1), Real(0.011), Real(0.013));
                }
                saved[f] = std::make_unique<MultiFab>(fine[f]->boxArray(), fine[f]->DistributionMap(),
                                                     fine[f]->nComp(), 0);
                MultiFab::Copy(*saved[f], *fine[f], 0, 0, fine[f]->nComp(), 0);
            }
            // A remake of the same layout must retain all three GLS components.
            model.RemakeLevel(1, time, model.boxArray(1), model.DistributionMap(1));
            fine = fields(model, 1);
            for (int f = 0; f < descriptors.size(); ++f) {
                check_equal(*fine[f], *saved[f], fine[f]->nComp());
            }
            // The per-step ghost fill takes the coarse previous (0.02) and latest (0.04) slots,
            // and a subcycled level interpolates them to its own time, here a quarter of the
            // coarse step. In lockstep both fine slots get the latest. A slot-for-slot copy
            // would leave 0.02 in fine slot 0.
            {
                int do_substep = 1;
                ParmParse("remora").query("do_substep", do_substep);
                const Real t0 = model.get_t_old(0);
                model.fill_gls_ghosts(1, t0 + Real(0.25)*(time - t0));
                const Real expected = do_substep ? Real(0.025) : Real(0.04);
                check_coarse_fine_ghosts(*model.vec_tke[1], model.Geom(1), expected);
                check_coarse_fine_ghosts(*model.vec_gls[1], model.Geom(1), expected);
            }
            // Enlarge and move the patch: retain some cells, remove others, and add new cells.
            Box box = model.Geom(1).Domain();
            box.setSmall(0, 4);
            box.setBig(0, 27);
            box.setSmall(1, 4);
            box.setBig(1, 35);
            BoxArray changed(box);
            changed.maxSize(IntVect(12, 16, box.length(2)));
            DistributionMapping mapping(changed);
            AMREX_ALWAYS_ASSERT(changed != model.boxArray(1));
            model.RemakeLevel(1, time, changed, mapping);
            model.SetBoxArray(1, changed);
            model.SetDistributionMap(1, mapping);
            fine = fields(model, 1);
            for (int f = 0; f < descriptors.size(); ++f) {
                int count = fine[f]->nComp();
                MultiFab expected(fine[f]->boxArray(), fine[f]->DistributionMap(), count, 0);
                for (int n = 0; n < count; ++n) {
                    Real value = descriptors[f].has_history && n < 2 ? Real(0.04) : Real(0.02)*(n+1);
                    expected.setVal(value, n, 1, 0);
                }
                if (descriptors[f].has_history) {
                    set_predictor_endpoints(expected, model.Geom(1), Real(0.07), Real(0.08));
                }
                expected.ParallelCopy(*saved[f], 0, 0, count, 0, 0, model.Geom(1).periodicity());
                check_equal(*fine[f], expected, count);
            }
            // Level creation must use the coarse latest slot even when fine parity differs.
            model.ClearLevel(1);
            model.MakeNewLevelFromCoarse(1, time, changed, mapping);
            fine = fields(model, 1);
            for (int f = 0; f < descriptors.size(); ++f) {
                int count = fine[f]->nComp();
                MultiFab expected(fine[f]->boxArray(), fine[f]->DistributionMap(), count, 0);
                for (int n = 0; n < count; ++n) {
                    Real value = descriptors[f].has_history && n < 2 ? Real(0.04) : Real(0.02)*(n+1);
                    expected.setVal(value, n, 1, 0);
                }
                if (descriptors[f].has_history) {
                    set_predictor_endpoints(expected, model.Geom(1), Real(0.07), Real(0.08));
                }
                check_equal(*fine[f], expected, count);
            }
            // Smooth data exposes tangential nodal interpolation errors at a periodic seam.
            const int nx = model.Geom(0).Domain().length(0);
            Vector<MultiFab*> smooth = coarse;
            for (auto* mf : state_fields(model, 0)) { smooth.push_back(mf); }
            for (auto* mf : smooth) {
                for (MFIter mfi(*mf); mfi.isValid(); ++mfi) {
                    auto values = mf->array(mfi);
                    ParallelFor(mfi.growntilebox(), mf->nComp(),
                        [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
                    {
                        values(i,j,k,n) = Real(2) + std::sin(Real(2)*Real(3.141592653589793)*
                            (Real(i)+Real(0.5))/nx) + Real(0.01)*(j+k+n);
                    });
                }
            }
            Box seam_box = model.Geom(1).Domain();
            seam_box.setSmall(1, 4);
            seam_box.setBig(1, 35);
            BoxArray seam(seam_box);
            DistributionMapping seam_mapping(seam);
            model.ClearLevel(1);
            model.MakeNewLevelFromCoarse(1, time, seam, seam_mapping);
            model.SetBoxArray(1, seam);
            model.SetDistributionMap(1, seam_mapping);
            check_level_periodic_ghosts(model, 1);
            // The same when a patch covering half the periodic width is widened to all of it.
            Box half_box = seam_box;
            half_box.setBig(0, seam_box.length(0)/2 - 1);
            for (const Box& b : {half_box, seam_box}) {
                BoxArray remade(b);
                DistributionMapping remade_mapping(remade);
                model.RemakeLevel(1, time, remade, remade_mapping);
                model.SetBoxArray(1, remade);
                model.SetDistributionMap(1, remade_mapping);
            }
            check_level_periodic_ghosts(model, 1);
            amrex::Print() << "GLS changing-layout transfer, history slots and periodic ghosts passed\n";
        }
        model.Evolve();
    }
    amrex::Finalize();
#ifdef AMREX_USE_MPI
    MPI_Finalize();
#endif
    return 0;
}
