#ifndef REMORA_EXCHANGE_PROBE_H_
#define REMORA_EXCHANGE_PROBE_H_

#include <REMORA_BoxLocalLoops.H>

#include <AMReX_BLProfiler.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParmParse.H>

#include <map>
#include <memory>

/**
 * For timing only, not for merging: extra work after each three-field barotropic exchange. It
 * touches only scratch data, so the answers do not change.
 *
 * remora.probe_separate = n : n exchanges of three scratch fields laid out like ubar, vbar and
 *                             zeta, each field in its own messages
 * remora.probe_merged = n   : n exchanges of one cell-centred scratch field with three components
 *                             and zeta's ghost cells, so one set of messages for all three
 * remora.probe_scopes = n   : n empty BoxLocalLoops scopes, which wait for idle GPU streams
 *
 * The difference in step time between probe_separate and probe_merged estimates what sending
 * the three fields together would save.
 */
inline void exchange_probe (int lev, const amrex::MultiFab& u, const amrex::MultiFab& v,
                            const amrex::MultiFab& z, const amrex::Periodicity& per)
{
    using namespace amrex;
    struct Scratch { MultiFab u, v, z, all; };
    static std::map<int, std::unique_ptr<Scratch>> scratch;
    static int separate = -1;
    static int merged = 0;
    static int scopes = 0;
    if (separate < 0) {
        separate = 0;
        ParmParse pp("remora");
        pp.query("probe_separate", separate);
        pp.query("probe_merged", merged);
        pp.query("probe_scopes", scopes);
        ExecOnFinalize([] () { scratch.clear(); });
        Print() << "exchange probe: separate " << separate << ", merged " << merged
                << ", scopes " << scopes << "\n";
    }
    if (separate + merged > 0) {
        auto& s = scratch[lev];
        if (!s || s->z.boxArray() != z.boxArray()
            || s->z.DistributionMap() != z.DistributionMap()) {
            s = std::make_unique<Scratch>();
            s->u.define(u.boxArray(), u.DistributionMap(), 1, u.nGrowVect());
            s->v.define(v.boxArray(), v.DistributionMap(), 1, v.nGrowVect());
            s->z.define(z.boxArray(), z.DistributionMap(), 1, z.nGrowVect());
            s->all.define(z.boxArray(), z.DistributionMap(), 3, z.nGrowVect());
            for (MultiFab* mf : {&s->u, &s->v, &s->z, &s->all}) { mf->setVal(Real(0.0)); }
        }
        for (int n = 0; n < separate; ++n) {
            BL_PROFILE("exchange_probe()::separate");
            exchange_then_sync([&] {
                FillBoundary(Vector<MultiFab*>{&s->u, &s->v, &s->z}, Vector<int>{0, 0, 0},
                             Vector<int>{1, 1, 1},
                             Vector<IntVect>{s->u.nGrowVect(), s->v.nGrowVect(),
                                             s->z.nGrowVect()},
                             Vector<Periodicity>{per, per, per});
            });
        }
        for (int n = 0; n < merged; ++n) {
            BL_PROFILE("exchange_probe()::merged");
            exchange_then_sync([&] {
                FillBoundary(Vector<MultiFab*>{&s->all}, Vector<int>{0}, Vector<int>{3},
                             Vector<IntVect>{s->all.nGrowVect()}, Vector<Periodicity>{per});
            });
        }
    }
    if (scopes > 0) {
        BL_PROFILE("exchange_probe()::scopes");
        for (int n = 0; n < scopes; ++n) { BoxLocalLoops empty; }
    }
}

#endif
