
 .. _RegressionTests:

Regression Tests
================

CTest labels these tests ``regression``. In a build without PnetCDF, they

* compare a plotfile against a stored reference;
* compare model outputs across runs, including layout, option, and restart checks;
* check field extrema against reference values;
* check the structure of the refined grid;
* check how far an integrated quantity drifts during a run;
* check whether the run log contains a specified message;
* check that a misconfigured input fails for the stated reason;
* run cases with built-in assertions, or check that a run writes a plotfile; or
* check GLS flux and stability arithmetic.

The GLS correction checks additionally test upstream fluxes, thickness-weighted
advection floors, implicit-solve floors, and the stability limiter against independent
reference calculations. A Seamount case checks tile independence, and moving-patch
cases check adaptive restart in lockstep and subcycling. ``GLS_regrid_floors``
checks the turbulence floors in valid and ghost cells after ratio-five remapping.
See :ref:`gls-closure-tests`.

PnetCDF builds add cases that read the refinement grid from NetCDF (see
:ref:`sec:ci-tagging-tests`), a boundary-nudging check, and checks of NetCDF history output
(see :ref:`sec:ci-netcdf-output-tests`). They run tidal boundary tests in place of the check for
the error raised when PnetCDF support is unavailable.

PnetCDF builds configured with ``-DREMORA_DATA_DIR=<path>``, a checkout of
`REMORA-data <https://github.com/remora-ocean/REMORA-data>`_, also add tests that read its
IdealMiniGrid, IdealRivGrid, BioToy and Dogbone files (see :ref:`sec:ci-netcdf-data-tests`).

The unit tests include ``DateClock``, ``LatLonRegrid``, ``BoundaryInterp``, ``StaggeredBilinear``,
``KPP``, ``Shortwave``, ``BiologyInterface``, ``TideMath`` and ``GLS_math``.
``GLS_math`` also carries the ``regression`` label. PnetCDF builds additionally
register ``NCFormats`` with both labels and ``TidalBoundaryReader`` as a unit test.
The PnetCDF PR workflow runs both regression and unit tests; the other PR workflows select
regression tests. These CMake builds use AMReX from the submodule. See :ref:`Testing` for
local test commands and the assertions each test uses. Model regression tests use two MPI ranks
in MPI builds; individual unit tests specify their own rank count.

In addition there is a suite of more extensive nightly tests that use GNUMake and use the current
development branch of AMReX.

Results from the nightly CPU tests can be found here: `CPU tests`_

Results from the nightly GPU tests can be found here: `GPU tests`_

.. _`CPU tests`: https://ccse.lbl.gov/pub/RegressionTesting1/REMORA

.. _`GPU tests`: https://ccse.lbl.gov/pub/GpuRegressionTesting/REMORA

Continuous Integration (CI) Tests
---------------------------------

The following problems are currently tested in the CI. More details about the problems underlying these tests are given in :ref:`sec:verification`.

+-------------------------+----------+-----------+----------+---------------------------------+
| Test                    | nx ny nz | xbc       | ybc      | Other                           |
+=========================+==========+===========+==========+=================================+
| Advection               | 81 81 16 | Periodic  | Periodic |                                 |
+-------------------------+----------+-----------+----------+---------------------------------+
| Advection_ML            | 80 80 16 | Periodic  | Periodic | multilevel                      |
+-------------------------+----------+-----------+----------+---------------------------------+
| BoundaryLayer           | 39 4 30  | Radiation | Periodic | Coriolis                        |
|                         |          |           |          |                                 |
|                         |          | / outflow |          | GLS mixing scheme               |
|                         |          |           |          |                                 |
|                         |          |           |          | non-flat bathymetry             |
+-------------------------+----------+-----------+----------+---------------------------------+
| Channel_Test            | 20 60 50 | Periodic  | SlipWall | Coriolis                        |
|                         |          |           |          |                                 |
|                         |          |           |          | GLS mixing scheme               |
|                         |          |           |          |                                 |
|                         |          |           |          | non-flat bathymetry             |
|                         |          |           |          |                                 |
|                         |          |           |          | quadratic bottom stress         |
|                         |          |           |          |                                 |
|                         |          |           |          | bulk fluxes                     |
|                         |          |           |          |                                 |
|                         |          |           |          | cloud cover                     |
|                         |          |           |          |                                 |
|                         |          |           |          | evaporation/precipitation with  |
|                         |          |           |          |                                 |
|                         |          |           |          | sea surface height correction   |
+-------------------------+----------+-----------+----------+---------------------------------+
| Channel_Test_ML_seam    | 20 60 50 | Periodic  | SlipWall | Coriolis                        |
|                         |          |           |          |                                 |
|                         |          |           |          | static multilevel, refined      |
|                         |          |           |          |                                 |
|                         |          |           |          | patch on the periodic seam      |
+-------------------------+----------+-----------+----------+---------------------------------+
| DogboneAnalytic         | 42 15 16 | SlipWall  | SlipWall | quadratic bottom stress         |
|                         |          |           |          |                                 |
|                         |          |           |          | land-sea masking                |
+-------------------------+----------+-----------+----------+---------------------------------+
| DogboneAnalytic_MLquad  | 42 15 16 | SlipWall  | SlipWall | quadratic bottom stress         |
|                         |          |           |          |                                 |
|                         |          |           |          | land-sea masking                |
|                         |          |           |          |                                 |
|                         |          |           |          | static multilevel               |
+-------------------------+----------+-----------+----------+---------------------------------+
| DogboneAnalytic_MLvel   | 42 15 16 | SlipWall  | SlipWall | quadratic bottom stress         |
|                         |          |           |          |                                 |
|                         |          |           |          | land-sea masking                |
|                         |          |           |          |                                 |
|                         |          |           |          | dynamic multilevel              |
+-------------------------+----------+-----------+----------+---------------------------------+
| DoubleGyre              | 54 108 4 | SlipWall  | SlipWall | Coriolis                        |
+-------------------------+----------+-----------+----------+---------------------------------+
| DoublyPeriodic          | 41 80 16 | Periodic  | Periodic | Coriolis                        |
|                         |          |           |          |                                 |
|                         |          |           |          | non-flat bathymetry             |
+-------------------------+----------+-----------+----------+---------------------------------+
| Seamount                | 49 48 13 | Periodic  | Periodic | Coriolis                        |
+-------------------------+----------+-----------+----------+---------------------------------+
| Upwelling               | 41 80 16 | Periodic  | SlipWall | Coriolis                        |
|                         |          |           |          |                                 |
|                         |          |           |          | non-flat bathymetry             |
+-------------------------+----------+-----------+----------+---------------------------------+
| Upwelling_Fennel        | 41 80 16 | Periodic  | SlipWall | Coriolis                        |
|                         |          |           |          |                                 |
|                         |          |           |          | non-flat bathymetry             |
|                         |          |           |          |                                 |
|                         |          |           |          | bulk fluxes                     |
|                         |          |           |          |                                 |
|                         |          |           |          | Fennel biology, analytic IC     |
|                         |          |           |          |                                 |
|                         |          |           |          | carbon, oxygen, river DON       |
|                         |          |           |          |                                 |
|                         |          |           |          | non-conservative alkalinity     |
|                         |          |           |          |                                 |
|                         |          |           |          | dated atmospheric pCO2          |
|                         |          |           |          |                                 |
|                         |          |           |          | Wanninkhof (2014) gas transfer  |
+-------------------------+----------+-----------+----------+---------------------------------+
| Upwelling_GLS           | 41 80 16 | Periodic  | SlipWall | Coriolis                        |
|                         |          |           |          |                                 |
|                         |          |           |          | non-flat bathymetry             |
|                         |          |           |          |                                 |
|                         |          |           |          | GLS mixing scheme               |
+-------------------------+----------+-----------+----------+---------------------------------+
| Upwelling_NLEOS         | 41 80 16 | Periodic  | SlipWall | Coriolis                        |
|                         |          |           |          |                                 |
|                         |          |           |          | non-flat bathymetry             |
|                         |          |           |          |                                 |
|                         |          |           |          | nonlinear equation of state     |
+-------------------------+----------+-----------+----------+---------------------------------+
| Upwelling_logdrag       | 41 80 16 | Periodic  | SlipWall | Coriolis                        |
|                         |          |           |          |                                 |
|                         |          |           |          | non-flat bathymetry             |
|                         |          |           |          |                                 |
|                         |          |           |          | logarithmic bottom stress       |
+-------------------------+----------+-----------+----------+---------------------------------+
| Upwelling_qdrag         | 41 80 16 | Periodic  | SlipWall | Coriolis                        |
|                         |          |           |          |                                 |
|                         |          |           |          | non-flat bathymetry             |
|                         |          |           |          |                                 |
|                         |          |           |          | quadratic bottom stress         |
+-------------------------+----------+-----------+----------+---------------------------------+

``DoubleGyre_layout``, ``DoubleGyre_layout_bcs_unexchanged`` and
``DoubleGyre_layout_bcs_first_exchanged`` run DoubleGyre, with walls on all sides, on one box and
on six, and require the same answer in every cell. The first uses the default
``remora.cf_set_2d_bcs``; the others set it to 0 and 2. With walls the boundary conditions of the
2D velocities fill every ghost face inside the domain, so no exchange follows them, and the
barotropic fluxes on box edges along a wall must still agree between layouts.

``Channel_Test_ML_seam`` places a refined patch whose low x edge lies on the periodic seam. It is the only
lane whose fine level touches a periodic boundary, and so the only one covering the periodic handling in
the mask construction, the ghost fill of the fine level, and the ubar/vbar average-down. It is also the
only multi-level lane with Coriolis on. Its reference was produced on one rank with one box per level;
under MPI the level-1 box splits, so the two-rank run also covers the ghost refresh at the internal box
boundary after the coarse-fine barotropic boundary conditions are set.

.. _sec:ci-hires-tests:

High-resolution initialization tests
------------------------------------

These cover ``remora.hires_grid_level`` and ``remora.hires_init_level``: bathymetry or the initial state
evaluated on a refined level and averaged down to level 0 (see :ref:`Inputs<sec:Inputs>`). They are
analytic, so they need no NetCDF build and no external data. The NetCDF reader behind
``remora.hires_init_level`` is covered by the developer lanes in ``Exec/GulfRefinementTest`` instead,
described in that directory's ``README.rst``.

The lanes come in three flavors, because "the run completed" is not evidence that an average-down
happened, let alone that it was right.

*Transparency.* ``ChannelTest`` sets ``h = 50`` and ``DogboneAnalytic`` sets ``h = 10``, both with
``setVal``, covering every grow cell. The mean over any refined block is then the same constant, so the
hires path must reproduce the corresponding non-hires baseline exactly. These lanes compare against the
existing ``Channel_Test`` and ``DogboneAnalytic_MLvel`` reference files rather than storing new ones.
They deliberately *cannot* detect a hires flag that is being ignored -- that is the next flavor's job.

*Discrimination.* ``Seamount``'s bathymetry is a Gaussian in physical position, so the mean of the
refined samples in a coarse cell is not the coarse midpoint sample. ``Seamount_hires`` must therefore
both match its own reference and **differ** from the plain ``Seamount`` one; the difference is about
16 m at the summit, some 12 orders of magnitude above the comparison tolerance. Without that second
clause a feature that silently stops taking effect still matches its own snapshot.

*Reference values.* The three ``Seamount_hires_init`` lanes assert level-0 temperature extrema computed by
``Tests/reference/hires_init_analytic_reference.py``, which rebuilds the Seamount bathymetry, vertical
grid, and temperature profile in NumPy on the refined grid and averages them down. It reproduces the
whole level-0 temperature field of all three lanes to about 1e-14, against a gap of about 7e-2 to the
plain level-0 evaluation. The asserted maxima therefore fail for a run that ignores
``hires_init_level`` (by 1.4e-4 against a 1e-8 tolerance), and they are not snapshots of the code under
test. The three lanes take the bathymetry at the initialization level from a different source each:
evaluated there, evaluated there although grid data exists on a coarser level, and averaged down from
grid data on a finer level.

*Misconfiguration.* Four lanes assert that a bad combination fails with the message that names it, rather
than segfaulting, writing out of bounds, or running on data it quietly ignored.

*Partial coverage.* The two ``DogboneAnalytic_MLmask`` tests are the only ones in which a coarse cell is
part land and part water, which is the case the mask-weighted average-down exists for. Producing such a
cell in the Dogbone case takes two things: ``hires_grid_level``, which resolves the coastline on the
refined level instead of injecting it from level 0, and a static box that places the fine grids over
the coast. The box is static because these cases are at rest, so a field-based indicator such as
``DogboneAnalytic_MLvel``'s ``x_velocity > 0.05`` would tag nothing anywhere; it also fixes which coarse
cells come out partly wet, and with ``amr.regrid_int = -1`` they cannot move between the two plotfiles.
Being at rest is also why they need no reference file of their own -- ``plt00010`` must equal ``plt00000``
to 1e-14. Under a plain arithmetic average-down the zeroed fine land cells drag the partly covered coarse
cells off that initial value and stationarity breaks by about 1e-2 in salinity and velocity, so a
lost mask weighting fails the comparison rather than quietly agreeing with its own snapshot.

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | nx ny nz | What it asserts                                         |
+=================================+==========+=========================================================+
| Channel_Test_hires              | 20 60 50 | constant bathymetry averages down exactly (ratio 3),    |
|                                 |          |                                                         |
|                                 |          | compared against the Channel_Test reference             |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_MLhires         | 42 15 16 | the same, with a live refined level and regridding,     |
|                                 |          |                                                         |
|                                 |          | so it also covers the regrid paths and masking          |
+---------------------------------+----------+---------------------------------------------------------+
| Seamount_hires                  | 49 48 13 | a Gaussian bathymetry averages down to something        |
|                                 |          |                                                         |
|                                 |          | different from the direct level-0 evaluation (ratio 3)  |
+---------------------------------+----------+---------------------------------------------------------+
| Seamount_hires_r4               | 49 48 13 | the same at ratio 4, wider than the standard grow       |
|                                 |          |                                                         |
|                                 |          | ring, and differing from the ratio-3 result             |
+---------------------------------+----------+---------------------------------------------------------+
| Upwelling_Fennel_hires_init     | 41 80 16 | biology coexists with an averaged-down bathymetry:      |
|                                 |          |                                                         |
|                                 |          | the six constant Fennel tracers and the zero dye are    |
|                                 |          |                                                         |
|                                 |          | asserted by value, catching a component-offset error    |
+---------------------------------+----------+---------------------------------------------------------+
| Seamount_hires_init             | 49 48 13 | the initial state evaluated on level 1 and averaged     |
|                                 |          |                                                         |
|                                 |          | down matches the reference extrema (ratio 3)            |
+---------------------------------+----------+---------------------------------------------------------+
| Seamount_hires_init_above_grid  | 49 48 13 | the same with initialization on level 2 above grid data |
|                                 |          |                                                         |
|                                 |          | on level 1, over the analytic level-2 bathymetry (6)    |
+---------------------------------+----------+---------------------------------------------------------+
| Seamount_hires_init_below_grid  | 49 48 13 | the same with initialization on level 1 below grid data |
|                                 |          |                                                         |
|                                 |          | on level 2, over the averaged-down bathymetry           |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_hires_init\_    | 42 15 16 | zeta averaged down from level 1: VOLUME at t = 0 equals |
| zeta                            |          |                                                         |
|                                 |          | its closed-form value, 63566666.667                     |
+---------------------------------+----------+---------------------------------------------------------+
| Upwelling_Fennel_hires_init_ic  | 41 80 16 | biology evaluated on level 1 and averaged down: the     |
|                                 |          |                                                         |
|                                 |          | Fennel constants survive exactly, and the max           |
|                                 |          |                                                         |
|                                 |          | temperature separates it from the lane above            |
+---------------------------------+----------+---------------------------------------------------------+
| Seamount_hires_init_gridscale\_ | 49 48 13 | analytic high-resolution initialization with a          |
| abort                           |          |                                                         |
|                                 |          | non-constant grid scale is rejected                     |
+---------------------------------+----------+---------------------------------------------------------+
| Seamount_hires_grid_max_abort   | 49 48 13 | a hires level above ``amr.max_level`` is rejected       |
+---------------------------------+----------+---------------------------------------------------------+
| Seamount_hires_init_max_abort   | 49 48 13 | the same for the initialization level                   |
+---------------------------------+----------+---------------------------------------------------------+
| Seamount_hires_grid_zero_abort  | 49 48 13 | a hires level of 0 is rejected rather than              |
|                                 |          |                                                         |
|                                 |          | dereferencing an array only allocated above level 0     |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_MLmask          | 42 15 16 | coarse cells that are 6 water of 9 keep their exact     |
|                                 |          |                                                         |
|                                 |          | values, so a run at rest stays at rest (ratio 3)        |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_MLmask_rr2      | 42 15 16 | the same at ratio 2, where the blocks are half water    |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_MLmask_hires\_  | 42 15 16 | the same with the initial state also averaged down      |
| init                            |          |                                                         |
|                                 |          | from level 1 through the partly wet cells               |
+---------------------------------+----------+---------------------------------------------------------+

``Upwelling_Fennel_hires_init`` runs to zero steps: it writes the initial plotfile and exits, which takes
about a second and keeps the time stepper out of an assertion about initialization. The six Fennel
constants come from the analytic profile in ``Source/Prob/REMORA_InitAnalyticBiology_BioToy.H``, and a
constant is unchanged by averaging, so the expected level-0 values are known outright rather than
snapshotted. Asserting the dye is zero alongside them is what catches a regression in the
``Bio_comp = Tracer_comp + remora.nscalar`` offset, which would shift a biology tracer into the dye slot.

The two ``DogboneAnalytic_MLmask`` lanes also assert where level 1 is. The static box spans the full
width of the domain in y, 0 to 750, and the coasts run through it; the basins at its two ends are water
from edge to edge, so level 1 must still reach both edges. Which of the box's cells are refined is
asserted by the ``_boxwater`` tests under :ref:`sec:ci-tagging-tests`.

.. _sec:ci-tagging-tests:

Refinement tagging tests
------------------------

Grid structure is the only place a tagging bug shows: a criterion that has stopped tagging, or one that
has started tagging the coastline, still writes a self-consistent plotfile that a snapshot comparison
accepts. These tests assert the grid itself instead -- which levels exist, or how many cells a level
covers -- using ``adjacent_difference_greater`` criteria, static boxes and, in PnetCDF builds, grid
files on the Dogbone case.

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | nx ny nz | What it asserts                                         |
+=================================+==========+=========================================================+
| DogboneAnalytic_MLcoastskip     | 42 15 16 | a gradient criterion on ``temp`` does not see the jump  |
|                                 |          |                                                         |
|                                 |          | to the zeroed land cells: no level 1 is built, and the  |
|                                 |          |                                                         |
|                                 |          | run stays at rest                                       |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_MLcoasttag      | 42 15 16 | the same criterion on ``mask`` does see the coast and   |
|                                 |          |                                                         |
|                                 |          | builds level 1                                          |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_MLdryface       | 42 15 16 | a criterion on ``x_velocity`` is guarded by the masks   |
|                                 |          |                                                         |
|                                 |          | of both cells sharing the face, not by the cell's own:  |
|                                 |          |                                                         |
|                                 |          | level 1 covers exactly 6480 cells                       |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_MLmask_boxwater | 42 15 16 | a static box across the coast tags only its water: of   |
|                                 |          |                                                         |
|                                 |          | its 240 level-0 cells the 100 wet ones are refined,     |
|                                 |          |                                                         |
|                                 |          | 14400 level-1 cells at ratio 3                          |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_MLmask_rr2\_    | 42 15 16 | the same at ratio 2: 6400 cells                         |
| boxwater                        |          |                                                         |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_MLmask\_        | 42 15 16 | a field test that every cell passes, given the same box,|
| fieldbox                        |          |                                                         |
|                                 |          | tags only inside it: the same 14400 cells               |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_MLmask\_        | 42 15 16 | the same without a land mask: the whole box, 34560      |
| fieldbox_nomask                 |          |                                                         |
|                                 |          | cells                                                   |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_MLmask_boxland  | 42 15 16 | with ``tag_land`` the same box is refined in full,      |
|                                 |          |                                                         |
|                                 |          | land included: 34560 cells                              |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_MLcoasttag\_    | 42 15 16 | ``tag_land`` on a field criterion is rejected           |
| tagland_abort                   |          |                                                         |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_gridref         | 42 15 16 | PnetCDF builds: a level-0 grid file's ``refinement``    |
|                                 |          |                                                         |
|                                 |          | asks for level 2 on nine cells, five of them water:     |
|                                 |          |                                                         |
|                                 |          | level 2 covers exactly 2880 cells                       |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_gridref_hires   | 42 15 16 | PnetCDF builds: the same given on level 1, starting     |
|                                 |          |                                                         |
|                                 |          | partway into level-0 cells, which must be refined       |
|                                 |          |                                                         |
|                                 |          | whole where they are water: 12096 level-1 cells         |
+---------------------------------+----------+---------------------------------------------------------+

``MLcoastskip`` and ``MLcoasttag`` are a pair: ``MLcoastskip`` catches a guard that has stopped skipping
the coast, and ``MLcoasttag`` catches a lost ``mask`` exemption. Neither catches a guard that tags nothing
at all. The exemption is a null mask, so ``MLcoasttag`` runs AMReX's unguarded test, and ``MLcoastskip``
expects no level 1 anyway. That case is caught by ``DogboneAnalytic_MLvel`` and ``_MLhires``, whose
``x_velocity`` criteria go through the guard; ``Advection_ML`` does not, since an unmasked run skips it.

``MLcoastskip`` and ``MLdryface`` set ``amr.regrid_int = 2``. The land values they contrast against are
created by masking during stepping -- at initialization ``temp`` is 10 on land as well as water -- so
tagging only at initialization would let both pass with the guard removed.

``MLdryface`` covers a face-staggered field, where the cell's own mask is not the whole story. A wet cell
whose low-x neighbor is land holds an exact zero in ``x_velocity`` that is a mask artifact, not slack
water. Guarding it by that cell's mask alone lets the jump between the zero and the real flow next to it
refine the coast, which refines 12960 cells instead of 6480. Both regions share a bounding box, so the
assertion is a cell count, summed over boxes so it does not depend on load balancing. The land band is
moved into the region the free-surface bump drives, so there is real flow beside the coast to contrast
against, and this case evolves, so there is no stationarity comparison. Its threshold, 0.025, sits near
the middle of the band that gives 6480 cells (roughly [0.019, 0.032]; 8640 or more below it, 5760 above),
so the flow has to change by about 30% before the count moves. With no gold file the count is the only
signal, so a failure here may be a change in the flow rather than in tagging.

The ``vorticity`` stencil, a 3x3 block, has no test: the only masked problem is near-irrotational, so any
assertion on it would be pinned to roundoff.

.. _sec:ci-subcycle-tests:

Time subcycling tests
---------------------

These cover ``remora.do_substep``, under which each refined level advances with its own time step. The
answers on the default path are pinned by the ``Advection_ML`` and ``DogboneAnalytic_ML`` reference lanes;
these lanes assert what those cannot -- that subcycling actually engages, that the subcycling and lockstep
drivers agree where they should, and that the assumptions underneath the coarse-fine treatment hold.
Unless noted otherwise, level 1 runs at half the level-0 step (``fixed_dt = 100``, ratio 2).

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | nx ny nz | What it asserts                                         |
+=================================+==========+=========================================================+
| Advection_ML_subcycle           | 80 80 16 | level 1 is advanced with ``dt = 50``                    |
+---------------------------------+----------+---------------------------------------------------------+
| Advection_ML_subcycle\_         | 80 80 16 | at a time-step ratio of 1, the subcycling driver        |
| identity                        |          |                                                         |
|                                 |          | reproduces the lockstep driver                          |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_ML_subcycle     | 42 15 16 | subcycling engages at ratio 3 over varying bathymetry,  |
|                                 |          |                                                         |
|                                 |          | three level-1 steps of 0.6667 s per level-0 step        |
+---------------------------------+----------+---------------------------------------------------------+
| Advection_ML_cf_metrics         | 80 80 16 | the fine cell edges along the coarse-fine interface sum |
|                                 |          |                                                         |
|                                 |          | to the coarse edge, to 1e-14 (ratio 2)                  |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_ML_cf_metrics   | 42 15 16 | the same at ratio 3, the grid the volume lanes below    |
|                                 |          |                                                         |
|                                 |          | are measured on                                         |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_ML_cf_metrics     | 39 4 30  | the same over non-uniform ``pm`` and ``pn``, where it   |
|                                 |          |                                                         |
|                                 |          | does not hold trivially                                 |
+---------------------------------+----------+---------------------------------------------------------+
| Seamount_ML_r5_avgdown          | 49 48 13 | the fine-to-coarse velocity average is ROMS's mean over |
|                                 |          |                                                         |
|                                 |          | 5 x 5 fine faces at ratio 5                             |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_MLmask_r5\_     | 42 15 16 | the same, ubar and vbar included, with land under part  |
| avgdown                         |          |                                                         |
|                                 |          | of the stencil: the mean is over the wet faces only     |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_ML_plot_z         | 39 4 30  | the node positions a viewer rebuilds from the plotfile  |
|                                 |          |                                                         |
|                                 |          | reproduce ``z_phys_nd`` on every level                  |
+---------------------------------+----------+---------------------------------------------------------+
| Advection_ML_do_substep_alias   | 80 80 16 | the old ``amr.do_substep`` spelling is still read, and  |
|                                 |          |                                                         |
|                                 |          | warns that it is deprecated                             |
+---------------------------------+----------+---------------------------------------------------------+
| Advection_ML_do_substep_both\_  | 80 80 16 | setting both ``remora.do_substep`` and                  |
| abort                           |          |                                                         |
|                                 |          | ``amr.do_substep`` is rejected                          |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_ML_remake\_        | 20 60 10 | remaking level 1 on smaller boxes that cover the same   |
| lockstep                        |          |                                                         |
|                                 |          | cells leaves the answer bitwise unchanged, in lockstep  |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_3L_remake\_        | 20 60 10 | the same with subcycling for levels 1 and 2, where      |
| subcycle                        |          |                                                         |
|                                 |          | level 2 interpolates level 1's history in time          |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_ML_remake\_        | 20 60 10 | the same in lockstep with a patch that stops one coarse |
| gap                             |          |                                                         |
|                                 |          | cell short of its own periodic image                    |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_3L_remake\_        | 20 60 10 | the subcycled one with level 2 growing to a wall in the |
| grow                            |          |                                                         |
|                                 |          | regrid that remakes level 1                             |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_3L_remake\_        | 20 60 10 | the subcycled one with ``remora.cf_flux_trend``, whose  |
| trend                           |          |                                                         |
|                                 |          | trend needs the flux level 1 stored before the regrid   |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_3L_regrid\_        | 20 60 10 | a level-2 patch that grows partway through stays close  |
| grow                            |          |                                                         |
|                                 |          | to a run with the larger patch from the start           |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_ML_regrid\_        | 20 60 10 | a patch that moves onto new cells does not depend on    |
| move                            |          |                                                         |
|                                 |          | where it was, with one-way coupling                     |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_3L_regrid\_        | 20 60 10 | levels 1 and 2, removed and made again on the same      |
| return                          |          |                                                         |
|                                 |          | boxes, keep nothing from before, with one-way coupling  |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_3L_regrid\_        | 20 60 10 | levels made again stay close to levels made there for   |
| return_new                      |          |                                                         |
|                                 |          | the first time, to 2e-3                                 |
+---------------------------------+----------+---------------------------------------------------------+
| DoublyPeriodic_ML_regrid\_      | 20 40 16 | in a uniform current, a level removed and made again    |
| return                          |          |                                                         |
|                                 |          |                                                         |
|                                 |          | when its step count and its parent's are both even      |
|                                 |          |                                                         |
|                                 |          | leaves the vertical velocity zero, in lockstep          |
+---------------------------------+----------+---------------------------------------------------------+
| DoublyPeriodic_ML_regrid\_      | 20 40 16 | in a uniform current, a lockstep level made at a        |
| parity                          |          |                                                         |
|                                 |          | level-0 step of the other parity keeps the vertical     |
|                                 |          |                                                         |
|                                 |          | velocity below 3e-6                                     |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_ML_regrid\_        | 20 60 10 | a restart whose first regrid enlarges a subcycled level |
| grow_restart                    |          |                                                         |
|                                 |          | continues the run bitwise                               |
+---------------------------------+----------+---------------------------------------------------------+

``Advection_ML_subcycle_identity`` is the load-bearing one: it separates a broken driver from the answer
changes subcycling legitimately makes. ``remora.do_reflux`` is off in its subcycled run, because
refluxing is a correction the lockstep driver does not apply at all, and leaving it on would compare a
feature rather than the drivers. ``Advection`` has a flat bottom, so the water depth matches across the
interface and the mass-flux boundary condition reduces to the interpolation it replaces; the Dogbone
lane, with varying bathymetry and ratio 3, is the one that exercises it.

The four ``remake`` lanes run ``Channel_Test_ML_seam`` for 10 steps and restart it from step 5 twice with
smaller boxes, so the first regrid, at step 6, remakes the refined levels. The final plotfile of the first
restarted run must equal the continuous run's, which keeps its boxes, and the two restarted runs must
agree in the final checkpoint too. The patch crosses the periodic boundary. They fail if a regrid drops or
alters any of the fields the next step starts from: the tracers of the last two steps, the velocities,
``ubar`` and ``vbar``, the right-hand sides, the averaged free surface with its ghost cells, and, for a
level that is itself a parent, its stored barotropic flux and free surface. In ``gap`` the coarse-fine
ghost cells at the two ends of the patch are periodic images of each other but hold different values, so
it fails if a regrid keeps old ghost cells through the periodic edge, which makes the answer depend on the
box layout. In ``grow`` level 2 gains cells at the wall in all three runs, interpolated from level 1's
previous-step tracers beyond the wall, so it fails if remaking level 1 drops those ghost cells. These
lanes do not cover a patch that spans the whole periodic width, whose answer still depends on the box
layout by about 1e-8 m/s.

The five ``regrid`` lanes cover what those cannot: cells a level gains, and levels that are removed and
made again. ``grow`` compares salinity only, to 1.2e-4, because the new cells' previous-step salinity is
what it checks. ``move`` compares salinity to 1e-9. One of its runs starts with the patch next to the new one
and the other with the patch far away, so it fails if ghost cells of the old patch overwrite the fill of the
new cells. In ``return`` the two runs have levels 1 and 2 at different times before the regrid that makes them
again, so it fails if the parent's stored flux or free surface from that time is used. Its levels are present
earlier in both runs because a level counts its own steps, and its first step uses a different time scheme.
``return_new`` runs the same case against one in which levels 1 and 2 are made at that regrid for the first
time. A level made again keeps counting its steps, so its first step reads the previous step's tracers,
interpolated from the coarser level in time, and the first-time level's does not; the two differ by up to
6.5e-4 in temperature, and by 0.44 in salinity if the returning levels start from zero previous-step tracers.

The three ``cf_metrics`` lanes check an identity the conservative coarse-fine flux depends on: unless the
fine edges sum to the coarse edge, the mass flux imposed at the interface cannot be conservative. The
check runs under ``remora.check_cf_metrics`` and aborts past ``remora.check_cf_tol``, so reaching the
printed summary is the assertion. It measures 0 at ratio 2 and 1.4e-16 at ratio 3; every other
multi-level case has uniform ``pm`` and ``pn``, which is why the BoundaryLayer lane is needed. It is not
guaranteed on the NetCDF grid path, where a finer level's metrics are interpolated from the parent's.

``Seamount_ML_r5_avgdown`` recomputes each fine-to-coarse velocity average the way ROMS's ``fine2coarse``
does, over the fine faces within (ratio - 1)/2 of the coarse face's centre in both directions, and aborts
under ``remora.check_cf_avgdown`` unless the coarse velocity matches it; the summary is printed only once
the fine velocity is nonzero, so reaching it is the assertion. Ratio 5 is the smallest at which that
stencil reaches more than one fine face either side of the coarse face, so it is the one that tells a
ratio-dependent stencil from a fixed one. It measures 7e-16 relative, against a tolerance of 1e-12.
``DogboneAnalytic_MLmask_r5_avgdown`` puts a coast under the patch, its four edges inside coarse cells and
off the boundaries between stencils, so the rows of fine faces in some x-face and some y-face stencils
have different numbers of wet faces. ROMS's mean is then over the wet fine faces alone; REMORA's two
passes reproduce it by weighting each normal row by its wet count, and the check also covers ubar and
vbar here. It measures 6e-16 relative, against a tolerance of 1e-12.

``Seamount_ML_bar_transport`` hands ``ubar`` and ``vbar`` back as transport
(``remora.cf_avgdown_bar_transport``) from a ratio-4 patch over the seamount's flank, with the
bathymetry evaluated on level 1 and averaged down, so a parent face's depth is not the mean of the
fine face depths under it. Without the stencil, ``remora.check_cf_avgdown`` sums the fine transports
through each covered parent face after every average-down and aborts unless the parent's ``ubar``
(``vbar``) times its own face length and depth matches; it measures below 2e-16 relative. Its control,
``Seamount_ML_bar_transport_control_abort``, hands them back as velocities, as ROMS does, and must
abort: there the two transports differ by 5% at the first average-down and by up to 20% in the
first 120 steps. ``Seamount_ML_r5_bar_transport`` runs the ratio-5 stencil case with the transport
hand-back, where the transport is smoothed and summed, and both checks pass.

``BoundaryLayer_ML_plot_z`` rebuilds each node's height the way a viewer does, from the plotfile header's
``prob_lo`` and ``dx`` plus the ``Nu_nd`` displacement, and aborts under ``remora.check_plot_z`` unless the
top and bottom node layers of every level reproduce ``z_phys_nd``. With ``expand_plotvars_to_unif_rr`` the
refined level's header ``dz`` is the native one divided by the ratio, and the refined patch's surface once
came out 32 m low because the nodal data was not refined in z to match.

.. _sec:ci-conservation-tests:

Conservation tests
------------------

``Advection`` is doubly periodic, and ``DogboneAnalytic`` and ``BoundaryLayer_ML_conservation`` are
closed by slip walls, so nothing can leave any of these domains and the totals of tracer and volume have to hold. Each lane runs 20 steps and asserts the
relative drift of a total in the integrated-quantity log against a bound, either below it or, for a
control, above it. The bounds come from measurement.

+---------------------------------------+------------+------------------------------------------------+
| Test                                  | Quantity   | What it asserts                                |
+=======================================+============+================================================+
| Advection_ML_conservation             | tracer     | with refluxing, the drift is below 1e-10       |
+---------------------------------------+------------+------------------------------------------------+
| Advection_ML_conservation_control     | tracer     | without refluxing, the same run drifts above   |
|                                       |            |                                                |
|                                       |            | 1e-6                                           |
+---------------------------------------+------------+------------------------------------------------+
| Advection_3L_conservation             | tracer     | the same as the first, with three levels       |
+---------------------------------------+------------+------------------------------------------------+
| Advection_conservation_baseline       | tracer,    | on one level, both drift below 1e-12           |
|                                       |            |                                                |
|                                       | volume     |                                                |
+---------------------------------------+------------+------------------------------------------------+
| DogboneAnalytic_energy                | kinetic +  | on one level without drag or mixing, the sum   |
|                                       |            |                                                |
|                                       | potential  | drifts below 1e-4 while potential energy alone |
|                                       |            |                                                |
|                                       | energy     | drifts above 5e-3                              |
+---------------------------------------+------------+------------------------------------------------+
| DogboneAnalytic_ML_conservation       | volume     | the default subcycling path drifts below 1e-7  |
+---------------------------------------+------------+------------------------------------------------+
| DogboneAnalytic_ML_conservation_cons  | volume     | with the two ghost-band free-surface options   |
|                                       |            |                                                |
|                                       |            | off, the drift is below 1e-8                   |
+---------------------------------------+------------+------------------------------------------------+
| DogboneAnalytic_ML_conservation_trend | volume     | with ``remora.cf_flux_trend`` and              |
|                                       |            |                                                |
|                                       |            | ``remora.cf_impose_flux``, the drift is below  |
|                                       |            |                                                |
|                                       |            | 1e-11                                          |
+---------------------------------------+------------+------------------------------------------------+
| DogboneAnalytic_ML_conservation\_     | volume     | the lockstep driver drifts above 1e-7          |
| lockstep                              |            |                                                |
+---------------------------------------+------------+------------------------------------------------+
| BoundaryLayer_ML_conservation         | tracer     | on a grid whose cell width varies, with        |
|                                       |            |                                                |
|                                       |            | refluxing, the drift is below 1e-10            |
+---------------------------------------+------------+------------------------------------------------+
| BoundaryLayer_ML_conservation_control | tracer     | without refluxing, the same run drifts above   |
|                                       |            |                                                |
|                                       |            | 1e-8                                           |
+---------------------------------------+------------+------------------------------------------------+

The controls are what make the bounds mean something: if one ever passes by conserving, its case has
stopped exercising the correction its partner is asserting, and the partner is proving nothing.
Refluxing takes the two-level tracer drift from 7.8e-5 to below what 12 digits resolve. The three-level
lanes exist because the correction at the level-1/level-2 interface has to be accumulated over several
level-1 steps before it is applied; a two-level case refluxes once per step of its only coarse level,
and so passes whether or not that accumulation is right. The single-level baseline is exact, so the AMR
bounds are measured against roundoff rather than against an unknown scheme error.

Every other multi-level case has uniform ``pm`` and ``pn``, where the coarse cell next to the patch
receives the right correction whatever area the fine fluxes are weighted by. ``BoundaryLayer``'s cell
width grows by nearly a factor of four across the domain, so only the receiving cell's own ``pm*pn``
conserves there. Its case, with walls in place of the open east boundary, E-P off and a passive dye that
starts with the salinity's profile, conserves the dye to below what 12 digits resolve; weighting by the
face average of ``pm*pn``, as the register once did, drifts 2.3e-9 in 20 steps.

Volume is the integral of the free surface, so what costs it is how that surface is written in the fine
ghost band. By default REMORA writes it as ROMS's ``put_refine2d`` does -- every leapfrog record plus
``Zt_avg1`` (``remora.cf_fill_all_kcomp``), interpolated onto the child's sub-time
(``remora.cf_time_interp_zeta``) -- and neither preserves volume: the default path measures 2.9e-8, and
with both off the drift falls to 2.0e-9. The lockstep driver interpolates the parent's ubar at the
interface instead of imposing its time-averaged flux and drifts 2.0e-6, which is what separates the two
drivers in this case.

.. _sec:ci-flux-trend-tests:

A turning current through a refined patch
-----------------------------------------

A uniform current over a flat bottom, turned by the Coriolis force and the wind, has no vertical
velocity. A subcycled patch creates one at its edges when the parent's barotropic flux is held over
the parent's step, 7e-4 m/s in this case. These tests run it with ``remora.cf_flux_trend``.

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | nx ny nz | What it asserts                                         |
+=================================+==========+=========================================================+
| DoublyPeriodic_ML_flux_trend    | 20 40 16 | the vertical velocity stays below 1.5e-4 m/s on both    |
|                                 |          |                                                         |
|                                 |          | levels, with a shorter last step                        |
+---------------------------------+----------+---------------------------------------------------------+
| DoublyPeriodic_ML_flux_trend\_  | 20 40 16 | a run restarted from a checkpoint matches the           |
| restart                         |          |                                                         |
|                                 |          | continuous run bitwise                                  |
+---------------------------------+----------+---------------------------------------------------------+
| DoublyPeriodic_ML_flux_trend\_  | 20 40 16 | the first step after a refined level comes back is the  |
| return                          |          |                                                         |
|                                 |          | same as without the option                              |
+---------------------------------+----------+---------------------------------------------------------+
| DoublyPeriodic_ML_flux_trend\_  | 20 40 16 | the option is rejected when the interface condition is  |
| schedule_abort                  |          |                                                         |
|                                 |          | imposed on the first fast step only                     |
+---------------------------------+----------+---------------------------------------------------------+

.. _sec:ci-reflux-slope-tests:

Refluxing over sloping bathymetry
---------------------------------

Where a patch edge crosses sloping bathymetry, the two levels' layers lie at different depths, so the
advective flux of each layer through the interface differs between the levels even where the
depth-integrated transports agree. Refluxing therefore sums the coarse correction over each column and
spreads it uniformly through it, as ROMS's ``correct_tracer_tile`` does. These two lanes run Seamount for
10 steps with a ratio-3 two-way subcycled patch whose north edge crosses the seamount's flank.

+---------------------------------------+----------------------------------------------------------------+
| Test                                  | What it asserts                                                |
+=======================================+================================================================+
| Seamount_ML_uniform_salt              | the salinity, uniform and passive (``Scoef = 0``), stays       |
|                                       |                                                                |
|                                       | within 1e-5 of its initial value on both levels                |
+---------------------------------------+----------------------------------------------------------------+
| Seamount_ML_uniform_salt_control      | the same run with ``remora.do_reflux = 0`` gives a different   |
|                                       |                                                                |
|                                       | answer, so the first lane exercises the correction             |
+---------------------------------------+----------------------------------------------------------------+

The salinity measures within 1.3e-7 of its initial value, 80 times inside the bound. Uniform salinity is
also what a run without refluxing keeps exactly, which is why the control is needed: without it, the first
lane would pass with the correction switched off.

.. _sec:ci-ndtfast-tests:

Barotropic substep count tests
------------------------------

``remora.ndtfast`` is the number of barotropic steps per baroclinic step. It has no usable default, and a
zero divides by zero and sizes the barotropic weights to one element, which the 2D step then reads past
the end of. These lanes, all on ``Channel_Test``, cover it and the input names around it.

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | nx ny nz | What it asserts                                         |
+=================================+==========+=========================================================+
| Channel_Test_ndtfast_alias      | 20 60 50 | ``remora.fixed_ndtfast_ratio`` gives the same answer as |
|                                 |          |                                                         |
|                                 |          | ``remora.ndtfast`` with the same count                  |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_ndtfast_unset\_    | 20 60 50 | a run that sets neither is rejected                     |
| abort                           |          |                                                         |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_fixed_fast_dt\_    | 20 60 50 | the removed ``remora.fixed_fast_dt`` is rejected rather |
| abort                           |          |                                                         |
|                                 |          | than silently ignored                                   |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_ndtfast_both\_     | 20 60 50 | setting both spellings is rejected                      |
| abort                           |          |                                                         |
+---------------------------------+----------+---------------------------------------------------------+

The alias comparison cannot pass for the wrong reason: a run that ignored the alias would be left without
a count and abort rather than agree.

.. _sec:ci-maskring-tests:

Wall masking tests
------------------

These place land on the boundary ring of rho points beside interior water, as in a ROMS closed basin
(``remora.prob.mask_ring``), on the ``DogboneAnalytic`` case with constant horizontal mixing so that the
ring is read.

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | nx ny nz | What it asserts                                         |
+=================================+==========+=========================================================+
| DogboneAnalytic_maskring        | 42 15 16 | the wall boundary conditions put zero on that land, as  |
|                                 |          |                                                         |
|                                 |          | ROMS's ``t3dbc`` and ``zetabc`` do                      |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_maskring\_      | 42 15 16 | writing a plotfile every step gives the same answer as  |
| plotint                         |          |                                                         |
|                                 |          | writing one at the end                                  |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_maskring\_      | 42 15 16 | a run restarted from its step-5 checkpoint finishes     |
| restart                         |          |                                                         |
|                                 |          | where the continuous run does                           |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_check_int_time  | 42 15 16 | with 0.3 s steps and ``remora.check_int_time = 1.5``,   |
|                                 |          |                                                         |
|                                 |          | checkpoints are 5 steps apart, and a run restarted from |
|                                 |          |                                                         |
|                                 |          | the one at step 10 finishes where the continuous run    |
|                                 |          |                                                         |
|                                 |          | does                                                    |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_MLmaskring      | 42 15 16 | a refined patch against the walls, with its mask        |
|                                 |          |                                                         |
|                                 |          | injected from level 0, agrees with the same run with    |
|                                 |          |                                                         |
|                                 |          | ``hires_grid_level = 1``, so its grow cells beyond the  |
|                                 |          |                                                         |
|                                 |          | domain keep the ring                                    |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_MLmaskring\_    | 42 15 16 | the same against a periodic x seam with land on its     |
| periodic                        |          |                                                         |
|                                 |          | far side, so those grow cells hold what lies across it  |
+---------------------------------+----------+---------------------------------------------------------+

Only the first needs a reference file.

.. _sec:ci-bc-tests:

Boundary condition tests
------------------------

These cover the two ways of specifying boundary conditions, per side and per variable (see
:ref:`Physical/Domain Boundary Conditions<sec:domainBCs>`). Both reach the same per-face state, so the
assertion is that they agree and neither needs a stored reference.

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | nx ny nz | What it asserts                                         |
+=================================+==========+=========================================================+
| BC_per_variable                 | 54 108 4 | a per-variable ``West South East North`` list lands on  |
|                                 |          |                                                         |
|                                 |          | the same four faces the per-side keywords name, and     |
|                                 |          |                                                         |
|                                 |          | both routes read the same inflow values                 |
+---------------------------------+----------+---------------------------------------------------------+
| BC_inflow_no_value              | 54 108 4 | an inflow face with no inflow value for one of its      |
|                                 |          |                                                         |
|                                 |          | tracers is rejected, naming the input it wants          |
+---------------------------------+----------+---------------------------------------------------------+
| BC_normal_velocity_own_type     | 54 108 4 | an East slip wall for ``u`` and ``ubar`` acts the same  |
|                                 |          |                                                         |
|                                 |          | whether ``v`` and ``vbar`` are outflow or slip walls,   |
|                                 |          |                                                         |
|                                 |          | since both give the tangential component ``foextrap``   |
+---------------------------------+----------+---------------------------------------------------------+
| BC_symmetry                     | 81 81 16 | symmetry sides and periodic sides give the same answer  |
|                                 |          |                                                         |
|                                 |          | for a diffusing tracer bump centred in the domain       |
+---------------------------------+----------+---------------------------------------------------------+
| BC_flather_no_zeta_data         | 54 108 4 | a Flather side whose ``zeta`` condition reads no        |
|                                 |          |                                                         |
|                                 |          | boundary file data is rejected, naming the side         |
+---------------------------------+----------+---------------------------------------------------------+
| BC_nudg_coeff_ghosts            | 10 16 4  | radiation conditions with nudging, with coefficients    |
|                                 |          |                                                         |
| (PnetCDF builds only)           |          | read from a file in 1/day, run 100 steps with the       |
|                                 |          |                                                         |
|                                 |          | overflow trap on: the coefficients are converted to 1/s |
|                                 |          |                                                         |
|                                 |          | in every ghost cell the boundary fill reads             |
+---------------------------------+----------+---------------------------------------------------------+
| TidalBoundary                   | 8 10 4   | fixed elevation and velocity harmonics agree            |
|                                 |          | with independently sampled boundary data (PnetCDF)      |
+---------------------------------+----------+---------------------------------------------------------+
| TidalBoundary_phase_units_abort | 8 10 4   | a tidal phase tagged as radians is rejected by name     |
|                                 |          | (PnetCDF)                                               |
+---------------------------------+----------+---------------------------------------------------------+
| TidalBoundary_restart           | 8 10 4   | tidal forcing continues with the same phase after a     |
|                                 |          | checkpoint/restart (PnetCDF)                            |
+---------------------------------+----------+---------------------------------------------------------+
| TidalBoundary_clamped           | 8 10 4   | the harmonics still agree with the sampled data when    |
|                                 |          | elevation and tangential velocities are clamped         |
|                                 |          | (PnetCDF)                                               |
+---------------------------------+----------+---------------------------------------------------------+
| TidalBoundary_mixed             | 8 10 4   | the harmonics agree with the sampled data with Flather  |
|                                 |          | on two sides and outflow on the others (PnetCDF)        |
+---------------------------------+----------+---------------------------------------------------------+
| TidalBoundary_withheld          | 8 10 4   | with every side clamped and none Flather, the tide file |
|                                 |          | changes nothing (PnetCDF)                               |
+---------------------------------+----------+---------------------------------------------------------+
| TidalBoundary_unused            | 8 10 4   | an all-outflow setup reports that tides are unused      |
|                                 |          | (PnetCDF)                                               |
+---------------------------------+----------+---------------------------------------------------------+
| TidalBoundary_type_abort        | 8 10 4   | an unknown ``remora.tide_type`` is rejected while the   |
|                                 |          | inputs are read (every build)                           |
+---------------------------------+----------+---------------------------------------------------------+
| TidalBoundary_no_pnetcdf_abort  | 8 10 4   | ``remora.tide_type = netcdf`` is rejected in a build    |
|                                 |          | without PnetCDF (builds without PnetCDF only)           |
+---------------------------------+----------+---------------------------------------------------------+

``TidalBoundary`` compares subtidal-plus-harmonic forcing with boundary time series evaluated
independently at each requested time. Both use Chapman/Flather on all four sides, with nonzero,
spatially varying elevation and normal velocity. The fixture contains two periods, 240 and 600
seconds, phase lags straddling 0/360 degrees, and a file epoch one day after ``remora.time_ref``.
``TidalBoundary_clamped`` repeats the equivalence check with clamped elevation and tangential
velocities. ``TidalBoundary_mixed`` uses Flather on the West and South with clamped elevation,
and outflow normal velocities on the East and North. Both compare against the sampled boundary
file, whose tangential velocities are subtidal. ``TidalBoundary_withheld`` clamps every side, so
every side reads the boundary file but none gets tides, and requires the run to match the same run
without tides; it fails if tides are added on clamped sides, as ROMS does.
``TidalBoundary_unused`` checks that an all-outflow setup reports unused tides even though it
reads no boundary file.
``TidalBoundaryReader`` additionally checks the boundary arrays directly, including repeated
updates and anisotropic refinement; see :ref:`Testing`. Regenerate the small CDF-2 fixtures with
``python3 Tests/tools/make_tidal_test_data.py`` (NumPy and netCDF4 are required).

``BC_per_variable`` runs both inputs in its test directory and compares the two plotfiles. All four sides
carry a different condition -- inflow, noslipwall, outflow, slipwall going West, South, East, North -- so
any other order changes the answer. A y-symmetric case cannot do this, so this lane is the one that targets a South/North
transposition.

The y pairing is discriminated by the *velocity* conditions specifically. For cell-centered tracers, and
for ``zeta`` and ``tke``, ``noslipwall`` and ``slipwall`` both translate to ``foextrap``, leaving South and
North indistinguishable in those fields; only ``u``/``v`` and ``ubar``/``vbar`` separate them, since
``no_slip_wall`` gives ``ext_dir`` on both components while ``slip_wall`` gives ``foextrap`` tangentially
and ``ext_dir`` normally. Substituting conditions that look equally distinct but coincide for the
velocities would blind this lane without changing its appearance.

The dye is a second readout: ``DoubleGyre`` initializes it to zero and the only dye enters through the
western inflow value, so a nonzero tracer field means that value was read, and an agreeing one means both
routes read it the same. Agreement alone cannot assert this -- two runs that both ignored the value would
agree at zero -- so the lane also carries a ``check_extrema.sh`` assertion on the dye's magnitude, with a
tolerance loose enough to be a claim about order of magnitude rather than a blessed digit string.

The inflow is driven by horizontal diffusion rather than advection. ``ubar`` and ``vbar`` take no inflow
value of their own, so the barotropic normal velocity at the face stays zero and the barotropic correction
holds the net flux near zero regardless of the 3D ``velocity`` entry: raising it tenfold moves the dye by
about 7%. Advective inflow is therefore not covered by either lane.

.. _sec:ci-netcdf-data-tests:

NetCDF data tests
-----------------

These tests read the grid, initial state, boundary data, wind forcing and climatology from the
NetCDF files in REMORA-data's ``IdealMiniGrid`` directory. They are registered only in PnetCDF
builds whose ``REMORA_DATA_DIR`` holds that directory; the PnetCDF PR workflow checks out the
files listed in ``Tests/REMORA_data_files.txt``, at the commit it names. Each test is an input from ``Exec/IdealMiniGrid`` with the additions in its test
directory, and runs 100 steps, as in the nightly suite, unless the table says otherwise. All but
``IdealMiniGrid_restart``, ``IdealMiniGrid_frc_latlon``, ``IdealMiniGridClim_ML`` and
``IdealMiniGrid_ML_restart_layout`` compare the final plotfile against a stored reference.

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | n_cell   | Covers                                                  |
+=================================+==========+=========================================================+
| IdealMiniGrid                   | 10 16 20 | grid, initial state and clamped boundaries from files   |
|                                 |          | (Salt boundary file)                                    |
+---------------------------------+----------+---------------------------------------------------------+
| IdealMiniGrid_restart           | 10 16 20 | a restart from step 50 reproduces the continuous run    |
|                                 |          | while the boundary data is read from file               |
+---------------------------------+----------+---------------------------------------------------------+
| IdealMiniGrid_Uvel              | 10 16 20 | the Uvel boundary file, with 20 barotropic steps        |
+---------------------------------+----------+---------------------------------------------------------+
| IdealMiniGrid_NSWall            | 10 16 20 | slip walls on the South and North with file boundaries  |
|                                 |          | on the West and East, in 16 by 16 tiles                 |
+---------------------------------+----------+---------------------------------------------------------+
| IdealMiniGridMask               | 10 16 20 | a land/sea mask from the grid file                      |
+---------------------------------+----------+---------------------------------------------------------+
| IdealMiniGrid_CF_Uvel           | 10 16 20 | Chapman/Flather barotropic and clamped baroclinic       |
|                                 |          | boundaries (``inputs_chapman_flather``)                 |
+---------------------------------+----------+---------------------------------------------------------+
| IdealMiniGrid_CFO_Salt          | 10 16 20 | Orlanski radiation with nudging (``inputs_cf_orlanski``)|
+---------------------------------+----------+---------------------------------------------------------+
| IdealMiniGridWind               | 10 16 20 | wind stress from a forcing file (``inputs_frc``)        |
+---------------------------------+----------+---------------------------------------------------------+
| IdealMiniGrid_frc_latlon        | 10 16 20 | wind and air temperature on a lat-lon grid, interpolated|
|                                 |          | to a rotated grid and turned to its directions, agree   |
|                                 |          | with the same forcing on the model grid; the lat-lon    |
|                                 |          | records are in two files with a NaN ``_FillValue``;     |
|                                 |          | 10 steps                                                |
|                                 |          | (``inputs_frc_latlon``, files in ``Tests/test_files``)  |
+---------------------------------+----------+---------------------------------------------------------+
| IdealMiniGridClim               | 10 16 20 | climatology nudging, with the climatology and nudging   |
|                                 |          | coefficients from files (``inputs_clim_nudg``)          |
+---------------------------------+----------+---------------------------------------------------------+
| IdealMiniGridClim_varying       | 10 16 20 | climatology nudging toward a file, kept in              |
|                                 |          | ``Tests/test_files``, whose every field differs from    |
|                                 |          | the initial state and changes in time; the run must     |
|                                 |          | also differ from ``IdealMiniGridClim``'s                |
+---------------------------------+----------+---------------------------------------------------------+
| IdealMiniGridClim_ML            | 10 16 20 | climatology nudging with a refined patch, whose         |
|                                 |          | nudging coefficients come from level 0; 10 steps, and   |
|                                 |          | level 1 must cover 2560 cells                           |
+---------------------------------+----------+---------------------------------------------------------+
| IdealMiniGrid_synth_hires       | 10 10 4  | grid and initial state read on level 1 and averaged     |
|                                 |          | down (``inputs_synth_hires``)                           |
+---------------------------------+----------+---------------------------------------------------------+
| IdealMiniGrid_ML_restart_layout | 10 16 20 | a refined patch on the West boundary, with Flather      |
|                                 |          | boundaries (``inputs_chapman_flather``), restarted from |
|                                 |          | step 5 twice with smaller boxes and remade on them at   |
|                                 |          | the first regrid; 10 steps; the two restarted runs must |
|                                 |          | agree bitwise in the plotfile and checkpoint, and match |
|                                 |          | the continuous run's plotfile bitwise                   |
+---------------------------------+----------+---------------------------------------------------------+

The IdealRivGrid tests read rivers, along with the grid, initial state and boundary data, from
REMORA-data's ``IdealRivGrid`` directory: five sources of fresh water in an ocean of uniform
temperature and salinity that stays at rest without them. They are registered when
``REMORA_DATA_DIR`` holds that directory, which the PnetCDF PR workflow also clones. Each runs
``Exec/IdealRivGrid/inputs`` for 100 steps. The rivers are as warm as the ocean, so these tests do
not check that river temperature is read.

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | n_cell   | Covers                                                  |
+=================================+==========+=========================================================+
| IdealRivGrid                    | 10 16 20 | rivers from a file, against a stored reference          |
+---------------------------------+----------+---------------------------------------------------------+
| IdealRivGrid_restart            | 10 16 20 | a restart from step 50 reproduces the continuous run    |
+---------------------------------+----------+---------------------------------------------------------+
| IdealRivGrid_no_rivers          | 10 16 20 | turning the rivers off with ``remora.do_rivers=false``  |
|                                 |          | changes the answer                                      |
+---------------------------------+----------+---------------------------------------------------------+

The BioToy tests run ``Exec/BioToy/inputs``, Fennel biology with carbon, denitrification and
sediment, on REMORA-data's ``BioToy`` files: the grid, the initial state including the biology
tracers, and bulk-flux forcing that varies only in time. They are registered when
``REMORA_DATA_DIR`` holds that directory, which the PnetCDF PR workflow also clones.

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | n_cell   | Covers                                                  |
+=================================+==========+=========================================================+
| BioToy                          | 4 4 30   | 100 steps, against a stored reference                   |
+---------------------------------+----------+---------------------------------------------------------+
| BioToy_restart                  | 4 4 30   | a restart from step 50 reproduces the continuous run    |
+---------------------------------+----------+---------------------------------------------------------+
| BioToy_init                     | 4 4 30   | the initial temperature, salinity and Fennel tracers    |
|                                 |          | have the extrema of the initial-state file              |
+---------------------------------+----------+---------------------------------------------------------+

The Dogbone tests run ``Exec/Dogbone/inputs`` for 10 steps on REMORA-data's ``Dogbone`` grid and
initial state, and require the run to agree with ``DogboneAnalytic``, which sets up the same
channel analytically (``analytic.i`` in the test directory). They are registered when
``REMORA_DATA_DIR`` holds that directory, which the PnetCDF PR workflow also clones.

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | n_cell   | Covers                                                  |
+=================================+==========+=========================================================+
| Dogbone                         | 42 15 10 | grid metrics, depth, mask and initial state from files  |
+---------------------------------+----------+---------------------------------------------------------+
| Dogbone_ML                      | 42 15 10 | the same with a level refined by 3 where the flow is    |
|                                 |          | fast, whose metrics come from level 0                   |
+---------------------------------+----------+---------------------------------------------------------+

.. _sec:ci-netcdf-output-tests:

NetCDF output tests
-------------------

These write the masked ``DogboneAnalytic_maskring`` case, or a version of the two-level
``DogboneAnalytic_MLmask_rr2`` case with moving water, as NetCDF history files
(``remora.plotfile_type = netcdf``). All but ``DogboneAnalytic_nc_chunks`` compare history files with
PnetCDF's ``ncmpidiff`` (see :ref:`Testing`). They run in every PnetCDF build where CMake finds
``ncmpidiff`` and ``ncmpidump``, and need no REMORA-data files.

+------------------------------------+----------+------------------------------------------------------+
| Test                               | nx ny nz | What it asserts                                      |
+====================================+==========+======================================================+
| DogboneAnalytic_nc_history         | 42 15 16 | the history file matches a stored reference to 1e-11 |
+------------------------------------+----------+------------------------------------------------------+
| DogboneAnalytic_nc_history_mgs8    | 42 15 16 | 12 boxes write the same file as 2: each box writes   |
|                                    |          | its part of the file in the right place, and points  |
|                                    |          | on a face between boxes once                         |
+------------------------------------+----------+------------------------------------------------------+
| DogboneAnalytic_nc_history_restart | 42 15 16 | a run restarted from its step-5 checkpoint continues |
|                                    |          | the history file at the right record and ends with   |
|                                    |          | the continuous run's file                            |
+------------------------------------+----------+------------------------------------------------------+
| DogboneAnalytic_nc_plot_int_time   | 42 15 16 | over 15 steps, output every 1.5 s of model time      |
|                                    |          | (``remora.plot_int_time``) writes the same file as   |
|                                    |          | output every 5 steps of 0.3 s                        |
+------------------------------------+----------+------------------------------------------------------+
| DogboneAnalytic_nc_chunks          | 42 15 16 | with ``remora.chunk_history_file`` and two records   |
|                                    |          | to a file, 15 steps write the records at 0 and 30 s  |
|                                    |          | to the first file and those at 60 and 90 s to the    |
|                                    |          | second (``ocean_time`` read with ``ncmpidump``)      |
+------------------------------------+----------+------------------------------------------------------+
| DogboneAnalytic_ML_nc_history      | 42 15 4  | the refined level's file, which covers the whole     |
|                                    |          | domain at that level's resolution with the cells     |
|                                    |          | the patch misses filled, matches a stored reference  |
+------------------------------------+----------+------------------------------------------------------+
| DogboneAnalytic_ML_nc_history_mgs8 | 42 15 4  | splitting both levels into boxes of at most 8 cells  |
|                                    |          | a side leaves the refined level's file unchanged     |
+------------------------------------+----------+------------------------------------------------------+


.. _sec:ci-relative-wind-tests:

Relative wind tests
-------------------

These cover **remora.bulk_flux_relative_wind** and **remora.bulk_flux_current_factor** on the
``Advection`` case with a uniform current of (0.5, 0.25) m/s. Each runs one step twice, once with the
relative wind and once with the absolute wind less the subtracted part of the current. Both runs start
from the same current, so on that step they see the same relative wind and must agree, and neither
needs a reference file.

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | nx ny nz | What it asserts                                         |
+=================================+==========+=========================================================+
| Advection_wind_minus_current    | 81 81 16 | the relative wind under (5.5, 1.25) m/s acts as the     |
|                                 |          |                                                         |
|                                 |          | absolute wind under (5, 1) m/s                          |
+---------------------------------+----------+---------------------------------------------------------+
| Advection_wind_minus_current\_  | 81 81 16 | with a factor of 0.5, the relative wind under           |
| factor                          |          |                                                         |
|                                 |          | (5.25, 1.125) m/s acts as the absolute wind under       |
|                                 |          |                                                         |
|                                 |          | (5, 1) m/s                                              |
+---------------------------------+----------+---------------------------------------------------------+
| Advection_wind_minus_current\_  | 81 81 16 | the relative wind without bulk fluxes is rejected       |
| no_bulk_abort                   |          |                                                         |
+---------------------------------+----------+---------------------------------------------------------+
| Advection_current_factor_abort  | 81 81 16 | a factor outside 0 to 1 is rejected                     |
+---------------------------------+----------+---------------------------------------------------------+
| Advection_current_factor\_      | 81 81 16 | a factor without the relative wind is rejected          |
| unused_abort                    |          |                                                         |
+---------------------------------+----------+---------------------------------------------------------+

The comparisons fail if the current or the factor is ignored, if the current is added instead of
subtracted, or if the stress keeps the absolute wind's direction. The values are exact in binary, so
both runs see the same relative wind to the last bit. The comparison holds for one step only: after
it, the two currents differ by the stress the wind put into them.

Shortwave penetration tests
---------------------------

These cover **remora.shortwave_penetration** and **remora.jerlov_type** on the ``Advection`` case
with bulk fluxes. Each comparison runs one step twice, with and without penetration, and needs no
reference file.

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | nx ny nz | What it asserts                                         |
+=================================+==========+=========================================================+
| Advection_sw_penetration        | 81 81 16 | with 400 W/m^2 of shortwave and Jerlov type IB,         |
|                                 |          |                                                         |
|                                 |          | penetration changes the answer                          |
+---------------------------------+----------+---------------------------------------------------------+
| Advection_sw_penetration_no_sw  | 81 81 16 | with no shortwave, penetration changes nothing          |
+---------------------------------+----------+---------------------------------------------------------+
| Advection_jerlov_type_abort     | 81 81 16 | an unknown Jerlov water type is rejected                |
+---------------------------------+----------+---------------------------------------------------------+
| Advection_sw_penetration\_      | 81 81 16 | penetration without bulk fluxes or flux coupling is     |
| no_bulk_abort                   |          |                                                         |
|                                 |          | rejected                                                |
+---------------------------------+----------+---------------------------------------------------------+

The first fails if the option is ignored; the second fails if penetration moves heat that the
surface flux did not bring in.

A uniform current is the same on every face, so these tests cannot tell which faces are averaged to
the rho points, and the domain is periodic, so the boundary faces are not covered either.

A relative wind of exactly zero is not a usable test. The stress is normalized by the wind speed
without gustiness, as in myROMS, so as the relative wind goes to zero the stress keeps the magnitude
the gustiness gives it and takes the direction of whatever round-off remains.

KPP vertical mixing tests
-------------------------

These cover **remora.vertical_mixing_type = kpp**. The comparisons run the case twice, with an
option on and off, and need no reference file. Upwelling_KPP_convection and the tests of the
Richardson number averages turn the surface boundary layer off, since in BoundaryLayer it
replaces the interior coefficients wherever the shear mixes.

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | nx ny nz | What it asserts                                         |
+=================================+==========+=========================================================+
| Upwelling_KPP_convection        | 41 80 16 | in a statically unstable column at rest (``Tcoef``      |
|                                 |          |                                                         |
|                                 |          | negative), Akv and Akt after one step are the internal  |
|                                 |          |                                                         |
|                                 |          | wave plus convective values of ROMS, to 1e-12           |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_KPP_ri_splines    | 39 4 30  | the spline and centered-difference shears give          |
|                                 |          |                                                         |
|                                 |          | different answers                                       |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_KPP_ri_horavg     | 39 4 30  | the horizontal average of the Richardson number         |
|                                 |          |                                                         |
|                                 |          | changes the answer                                      |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_KPP_ri_veravg     | 39 4 30  | the vertical average of the Richardson number changes   |
|                                 |          |                                                         |
|                                 |          | the answer                                              |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_KPP_ddmix         | 39 4 30  | double diffusion changes the answer in a column in the  |
|                                 |          |                                                         |
|                                 |          | diffusive convection regime (linear equation of state   |
|                                 |          |                                                         |
|                                 |          | with negative ``Tcoef``)                                |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_KPP_tiled         | 39 4 30  | with both averages on, small tiles give the same        |
|                                 |          |                                                         |
|                                 |          | answer as one tile per box, bitwise                     |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_KPP_surface_layer | 39 4 30  | the surface boundary layer changes the answer           |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_KPP_nonlocal      | 39 4 30  | under surface cooling (``air_temperature = 5``), the    |
|                                 |          |                                                         |
|                                 |          | nonlocal transport changes the answer                   |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_KPP_shapiro       | 39 4 30  | the Shapiro filter of the surface layer depth changes   |
|                                 |          |                                                         |
|                                 |          | the answer                                              |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_KPP\_             | 39 4 30  | with the Shapiro filter on, small tiles give the same   |
| shapiro_tiled                   |          |                                                         |
|                                 |          | answer as one tile per box, bitwise                     |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_KPP_restart       | 39 4 30  | under surface cooling, a run restarted from step 5      |
|                                 |          |                                                         |
|                                 |          | matches the continuous run at step 10, bitwise, so the  |
|                                 |          |                                                         |
|                                 |          | checkpoint carries the surface layer depth              |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_KPP\_             | 39 4 30  | the nonlocal transport requested without the surface    |
| nonlocal_abort                  |          |                                                         |
|                                 |          | boundary layer is rejected                              |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_KPP\_             | 39 4 30  | the Shapiro filter requested without either boundary    |
| shapiro_abort                   |          |                                                         |
|                                 |          | layer is rejected                                       |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_KPP_bottom_layer   | 20 60 50 | the bottom boundary layer changes the answer, under an  |
|                                 |          |                                                         |
|                                 |          | initial current sheared down to the bottom              |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_KPP_bottom_shapiro | 20 60 50 | with the surface layer off, the Shapiro filter of the   |
|                                 |          |                                                         |
|                                 |          | bottom layer height changes the answer                  |
+---------------------------------+----------+---------------------------------------------------------+
| Channel_Test_KPP_bottom_tiled   | 20 60 50 | with the bottom layer and its Shapiro filter, small     |
|                                 |          |                                                         |
|                                 |          | tiles give the same answer as one tile per box, bitwise |
+---------------------------------+----------+---------------------------------------------------------+
| DoublyPeriodic_KPP\_            | 8 8 40   | under cooling and evaporation, salinity stays at or     |
| nonlocal_salt                   |          |                                                         |
|                                 |          | above its initial 35: the nonlocal transport carries    |
|                                 |          |                                                         |
|                                 |          | the added salt down, opposite to ROMS                   |
+---------------------------------+----------+---------------------------------------------------------+
| DoublyPeriodic_KPP_ML_regrid    | 20 40 40 | with every column the same and at rest under surface    |
|                                 |          |                                                         |
|                                 |          | cooling, velocities stay zero when a refined level      |
|                                 |          |                                                         |
|                                 |          | appears and then grows during the run                   |
+---------------------------------+----------+---------------------------------------------------------+
| Upwelling_KPP_ri\_              | 41 80 16 | an average of the Richardson number requested with      |
| smoothing_abort                 |          |                                                         |
|                                 |          | the spline shear is rejected                            |
+---------------------------------+----------+---------------------------------------------------------+

Shear mixing needs a shear of more than about 6e-3 1/s. BoundaryLayer reaches it within a few
steps; Upwelling, Seamount and DoubleGyre do not. BoundaryLayer is uniform in y, so the tiling test
cannot show a mix-up of columns in y. Its x edges are walls, so the copy of the Richardson number
outside them is exercised; the periodic y edges are not. No test checks the double-diffusive ratio
of the nonlinear equation of state: BoundaryLayer's temperature and salinity both stabilize, so
they are in neither double-diffusive regime.

REMORA's bottom tracer fluxes are zero, so with a positive thermal expansion coefficient the bottom
buoyancy flux is never destabilizing and the bottom layer height of the previous step never changes
the answer. The restart test therefore cannot show that the checkpoint carries it, nor can the
regrid test show that a refined level takes it over.

Grid input tests
----------------

These check that grid, Coriolis and domain inputs which would otherwise run with wrong or
misleading values are rejected or reported, and that an analytic grid is placed where the
domain says.


+---------------------------------+----------+---------------------------------------------------------+
| Test                            | nx ny nz | What it asserts                                         |
+=================================+==========+=========================================================+
| Seamount_zero_beta_plane_abort  | 49 48 13 | Coriolis on with a beta-plane whose ``coriolis_f0`` and |
|                                 |          |                                                         |
|                                 |          | ``coriolis_beta`` are both 0 is rejected                |
+---------------------------------+----------+---------------------------------------------------------+
| Seamount_prob_hi_z_abort        | 49 48 13 | a ``prob_hi`` z other than 0 is rejected                |
+---------------------------------+----------+---------------------------------------------------------+
| Seamount_deep_bathymetry        | 49 48 13 | bathymetry deeper than ``prob_lo`` z (5000 m against    |
|                                 |          |                                                         |
|                                 |          | 4000 m) runs and is reported                            |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_prob_lo_coords    | 39 4 30  | on a uniform analytic grid starting 50 km offshore      |
|                                 |          |                                                         |
|                                 |          | (``prob_lo`` x = 50000), ``x_rho`` starts at            |
|                                 |          |                                                         |
|                                 |          | ``prob_lo``: the initial volume of the bathymetry, a    |
|                                 |          |                                                         |
|                                 |          | function of ``x_rho``, matches the closed form          |
+---------------------------------+----------+---------------------------------------------------------+

Plotfile variable tests
-----------------------

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | nx ny nz | What it asserts                                         |
+=================================+==========+=========================================================+
| Channel_Test_mixing_plot_vars   | 20 60 50 | at initialization, ``Akv``, ``Akt``, ``tke`` and        |
|                                 |          |                                                         |
|                                 |          | ``gls`` in the plotfile match the background values the |
|                                 |          |                                                         |
|                                 |          | inputs set: ``tke`` and ``gls`` equal to ``gls_Kmin``   |
|                                 |          |                                                         |
|                                 |          | and ``gls_Pmin``, ``Akv`` and ``Akt`` from half to all  |
|                                 |          |                                                         |
|                                 |          | of ``Akv_bak`` and ``Akt_bak``                          |
+---------------------------------+----------+---------------------------------------------------------+

The half values are in the top and bottom cells, whose surface and bottom w-levels start at zero.

.. _sec:ci-vert-adv-implicit-tests:

Implicit vertical advection tests
---------------------------------

These cover **remora.vert_adv_implicit**. Low Courant limits (**remora.vert_adv_cu_max** and
**remora.vert_adv_cu_max_uv**) force the split on: its implicit part takes most of W wherever W is not
zero. Uniform salinity and a conserved tracer total also hold when the split never engages, so each
test also runs its case with the option off and fails if the answer is unchanged
(``add_test_r_selfdiffer`` with a check on the run with the option on).

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | nx ny nz | What it asserts                                         |
+=================================+==========+=========================================================+
| Upwelling_GLS_vert_adv\_        | 41 80 16 | with limits of 1e-3, the option changes the answer      |
| implicit                        |          |                                                         |
|                                 |          | after 10 steps, and the salinity, uniform at 35 with no |
|                                 |          |                                                         |
|                                 |          | source, stays 35 to 1e-9                                |
+---------------------------------+----------+---------------------------------------------------------+
| Advection_ML_conservation\_     | 80 80 16 | with two subcycled levels, refluxing and limits of      |
| vert_adv_implicit               |          |                                                         |
|                                 |          | 0.02, the option changes the answer after 20 steps,     |
|                                 |          |                                                         |
|                                 |          | and the drift of the tracer total stays below 1e-10     |
+---------------------------------+----------+---------------------------------------------------------+

The Upwelling case uses GLS, but nothing here checks the implicit terms in the tke and gls solves: the
salinity does not depend on them, and the comparison with the option off only needs the answer to change.

.. _sec:ci-gls-max-dt-tests:

GLS sub-step tests
------------------

These cover **remora.gls_max_dt**. None needs a reference file. The first two run the
``BoundaryLayer`` case, which uses GLS with 50 s steps, for 10 steps twice; ``tke`` and ``gls`` are
added to the plotfile, so the comparison sees them directly. The next two run ``Upwelling_GLS``
stretched to 100 levels at 600 s steps for one day, the second with **remora.vert_adv_implicit**
too. The last two check that bad values stop the run.

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | nx ny nz | What it asserts                                         |
+=================================+==========+=========================================================+
| BoundaryLayer_gls_max_dt\_      | 39 4 30  | a limit equal to the step (50 s) gives one sub-step and |
| one_substep                     |          |                                                         |
|                                 |          | the same answer as the default                          |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_gls_max_dt\_      | 39 4 30  | a limit of 10 s gives five sub-steps and changes the    |
| engaged                         |          |                                                         |
|                                 |          | answer                                                  |
+---------------------------------+----------+---------------------------------------------------------+
| Upwelling_GLS_stretched\_       | 8 80 100 | with 60 s sub-steps, the along-channel velocity's       |
| gls_max_dt                      |          |                                                         |
|                                 |          | extremes are within 0.012 m/s of a 150 s run's, and tke |
|                                 |          |                                                         |
|                                 |          | stays below 0.012 m\ :sup:`2`/s\ :sup:`2`               |
+---------------------------------+----------+---------------------------------------------------------+
| Upwelling_GLS_stretched\_       | 8 80 100 | the same with the implicit split forced on (limits of   |
| gls_max_dt_vert_adv_implicit    |          |                                                         |
|                                 |          | 0.02): the answer changes, and peak tke stays within    |
|                                 |          |                                                         |
|                                 |          | 7e-4 of the run without the split (2.1e-3)              |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_gls_max_dt\_      | 39 4 30  | a negative ``gls_max_dt`` stops the run                 |
| negative_abort                  |          |                                                         |
+---------------------------------+----------+---------------------------------------------------------+
| BoundaryLayer_gls_max_dt\_      | 39 4 30  | a ``gls_max_dt`` of 0.01 s, 5000 sub-steps a step,      |
| too_many_abort                  |          |                                                         |
|                                 |          | stops the run (the limit is 1000)                       |
+---------------------------------+----------+---------------------------------------------------------+

The stretched case (``theta_s = theta_b = 6``, ``tcline`` 25 m) is where GLS misbehaves at long
steps. The channel is uniform along x, so 8 cells in x give the same answer as the base case's 41.
After one day at 600 s steps without sub-steps, tke peaks at 0.017 m\ :sup:`2`/s\ :sup:`2` and the
along-channel flow ranges over -0.445 to 0.037 m/s. A run at 150 s steps gives 6.1e-4
m\ :sup:`2`/s\ :sup:`2` and -0.293 to 0.015 m/s, and the test's run, with 60 s sub-steps, 2.1e-3
m\ :sup:`2`/s\ :sup:`2` and -0.287 to 0.005 m/s. The test fails without sub-steps, on both
variables, and also when the sub-steps after the first skip weighting tke and gls by the layer
thickness: tke then reaches 0.87 m\ :sup:`2`/s\ :sup:`2` and the flow only -0.088 m/s.

With **remora.vert_adv_implicit**, the implicit part of W enters the tke and gls solves of the
first sub-step only, with the whole step, so advection of tke and gls stays one step and a uniform
tke or gls stays uniform. The combined test fails if those terms are taken with the whole step in
every sub-step: W then advects tke and gls ten times a step, and peak tke falls to 8.1e-4
m\ :sup:`2`/s\ :sup:`2`. Taking them with the sub-step in every sub-step would give 2.4e-3, close
to the chosen form's 2.2e-3, which the test does not separate.

.. _sec:ci-implicit-bdrag-tests:

Implicit bottom drag tests
--------------------------

These cover **remora.implicit_bdrag**. None needs a reference file. The first two run the
``DogboneAnalytic`` case, which has quadratic bottom drag, for 10 steps twice, with and without
the option. The third runs a column of ``DoublyPeriodic`` to a steady state.

+---------------------------------+----------+---------------------------------------------------------+
| Test                            | nx ny nz | What it asserts                                         |
+=================================+==========+=========================================================+
| DogboneAnalytic_implicit\_      | 42 15 16 | with no drag (``remora.rdrag2 = 0``), the option gives  |
| bdrag_no_drag                   |          |                                                         |
|                                 |          | the same answer as the explicit route                   |
+---------------------------------+----------+---------------------------------------------------------+
| DogboneAnalytic_implicit\_      | 42 15 16 | with drag, the option changes the answer                |
| bdrag_engaged                   |          |                                                         |
+---------------------------------+----------+---------------------------------------------------------+
| DoublyPeriodic_implicit\_       | 8 8 16   | a wind-driven column at 1200 s steps reaches the steady |
| bdrag_long_step                 |          |                                                         |
|                                 |          | state of explicit drag at 300 s steps, to 1e-9 m/s      |
+---------------------------------+----------+---------------------------------------------------------+

With no drag the implicit bottom row of the solve reduces to the zero-flux row it replaces, and the
stress the option leaves out of the predictor is zero, so the first test checks that the option
changes nothing else.

The column in the third test is 10 m deep, with 16 levels, the analytic Akv of about
1e-2 m\ :sup:`2`/s, no Coriolis, linear drag ``remora.rdrag = 1e-2`` and a wind stress of
0.1 N/m\ :sup:`2` in y. Every column is the same. At steady state the bottom stress balances the
wind, so the bottom layer moves at ``-tau/r`` (-0.009756097561 m/s) whichever way the drag is taken,
and the explicit and implicit routes reach the same profile, since ``r v_old = r v_new`` there. The
test asserts that bottom value and the top layer's -0.10130859096 m/s, which explicit drag reaches
at 300 s steps. At 1200 s, ``dt r / Hz`` is 19 in the bottom layer, and explicit drag grows without
bound. The test fails if the drag is left out of the 3D solve (the top layer then moves at
-0.0556 m/s), if the drag rate is doubled (-0.1148 m/s), or if the predictor keeps the explicit
stress as well (the run grows without bound).

Nightly Regression Tests on CPU
-------------------------------
And the following are currently tested nighly on CPU.

Based on :ref:`Advection<advection>`:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| Advection-1grid-xy                     | 81 81 16     | Periodic         | Periodic          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Advection-1grid-xy-ML                  | 80 80 16     | Periodic         | Periodic          | multilevel                       |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Advection-OMP-xy                       | 81 81 16     | Periodic         | Periodic          | MPI + OpenMP                     |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Advection-OMP-xy-ML                    | 80 80 16     | Periodic         | Periodic          | MPI + OpenMP                     |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | multilevel                       |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Advection-xy                           | 81 81 16     | Periodic         | Periodic          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Advection-xy-restart                   | 81 81 16     | Periodic         | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Advection-xy-restart-ML                | 80 80 16     | Periodic         | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | multilevel                       |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| AdvectionU3-xy                         | 81 81 16     | Periodic         | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | advection: upstream 3rd order    |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`BioToy<biotoy>`, a small doubly periodic box initialized and forced from NetCDF, which
always includes PnetCDF, Coriolis, non-flat bathymetry, GLS mixing scheme, a nonlinear equation of state,
quadratic bottom stress, bulk fluxes from NetCDF surface forcing, and the Fennel biology model with
carbon, denitrification, and bottom-sediment fluxes:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| BioToy                                 | 4 4 30       | Periodic         | Periodic          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| BioToy-1grid                           | 4 4 30       | Periodic         | Periodic          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| BioToy-restart                         | 4 4 30       | Periodic         | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Boundary Layer<boundarylayer>`, which always includes Coriolis, GLS mixing scheme, non-flat
bathymetry, quadratic bottom stress, bulk fluxes, cloud cover, and evaporation/precipitation with sea
surface height correction:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| BoundaryLayer                          | 39 4 30      | Radiation        | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              | / outflow        |                   |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| BoundaryLayer-OMP                      | 39 4 30      | Radiation        | Periodic          | MPI + OpenMP                     |
|                                        |              |                  |                   |                                  |
|                                        |              | / outflow        |                   |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| BoundaryLayer-OMP-1grid                | 39 4 30      | Radiation        | Periodic          | OpenMP                           |
|                                        |              |                  |                   |                                  |
|                                        |              | / outflow        |                   |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| BoundaryLayer-restart                  | 39 4 30      | Radiation        | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              | / outflow        |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Channel Test<channeltest>`, which always includes Coriois, GLS mixing scheme, and non-flat bathymetry:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| ChannelTest                            | 20 60 50     | Periodic         | SlipWall          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| ChannelTest-OMP                        | 20 60 50     | Periodic         | SlipWall          | MPI + OpenMP                     |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| ChannelTest-OMP-1grid-xy               | 20 60 50     | Periodic         | SlipWall          | OpenMP                           |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| ChannelTest-xy-restart                 | 20 60 50     | Periodic         | SlipWall          | MPI + OpenMP                     |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Dogbone<dogbone>`, which always includes PnetCDF and land-sea masking:

+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                                |
+========================================+==============+==================+===================+======================================+
| Dogbone                                | 42 15 10     | Slipwall         | SlipWall          | MPI                                  |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| Dogbone-1grid                          | 42 15 10     | Slipwall         | SlipWall          |                                      |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| Dogbone-OMP                            | 42 15 10     | Slipwall         | SlipWall          | MPI + OpenMP                         |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| Dogbone-OMP-1grid                      | 42 15 10     | Slipwall         | SlipWall          | OpenMP                               |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| Dogbone-restart                        | 42 15 10     | Slipwall         | Slipwall          | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+


Based on :ref:`DogboneAnalytic<dogboneanalytic>`, the analytically initialized version of
:ref:`Dogbone<dogbone>`, which always includes land-sea masking, non-flat bathymetry, quadratic bottom
stress, and one refined level at ratio 3. ``MLquad`` refines a fixed lower-left quadrant of the domain,
while ``MLvel`` regrids on the cells where the absolute x-velocity exceeds 0.05:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| DogboneAnalytic_MLquad                 | 42 15 16     | SlipWall         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | static multilevel                |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DogboneAnalytic_MLquad-1grid           | 42 15 16     | SlipWall         | SlipWall          | static multilevel                |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DogboneAnalytic_MLquad-OMP             | 42 15 16     | SlipWall         | SlipWall          | MPI + OpenMP                     |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | static multilevel                |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DogboneAnalytic_MLquad-OMP-1grid       | 42 15 16     | SlipWall         | SlipWall          | OpenMP                           |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | static multilevel                |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DogboneAnalytic_MLquad-restart         | 42 15 16     | SlipWall         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | static multilevel                |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DogboneAnalytic_MLvel                  | 42 15 16     | SlipWall         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | dynamic multilevel               |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DogboneAnalytic_MLvel-1grid            | 42 15 16     | SlipWall         | SlipWall          | dynamic multilevel               |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DogboneAnalytic_MLvel-OMP              | 42 15 16     | SlipWall         | SlipWall          | MPI + OpenMP                     |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | dynamic multilevel               |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DogboneAnalytic_MLvel-OMP-1grid        | 42 15 16     | SlipWall         | SlipWall          | OpenMP                           |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | dynamic multilevel               |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DogboneAnalytic_MLvel-restart          | 42 15 16     | SlipWall         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | dynamic multilevel               |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Double Gyre<doublegyre>`, which always includes Coriolis:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| DoubleGyre                             | 54 108 4     | SlipWall         | SlipWall          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoubleGyre-OMP                         | 54 108 4     | SlipWall         | SlipWall          | MPI + OpenMP                     |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoubleGyre-OMP-1grid-xy                | 54 108 4     | SlipWall         | SlipWall          | OpenMP                           |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoubleGyre-xy-restart                  | 54 108 4     | SlipWall         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Doubly Periodic<doublyperiodic>`, which always includes Coriolis:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| DoublyPeriodic-1grid-xy                | 41 80 16     | Periodic         | Periodic          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic-1grid-xy-bathy          | 41 80 16     | Periodic         | Periodic          | non-flat bathyemtry              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic-NETCDF-build            | 41 80 16     | N/A              | N/A               | Build w/PnetCDF                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic-OMP-1grid-xy            | 41 80 16     | Periodic         | Periodic          | OpenMP                           |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic-OMP-xy                  | 41 80 16     | Periodic         | Periodic          | MPI + OpenMP                     |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic-OMP-xy-bathy            | 41 80 16     | Periodic         | Periodic          | MPI + OpenMP                     |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | non-flat bathymetry              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic-xy                      | 41 80 16     | Periodic         | Periodic          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic-xy-bathy                | 41 80 16     | Periodic         | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | non-flat bathymetry              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic-xy-restart              | 41 80 16     | Periodic         | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic64-OMP-xy                | 328 320 64   | Periodic         | Periodic          | MPI + OpenMP,                    |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | large problem                    |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic64-OMP-xy-bathy          | 328 320 64   | Periodic         | Periodic          | MPI + OpenMP                     |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | large problem                    |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | non-flat bathymetry              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic64-xy                    | 328 320 64   | Periodic         | Periodic          | MPI, large problem               |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodicC4-xy                    | 41 80 16     | Periodic         | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | adv.: centered 4th order         |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Ideal Mini Grid<idealminigrid>`, which always includes Coriolis and PnetCDF. Replace braces in test name with ``IdealMiniGrid``. C-F stands for Chapman-Flather:

+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                                |
+========================================+==============+==================+===================+======================================+
| {}                                     | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-1grid                               | 10 16 20     | Clamped          | Clamped           | Vary salt at boundary                |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-CF-Uvel-OMP                         | 10 16 20     | C-F              | C-F               | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-CFO-Salt-OMP                        | 10 16 20     | C-F              | C-F               | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiation         | Vary salt at boundary                |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-CFO-Temp-OMP                        | 10 16 20     | C-F              | C-F               | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiation         | Vary temperature at boundary         |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-CFO-Uvel-OMP                        | 10 16 20     | C-F              | C-F               | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiation         | Vary velocity at boundary            |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-EWWall-OMP                          | 10 16 20     | SlipWall         | Clamped           | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-EWWall-restart                      | 10 16 20     | SlipWall         | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-NSWall-OMP                          | 10 16 20     | Clamped          | SlipWall          | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-NSWall-restart                      | 10 16 20     | Clamped          | Slipwall          | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-OMP                                 | 10 16 20     | Clamped          | Clamped           | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-OMP-1grid                           | 10 16 20     | Clamped          | Clamped           | OpenMP                               |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-Temp                                | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary temperature at boundary         |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-Uvel                                | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-Uvel-1grid                          | 10 16 20     | Clamped          | Clamped           | Vary velocity at boundary            |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-Uvel-EWWall-OMP                     | 10 16 20     | SlipWall         | Clamped           | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-Uvel-NSWall-OMP                     | 10 16 20     | Clamped          | SlipWall          | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-Uvel-OMP                            | 10 16 20     | Clamped          | Clamped           | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-Uvel-OMP-1grid                      | 10 16 20     | Clamped          | Clamped           | OpenMP                               |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-restart                             | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}_synth_hires                         | 10 10 4      | Outflow          | Outflow           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | multilevel (ratio 3)                 |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | high-resolution grid and IC          |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | no Coriolis                          |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}_synth_hires-1grid                   | 10 10 4      | Outflow          | Outflow           | multilevel (ratio 3)                 |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | high-resolution grid and IC          |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | no Coriolis                          |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}_synth_hires-restart                 | 10 10 4      | Outflow          | Outflow           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | multilevel (ratio 3)                 |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | high-resolution grid and IC          |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | no Coriolis                          |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask                                 | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-1grid                           | 10 16 20     | Clamped          | Clamped           | Coriolis                             |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-CF-Uvel-OMP                     | 10 16 20     | C-F              | C-F               | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-CFO-Salt-OMP                    | 10 16 20     | C-F              | C-F               | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiaion          | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-CFO-Temp-OMP                    | 10 16 20     | C-F              | C-F               | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiaion          | Vary temperature at boundary         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-CFO-Uvel-OMP                    | 10 16 20     | C-F              | C-F               | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiaion          | Vary velocity at boundary            |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-EWWall-OMP                      | 10 16 20     | SlipWall         | Clamped           | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-NSWall-OMP                      | 10 16 20     | Clamped          | SlipWall          | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-OMP                             | 10 16 20     | Clamped          | Clamped           | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-OMP-1grid                       | 10 16 20     | Clamped          | Clamped           | OpenMP                               |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-Temp                            | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary temperature at boundary         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-Uvel                            | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-Uvel-1grid                      | 10 16 20     | Clamped          | Clamped           | Vary velocity at boundary            |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-Uvel-EWWall-OMP                 | 10 16 20     | SlipWall         | Clamped           | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-Uvel-NSWall-OMP                 | 10 16 20     | Clamped          | SlipWall          | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-Uvel-OMP                        | 10 16 20     | Clamped          | Clamped           | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-Uvel-OMP-1grid                  | 10 16 20     | Clamped          | Clamped           | OpenMP                               |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-restart                         | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Wind                                 | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Surface wind and bulk fluxes         |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Wind-1grid                           | 10 16 20     | Clamped          | Clamped           | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Surface wind and bulk fluxes         |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Wind-OMP                             | 10 16 20     | Clamped          | Clamped           | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Surface wind and bulk fluxes         |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Wind-OMP-1grid                       | 10 16 20     | Clamped          | Clamped           | OpenMP                               |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Surface wind and bulk fluxes         |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Wind-restart                         | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Surface wind and bulk fluxes         |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Clim                                 | 10 16 20     | C-F              | C-F               | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiation         | Vary salt, temp, v at boundary       |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Climatology nudging                  |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Clim-OMP                             | 10 16 20     | C-F              | C-F               | MPI + OpenMP                         |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiation         | Vary salt, temp, v at boundary       |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Climatology nudging                  |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Clim-OMP-1grid                       | 10 16 20     | C-F              | C-F               | OpenMP                               |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiation         | Vary salt, temp, v at boundary       |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Climatology nudging                  |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Clim-restart                         | 10 16 20     | C-F              | C-F               | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiation         | Vary salt, temp, v at boundary       |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Climatology nudging                  |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+

Based on :ref:`Ideal River Grid<idealrivgrid>`, which always includes Coriolis, PnetCDF, and rivers:

+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                                |
+========================================+==============+==================+===================+======================================+
| IdealRivGrid                           | 10 16 20     | Clamped          | Clamped           | MPI                                  |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| IdealRivGrid-1grid                     | 10 16 20     | Clamped          | Clamped           |                                      |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| IdealRivGrid-OMP                       | 10 16 20     | Clamped          | Clamped           | MPI + OpenMP                         |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| IdealRivGrid-OMP-1grid                 | 10 16 20     | Clamped          | Clamped           | OpenMP                               |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| IdealRivGrid-restart                   | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+

Based on :ref:`Particle Advection Flat<particleadvectionflat>`, which always include MPI, Coriolis, and tracer particles:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| ParticleAdvectionFlat                  | 41 80 16     | Periodic         | Periodic          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| ParticleAdvectionFlat-restart          | 41 80 16     | Periodic         | Periodic          | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Seamount<seamount-desc>`, which always includes Coriolis and non-flat bathymetry:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| Seamount-1grid-xy                      | 49 48 13     | Periodic         | Periodic          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Seamount-OMP-xy                        | 49 48 13     | Periodic         | Periodic          | MPI + OpenMP                     |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Seamount-xy                            | 49 48 13     | Periodic         | Periodic          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Seamount-xy-restart                    | 49 48 13     | Periodic         | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Seamount64-OMP-xy                      | 320 320 64   | Periodic         | Periodic          | MPI + OpenMP, large problem      |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Upwelling<upwelling-desc>`, which always includes Coriolis and non-flat bathymetry:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| Upwelling                              | 41 80 16     | Periodic         | SlipWall          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-1grid                        | 41 80 16     | Periodic         | SlipWall          | Coriolis                         |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-OMP                          | 41 80 16     | Periodic         | SlipWall          | MPI + OpenMP                     |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-logDrag-OMP                  | 41 80 16     | Periodic         | SlipWall          | MPI + OpenMP                     |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | logarithmic bottom stress        |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-nonlinEOS-OMP                | 41 80 16     | Periodic         | SlipWall          | MPI + OpenMP                     |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | nonlinear equation of state      |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-quadDrag-OMP                 | 41 80 16     | Periodic         | SlipWall          | MPI + OpenMP                     |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | quadratic bottom stress          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-OMP-1grid                    | 41 80 16     | Periodic         | SlipWall          | OpenMP                           |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-restart                      | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-x                            | 41 80 16     | SlipWall         | Periodic          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-x-1grid                      | 41 80 16     | SlipWall         | Periodic          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-x-OMP                        | 41 80 16     | SlipWall         | Periodic          | MPI + OpenMP                     |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling64-OMP                        | 328 320 64   | SlipWall         | Periodic          | MPI + OpenMP, large problem      |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| UpwellingC4                            | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | advection: centered 4th order    |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling_GeopotentialMixing           | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | constant horizontal mixing       |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | harmonic tracer diffusion        |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | rotated along geopotential       |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling_GLS                          | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | GLS mixing scheme                |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling_GLS-restart                  | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | GLS mixing scheme                |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling_GLS_Canuto_A                 | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | GLS mixing scheme                |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | Canuto A stability               |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling_GLS_Canuto_B                 | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | GLS mixing scheme                |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | Canuto B stability               |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Upwelling<upwelling-desc>` with the Fennel biology model, which always includes Coriolis,
non-flat bathymetry, bulk fluxes, and analytically initialized Fennel biology. The tests without ``hires``
additionally enable carbon, oxygen, river DON, non-conservative alkalinity, a dated atmospheric pCO2, and
Wanninkhof (2014) gas transfer. The ``hires`` tests instead add one refined level at ratio 3, with the
level-0 bathymetry averaged down from it:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| Upwelling-Fennel                       | 41 80 16     | Periodic         | SlipWall          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-Fennel-1grid                 | 41 80 16     | Periodic         | SlipWall          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-Fennel-hires                 | 41 80 16     | Periodic         | SlipWall          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-Fennel-hires-1grid           | 41 80 16     | Periodic         | SlipWall          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-fennel-hires-restart         | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-fennel-restart               | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Nightly Regression Tests on GPU
-------------------------------

And the following are currently tested nighly on GPU. All are compiled and run with CUDA.

Based on :ref:`Advection<advection>`:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| Advection-1grid-xy                     | 81 81 16     | Periodic         | Periodic          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Advection-1grid-xy-ML                  | 80 80 16     | Periodic         | Periodic          | multilevel                       |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Advection-xy                           | 81 81 16     | Periodic         | Periodic          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Advection-xy-ML                        | 80 80 16     | Periodic         | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | multilevel                       |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Advection-xy-restart                   | 81 81 16     | Periodic         | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Advection64-xy                         | 328 320 64   | Periodic         | Periodic          | MPI, large problem               |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| AdvectionU3-xy                         | 81 81 16     | Periodic         | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | advection: upstream 3rd order    |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`BioToy<biotoy>`, a small doubly periodic box initialized and forced from NetCDF, which
always includes PnetCDF, Coriolis, non-flat bathymetry, GLS mixing scheme, a nonlinear equation of state,
quadratic bottom stress, bulk fluxes from NetCDF surface forcing, and the Fennel biology model with
carbon, denitrification, and bottom-sediment fluxes:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| BioToy                                 | 4 4 30       | Periodic         | Periodic          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| BioToy-1grid                           | 4 4 30       | Periodic         | Periodic          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| BioToy-restart                         | 4 4 30       | Periodic         | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Boundary Layer<boundarylayer>`, which always includes Coriolis, GLS mixing scheme, non-flat
bathymetry, quadratic bottom stress, bulk fluxes, cloud cover, and evaporation/precipitation with sea
surface height correction. This problem is sensitive enough on GPU that its comparison
tolerance is loosened to ``2e-5``:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| BoundaryLayer-1grid-xy                 | 39 4 30      | Radiation        | Periodic          |                                  |
|                                        |              |                  |                   |                                  |
|                                        |              | / outflow        |                   |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| BoundaryLayer-xy                       | 39 4 30      | Radiation        | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              | / outflow        |                   |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| BoundaryLayer-xy-restart               | 39 4 30      | Radiation        | Periodic          | restart                          |
|                                        |              |                  |                   |                                  |
|                                        |              | / outflow        |                   |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Channel Test<channeltest>`, which always includes Coriolis, GLS mixing scheme, and non-flat bathymetry:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| ChannelTest-1grid-xy                   | 20 60 50     | Periodic         | SlipWall          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| ChannelTest-xy                         | 20 60 50     | Periodic         | SlipWall          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| ChannelTest-xy-restart                 | 20 60 50     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Dogbone<dogbone>`, which always includes PnetCDF and land-sea masking:

+----------------------------------------+--------------+------------------+-------------------+-------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other       |
+========================================+==============+==================+===================+=============+
| Dogbone                                | 42 15 10     | Slipwall         | Slipwall          | MPI         |
+----------------------------------------+--------------+------------------+-------------------+-------------+
| Dogbone-1grid                          | 42 15 10     | Slipwall         | Slipwall          |             |
+----------------------------------------+--------------+------------------+-------------------+-------------+
| Dogbone-restart                        | 42 15 10     | Slipwall         | Slipwall          | MPI         |
|                                        |              |                  |                   |             |
|                                        |              |                  |                   | restart     |
+----------------------------------------+--------------+------------------+-------------------+-------------+


Based on :ref:`DogboneAnalytic<dogboneanalytic>`, the analytically initialized version of
:ref:`Dogbone<dogbone>`, which always includes land-sea masking, non-flat bathymetry, quadratic bottom
stress, and one refined level at ratio 3. ``MLquad`` refines a fixed lower-left quadrant of the domain,
while ``MLvel`` regrids on the cells where the absolute x-velocity exceeds 0.05:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| DogboneAnalytic_MLquad                 | 42 15 16     | SlipWall         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | static multilevel                |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DogboneAnalytic_MLquad-1grid           | 42 15 16     | SlipWall         | SlipWall          | static multilevel                |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DogboneAnalytic_MLquad-restart         | 42 15 16     | SlipWall         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | static multilevel                |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DogboneAnalytic_MLvel                  | 42 15 16     | SlipWall         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | dynamic multilevel               |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DogboneAnalytic_MLvel-1grid            | 42 15 16     | SlipWall         | SlipWall          | dynamic multilevel               |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DogboneAnalytic_MLvel-restart          | 42 15 16     | SlipWall         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | dynamic multilevel               |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Double Gyre<doublegyre>`, which always includes Coriolis:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| DoubleGyre-1grid-xy                    | 54 108 4     | SlipWall         | SlipWall          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoubleGyre-xy                          | 54 108 4     | SlipWall         | SlipWall          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoubleGyre-xy-restart                  | 54 108 4     | SlipWall         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Doubly Periodic<doublyperiodic>`, which always includes Coriolis:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| DoublyPeriodic-1grid-xy                | 41 80 16     | Periodic         | Periodic          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic-xy                      | 41 80 16     | Periodic         | Periodic          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic-xy-bathy                | 41 80 16     | Periodic         | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | non-flat bathymetry              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic-xy-restart              | 41 80 16     | Periodic         | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic64-xy                    | 328 320 64   | Periodic         | Periodic          | MPI, large problem               |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodic64-xy-bathy              | 328 320 64   | Periodic         | Periodic          | MPI, large problem               |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | non-flat bathymetry              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| DoublyPeriodicC4-xy                    | 41 80 16     | Periodic         | Periodic          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | adv.: centered 4th order         |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Ideal Mini Grid<idealminigrid>`, which always includes Coriolis and PnetCDF. Replace braces in test name with ``IdealMiniGrid``. C-F stands for Chapman-Flather:

+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                                |
+========================================+==============+==================+===================+======================================+
| {}                                     | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-1grid                               | 10 16 20     | Clamped          | Clamped           | Vary salt at boundary                |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-CF-Uvel                             | 10 16 20     | C-F              | C-F               | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-CFO-Salt                            | 10 16 20     | C-F              | C-F               | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiation         | Vary salt at boundary                |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-CFO-Temp                            | 10 16 20     | C-F              | C-F               | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiation         | Vary temperature at boundary         |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-CFO-Uvel                            | 10 16 20     | C-F              | C-F               | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiation         | Vary velocity at boundary            |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-EWWall                              | 10 16 20     | SlipWall         | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-NSWall                              | 10 16 20     | Clamped          | SlipWall          | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-Temp                                | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary temperature at boundary         |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-Uvel                                | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-Uvel-1grid                          | 10 16 20     | Clamped          | Clamped           | Vary velocity at boundary            |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-Uvel-EWWall                         | 10 16 20     | SlipWall         | Clamped           | Vary velocity at boundary            |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-Uvel-NSWall                         | 10 16 20     | Clamped          | SlipWall          | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}-restart                             | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}_synth_hires                         | 10 10 4      | Outflow          | Outflow           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | multilevel (ratio 3)                 |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | high-resolution grid and IC          |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | no Coriolis                          |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}_synth_hires-1grid                   | 10 10 4      | Outflow          | Outflow           | multilevel (ratio 3)                 |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | high-resolution grid and IC          |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | no Coriolis                          |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}_synth_hires-restart                 | 10 10 4      | Outflow          | Outflow           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | multilevel (ratio 3)                 |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | high-resolution grid and IC          |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | no Coriolis                          |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask                                 | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-1grid                           | 10 16 20     | Clamped          | Clamped           | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-CF-Uvel                         | 10 16 20     | C-F              | C-F               | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-CFO-Salt                        | 10 16 20     | C-F              | C-F               | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiaion          | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-CFO-Temp                        | 10 16 20     | C-F              | C-F               | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiaion          | Vary temperature at boundary         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-CFO-Uvel                        | 10 16 20     | C-F              | C-F               | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiaion          | Vary velocity at boundary            |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-EWWall                          | 10 16 20     | SlipWall         | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-EWWall-restart                  | 10 16 20     | SlipWall         | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-NSWall                          | 10 16 20     | Clamped          | Slipwall          | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-NSWall-restart                  | 10 16 20     | Clamped          | Slipwall          | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-Temp                            | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary temperature at boundary         |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-Uvel                            | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary velocity at boundary            |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-Uvel-1grid                      | 10 16 20     | Clamped          | Clamped           | Vary velocity at boundary            |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-Uvel-EWWall                     | 10 16 20     | SlipWall         | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-Uvel-NSWall                     | 10 16 20     | Clamped          | Periodic          | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Mask-restart                         | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | land-sea masking                     |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Wind                                 | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Surface wind and bulk fluxes         |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Wind-1grid                           | 10 16 20     | Clamped          | Clamped           | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Surface wind and bulk fluxes         |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Wind-restart                         | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Vary salt at boundary                |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Surface wind and bulk fluxes         |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Clim                                 | 10 16 20     | C-F              | C-F               | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiation         | Vary salt, temp, v at boundary       |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Climatology nudging                  |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Clim-1grid                           | 10 16 20     | C-F              | C-F               | Vary salt, temp, v at boundary       |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiation         | Climatology nudging                  |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| {}Clim-restart                         | 10 16 20     | C-F              | C-F               | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              | Radiation        | Radiation         | Vary salt, temp, v at boundary       |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | Climatology nudging                  |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+

Based on :ref:`Ideal River Grid<idealrivgrid>`, which always includes Coriolis, PnetCDF, and rivers:

+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                                |
+========================================+==============+==================+===================+======================================+
| IdealRivGrid                           | 10 16 20     | Clamped          | Clamped           | MPI                                  |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| IdealRivGrid-1grid                     | 10 16 20     | Clamped          | Clamped           |                                      |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+
| IdealRivGrid-restart                   | 10 16 20     | Clamped          | Clamped           | MPI                                  |
|                                        |              |                  |                   |                                      |
|                                        |              |                  |                   | restart                              |
+----------------------------------------+--------------+------------------+-------------------+--------------------------------------+

Based on :ref:`Particle Advection Flat<particleadvectionflat>`, which always includes MPI, Coriolis, and tracer particles:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| ParticleAdvectionFlat                  | 41 80 16     | Periodic         | Periodic          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| ParticleAdvectionFlat-restart          | 41 80 16     | Periodic         | Periodic          | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Seamount<seamount-desc>`, which always includes Coriolis and non-flat bathymetry:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| Seamount-1grid-xy                      | 49 48 13     | Periodic         | Periodic          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Seamount-xy                            | 49 48 13     | Periodic         | Periodic          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Seamount64-xy                          | 320 320 64   | Periodic         | Periodic          | MPI, large problem               |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Upwelling<upwelling-desc>`, which always includes Coriolis and non-flat bathymetry:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| Upwelling                              | 41 80 16     | Periodic         | SlipWall          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-1grid                        | 41 80 16     | Periodic         | SlipWall          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-logDrag                      | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | logarithmic bottom stress        |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-nonlinEOS                    | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | nonlinear equation of state      |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-quadDrag                     | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | quadratic bottom stress          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-x                            | 41 80 16     | SlipWall         | Periodic          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-x-1grid                      | 41 80 16     | SlipWall         | Periodic          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling64                            | 328 320 64   | SlipWall         | Periodic          | MPI, large problem               |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| UpwellingC4                            | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | advection: centered 4th order    |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-GeopotentialMixing           | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | constant horizontal mixing       |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | harmonic tracer diffusion        |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | rotated along geopotential       |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling_GLS                          | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | GLS mixing scheme                |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling_GLS-restart                  | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | GLS mixing scheme                |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling_GLS_Canuto_A                 | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | GLS mixing scheme                |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | Canuto A stability               |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling_GLS_Canuto_B                 | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | GLS mixing scheme                |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | Canuto B stability               |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+

Based on :ref:`Upwelling<upwelling-desc>` with the Fennel biology model, which always includes Coriolis,
non-flat bathymetry, bulk fluxes, and analytically initialized Fennel biology. The tests without ``hires``
additionally enable carbon, oxygen, river DON, non-conservative alkalinity, a dated atmospheric pCO2, and
Wanninkhof (2014) gas transfer. The ``hires`` tests instead add one refined level at ratio 3, with the
level-0 bathymetry averaged down from it:

+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Test                                   | nx ny nz     | xbc              | ybc               | Other                            |
+========================================+==============+==================+===================+==================================+
| Upwelling-Fennel                       | 41 80 16     | Periodic         | SlipWall          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-Fennel-1grid                 | 41 80 16     | Periodic         | SlipWall          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-Fennel-hires                 | 41 80 16     | Periodic         | SlipWall          | MPI                              |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-Fennel-hires-1grid           | 41 80 16     | Periodic         | SlipWall          |                                  |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-Fennel-hires-restart         | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
| Upwelling-Fennel-restart               | 41 80 16     | Periodic         | SlipWall          | MPI                              |
|                                        |              |                  |                   |                                  |
|                                        |              |                  |                   | restart                          |
+----------------------------------------+--------------+------------------+-------------------+----------------------------------+
