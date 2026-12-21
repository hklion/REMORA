.. _Testing:

Testing and Verification
------------------------

Testing and verification of REMORA can be performed using CTest, which is included in the CMake build system. If one builds REMORA with CMake, the testing suite, and the verification suite, can be enabled during the CMake configure step.

An example ``cmake`` configure/build command performed in the ``Build`` directory in REMORA is shown below with options relevant to the testing suite:

::

  cmake -DCMAKE_INSTALL_PREFIX:PATH=./install \
        -DCMAKE_BUILD_TYPE:STRING=Release \
        -DREMORA_ENABLE_MPI:BOOL=ON \
        -DCMAKE_CXX_COMPILER:STRING=mpicxx \
        -DREMORA_ENABLE_FCOMPARE:BOOL=ON \
        -DREMORA_ENABLE_TESTS:BOOL=ON \
        -DREMORA_USE_CPP:BOOL=ON \
        .. && make

To run CTest on GPU, add one of the options: ``REMORA_ENABLE_CUDA``, ``REMORA_ENABLE_HIP``, or ``REMORA_ENABLE_SYCL``, depending on the type of GPU on your system. For example:

::

  cmake -DCMAKE_INSTALL_PREFIX:PATH=./install \
        -DCMAKE_BUILD_TYPE:STRING=Release \
        -DREMORA_ENABLE_MPI:BOOL=ON \
        -DREMORA_ENABLE_CUDA:BOOL=ON \
        -DCMAKE_CXX_COMPILER:STRING=mpicxx \
        -DREMORA_ENABLE_FCOMPARE:BOOL=ON \
        -DREMORA_ENABLE_TESTS:BOOL=ON \
        -DREMORA_USE_CPP:BOOL=ON \
        .. && make

While performing a ``cmake -LAH ..`` command will give descriptions of every option for the CMake project. Descriptions of particular options regarding the testing suite are listed below:

**REMORA_ENABLE_FCOMPARE** -- builds the ``fcompare`` utility from AMReX as well as the executable(s), to allow for testing differences between plot files. The tests that compare plotfiles or check their extrema fail without it, and CMake warns when the tests are enabled with this option off

**REMORA_ENABLE_ASSERTIONS** -- checks ``AMREX_ASSERT`` in any build type. Debug builds check them anyway. CI does not turn it on: with assertions, GCC 15 warns (-Wstringop-overflow) inside AMReX's bounds-check message in amrex::Vector, and the CI jobs fail on warnings

**REMORA_ENABLE_TESTS** -- enables the base level regression test suite that will check whether each test will run its executable to completion successfully, and the unit tests in ``Tests/Unit``

**REMORA_DATA_DIR** -- path to a checkout of `REMORA-data <https://github.com/remora-ocean/REMORA-data>`_. In a build with ``REMORA_ENABLE_PNETCDF``, it adds the IdealMiniGrid, IdealRivGrid, BioToy and Dogbone tests, which read the NetCDF files in its ``IdealMiniGrid``, ``IdealRivGrid``, ``BioToy`` and ``Dogbone`` directories (see :ref:`sec:ci-netcdf-data-tests`). The tests need only the files listed in ``Tests/REMORA_data_files.txt``, from the REMORA-data commit it names, and configuring stops with an error if ``REMORA_DATA_DIR`` is set but lacks any of them. To check out just those files, as the PnetCDF workflow does:

::

  list=<REMORA>/Tests/REMORA_data_files.txt
  sha=$(sed -n 's/^# commit //p' $list)
  git clone --depth 1 --filter=blob:none --no-checkout https://github.com/remora-ocean/REMORA-data.git
  git -C REMORA-data fetch --depth 1 --filter=blob:none origin $sha
  git -C REMORA-data sparse-checkout set --no-cone --stdin < $list
  git -C REMORA-data checkout --detach $sha

When a test starts reading another REMORA-data file, or the data move to a newer commit, update ``Tests/REMORA_data_files.txt``.


Building the Tests
~~~~~~~~~~~~~~~~~~

Once the user has performed the CMake configure step, the ``make`` command will build
every executable required for each test.
In this step, it is highly beneficial for the user to use the ``-j`` option for ``make``
to build source files in parallel. For example:

   .. code:: shell

        make -j8

Running the Tests
~~~~~~~~~~~~~~~~~

Once the test executables are built, CTest also creates working directories for each test within the ``Build`` directory
where plot files will be output, etc. This directory is analogous to the source location of the tests in ``Tests/test_files``.

To run the test suite, run ``ctest`` in the ``Build`` directory. CTest will run the tests and report their exit status.
Useful options for CTest are ``-VV`` which runs in a verbose mode where the output of each test can be seen. ``-R``
where a regex string can be used to run specific sets of tests. ``-j`` where CTest will bin pack and run tests in
parallel based on how many processes each test is specified to use and fit them into the amount of cores available
on the machine.
Output for the last set of tests run is available in the ``Build`` directory in ``Testing/Temporary/LastTest.log``.

The tests labelled ``debug`` are a short list, about ten minutes in a Debug build, chosen to reach each
part of the code: ``ctest -L debug``. CI runs the full suite in Release (the PnetCDF and Windows
workflows) and only this list in Debug (the Linux GCC workflow, built without PnetCDF), where AMReX
checks array bounds and ``AMREX_ASSERT`` and fills new arrays with NaN. The list is ``DEBUG_TESTS`` at
the end of ``Tests/CTestList.cmake``; when new code is reached by none of its tests, add a short case
that reaches it. The suite also passes ``fab.do_initval=1``, so Release runs fill new arrays with NaN
as well.

.. _gls-closure-tests:

GLS closure and level lifecycle checks
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Run ``ctest -R GLS_ --output-on-failure`` for the closure and regrid checks.
``GLS_math`` checks the expanded upstream face stencil for both flow directions,
both horizontal axes, masked gradients, and physical-edge extrapolation. It also
checks the ``Gh`` transition, monotonicity, and the inactive denominator's zero.

``GLS_correction_predictor`` uses quartic fields to distinguish upstream and
centered flux divergence in the interior. It checks both transport directions
and predictor time coefficients on a refined channel, where the coarse north
face index falls inside the fine domain. ``GLS_correction_bounds`` uses 0.25 m and
4 m layers to activate the thickness-weighted floors after horizontal and
vertical advection.
``GLS_correction_solve`` uses a three-interface column in which the bottom and
middle GLS values hit the physical minimum; the upper value must reflect both
limits during substitution. A second profile keeps the middle value above its floor
so the bottom limit is checked independently. These manufactured-column tests use a GLS minimum
of 1e-5 to expose the solve's result without activating the length cap. The physical
application defaults, including the TKE minimum, are unchanged.
The tests use an expanded upstream stencil and independently evaluated column
equations from the ROMS closure in COAWST v3.9. The solve reference applies the
minimum during substitution, following lines 1058 to 1063 of `gls_corstep.F
<https://github.com/DOI-USGS/COAWST/blob/457b5819034f2b3ba33a1ced02a0f4f6c08fc262/ROMS/Nonlinear/gls_corstep.F>`_.
MY25 uses the same GLS predictor with p=0, m=n=1.

``GLS_correction_cap`` checks the physical length scale against 0.4 times total
water depth with the cap active; ``GLS_correction_cap_disabled`` checks the existing
opt-out. The coefficient is separate from the 0.41 von Karman constant used for other
boundary physics. ``GLS_MY25_layout`` checks the shared
MY25 route under tiled and untiled execution.

``GLS_Seamount_layout`` advances Canuto A at a 10 s timestep and compares plotfiles
and every checkpoint field between tiled and untiled runs. The two
``GLS_adaptive_restart_*`` cases move the refined patch after the first step, assert
that its layout changed and all seven turbulence fields remain finite, and compare
all valid checkpoint values against a restart. Both lockstep and subcycling are
covered. These short model runs retain the default turbulence minima and length cap.

Run ``ctest -R GLS_regrid_ --output-on-failure`` for these channel-based checks:

- ``GLS_regrid_lockstep`` and ``GLS_regrid_subcycle`` assert exact preservation of
  retained turbulence fields, coarse latest-slot mapping into both new history slots,
  and transfer of predictor values including endpoints.
  In a new patch spanning the periodic direction, and in one widened to span it, the ghosts
  of the GLS fields, tracers, velocities and momentum right-hand sides must equal their
  periodic images.
  The per-step ghost fill, given distinct constants in the two coarse history slots, must
  put the value at the fine time (interpolated in time when subcycling, the latest in
  lockstep) into the coarse-fine ghost cells of both fine history slots.
- ``GLS_regrid_floors`` remaps across a sharp horizontal turbulence gradient at a
  refinement ratio of five. On both a remade and a newly created level, valid
  and ghost cells in both history slots must meet the TKE and GLS floors before
  the next timestep.
- ``GLS_regrid_restart_lockstep`` and ``GLS_regrid_restart_subcycle`` restart from a
  checkpoint before a timed refinement-box expansion. Both runs regrid and must produce
  identical final plotfiles and valid checkpoint values, including every GLS component.

These tests need no NetCDF files or gold plotfiles and run with invalid-operation traps on.

Six tests cover **remora.gls_max_dt** (see :ref:`sec:ci-gls-max-dt-tests`). On
``BoundaryLayer``, a limit equal to the step must reproduce the default, and a limit of a fifth of
the step must change the answer. With sub-steps, a stretched upwelling case at 600 s steps must stay
close to the same case at 150 s steps (``Upwelling_GLS_stretched_gls_max_dt``), also with
**remora.vert_adv_implicit** forced on (``Upwelling_GLS_stretched_gls_max_dt_vert_adv_implicit``).
A negative limit, and one that needs more than 1000 sub-steps a step, must stop the run. Run them
with ``ctest -R gls_max_dt --output-on-failure``.

Whole-run comparison with ROMS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use the ROMS code from `COAWST v3.9, commit 457b581
<https://github.com/DOI-USGS/COAWST/tree/457b5819034f2b3ba33a1ced02a0f4f6c08fc262>`_,
with ``GLS_MIXING`` enabled and ``K_C4ADVECTION`` disabled. This revision applies
the GLS minimum during substitution. Match the stability function,
closure parameters, minima and 0.4-times-depth cap. An upwelling comparison also
needs matching gravity, vertical coordinates, advection, diffusion, wind stress,
boundary conditions and time steps. ROMS spline vertical diffusion and viscosity
must be disabled when comparing against REMORA's standard vertical operators.
Use double-precision ROMS history output (``OUT_DOUBLE``).

Check bathymetry and every initial field before comparing evolved output. The two
analytic upwelling grids have different half-cell bathymetry conventions. A
PnetCDF-enabled REMORA run can read the initial ROMS history record as both its
``nc_grid_file_0`` and ``nc_init_file_0`` with ``ic_type=netcdf`` and
``mask_type=none`` for this unmasked case. This preserves the unmodified ROMS grid
and initial state. Keep the Upwelling problem selection for its analytic wind.

Compare records at equal elapsed seconds, trim ROMS horizontal halo cells and
retain the full normal extent of staggered velocity faces. Read the latest GLS
history component from the REMORA checkpoint, rather than predictor component 2.
Report absolute errors with units and errors relative to the ROMS field maximum.
Run long enough for interior TKE to exceed its floor; otherwise an apparently
close TKE comparison can miss differences in the evolving turbulence. Agreement
of the isolated closure equations does not establish agreement of the complete
models.

Implicit vertical advection checks
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Run ``ctest -R vert_adv_implicit --output-on-failure`` for the two checks of
**remora.vert_adv_implicit**, with the split forced on by low Courant limits (see
:ref:`sec:ci-vert-adv-implicit-tests`). ``Upwelling_GLS_vert_adv_implicit`` checks that uniform
salinity stays uniform, and ``Advection_ML_conservation_vert_adv_implicit`` that a two-level
subcycled run with refluxing conserves its tracer. Each also runs its case with the option off and
fails if the answer is unchanged, so neither can pass because the split never engaged. Neither
checks the implicit terms in the tke and gls solves.

Implicit bottom drag checks
~~~~~~~~~~~~~~~~~~~~~~~~~~~

Run ``ctest -R implicit_bdrag --output-on-failure`` for the three checks of
**remora.implicit_bdrag** (see :ref:`sec:ci-implicit-bdrag-tests`).
``DogboneAnalytic_implicit_bdrag_no_drag`` requires the option to give the explicit answer when
there is no drag, and ``DogboneAnalytic_implicit_bdrag_engaged`` requires it to change the answer
when there is. ``DoublyPeriodic_implicit_bdrag_long_step`` requires a wind-driven column to reach,
at a step where explicit drag grows without bound, the steady state that explicit drag reaches at
a quarter of that step.

Adding Tests
~~~~~~~~~~~~

Developers are encouraged to add tests to REMORA and in this section we describe how the tests are organized in the
CTest framework. The locations (relative to the REMORA code base) of the tests are in ``Tests``. To add a test, first
create a problem directory with a name in ``Exec/<prob_name>``. This problem directory is meant for a production
run where the simulation is run until convergence or a solution is developed. This problem setup could comprise
of a more complex physics than the corresponding tests for regression at ``Tests/test_files/<test_name>``. Prepare
toned down versions of the input file(s) for each combination of physics that a regression test is desired.
For example, ``Upwelling`` problem with input file ``Exec/Upwelling/inputs`` solves the double gyre problem. The corresponding regression test is driven by the input files
``Tests/test_files/Upwelling/Upwelling.i``.

Any file in the test directory will be copied during CMake configure to the test's working directory.
The input files meant for regression test run only until a few time steps. The reference solution that the
regression test will refer to should be placed in ``Tests/REMORA_Gold_Files/<test_name>``. Next, edit the
``Exec/CMakeLists.txt`` and ``Tests/CTestList.cmake`` files, add the problem and the corresponding tests
to the list. Note that there are different categories of tests and if your test falls outside of these
categories, a new function to add the test will need to be created. After these steps, your test will be
automatically added to the test suite database when doing the CMake configure with the testing suite enabled.

Because the copy happens at CMake *configure* time via ``file(GLOB)``, adding or changing a file in a test
directory does not reach the working directory on an incremental ``cmake --build``. Re-run ``cmake`` after
adding a test or editing its input.

Kinds of test
~~~~~~~~~~~~~

The functions in ``Tests/CTestList.cmake`` cover several kinds of assertion. A snapshot against a gold file
is the default, but it only says "this run still does what it did when the baseline was blessed" -- it cannot
say the baseline was right, and it cannot notice a feature that has silently stopped doing anything.

``add_test_r``, ``add_test_r_hitol``
    Snapshot against ``Tests/REMORA_Gold_Files/<test_name>``, at 1e-11 and 1e-5 respectively.

``add_test_r_gold``
    Snapshot against *another* test's gold file. Use it when a run is expected to reproduce an existing
    baseline exactly -- for instance a high-resolution-bathymetry lane over a problem whose bathymetry is
    constant, where the average-down has to be a no-op. Costs no new gold data.

``add_test_r_differ``
    Must agree with its own gold **and** disagree with another one. This is the shape to use for a feature
    whose purpose is to change the answer: a lane that stops taking effect (a misspelled parameter, a dropped
    branch) still matches its own snapshot, and only the disagreement clause catches it. Both clauses are
    needed, since ``fcompare`` aborts outright on a level-count mismatch and a bare disagreement test would
    then pass for the wrong reason.

``add_test_equiv``
    Two inputs in one test directory, describing the same configuration by different routes, must agree.
    Neither run is a baseline, so a translation layer is covered without a gold file blessed by the code
    under test, and neither route can drift alone. The second input needs a different plotfile prefix,
    since both runs share a working directory. Agreement is blind to a value that both routes read wrongly
    in the same way -- two runs that each ignore an input agree perfectly -- so trailing
    ``<tol> <var> <min> <max> ...`` arguments add a ``check_extrema.sh`` assertion on the first run's
    plotfile, pinning the magnitude of whatever must not go degenerate.

``add_test_extrema``
    Assert a variable's min and max against values known from outside REMORA -- a closed-form reference, or
    a constant an initial condition must reproduce. Takes any number of ``<var> <min> <max>`` triples after
    the tolerance, all checked against one model run. Unlike a gold file this says what the number should
    *be*, so it also catches a baseline that was wrong when it was blessed, and it needs no baseline bytes.

``add_test_abort``
    Assert that a misconfigured input fails, and fails for the stated reason. The run must exit nonzero and
    the log must contain the given plain-text substring, so a successful run, a different abort, and a
    segfault all fail the test. Prefer this to ``WILL_FAIL``, which any nonzero exit satisfies. It runs
    with ``amrex.signal_handling=0``, so the abort writes no backtrace: AMReX's handler runs ``addr2line``
    on each frame, which took several seconds a test.

``add_test_r_selfcompare``
    Run one input twice under two sets of command-line options and require the plotfiles to agree to
    1e-11. For an invariant between two code paths, such as a driver that must reproduce another at a
    degenerate setting, or output frequency not changing the answer. An optional last argument gives
    another absolute tolerance, for two runs that should only be close. Needs no gold file.

``add_test_r_selfdiffer``
    Run one input twice under two sets of command-line options and require both plotfiles to exist and
    to *differ* beyond 1e-11. For an option whose point is to change the answer, without a gold file: an
    option that silently does nothing makes the runs agree. The test fails if ``fcompare`` has not been
    built, since a comparison that cannot run does not show a difference. Optional trailing arguments
    also check the second run, so a feature's own property and the check that it is engaged share one
    pair of runs: ``EXTREMA <tol> <var> <min> <max> ...`` as ``add_test_extrema``, or
    ``CONSERVATION <column> <bound> <below|above> ...`` as ``add_test_conservation``.

``add_test_restart``
    Run an input to the end with a checkpoint partway, restart a second run from the named checkpoint,
    and require the two final plotfiles to agree: a restart must continue the run it was saved from.

``add_test_restart_layout``
    Run an input to its end with a checkpoint partway, and restart from the named checkpoint twice under
    two sets of options that give the restarted runs different box layouts. The two restarted runs must
    agree bitwise, cell by cell, in the final plotfile and in every field of the final checkpoint, with
    ``remora_subset_compare``. The refined levels may be split into different boxes but must cover the
    same cells. The first restarted run must also match the continuous run's plotfile to a given
    tolerance, relative to each variable's largest magnitude on each level, to catch an error that is the
    same on both layouts. Both restarted runs' logs must contain a given substring, to show the options
    took effect. For a restart that remakes a level on new boxes.

``add_test_0``
    Require the final plotfile to equal ``plt00000`` to 1e-14. For a case whose exact solution is rest.

``add_test_conservation``
    Assert how far an integrated quantity drifts over a run, from the integrated-quantity log. The second
    argument names the input file, so several tests can share one case under different options, and the
    trailing ``<column> <bound> <below|above>`` triples are checked by ``check_conservation.sh``. A column
    can be a sum of columns, such as ``kineng+poteng``. An
    ``above`` bound is a control: it asserts the case drifts without the correction under test, so its
    ``below`` partner cannot pass because the case has stopped exercising anything.

``add_test_log``
    The run must succeed **and** its log must contain the given substring. For a code path whose answers
    are not worth a gold file but which must keep reaching a behavior it reports, or for a diagnostic that
    aborts on failure and prints a line on success.

``add_test_log_absent``
    The run must succeed and its log must **not** contain the given substring. The counterpart of
    ``add_test_log`` for a warning that must stay quiet where it does not apply.

``add_test_nlevels``, ``add_test_extent``, ``add_test_cells``
    Assert the refined grid: the deepest level that exists, the physical extent a level spans in one
    direction, or the number of cells a level covers, summed over boxes. A tagging bug still writes a
    self-consistent plotfile, so grid structure is the only place it shows. The first two also require
    the run to stay at rest, as ``add_test_0`` does; ``add_test_cells`` does not, for a case that evolves.
    Pin ``amr.n_error_buf``, ``amr.blocking_factor`` and ``amr.grid_eff`` in the input: each moves the grids
    without any tagging having changed, and ``main.cpp`` sets the first two rather than taking AMReX's
    defaults.

``add_test_nc_history``, ``add_test_nc_layout``, ``add_test_nc_history_restart``
    PnetCDF builds where CMake finds PnetCDF's ``ncmpidiff`` and ``ncmpidump`` only. Compare NetCDF
    history files with ``ncmpidiff``, which checks the headers and every value.
    ``add_test_nc_history`` compares the run's history file with a gold copy in
    ``REMORA_Gold_Files/<Name>/``; a value passes if it is within 1e-11 absolute or relative.
    ``add_test_nc_layout`` runs a case under two sets of options that must not change the output, such
    as two box layouts, and requires identical files. ``add_test_nc_history_restart`` stops a run
    partway with a checkpoint, restarts it, and requires the history file the restart continues to end
    up identical to that of a continuous run.

``add_test_nc_times``
    Registered in the same builds. Runs a case and requires each history file it names to hold exactly
    the given ``ocean_time`` records, read with ``ncmpidump`` (``Tests/check_nc_times.sh``).

Cheap lanes are worth adding: ``remora.max_step = 0`` with ``remora.plot_int = 1`` is a legal
initialize-and-dump run of about a second, which is enough for ``add_test_extrema`` to pin an initial
condition with no time stepper in the way.

Unit tests
~~~~~~~~~~

Unit tests that exercise individual functions live in ``Tests/Unit``, each built as its own executable and
labelled ``unit`` so ``ctest -L unit`` runs them alone and ``ctest -LE unit`` skips them.

There is no framework: a unit test is a ``main()`` that checks answers, prints a line per failure, and
returns nonzero. To add one, add a ``.cpp``
beside the existing tests and list it in ``Tests/Unit/CMakeLists.txt``. The targets link AMReX, so a test
sees the same precision as the build around it; a case that only holds in double has to be gated on that
rather than assumed.

- ``REMORA_DateClock_test.cpp`` (ctest ``DateClock``) tests that the date and calendar functions in
  ``REMORA_DateClock.H`` match ROMS's ``dateclock.F``.
- ``REMORA_LatLonRegrid_test.cpp`` (ctest ``LatLonRegrid``) tests the arithmetic of interpolating forcing
  from a lat-lon grid and rotating it onto the grid axes, in ``REMORA_LatLonRegridMath.H``: axis
  bracketing, longitude wrapping and unwrapping, global grids, bilinear weights (a partition of unity
  that reproduces bilinear fields exactly), decreasing axes, and the rotation. It needs no NetCDF, so it
  runs in every build.
- ``REMORA_BoundaryInterp_test.cpp`` (ctest ``BoundaryInterp``) tests how NetCDF boundary data is
  interpolated along a boundary onto a refined level, in ``REMORA_BoundaryInterpMath.H``. For
  refinement ratios 1 to 4, every fine cell center (the strip's end cells included) and every fine
  node must reproduce a linear profile exactly, using only coarse points inside the strip. So must
  a clamped value placed across the boundary at a fine ghost-cell center. It needs no NetCDF, so it
  runs in every build.
- ``REMORA_StaggeredBilinear_test.cpp`` (ctest ``StaggeredBilinear``) tests the bilinear value used to
  interpolate grid coordinates onto a refined level, in ``REMORA_StaggeredBilinear.H``: a bilinear field
  is reproduced exactly, extrapolation included, and a longitude or angle crossing a branch cut (the date
  line, the prime meridian in [0, 360), pi) gives the continuous field's value on the branch of the
  nearest coarse value. It needs no NetCDF, so it runs in every build.
- ``REMORA_KPP_test.cpp`` (ctest ``KPP``) tests the turbulent velocity scales of the KPP vertical
  mixing scheme (Large et al. 1994) in ``REMORA_KPP.H`` against closed forms: in each stability
  regime, in the free-convection limit of zero stress, and across the regime boundaries, where the
  profiles are continuous to three figures. It also tests the double-diffusive diffusivities in the
  salt fingering and diffusive convection regimes against their closed forms, and that they are
  zero outside them. It also tests that the slope of the shape function at the edge of a boundary
  layer makes the K-profile take the value and slope of the coefficient it matches, under neutral
  and stable forcing. It needs no NetCDF, so it runs in every build.
- ``REMORA_Shortwave_test.cpp`` (ctest ``Shortwave``) tests the Jerlov shortwave absorption profile
  in ``REMORA_Shortwave.H``: the coefficients of all nine water types against ROMS's table, and the
  fraction of the surface flux reaching the surface and 10 m against the two-band closed form. It
  needs no NetCDF, so it runs in every build.
- ``REMORA_Biology_test.cpp`` (ctest ``BiologyInterface``) tests the biology interface in
  ``Source/Biology`` without running the model: the tracers Fennel and ECB declare and their order,
  finding a tracer's state component by name, configuring each model from its ROMS defaults, constant and
  analytic initial values written only to the biology tracers, and an advance that does nothing when no
  model is set or ``BioIter`` is 0.
- ``REMORA_NCFormats_test.cpp`` (ctest ``NCFormats``, PnetCDF builds only, two ranks) tests the NetCDF
  readers. It writes a small file in each format the linked PnetCDF can create (CDF-5, and NetCDF-4 and
  NetCDF-4 classic when PnetCDF has its NetCDF-4 driver) and reads it back through ``ReadNetCDFFile``,
  the attribute and variable queries and the time-units offset; with the driver it also reads the
  compressed NetCDF-4 file ``Tests/test_files/NCFormats/nc_format_test_deflate.nc``. It compares the
  per-rank reader ``BuildLocalFABsFromNetCDFFile`` with ``BuildFABsFromNetCDFFile`` cell for cell, ghost
  cells included, for a record variable, a static one and a face-centered one, on three layouts: the
  default distribution, two boxes at opposite corners on one rank, and a single box that leaves every
  rank but one with nothing to read. It is also labelled ``regression``, so the PnetCDF CI runs it.

- ``REMORA_TideMath_test.cpp`` (ctest ``TideMath``) checks degree-based phase lags, phase wrapping,
  coefficient interpolation and time arguments with calendar-sized reference times. It needs no NetCDF.
- ``REMORA_TidalBoundary_test.cpp`` (ctest ``TidalBoundaryReader``, PnetCDF builds only) checks the
  actual boundary reader on two MPI ranks against independently evaluated harmonics. It covers all
  four sides, normal and tangential components, repeated and decreasing time requests, shifted epochs,
  disabled tides and refinement ratios of 2 in x and 3 in y. It also executes the boundary kernels on
  the device in GPU builds.

The PnetCDF PR workflow runs both the regression and unit labels, including ``TideMath`` and
``TidalBoundaryReader``. Tidal model variants also check clamped elevation and tangential
velocities, mixed Flather/outflow sides with clamped elevation, and unused-tide warnings.

The lat-lon forcing interpolation as a whole is tested by ``IdealMiniGrid_frc_latlon`` (see
:ref:`sec:ci-netcdf-data-tests`), in PnetCDF builds with ``REMORA_DATA_DIR``. Its files come from
``Tests/tools/make_latlon_forcing_test_data.py``, which also checks a run's forcing against the
exact fields for other decks.

Regenerating gold files
~~~~~~~~~~~~~~~~~~~~~~~

A gold file is only meaningful if what produced it is known, so when regenerating one:

#. Work from a clean tree. ``git status --porcelain`` must be empty -- a plotfile's ``job_info`` records the
   REMORA git hash, and a ``-dirty`` hash makes the baseline unreproducible.
#. Delete the build directory first, or ``AMReX_buildInfo.cpp`` may be stale and record a build date and
   hash from an older configure.
#. Record what is not in ``job_info``: the number of MPI ranks used, and the SHA-256 of every input file
   the run read, including NetCDF data. Gold files are shared between the serial and 2-rank paths, so a
   baseline is only valid if the run is rank-invariant to the accepted tolerance.
#. Treat a change to any input datum as invalidating the baseline: the same commit should update the data,
   the gold file, and the recorded checksums together.
