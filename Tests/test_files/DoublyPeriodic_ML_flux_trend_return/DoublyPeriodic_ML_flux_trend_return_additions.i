# The patch is there for the first steps, goes away, and comes back before step 12. Without
# feedback the coarse level is the same in both runs up to then.
remora.max_step = 12
remora.plot_int = 12
remora.coupling_type = "OneWay"
amr.regrid_int = 1
remora.refinement_indicators = first second
remora.first.max_level = 1
remora.first.in_box_lo = 10000. 20000. -150.
remora.first.in_box_hi = 30000. 60000. 0.
remora.first.start_time = 0.
remora.first.end_time = 600.
remora.second.max_level = 1
remora.second.in_box_lo = 10000. 20000. -150.
remora.second.in_box_hi = 30000. 60000. 0.
remora.second.start_time = 1600.
