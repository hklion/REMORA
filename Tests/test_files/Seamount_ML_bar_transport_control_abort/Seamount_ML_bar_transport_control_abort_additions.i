
# The control for Seamount_ML_bar_transport: the same case with ubar and vbar handed back as
# velocities, ROMS's way. The parent's transport under the patch then differs from the patch's,
# and the same check must abort; if it ever passes, the case has stopped exercising a parent
# face whose depth differs from the fine ones under it.
remora.cf_avgdown_bar_transport = 0
