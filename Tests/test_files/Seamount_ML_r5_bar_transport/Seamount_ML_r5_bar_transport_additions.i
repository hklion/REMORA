
# Seamount_ML_r5_avgdown with ubar and vbar handed back as transport through the stencil: the
# transport, not the velocity, is smoothed along the normal over the wet fine faces and summed
# along the face. check_cf_avgdown checks the 3D velocities against ROMS's stencil as before, and
# ubar and vbar against the smoothed fine transport.
remora.cf_avgdown_bar_transport = 1
