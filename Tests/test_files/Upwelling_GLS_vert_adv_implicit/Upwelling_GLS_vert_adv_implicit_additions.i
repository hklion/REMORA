# remora.vert_adv_implicit with Courant limits so low that the split takes most of W implicitly
# wherever it is not zero. Salt starts uniform at S0 = 35 and has no source, so it must stay 35.
# The test also runs it with the option off and requires a different answer. 10 steps: with
# limits of 1e-3 the split has changed temperature by 7e-6 and u by 6e-5 relative by then. (With
# limits of 0.02, W was still too weak at 10 or 30 steps for the split to change anything
# beyond 1e-11.)
remora.vert_adv_implicit = true
remora.vert_adv_cu_max = 1e-3
remora.vert_adv_cu_max_uv = 1e-3
remora.max_step = 10
remora.plot_int = 10
remora.plot_vars_3d = salt temp x_velocity
