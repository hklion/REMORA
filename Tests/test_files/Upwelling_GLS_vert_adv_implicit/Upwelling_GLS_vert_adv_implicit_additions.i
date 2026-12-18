# remora.vert_adv_implicit with Courant limits so low that the split takes most of W implicitly
# wherever it is not zero. Salt starts uniform at S0 = 35 and has no source, so it must stay 35.
# 100 steps, since W is still too weak at 10 or 30 for the split to change anything beyond
# 1e-11; by 100 it changes temperature by up to 0.035 and u by 5 %.
remora.vert_adv_implicit = true
remora.vert_adv_cu_max = 0.02
remora.vert_adv_cu_max_uv = 0.02
remora.max_step = 100
remora.plot_int = 100
remora.plot_vars_3d = salt
