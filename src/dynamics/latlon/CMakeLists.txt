# ==============================================================================
# This file is part of GMCORE since 2019.
#
# GMCORE is a dynamical core for atmospheric model.
#
# GMCORE is distributed in the hope that it will be useful, but WITHOUT ANY
# WARRANTY. You may contact authors for helping or cooperation.
# ==============================================================================

cmake_policy(SET CMP0076 NEW)

target_sources(gmcore PRIVATE
  latlon_block_mod.F90
  adv/latlon_adv_batch_mod.F90
  adv/latlon_adv_mod.F90
  adv/latlon_ffsl_mod.F90
  adv/limiter_mod.F90
  adv/ppm_mod.F90
  adv/tvd_mod.F90
  adv/latlon_upwind_mod.F90
  adv/latlon_weno_mod.F90
  damp/latlon_damp_mod.F90
  damp/latlon_div_damp_mod.F90
  damp/latlon_vor_damp_mod.F90
  damp/latlon_laplace_damp_mod.F90
  damp/latlon_smag_damp_mod.F90
  latlon_dynamics_types_mod.F90
  filter_mod.F90
  filter_types_mod.F90
  latlon_gmcore_mod.F90
  latlon_space_operators_mod.F90
  latlon_nh_mod.F90
  pgf/latlon_pgf_lin97_mod.F90
  pgf/latlon_pgf_deep_mod.F90
  pgf/latlon_pgf_ptb_mod.F90
  pgf/latlon_pgf_mod.F90
  pgf/latlon_pgf_swm_mod.F90
  latlon_time_schemes_mod.F90
  tracer_mod.F90
  tracer_types_mod.F90
)
