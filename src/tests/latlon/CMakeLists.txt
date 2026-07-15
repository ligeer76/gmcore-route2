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
  aquaplanet_test_mod.F90
  adv/dcmip12_test_mod.F90
  adv/deform_test_mod.F90
  adv/moving_vortices_test_mod.F90
  adv/solid_rotation_test_mod.F90
  baroclinic_wave_test_mod.F90
  dcmip31_test_mod.F90
  held_suarez_test_mod.F90
  ksp15_test_mod.F90
  mars_cold_run_mod.F90
  mountain_wave_test_mod.F90
  rossby_haurwitz_wave_3d_test_mod.F90
  steady_state_pgf_test_mod.F90
  steady_state_test_mod.F90
  swm/cross_pole_flow_test_mod.F90
  swm/jet_zonal_flow_test_mod.F90
  swm/mountain_zonal_flow_test_mod.F90
  swm/rossby_haurwitz_wave_test_mod.F90
  swm/shallow_water_waves_test_mod.F90
  swm/splash_test_mod.F90
  swm/steady_geostrophic_flow_test_mod.F90
  swm/vortex_erosion_test_mod.F90
  tropical_cyclone_test_mod.F90
  colliding_modons_test_mod.F90
  supercell_test_mod.F90
)
