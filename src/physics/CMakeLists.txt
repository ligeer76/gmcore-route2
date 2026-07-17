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
  latlon_dp_coupling_mod.F90
  latlon_physics_mod.F90
  physics_mod.F90
  physics_mesh_mod.F90
  physics_types_mod.F90
  physics_parallel_mod.F90
  simple_physics/simple_physics_v6.f90
  simple_physics/kessler.f90
  simple_physics/simple_physics_types_mod.F90
  simple_physics/simple_physics_objects_mod.F90
  simple_physics/simple_physics_output_mod.F90
  simple_physics/simple_physics_driver_mod.F90
  test_forcing_mod.F90
)
