module vert_coord_levels_mod

  use const_mod, only: r8

  implicit none

  real(r8), allocatable :: full_lev (:)
  real(r8), allocatable :: half_lev (:)
  real(r8), allocatable :: full_dlev(:)
  real(r8), allocatable :: half_dlev(:)

end module vert_coord_levels_mod
