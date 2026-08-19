! ==============================================================================
! Route 2 deep-atmosphere geometry.
!
! gz remains the prognostic physical geopotential Phi.  Radius, gravity, the
! Wood--Staniforth mass coordinate chi, C=dchi/dr, and J=dchi/dPhi are all
! diagnostics of Phi; chi is never transported as an independent tracer.
! ==============================================================================

module deep_atmosphere_metrics_mod

  use const_mod, only: r8, radius, g
  use namelist_mod, only: deep_variable_gravity

  implicit none

  private

  public deep_radius_from_geopotential
  public deep_geopotential_from_height
  public deep_height_from_geopotential
  public deep_chi_from_radius
  public deep_gravity_from_radius
  public deep_c_from_radius
  public deep_j_from_radius
  public deep_metrics_from_geopotential
  public deep_set_reference_geopotential
  public deep_r_ref_full, deep_r_ref_half

  real(r8), allocatable :: deep_r_ref_full(:)
  real(r8), allocatable :: deep_r_ref_half(:)

contains

  elemental real(r8) function deep_radius_from_geopotential(phi) result(r)
    real(r8), intent(in) :: phi

    if (deep_variable_gravity) then
      ! Phi = G a (1-a/r), with Phi=0 at r=a.
      r = radius / (1.0_r8 - phi / (g * radius))
    else
      r = radius + phi / g
    end if
  end function deep_radius_from_geopotential

  elemental real(r8) function deep_geopotential_from_height(z) result(phi)
    real(r8), intent(in) :: z
    real(r8) :: r

    r = radius + z
    if (deep_variable_gravity) then
      phi = g * radius * (1.0_r8 - radius / r)
    else
      phi = g * z
    end if
  end function deep_geopotential_from_height

  elemental real(r8) function deep_height_from_geopotential(phi) result(z)
    real(r8), intent(in) :: phi
    z = deep_radius_from_geopotential(phi) - radius
  end function deep_height_from_geopotential

  elemental real(r8) function deep_chi_from_radius(r) result(chi)
    real(r8), intent(in) :: r

    chi = g * r**3 / (3.0_r8 * radius**2)
  end function deep_chi_from_radius

  elemental real(r8) function deep_gravity_from_radius(r) result(grav)
    real(r8), intent(in) :: r

    if (deep_variable_gravity) then
      grav = g * (radius / r)**2
    else
      grav = g
    end if
  end function deep_gravity_from_radius

  elemental real(r8) function deep_c_from_radius(r) result(cap_c)
    real(r8), intent(in) :: r

    cap_c = g * (r / radius)**2
  end function deep_c_from_radius

  elemental real(r8) function deep_j_from_radius(r) result(jac)
    real(r8), intent(in) :: r

    jac = deep_c_from_radius(r) / deep_gravity_from_radius(r)
  end function deep_j_from_radius

  elemental subroutine deep_metrics_from_geopotential(phi, r, chi, grav, cap_c, jac)
    real(r8), intent(in)  :: phi
    real(r8), intent(out) :: r, chi, grav, cap_c, jac

    r     = deep_radius_from_geopotential(phi)
    chi   = deep_chi_from_radius(r)
    grav  = deep_gravity_from_radius(r)
    cap_c = deep_c_from_radius(r)
    jac   = cap_c / grav
  end subroutine deep_metrics_from_geopotential

  subroutine deep_set_reference_geopotential(phi_full, phi_half)
    real(r8), intent(in) :: phi_full(:), phi_half(:)

    if (allocated(deep_r_ref_full)) deallocate(deep_r_ref_full)
    if (allocated(deep_r_ref_half)) deallocate(deep_r_ref_half)
    allocate(deep_r_ref_full(size(phi_full)))
    allocate(deep_r_ref_half(size(phi_half)))
    deep_r_ref_full = deep_radius_from_geopotential(phi_full)
    deep_r_ref_half = deep_radius_from_geopotential(phi_half)
  end subroutine deep_set_reference_geopotential

end module deep_atmosphere_metrics_mod
