!==============================================================================
! cloud_wind_2D : a simple cloud-wind interaction setup for MPI-AMRVAC 3.3
!
! Physics : 2D Cartesian Euler equations (HD module, adiabatic, no gravity,
!           no cooling) + 1 passive tracer that marks the blob material.
! Problem : A round blob (radius R_cl = 1) with density chi * rho_wind sits
!           at (0,0). It is in pressure balance with a uniform wind
!           (rho_wind = 1, sound speed c_s = 1) that blows in the +y
!           direction at Mach number "mach_wind".
!           chi > 1 : "cloud crushing"  (dense cloud in a light wind)
!           chi < 1 : "bubble drag"     (light bubble in a dense wind)
!           This is the 2D, gravity-free version of "Control setup II" in
!           Ghosh, Dutta & Sharma (2024, MNRAS 531, 3445).
!
! Units   : dimensionless. Length unit = R_cl, density unit = rho_wind,
!           velocity unit = c_s,wind. So time unit = R_cl / c_s,wind.
!
! Change the physics in the &usr_list block of the .par file.
!==============================================================================
module mod_usr
  use mod_hd
  use mod_eos, only: eos
  implicit none

  ! --- user parameters (read from &usr_list) --------------------------------
  double precision :: chi        = 10.0d0  ! blob density / wind density
  double precision :: mach_wind  = 1.2d0   ! wind speed / wind sound speed
  double precision :: r_cl       = 1.0d0   ! blob radius
  double precision :: x_cl       = 0.0d0   ! blob center, x
  double precision :: y_cl       = 0.0d0   ! blob center, y
  double precision :: smooth_w   = 0.05d0  ! width of the tanh blob edge
  logical          :: wind_everywhere = .true. ! .true. : wind fills the box
                                               ! at t=0 (as in the paper)

  ! --- derived values ---------------------------------------------------------
  double precision :: rho_w, p_w, v_w

contains

  !----------------------------------------------------------------------------
  subroutine usr_init()
    call usr_params_read(par_files)

    usr_set_parameters => initglobaldata_usr
    usr_init_one_grid  => initonegrid_usr
    usr_special_bc     => specialbound_usr
    usr_aux_output     => extra_var_output
    usr_add_aux_names  => extra_var_names_output

    call set_coordinate_system("Cartesian_2D")
    call hd_activate()
  end subroutine usr_init

  !----------------------------------------------------------------------------
  subroutine usr_params_read(files)
    use mod_global_parameters, only: unitpar
    character(len=*), intent(in) :: files(:)
    integer :: n

    namelist /usr_list/ chi, mach_wind, r_cl, x_cl, y_cl, smooth_w, &
                        wind_everywhere

    do n = 1, size(files)
       open(unitpar, file=trim(files(n)), status='old')
       read(unitpar, usr_list, end=111)
111    close(unitpar)
    end do
  end subroutine usr_params_read

  !----------------------------------------------------------------------------
  subroutine initglobaldata_usr()
    use mod_global_parameters

    rho_w = 1.0d0
    ! choose p so that the wind sound speed c_s = sqrt(gamma p / rho) = 1
    p_w   = rho_w / eos%gamma
    v_w   = mach_wind

    if (mype == 0) then
       print *, '==== cloud_wind_2D ======================================='
       print *, ' chi (blob/wind density) = ', chi
       print *, ' wind Mach number        = ', mach_wind
       print *, ' wind speed (code units) = ', v_w
       print *, ' gamma                   = ', eos%gamma
       print *, ' t_cc = sqrt(chi_eff) R / v_wind = ', &
                dsqrt(max(chi, 1.0d0/chi)) * r_cl / v_w
       if (chi >= 1.0d0) then
          print *, ' regime: CLOUD CRUSHING (chi > 1)'
          print *, ' t_drag ~ chi R / v_wind = ', chi * r_cl / v_w
       else
          print *, ' regime: BUBBLE DRAG (chi < 1)'
          print *, ' t_drag ~ 0.45 R / v_wind = ', 0.45d0 * r_cl / v_w
       end if
       print *, '=========================================================='
    end if
  end subroutine initglobaldata_usr

  !----------------------------------------------------------------------------
  ! Initial condition: fill ALL cells (ghost cells too) in primitive form,
  ! then convert to conservative variables.
  subroutine initonegrid_usr(ixI^L, ixO^L, w, x)
    use mod_global_parameters
    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S, 1:ndim)
    double precision, intent(inout) :: w(ixI^S, 1:nw)

    double precision :: r(ixI^S), blob(ixI^S)

    ! distance from blob center
    r(ixI^S) = dsqrt((x(ixI^S,1) - x_cl)**2 + (x(ixI^S,2) - y_cl)**2)

    ! smooth "inside" function: 1 in the blob, 0 outside
    blob(ixI^S) = 0.5d0 * (1.0d0 - dtanh((r(ixI^S) - r_cl) / smooth_w))

    ! density: wind value outside, chi * wind value inside
    w(ixI^S, rho_)   = rho_w * (1.0d0 + (chi - 1.0d0) * blob(ixI^S))
    ! velocity: blob at rest, wind moves in +y
    w(ixI^S, mom(1)) = 0.0d0
    if (wind_everywhere) then
       w(ixI^S, mom(2)) = v_w * (1.0d0 - blob(ixI^S))
    else
       w(ixI^S, mom(2)) = 0.0d0
    end if
    ! pressure: uniform (pressure balance)
    w(ixI^S, p_)     = p_w
    ! tracer: 1 in blob material, 0 in wind material
    if (hd_n_tracer > 0) w(ixI^S, tracer(1)) = blob(ixI^S)

    call eos%to_conserved(ixI^L, ixI^L, w, x)
  end subroutine initonegrid_usr

  !----------------------------------------------------------------------------
  ! Special boundary: the lower y boundary (iB = 3) is a fixed wind inflow.
  subroutine specialbound_usr(qdt, qt, ixI^L, ixO^L, iB, w, x)
    use mod_global_parameters
    integer, intent(in)             :: ixI^L, ixO^L, iB
    double precision, intent(in)    :: qdt, qt, x(ixI^S, 1:ndim)
    double precision, intent(inout) :: w(ixI^S, 1:nw)

    select case (iB)
    case (3)
       w(ixO^S, rho_)   = rho_w
       w(ixO^S, mom(1)) = 0.0d0
       w(ixO^S, mom(2)) = v_w
       w(ixO^S, p_)     = p_w
       if (hd_n_tracer > 0) w(ixO^S, tracer(1)) = 0.0d0
       call eos%to_conserved(ixI^L, ixO^L, w, x)
    case default
       call mpistop('specialbound_usr: only the lower y boundary is special')
    end select
  end subroutine specialbound_usr

  !----------------------------------------------------------------------------
  ! Extra output variables for ParaView:
  !   T       = p / rho          (temperature in code units)
  !   rhotr   = rho * tracer     (density of blob material only)
  !   logrho  = log10(rho)
  subroutine extra_var_output(ixI^L, ixO^L, w, x, normconv)
    use mod_global_parameters
    use mod_physics
    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S, 1:ndim)
    double precision                :: w(ixI^S, nw+nwauxio)
    double precision                :: normconv(0:nw+nwauxio)

    double precision :: wlocal(ixI^S, 1:nw), pth(ixI^S)

    wlocal(ixI^S, 1:nw) = w(ixI^S, 1:nw)
    call phys_get_pthermal(wlocal, x, ixI^L, ixO^L, pth)

    w(ixO^S, nw+1) = pth(ixO^S) / w(ixO^S, rho_)
    if (hd_n_tracer > 0) then
       w(ixO^S, nw+2) = w(ixO^S, rho_) * w(ixO^S, tracer(1))
    else
       w(ixO^S, nw+2) = 0.0d0
    end if
    w(ixO^S, nw+3) = dlog10(w(ixO^S, rho_))
  end subroutine extra_var_output

  subroutine extra_var_names_output(varnames)
    character(len=*) :: varnames
    varnames = 'T rhotr logrho'
  end subroutine extra_var_names_output

end module mod_usr
