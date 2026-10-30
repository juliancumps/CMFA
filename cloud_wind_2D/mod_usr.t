!==============================================================================

! cloud_wind_2D: cloud/bubble interaction with a uniform wind.

! MPI-AMRVAC 3.3

!

! Physics: 2D Cartesian hydrodynamics, adiabatic, no gravity or cooling.

! Tracer convention: tracer(1) = 1 in blob material, 0 in wind material.

!

! Bubble tracking:

!   bubble_mass = integral(rho * tracer) dA

!   vx_bubble   = mass-weighted mean x-velocity

!   vy_bubble   = mass-weighted mean y-velocity

!   x_bubble    = mass-weighted centroid x-position

!   y_bubble    = mass-weighted centroid y-position

!

! Tracking does not change the simulation dynamics.

!==============================================================================

module mod_usr

  use mod_hd

  use mod_eos, only: eos

  use mod_ghostcells_update, only: getbc

  implicit none

  ! User parameters

  double precision :: chi = 10.0d0

  double precision :: mach_wind = 1.2d0

  double precision :: r_cl = 1.0d0

  double precision :: x_cl = 0.0d0

  double precision :: y_cl = 0.0d0

  double precision :: smooth_w = 0.05d0

  logical :: wind_everywhere = .true.

  ! Derived values

  double precision :: rho_w, p_w, v_w

  ! Bubble-frame tracking variables

  double precision :: frame_vx = 0.0d0
  double precision :: frame_vy = 0.0d0

  double precision :: frame_x  = 0.0d0
  double precision :: frame_y  = 0.0d0


  ! Moving-frame variables

  double precision :: target_vx = 0.0d0
  double precision :: target_vy = 0.0d0

  double precision :: dvx = 0.0d0
  double precision :: dvy = 0.0d0

contains

  !----------------------------------------------------------------------------

  subroutine usr_init()

    call usr_params_read(par_files)

    usr_set_parameters => initglobaldata_usr

    usr_init_one_grid  => initonegrid_usr

    usr_special_bc     => specialbound_usr

    usr_aux_output     => extra_var_output

    usr_add_aux_names  => extra_var_names_output

    ! Register bubble-tracking output.

    usr_write_analysis => bubble_history
    usr_process_adv_global => follow_bubble

    call set_coordinate_system("Cartesian_2D")

    call hd_activate()

  end subroutine usr_init

  !----------------------------------------------------------------------------

  subroutine usr_params_read(files)

    use mod_global_parameters, only: unitpar

    character(len=*), intent(in) :: files(:)

    integer :: n

    namelist /usr_list/ chi, mach_wind, r_cl, x_cl, y_cl, &

                        smooth_w, wind_everywhere

    do n = 1, size(files)

open(unitpar, file=trim(files(n)), status='old')

read(unitpar, usr_list, end=111)

111   close(unitpar)

    end do

  end subroutine usr_params_read

  !----------------------------------------------------------------------------

  subroutine initglobaldata_usr()

    use mod_global_parameters

    rho_w = 1.0d0

    ! Set the wind sound speed to 1:

    ! cs = sqrt(gamma * p_w / rho_w).

    p_w = rho_w / eos%gamma

    v_w = mach_wind

    if (mype == 0) then

print *, '==== cloud_wind_2D ======================================='

print *, ' chi (blob/wind density) = ', chi

print *, ' wind Mach number        = ', mach_wind

print *, ' wind speed              = ', v_w

print *, ' gamma                   = ', eos%gamma

print *, ' t_cc                    = ', &

           dsqrt(max(chi, 1.0d0/chi)) * r_cl / v_w

      if (chi >= 1.0d0) then

print *, ' regime: CLOUD CRUSHING'

print *, ' approximate t_drag      = ', chi * r_cl / v_w

      else

print *, ' regime: BUBBLE DRAG'

print *, ' approximate t_drag      = ', 0.45d0 * r_cl / v_w

      end if

print *, '=========================================================='

    end if

  end subroutine initglobaldata_usr

  !----------------------------------------------------------------------------

  ! Initial conditions.

  subroutine initonegrid_usr(ixI^L, ixO^L, w, x)

    use mod_global_parameters

    integer, intent(in) :: ixI^L, ixO^L

    double precision, intent(in) :: x(ixI^S, 1:ndim)

    double precision, intent(inout) :: w(ixI^S, 1:nw)

    double precision :: r(ixI^S), blob(ixI^S)

    ! Distance from the blob centre.

    r(ixI^S) = dsqrt((x(ixI^S,1) - x_cl)**2 + &

                     (x(ixI^S,2) - y_cl)**2)

    ! Smooth blob profile.

    blob(ixI^S) = 0.5d0 * &

         (1.0d0 - dtanh((r(ixI^S) - r_cl) / smooth_w))

    ! Density.

    w(ixI^S, rho_) = rho_w * &

         (1.0d0 + (chi - 1.0d0) * blob(ixI^S))

    ! Velocity: blob at rest, wind in the +y direction.

    w(ixI^S, mom(1)) = 0.0d0

    if (wind_everywhere) then

      w(ixI^S, mom(2)) = v_w * (1.0d0 - blob(ixI^S))

    else

      w(ixI^S, mom(2)) = 0.0d0

    end if

    ! Uniform pressure.

    w(ixI^S, p_) = p_w

    ! Passive tracer: 1 for blob material, 0 for wind.

    if (hd_n_tracer > 0) then

      w(ixI^S, tracer(1)) = blob(ixI^S)

    end if

    call eos%to_conserved(ixI^L, ixI^L, w, x)

  end subroutine initonegrid_usr

  !----------------------------------------------------------------------------

  ! Lower-y boundary: fixed wind inflow.

  subroutine specialbound_usr(qdt, qt, ixI^L, ixO^L, iB, w, x)

    use mod_global_parameters

    integer, intent(in) :: ixI^L, ixO^L, iB

    double precision, intent(in) :: qdt, qt

    double precision, intent(in) :: x(ixI^S, 1:ndim)

    double precision, intent(inout) :: w(ixI^S, 1:nw)

    select case (iB)

    case (3)

      w(ixO^S, rho_) = rho_w

      w(ixO^S, mom(1)) = 0.0d0

      w(ixO^S, mom(2)) = v_w - frame_vy

      w(ixO^S, p_) = p_w

      if (hd_n_tracer > 0) then

        w(ixO^S, tracer(1)) = 0.0d0

      end if

      call eos%to_conserved(ixI^L, ixO^L, w, x)

    case default

      call mpistop('specialbound_usr: unsupported special boundary')

    end select

  end subroutine specialbound_usr

  !----------------------------------------------------------------------------

  ! Extra output variables:

  ! T      = p / rho

  ! rhotr  = rho * tracer(1), the density of blob material

  ! logrho = log10(rho)

  subroutine extra_var_output(ixI^L, ixO^L, w, x, normconv)

    use mod_global_parameters

    use mod_physics

    integer, intent(in) :: ixI^L, ixO^L

    double precision, intent(in) :: x(ixI^S, 1:ndim)

    double precision :: w(ixI^S, nw+nwauxio)

    double precision :: normconv(0:nw+nwauxio)

    double precision :: wlocal(ixI^S, 1:nw)

    double precision :: pth(ixI^S)

    wlocal(ixI^S, 1:nw) = w(ixI^S, 1:nw)

    call phys_get_pthermal(wlocal, x, ixI^L, ixO^L, pth)

    w(ixO^S, nw+1) = pth(ixO^S) / w(ixO^S, rho_)

    if (hd_n_tracer > 0) then

      w(ixO^S, nw+2) = &

           w(ixO^S, rho_) * w(ixO^S, tracer(1))

    else

      w(ixO^S, nw+2) = 0.0d0

    end if

    w(ixO^S, nw+3) = dlog10(w(ixO^S, rho_))

  end subroutine extra_var_output

  !----------------------------------------------------------------------------

  subroutine extra_var_names_output(varnames)

    character(len=*) :: varnames

    varnames = 'T rhotr logrho'

  end subroutine extra_var_names_output

  !----------------------------------------------------------------------------

  ! Calculate globally integrated bubble-material quantities.

  !

  ! total_sum(1) = integral(rho * tracer) dA

  ! total_sum(2) = integral(rho * tracer * vx) dA

  ! total_sum(3) = integral(rho * tracer * vy) dA

  ! total_sum(4) = integral(rho * tracer * x)  dA

  ! total_sum(5) = integral(rho * tracer * y)  dA

  !

  ! Each local grid contributes its interior cells. MPI_ALLREDUCE

  ! combines the contributions from all MPI processes.

  subroutine tracer_moments(total_sum)

    use mod_global_parameters

    implicit none

    double precision, intent(out) :: total_sum(5)

    integer :: iigrid, igrid, ierr

    double precision :: local_sum(5), area

    double precision :: q(ixG^T), rho(ixG^T)

    local_sum = 0.0d0

    do iigrid = 1, igridstail

      igrid = igrids(iigrid)

      ! Cell area for this grid level in 2D Cartesian coordinates.

      area = rnode(rpdx1_, igrid) * rnode(rpdx2_, igrid)

      ! Density in the active interior cells.

      rho(ixM^T) = ps(igrid)%w(ixM^T, rho_)

      ! Bubble-material density.

      q(ixM^T) = rho(ixM^T) * ps(igrid)%w(ixM^T, tracer(1))

      ! Bubble-material mass.

      local_sum(1) = local_sum(1) + &
          area * sum(q(ixM^T))

      ! Momentum-weighted integrals, expressed using velocity.

      local_sum(2) = local_sum(2) + &
          area * sum(q(ixM^T) * &
          ps(igrid)%w(ixM^T, mom(1)) / rho(ixM^T))

      local_sum(3) = local_sum(3) + &
          area * sum(q(ixM^T) * &
          ps(igrid)%w(ixM^T, mom(2)) / rho(ixM^T))

      ! Position-weighted integrals.

      local_sum(4) = local_sum(4) + &
          area * sum(q(ixM^T) * ps(igrid)%x(ixM^T,1))

      local_sum(5) = local_sum(5) + &
          area * sum(q(ixM^T) * ps(igrid)%x(ixM^T,2))

    end do

    ! Sum contributions from all MPI processes.

    call MPI_ALLREDUCE(local_sum, total_sum, 5, &
        MPI_DOUBLE_PRECISION, MPI_SUM, icomm, ierr)

  end subroutine tracer_moments

  !----------------------------------------------------------------------------
  ! Follow the bubble and update tracking quantities.
  !----------------------------------------------------------------------------
  subroutine follow_bubble(iit,qt)

    use mod_global_parameters

    integer, intent(in) :: iit
    double precision, intent(in) :: qt
    integer :: iigrid, igrid

    double precision :: rho(ixG^T)

    double precision :: momx_old(ixG^T)
    double precision :: momy_old(ixG^T)

    double precision :: sums(5)

    ! Accumulate frame displacement
    frame_x = frame_x + frame_vx*dt
    frame_y = frame_y + frame_vy*dt

    call tracer_moments(sums)

    if (sums(1) <= smalldouble) return

    ! Mass-weighted bubble velocity
    target_vx = frame_vx + sums(2) / sums(1)
    target_vy = frame_vy + sums(3) / sums(1)

    dvx = target_vx - frame_vx
    dvy = target_vy - frame_vy

    do iigrid = 1, igridstail

      igrid = igrids(iigrid)

      rho(ixM^T) = ps(igrid)%w(ixM^T,rho_)

      momx_old(ixM^T) = ps(igrid)%w(ixM^T,mom(1))
      momy_old(ixM^T) = ps(igrid)%w(ixM^T,mom(2))

      ps(igrid)%w(ixM^T,e_) = &
           ps(igrid)%w(ixM^T,e_) &
           - dvx*momx_old(ixM^T) &
           - dvy*momy_old(ixM^T) &
           + 0.5d0*rho(ixM^T)*(dvx*dvx + dvy*dvy)

      ps(igrid)%w(ixM^T,mom(1)) = &
           momx_old(ixM^T) - rho(ixM^T)*dvx

      ps(igrid)%w(ixM^T,mom(2)) = &
           momy_old(ixM^T) - rho(ixM^T)*dvy

    end do

    frame_vx = target_vx
    frame_vy = target_vy

    ! Refresh ghost cells
    call getbc(qt+dt,dt,ps,iwstart,nwgc)

  end subroutine follow_bubble

  ! Write the bubble history to <base_filename>_history.csv.

  !

  ! The file columns are:

  ! time, bubble_mass, vx_bubble, vy_bubble, x_bubble, y_bubble

  subroutine bubble_history()

    use mod_global_parameters

    implicit none

    double precision :: sums(5), means(4)
    double precision :: x_lab, y_lab
    double precision :: y_frame_error
    double precision :: wind_vy_frame

    double precision :: bubble_residual_vy

    character(len=256) :: filename

    logical :: exists

    call tracer_moments(sums)

    ! means(1:2) = mass-weighted velocity components

    ! means(3:4) = mass-weighted centroid coordinates

    if (sums(1) > smalldouble) then

      means = sums(2:5) / sums(1)

    else

      means = 0.0d0

    end if

    x_lab = means(3) + frame_x
    y_lab = means(4) + frame_y
    y_frame_error = y_lab - means(4) - frame_y
    wind_vy_frame = v_w - frame_vy

    bubble_residual_vy = means(2)

    ! Only the root MPI process writes the file.

    if (mype == 0) then

      filename = trim(base_filename) // '_history.csv'

      inquire(file=trim(filename), exist=exists)

      if (.not. exists) then

open(unitanalysis, file=trim(filename), status='new')

write(unitanalysis, '(a)') &
     'time,bubble_mass,vx_bubble,vy_bubble,x_bubble,y_bubble,'// &
     'frame_vx,frame_vy,frame_x,frame_y,'// &
     'x_lab,y_lab,y_frame_error,'// &
     'wind_vy_frame,dvx,dvy,bubble_residual_vy'

close(unitanalysis)

      end if

open(unitanalysis, file=trim(filename), &

           status='old', position='append')

write(unitanalysis, '(es24.16,16(",",es24.16))') &

     global_time, sums(1), means, &
     frame_vx, frame_vy, frame_x, frame_y, &
     x_lab, y_lab, y_frame_error, wind_vy_frame, &
     dvx, dvy, bubble_residual_vy
  
close(unitanalysis)

    end if

  end subroutine bubble_history

end module mod_usr
