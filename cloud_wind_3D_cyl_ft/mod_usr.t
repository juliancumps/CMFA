!Physics : 2D axisymmetric (r, z); Euler equations (HD module, adiabatic, no gravity, no cooling) + 1 passive tracer that marks the blob material.
!Geometry: cylindrical_2D. x1 = r (distance from the axis), x2 = z (wind direction). The round blob is a 'sphere'.
!Problem : A spherical blob (radius R_cl = 1) with density chi * rho_wind sits on the axis at (r,z) = (0,0). It is in pressure balance with a uniform wind
!(rho_wind = 1, sound speed c_s = 1) that blows in the +z direction (x2) at Mach number "mach_wind".
!For chi > 1, we get the papers "cloud crushing" case (dense cloud in a light wind)
!For chi < 1, we get the papers  "bubble drag" case (light bubble in a dense wind)
!Units: dimensionless. Length unit = R_cl, density unit = rho_wind, velocity unit = c_s,wind. So time unit = R_cl / c_s,wind.

module mod_usr
  use mod_hd
  use mod_eos, only: eos
  implicit none

  ! user parameters (read from &usr_list) 
  double precision :: chi = 0.1d0  ! blob density / wind density
  double precision :: mach_wind = 0.8d0   ! wind speed / wind sound speed
  double precision :: rad_cl = 1.0d0   ! blob radius
  double precision :: r_cl = 0.0d0   ! blob center, r
  double precision :: z_cl = 0.0d0   ! blob center, z
  double precision :: phi_cl       = 0.0d0
  double precision :: smooth_w = 0.05d0  ! width of the tanh blob edge
  logical :: wind_everywhere = .true. ! .true. : wind fills the box at t=0 (as in the paper)

  ! Derived values 
  double precision :: rho_w, p_w, v_w

  ! Frame tracking 
  ! The grid moves in +z at frame_vz (lab frame). frame_z is the distance the
  ! grid moved. Lab-frame vz = grid vz + frame_vz (vr, vphi does not change)
  logical :: track_frame = .true.
  double precision :: frame_vz = 0.0d0
  double precision :: frame_z = 0.0d0
  integer :: inlet_switches = 0

contains

  subroutine usr_init()
    call usr_params_read(par_files)

    usr_set_parameters => initglobaldata_usr
    usr_init_one_grid => initonegrid_usr
    usr_special_bc => specialbound_usr
    usr_aux_output => extra_var_output
    usr_add_aux_names => extra_var_names_output
    usr_process_adv_global => follow_cloud
    usr_write_analysis => cloud_history

    call set_coordinate_system("cylindrical_3D") 
    call hd_activate()
  end subroutine usr_init

  subroutine usr_params_read(files)
    use mod_global_parameters, only: unitpar
    character(len=*), intent(in) :: files(:)
    integer :: n

    namelist /usr_list/ chi, mach_wind, rad_cl, r_cl, z_cl, phi_cl, smooth_w, &
                        wind_everywhere, track_frame

    do n = 1, size(files)
       open(unitpar, file=trim(files(n)), status='old')
       read(unitpar, usr_list, end=111)
111    close(unitpar)
    end do
  end subroutine usr_params_read

  subroutine initglobaldata_usr()
    use mod_global_parameters

    rho_w = 1.0d0
   
   ! choose p so that the wind sound speed c_s = sqrt(gamma p / rho) = 1
    p_w = rho_w / eos%gamma
    v_w = mach_wind

   !This frame shift is only exact for ideal HD without source terms...wont work with gravity...
    if (track_frame .and. (hd_gravity .or. hd_radiative_cooling .or. &
         hd_thermal_conduction .or. hd_viscosity)) &
       call mpistop('track_frame needs ideal HD: no gravity/cooling/conduction/viscosity')

   !The frame state is not stored in the .dat files.
    if (track_frame .and. restart_from_file /= undefined) &
       call mpistop('track_frame: restart from a .dat file is not supported')

    if (mype == 0) then
       print *, '==== cloud_wind_2D ===='
       print *, ' chi (blob/wind density) = ', chi
       print *, ' wind Mach number = ', mach_wind
       print *, ' wind speed (code units) = ', v_w
       print *, ' gamma = ', eos%gamma
       print *, ' frame tracking = ', track_frame
       print *, ' t_cc = sqrt(chi_eff) R / v_wind = ', dsqrt(max(chi, 1.0d0/chi)) * rad_cl / v_w
       if (chi >= 1.0d0) then
          print *, ' regime: CLOUD CRUSHING (chi > 1)'
          print *, ' t_drag ~ chi R / v_wind = ', chi * rad_cl / v_w
       else
          print *, ' regime: BUBBLE DRAG (chi < 1)'
          print *, ' t_drag ~ 0.45 R / v_wind = ', 0.45d0 * rad_cl / v_w
       end if
       print *, '===='
    end if
  end subroutine initglobaldata_usr


  ! Initial condition: fill ALL cells, including ghost cells in primitive form, then convert to conservative variables.
  subroutine initonegrid_usr(ixI^L, ixO^L, w, x)
    use mod_global_parameters
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S, 1:ndim)
    double precision, intent(inout) :: w(ixI^S, 1:nw)

    double precision :: r(ixI^S), blob(ixI^S)

    !Distance from blob center
    r(ixI^S) = dsqrt((x(ixI^S,1) - r_cl)**2 + (x(ixI^S,2) - z_cl)**2)

    !smooth 'inside' function: 1 in the blob, 0 outside
    blob(ixI^S) = 0.5d0 * (1.0d0 - dtanh((r(ixI^S) - rad_cl) / smooth_w))

    !density: wind value outside, chi * wind value inside
    w(ixI^S, rho_)   = rho_w * (1.0d0 + (chi - 1.0d0) * blob(ixI^S))
    
    !velocity: blob at rest, wind moves in +z
    w(ixI^S, mom(1)) = 0.0d0
    w(ixI^S, mom(2)) = v_w * (1.0d0 - blob(ixI^S))
    w(ixI^S, mom(3)) = 0.0d0
    
    !Pressure: uniform (pressure balance)
    w(ixI^S, p_) = p_w
    
    !Tracer: 1 in blob material, 0 in wind material
    if (hd_n_tracer > 0) w(ixI^S, tracer(1)) = w(ixI^S, rho_) * blob(ixI^S)

    call eos%to_conserved(ixI^L, ixI^L, w, x)
  end subroutine initonegrid_usr

    !-----------------------
  ! Special boundary: the lower z boundary (iB = 3) is a fixed wind inflow.
  subroutine specialbound_usr(qdt, qt, ixI^L, ixO^L, iB, w, x)
    use mod_global_parameters
    integer, intent(in)             :: ixI^L, ixO^L, iB
    double precision, intent(in)    :: qdt, qt, x(ixI^S, 1:ndim)
    double precision, intent(inout) :: w(ixI^S, 1:nw)

    integer :: iz, iz_inside
    double precision :: v_rel
    logical :: is_inlet

    if (iB /= 3 .and. iB /= 4) &
       call mpistop('Only the axial faces should use special boundaries')

    v_rel = v_w - frame_vz
    is_inlet = (iB == 3 .and. v_rel >= 0.d0) .or. &
               (iB == 4 .and. v_rel < 0.d0)

    if (is_inlet) then
       w(ixO^S, rho_) = rho_w
       w(ixO^S, mom(1)) = 0.d0
       w(ixO^S, mom(2)) = v_rel
       w(ixO^S, mom(3)) = 0.d0
       w(ixO^S, p_) = p_w
       if (hd_n_tracer > 0) w(ixO^S, tracer(1)) = 0.d0
       call eos%to_conserved(ixI^L, ixO^L, w, x)
    else
       iz_inside = merge(ixOmax2+1, ixOmin2-1, iB == 3)
       do iz = ixOmin2, ixOmax2
          w(ixOmin1:ixOmax1, iz, ixOmin3:ixOmax3, :) = &
               w(ixOmin1:ixOmax1, iz_inside, ixOmin3:ixOmax3, :)
       end do
    end if
 end subroutine specialbound_usr

  !Extra output variables for ParaView:
  !T = p / rho (temperature in code units)
  !rhotr = rho * tracer (blob marker)
  !logrho = log10(rho)
  !v2_lab = v2 + frame_vz (lab frame)
  !y_lab = y + frame_y (lab frame)
  subroutine extra_var_output(ixI^L, ixO^L, w, x, normconv)
    use mod_global_parameters
    use mod_physics
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S, 1:ndim)
    double precision :: w(ixI^S, nw+nwauxio)
    double precision :: normconv(0:nw+nwauxio)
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

   !Lab frame values (w is conserved here, so v2 = m2/rho) 
    w(ixO^S, nw+4) = w(ixO^S, mom(2)) / w(ixO^S, rho_) + frame_vz
    w(ixO^S, nw+5) = x(ixO^S, 2) + frame_z

  end subroutine extra_var_output

  subroutine extra_var_names_output(varnames)
    character(len=*) :: varnames
    varnames = 'T rhotr logrho v2_lab z_lab'
  end subroutine extra_var_names_output


  ! Tracer-weighted integrals over all leaf cells (all MPI processes).
  ! w(tracer) is advected like a density, and it is proportional to the cloud gas mass, so it is the weight. 
  ! dvolume is the true cell volume (includes factor r in cylindrical coords), so this is correct for Cartesian and axisymmetric runs.
  ! sums(1) = total weight | sums(2) = weight * v1 | sums(3) = weight * v2 (grid frame) | sums(4) = weight * v3 | sums(5) = weight * x1 | sums(6) = weight * x2 (grid frame) | sums(7) = weight * x3
  !In cylindrical_3D: 1 = r, 2 = z, 3 = phi. The mean v_r and mean r are not 0.

  subroutine cloud_moments(sums)
    use mod_global_parameters
    double precision, intent(out) :: sums(7)
    integer :: iigrid, igrid, ierr
    double precision :: local(7)
    double precision :: q(ixG^T), rho(ixG^T)

    local = 0.0d0
    do iigrid = 1, igridstail
       igrid = igrids(iigrid)
       rho(ixM^T) = ps(igrid)%w(ixM^T, rho_)
       ! Weight = clipped tracer * cell volume. Do not clip the evolved tracer.
       q(ixM^T) = max(0.0d0, ps(igrid)%w(ixM^T, tracer(1))) * ps(igrid)%dvolume(ixM^T)
       local(1) = local(1) + sum(q(ixM^T))
       local(2) = local(2) + sum(q(ixM^T)*ps(igrid)%w(ixM^T, mom(1))/rho(ixM^T))
       local(3) = local(3) + sum(q(ixM^T)*ps(igrid)%w(ixM^T, mom(2))/rho(ixM^T))
       local(4) = local(4) + sum(q(ixM^T)*ps(igrid)%w(ixM^T, mom(2))/rho(ixM^T))
       local(5) = local(5) + sum(q(ixM^T)*ps(igrid)%x(ixM^T, 1))
       local(6) = local(6) + sum(q(ixM^T)*ps(igrid)%x(ixM^T, 2))
       local(7) = local(7) + sum(q(ixM^T)*ps(igrid)%x(ixM^T, 2))
    end do
    call MPI_ALLREDUCE(local, sums, 7, MPI_DOUBLE_PRECISION, MPI_SUM, icomm, ierr)
  end subroutine cloud_moments

  !ss
  !Runs after each full time step. Boosts all gas (ghost cells included) by -dv in z, so the mean cloud velocity in the grid frame becomes 0.
  !The density, tracer and thermal pressure do not change.

  subroutine follow_cloud(iit, qt)
    use mod_global_parameters
    use mod_ghostcells_update, only: getbc
    integer, intent(in) :: iit
    double precision, intent(in) :: qt
    integer :: iigrid, igrid
    double precision :: sums(7), dv, target_vz

    !The step that just ended used the old frame velocity.
    frame_z = frame_z + frame_vz*dt
    if (.not. track_frame) return

    call cloud_moments(sums)
    if (sums(1) <= smalldouble) &
       call mpistop('track_frame: no cloud material is left in the box')
    dv = sums(3)/sums(1)
    target_vz = frame_vz + dv

   !Print when relative wind switches
    if ((v_w - frame_vz >= 0.0d0) .neqv. (v_w - target_vz >= 0.0d0)) then
       inlet_switches = inlet_switches + 1
       if (mype == 0) print *, 'Relative wind reversed: inlet switched at t =', qt + dt
    end if

    do iigrid = 1, igridstail
       igrid = igrids(iigrid)
       !Use the old momentum for the energy update
       ps(igrid)%w(ixG^T, e_) = ps(igrid)%w(ixG^T, e_) &
            - dv*ps(igrid)%w(ixG^T, mom(2)) + 0.5d0*ps(igrid)%w(ixG^T, rho_)*dv**2
       ps(igrid)%w(ixG^T, mom(2)) = ps(igrid)%w(ixG^T, mom(2)) &
            - ps(igrid)%w(ixG^T, rho_)*dv
    end do
    frame_vz = target_vz

    !Update the ghost cells (new inflow speed) before the next dt and regrid.
    call getbc(qt + dt, dt, ps, iwstart, nwgc)
  end subroutine follow_cloud


  !Writes one row each dtsave_custom to history.csv
  subroutine cloud_history()
    use mod_global_parameters
    double precision       :: sums(7), mean(6)
    character(len=std_len) :: filename
    logical, save          :: first_call = .true.

    call cloud_moments(sums)
    mean = 0.0d0
    if (sums(1) > smalldouble) mean = sums(2:7)/sums(1)

    if (mype == 0) then
       filename = trim(base_filename)//'history.csv'
       if (first_call) then
          open(unitanalysis, file=trim(filename), status='replace')
          write(unitanalysis,'(a)') 'time,cloud_weight,vr_grid,vz_grid,vphi_grid,r_grid,z_grid,phi_grid,'// &
               'frame_vz,frame_z,vz_lab,z_lab,inlet_switches'
       else
          open(unitanalysis, file=trim(filename), status='old', position='append')
       end if
       write(unitanalysis,'(es24.16,10(",",es24.16))') global_time, sums(1), mean, &
            frame_vz, frame_z, mean(2) + frame_vz, mean(5) + frame_z, dble(inlet_switches)
       close(unitanalysis)
    end if
    first_call = .false.
  end subroutine cloud_history

end module mod_usr
