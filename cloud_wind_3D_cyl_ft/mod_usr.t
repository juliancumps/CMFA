!Physics : 3D cylindrical (r, z, phi); 
!Geometry: cylindrical_3D


module mod_usr
  use mod_hd
  use mod_eos, only: eos
  implicit none

  ! user parameters (read from &usr_list) 
  double precision :: chi = 10.0d0  ! blob density / wind density
  double precision :: mach_wind = 1.2d0   ! wind speed / wind sound speed
  double precision :: r_cl = 1.0d0   ! blob radius
  double precision :: x_cl = 0.0d0   ! blob center, r... keep this 0 so that the cloud is centered on the axis
  double precision :: y_cl = 0.0d0   ! blob center, z
  double precision :: smooth_w = 0.05d0  ! width of the tanh blob edge
  logical :: wind_everywhere = .true. ! .true. : wind fills the box at t=0 (as in the paper)

  ! Derived values 
  double precision :: rho_w, p_w, v_w

  ! Frame tracking 
  ! The grid moves in +z at frame_vy (lab frame). frame_y is the distance the
  ! grid moved in z. Lab-frame v_z = grid v_z + frame_vy (v_r and v_phi do not change)
  logical :: track_frame = .true.
  double precision :: frame_vy = 0.0d0
  double precision :: frame_y = 0.0d0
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

    call set_coordinate_system("cylindrical_3D") ! x1 = r (cylinder radius), x2 = z (wind direction), x3 = phi   
    call hd_activate()
  end subroutine usr_init

  subroutine usr_params_read(files)
    use mod_global_parameters, only: unitpar
    character(len=*), intent(in) :: files(:)
    integer :: n

    namelist /usr_list/ chi, mach_wind, r_cl, x_cl, y_cl, smooth_w, &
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

   !This frame shift is only exact for ideal HD without source terms...i dont think it will work with gravity...
    if (track_frame .and. (hd_gravity .or. hd_radiative_cooling .or. &
         hd_thermal_conduction .or. hd_viscosity)) &
       call mpistop('track_frame needs ideal HD: no gravity/cooling/conduction/viscosity')

   !The frame state is not stored in the .dat files.
    if (track_frame .and. restart_from_file /= undefined) &
       call mpistop('track_frame: restart from a .dat file is not supported')

    if (mype == 0) then
       print *, '==== cloud_wind_3D (cylindrical r, z, phi) ===='   
       print *, ' chi (blob/wind density) = ', chi
       print *, ' wind Mach number = ', mach_wind
       print *, ' wind speed (code units) = ', v_w
       print *, ' gamma = ', eos%gamma
       print *, ' frame tracking = ', track_frame
       print *, ' t_cc = sqrt(chi_eff) R / v_wind = ', dsqrt(max(chi, 1.0d0/chi)) * r_cl / v_w
       if (chi >= 1.0d0) then
          print *, ' regime: CLOUD CRUSHING (chi > 1)'
          print *, ' t_drag ~ chi R / v_wind = ', chi * r_cl / v_w
       else
          print *, ' regime: BUBBLE DRAG (chi < 1)'
          print *, ' t_drag ~ 0.45 R / v_wind = ', 0.45d0 * r_cl / v_w
       end if
       print *, '====   ===='
    end if
  end subroutine initglobaldata_usr


  ! Initial condition: fill ALL cells, including ghost cells in primitive form, then convert to conservative variables.
  subroutine initonegrid_usr(ixI^L, ixO^L, w, x)
    use mod_global_parameters
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S, 1:ndim)
    double precision, intent(inout) :: w(ixI^S, 1:nw)

    double precision :: r(ixI^S), blob(ixI^S)

    !Distance from blob center in (r, z) plane
    r(ixI^S) = dsqrt((x(ixI^S,1) - x_cl)**2 + (x(ixI^S,2) - y_cl)**2)

    !smooth 'inside' function: 1 in the blob, 0 outside
    blob(ixI^S) = 0.5d0 * (1.0d0 - dtanh((r(ixI^S) - r_cl) / smooth_w))

    !density: wind value outside, chi * wind value inside
    w(ixI^S, rho_)   = rho_w * (1.0d0 + (chi - 1.0d0) * blob(ixI^S))
    
    !velocity: blob at rest, wind moves in +z
    w(ixI^S, mom(1)) = 0.0d0
    w(ixI^S, mom(3)) = 0.0d0   !now for 3D. v_phi = 0 (no rotation). In 2D there was no mom(3)
    if (wind_everywhere) then
       w(ixI^S, mom(2)) = v_w * (1.0d0 - blob(ixI^S))
    else
       w(ixI^S, mom(2)) = 0.0d0
    end if
    !Pressure: uniform (pressure balance)
    w(ixI^S, p_) = p_w
    !Tracer: updated to match Orans code
    if (hd_n_tracer > 0) w(ixI^S, tracer(1)) = w(ixI^S, rho_) * blob(ixI^S)

    call eos%to_conserved(ixI^L, ixI^L, w, x)
  end subroutine initonegrid_usr



  !Special z boundaries. The relative wind (v_w - frame_vy) enters at the lower z face if it is >= 0, and at the upper z face if it is < 0.
  !The other z face is an outflow: it copies the nearest interior row, which is the same as 'cont'. With track_frame = .false., frame_vy = 0.
  subroutine specialbound_usr(qdt, qt, ixI^L, ixO^L, iB, w, x)
    use mod_global_parameters
    integer, intent(in) :: ixI^L, ixO^L, iB
    double precision, intent(in) :: qdt, qt, x(ixI^S, 1:ndim)
    double precision, intent(inout) :: w(ixI^S, 1:nw)
    integer :: iy, iy_in
    logical :: is_inlet

    if (iB /= 3 .and. iB /= 4)&
       call mpistop('specialbound_usr: only the z boundaries are special')

    is_inlet = (iB == 3 .and. v_w - frame_vy >= 0.0d0) .or. &
               (iB == 4 .and. v_w - frame_vy <  0.0d0)

    if (is_inlet) then
       w(ixO^S, rho_) = rho_w
       w(ixO^S, mom(1)) = 0.0d0
       w(ixO^S, mom(2)) = v_w - frame_vy
       w(ixO^S, mom(3)) = 0.0d0   !now for 3d. inflow has v_phi = 0
       w(ixO^S, p_) = p_w
       if (hd_n_tracer > 0) w(ixO^S, tracer(1)) = 0.0d0
       call eos%to_conserved(ixI^L, ixO^L, w, x)
    else
       iy_in = merge(ixOmax2+1, ixOmin2-1, iB == 3)
       do iy = ixOmin2, ixOmax2
          w(ixOmin1:ixOmax1, iy, ixOmin3:ixOmax3, 1:nw) = w(ixOmin1:ixOmax1, iy_in, ixOmin3:ixOmax3, 1:nw)   !for 3d now. added phi index range ixOmin3:ixOmax3
       end do
    end if
  end subroutine specialbound_usr

  !Extra output variables for ParaView:
  !T = p / rho (temperature in code units)
  !rhotr = rho * tracer (blob marker)
  !logrho = log10(rho)
  !y_lab = z + frame_y (lab-frame z position)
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
    w(ixO^S, nw+4) = w(ixO^S, mom(2)) / w(ixO^S, rho_) + frame_vy
    w(ixO^S, nw+5) = x(ixO^S, 2) + frame_y

  end subroutine extra_var_output

  subroutine extra_var_names_output(varnames)
    character(len=*) :: varnames
    varnames = 'T rhotr logrho v2_lab y_lab'
  end subroutine extra_var_names_output


  subroutine cloud_moments(sums)
    use mod_global_parameters
    double precision, intent(out) :: sums(5)
    integer :: iigrid, igrid, ierr
    double precision :: local(5)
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
       local(4) = local(4) + sum(q(ixM^T)*ps(igrid)%x(ixM^T, 1))
       local(5) = local(5) + sum(q(ixM^T)*ps(igrid)%x(ixM^T, 2))
    end do
    call MPI_ALLREDUCE(local, sums, 5, MPI_DOUBLE_PRECISION, MPI_SUM, icomm, ierr)
  end subroutine cloud_moments

  
  !Runs after each full time step. Boosts all gas (ghost cells included) by -dv in z, so the mean cloud velocity in the grid frame becomes 0.
  !The density, tracer and thermal pressure do not change.

  subroutine follow_cloud(iit, qt)
    use mod_global_parameters
    use mod_ghostcells_update, only: getbc
    integer, intent(in) :: iit
    double precision, intent(in) :: qt
    integer :: iigrid, igrid
    double precision :: sums(5), dv, target_vy

    !The step that just ended used the old frame velocity.
    frame_y = frame_y + frame_vy*dt
    if (.not. track_frame) return

    call cloud_moments(sums)
    if (sums(1) <= smalldouble) &
       call mpistop('track_frame: no cloud material is left in the box')
    dv = sums(3)/sums(1)
    target_vy = frame_vy + dv

   !Print when relative wind switches
    if ((v_w - frame_vy >= 0.0d0) .neqv. (v_w - target_vy >= 0.0d0)) then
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
    frame_vy = target_vy

    !Update the ghost cells (new inflow speed) before the next dt and regrid.
    call getbc(qt + dt, dt, ps, iwstart, nwgc)
  end subroutine follow_cloud


  !Writes one row each dtsave_custom to history.csv
  subroutine cloud_history()
    use mod_global_parameters
    double precision       :: sums(5), mean(4)
    character(len=std_len) :: filename
    logical, save          :: first_call = .true.

    call cloud_moments(sums)
    mean = 0.0d0
    if (sums(1) > smalldouble) mean = sums(2:5)/sums(1)

    if (mype == 0) then
       filename = trim(base_filename)//'history.csv'
       if (first_call) then
          open(unitanalysis, file=trim(filename), status='replace')
          write(unitanalysis,'(a)') 'time,cloud_weight,vx_grid,vy_grid,x_grid,y_grid,'// &
               'frame_vy,frame_y,vy_lab,y_lab,inlet_switches'
       else
          open(unitanalysis, file=trim(filename), status='old', position='append')
       end if
       write(unitanalysis,'(es24.16,10(",",es24.16))') global_time, sums(1), mean, &
            frame_vy, frame_y, mean(2) + frame_vy, mean(4) + frame_y, dble(inlet_switches)
       close(unitanalysis)
    end if
    first_call = .false.
  end subroutine cloud_history

end module mod_usr
