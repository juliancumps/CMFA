!Physics : 2D axisymmetric HD (r, z) + Euler equations  + 1 passive tracer that marks the blob material

!Geometry: cylindrical_2D. x1 = r (distance from the axis), x2 = z (wind direction)

!Problem : A spherical blob (radius R_cl = 1) with density chi * rho_wind sits on the axis at (r,z) = (0,0). 
!          It is in pressure balance with a uniform wind that blows from the +z direction (x2) at mach 0.8.
!          This is the chi<1 case from the paper called 'bubble drag'. 
!          Paper: Ghosh, Dutta & Sharma (2024), MNRAS 531, 3445, Sect. 3.2.2. 
!          The paper uses 3D Cartesian coordinates. In this simulation we use 2D axisymmetric.

!Units: dimensionless. Length unit = R_cl, density unit = rho_wind, velocity unit = c_s,wind. So time unit = R_cl / c_s,wind.
!Names: some names in the code use x/y. In this geometry, x = r and y = z (for example x_cl, y_cl, frame_vy, frame_y, vy_grid, y_lab)
!       This is because this code was originally written for Cartesian 2D (x,y) and then modified for cylindrical_2D (r,z). 
!       The names were not changed to avoid confusion with the original code.

!TRACER  : AMRVAC advects w(tracer) as a density (flux = v * w(tracer)) and does not
!           change it in the primitive <-> conserved conversion. So we store
!           w(tracer) = rho * C, with C = 1 in blob material and C = 0 in wind material.
!           To get C, divide by rho. C= trp1/rho 


module mod_usr
  use mod_hd
  use mod_eos, only: eos
  implicit none

  !user parameters (read from &usr_list) 
  double precision :: chi = 10.0d0               ! blob density / wind density
  double precision :: mach_wind = 1.2d0          ! wind speed / wind sound speed
  double precision :: r_cl = 1.0d0               ! blob radius
  double precision :: x_cl = 0.0d0               ! blob center, r (keep 0: so the blob stays on axis)
  double precision :: y_cl = 0.0d0               ! blob center, z
  double precision :: smooth_w = 0.05d0          ! width of the tanh blob edge
  logical :: wind_everywhere = .true.            ! .true.  : wind fills the box at t=0 (as in the paper)
                                                 ! .false. : gas at rest at t = 0, wind enters at the inlet

  ! Derived values (set in initglobaldata_usr)
  double precision :: rho_w, p_w, v_w

  !FRAME TRACKING...
  !   Follows the blob with a Galilean boost. 
  !   The grid frame moves in +z at frame_vy relative to the lab frame.  
  !   frame_y is the distance that the grid frame moved since t = 0. 
  !   Lab-frame v_z = grid-frame v_z + frame_vy. v_r does not change.

  logical :: track_frame = .true.
  double precision :: frame_vy = 0.0d0
  double precision :: frame_y = 0.0d0
  integer :: inlet_switches = 0           !number of times the inlet moved to the other z face (when bubble moves faster than the wind)

contains

  subroutine usr_init()
    call usr_params_read(par_files)

    usr_set_parameters => initglobaldata_usr          !Derived values and setup summary
    usr_init_one_grid => initonegrid_usr              !Initial conditions
    usr_special_bc => specialbound_usr                !z boundaries (inlet/outflow)
    usr_aux_output => extra_var_output                !Extra vars in the .vtu files
    usr_add_aux_names => extra_var_names_output       !Names of the extra vars 
    usr_process_adv_global => follow_cloud            !Frame boost after each time step 
    usr_write_analysis => cloud_history               !history.csv write out

    call set_coordinate_system("cylindrical_2D") ! x1 = r (cylinder radius), x2 = z (wind direction)
    call hd_activate()
  end subroutine usr_init

! read &usr_list the .par files. If no &usr_list skip it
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
   ! c_s = 1, so the wind speed in code units is equal to the Mach number
    v_w = mach_wind

   !This frame shift is only exact for ideal HD without source terms...wont work with gravity...
   !We did not test other physics, so the run stops if other physics is on...
    if (track_frame .and. (hd_gravity .or. hd_radiative_cooling .or. &
         hd_thermal_conduction .or. hd_viscosity)) &
       call mpistop('track_frame needs ideal HD: no gravity/cooling/conduction/viscosity')


   !The frame state (frame_vy and frame_y) is not stored in the .dat files
   !A restart would lose the frame state.
    if (track_frame .and. restart_from_file /= undefined) &
       call mpistop('track_frame: restart from a .dat file is not supported')


   ! t_cc = sqrt(chi_eff) R / v_wind, with chi_eff = max(chi, 1/chi) (Sect. 3.2.2 of Ghosh paper)
   ! Cloud:    t_drag ~ chi R / v_wind
   ! Bubble:   t_drag = C_vam R / v_wind, with C_vam = 0.45 for a sphere (Sect. 4.2.2of Ghosh paper)
    if (mype == 0) then
       print *, '==== cloud_wind_2D ===='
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
       print *, '===='
    end if
  end subroutine initglobaldata_usr


  ! Initial condition: fill ALL cells, ghost cells included (ixI), with primitive variables
  ! then convert them to conserved vars
  subroutine initonegrid_usr(ixI^L, ixO^L, w, x)
    use mod_global_parameters
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S, 1:ndim)
    double precision, intent(inout) :: w(ixI^S, 1:nw)

    double precision :: r(ixI^S), blob(ixI^S)

    !Distance from blob center in the (r,z) plane
    !This r is local. not the same as the cylinder radius, x1
    r(ixI^S) = dsqrt((x(ixI^S,1) - x_cl)**2 + (x(ixI^S,2) - y_cl)**2)

    !smooth 'inside' function: 1 in the blob, 0 outside
    blob(ixI^S) = 0.5d0 * (1.0d0 - dtanh((r(ixI^S) - r_cl) / smooth_w))

    !density: wind value outside, chi * wind value inside
    w(ixI^S, rho_)   = rho_w * (1.0d0 + (chi - 1.0d0) * blob(ixI^S))
    
    !velocity: v_r=0   the blob is at rest and the wind moves in +z
    !At t=0, frame_vy=0, so these are also the lab frame values
    w(ixI^S, mom(1)) = 0.0d0
    if (wind_everywhere) then
       w(ixI^S, mom(2)) = v_w * (1.0d0 - blob(ixI^S))
    else
       w(ixI^S, mom(2)) = 0.0d0
    end if

    !Pressure is uniform (pressure balance)
    w(ixI^S, p_) = p_w
    if (hd_n_tracer > 0) w(ixI^S, tracer(1)) = w(ixI^S, rho_) * blob(ixI^S) !(tracer) = rho * C, with C = blob (see the tracer note at the top).

    call eos%to_conserved(ixI^L, ixI^L, w, x)
  end subroutine initonegrid_usr

   !Special z boundaries (iB = 3: lower z face, iB = 4: upper z face).
   !  In the grid frame, the wind speed is v_w - frame_vy. If this is >= 0, the wind enters
   !  at the lower z face. If it is < 0, the wind enters at the upper z face. Inflow swap..
   !The other z face is an outflow: it copies the nearest interior row into the ghost rows,
   !which is the same as 'cont'. 
   !  With track_frame = .false., frame_vy = 0, so the inlet is always the lower z face.

  subroutine specialbound_usr(qdt, qt, ixI^L, ixO^L, iB, w, x)
    use mod_global_parameters
    integer, intent(in) :: ixI^L, ixO^L, iB
    double precision, intent(in) :: qdt, qt, x(ixI^S, 1:ndim)
    double precision, intent(inout) :: w(ixI^S, 1:nw)
    integer :: iy, iy_in
    logical :: is_inlet


   ! Only the z boundaries are 'special' in amrvac.par
    if (iB /= 3 .and. iB /= 4) &
       call mpistop('specialbound_usr: only the y boundaries are special')

    is_inlet = (iB == 3 .and. v_w - frame_vy >= 0.0d0) .or. &
               (iB == 4 .and. v_w - frame_vy <  0.0d0)

    if (is_inlet) then
       !Inlet: set the wind state (primitive) in ghost cells
       !then convert only these cells to conserved variables.
       w(ixO^S, rho_) = rho_w
       w(ixO^S, mom(1)) = 0.0d0
       w(ixO^S, mom(2)) = v_w - frame_vy
       w(ixO^S, p_) = p_w
       if (hd_n_tracer > 0) w(ixO^S, tracer(1)) = 0.0d0
       call eos%to_conserved(ixI^L, ixO^L, w, x)
    else
       !Outflow: iy_in is the first interior row next to ghost cells
       !(above them for iB = 3, below them for iB = 4)
       !Copy all conserved variables from this row into each ghost row
       iy_in = merge(ixOmax2+1, ixOmin2-1, iB == 3)
       do iy = ixOmin2, ixOmax2
          w(ixOmin1:ixOmax1, iy, 1:nw) = w(ixOmin1:ixOmax1, iy_in, 1:nw)
       end do
    end if
  end subroutine specialbound_usr

  !Extra output variables for ParaView. nwauxio=5 in amrvac.par
  !T           = p / rho (temp in code units)
  !rhotr       = rho * w(tracer)
  !logrho      = log10(rho)
  !v2_lab      = v_z + frame_vy (lab-frame v_z)
  !y_lab       = z + frame_y (lab-frame z)
  subroutine extra_var_output(ixI^L, ixO^L, w, x, normconv)
    use mod_global_parameters
    use mod_physics
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S, 1:ndim)
    double precision :: w(ixI^S, nw+nwauxio)
    double precision :: normconv(0:nw+nwauxio)
    double precision :: wlocal(ixI^S, 1:nw), pth(ixI^S)
   !Copy of the nw state variables for phys_get_pthermal
    wlocal(ixI^S, 1:nw) = w(ixI^S, 1:nw)
    call phys_get_pthermal(wlocal, x, ixI^L, ixO^L, pth)
    w(ixO^S, nw+1) = pth(ixO^S) / w(ixO^S, rho_)
    if (hd_n_tracer > 0) then
       w(ixO^S, nw+2) = w(ixO^S, rho_) * w(ixO^S, tracer(1))
    else
       w(ixO^S, nw+2) = 0.0d0
    end if
    w(ixO^S, nw+3) = dlog10(w(ixO^S, rho_))

   !Lab frame values (w is conserved here, so v_z= m2/rho) 
    w(ixO^S, nw+4) = w(ixO^S, mom(2)) / w(ixO^S, rho_) + frame_vy
    w(ixO^S, nw+5) = x(ixO^S, 2) + frame_y

  end subroutine extra_var_output

  !names of extra variables, in the same order as nw+1 ... nw+5 above
  subroutine extra_var_names_output(varnames)
    character(len=*) :: varnames
    varnames = 'T rhotr logrho v2_lab y_lab'
  end subroutine extra_var_names_output


  ! Tracer-weighted sums over all leaf cells (all MPI processes).
  ! w(tracer) = rho * C is the blob mass density, so weight = blob mass in the cell.
  ! This is the weight rho * C * dV of eq. (13) in the paper.
  ! dvolume is the cell volume. In cylindrical_2D it is r dr dz (no factor 2 pi), so
  ! sums(1) = blob mass / (2 pi). The 2 pi cancels in the means. In Cartesian it is dx dy.
  ! sums(1) = total weight | sums(2) = weight * v_r | sums(3) = weight * v_z (grid frame)
  ! sums(4) = weight * r   | sums(5) = weight * z (grid frame)
  ! The mean r is > 0, because r >= 0. The mean v_r is not 0 when the blob expands or contracts.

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
       !weight = tracer clipped at 0, times the cell volume.
       !clip is only in this sum. The evolved tracer does not change.
       q(ixM^T) = max(0.0d0, ps(igrid)%w(ixM^T, tracer(1))) * ps(igrid)%dvolume(ixM^T)
       local(1) = local(1) + sum(q(ixM^T))
       local(2) = local(2) + sum(q(ixM^T)*ps(igrid)%w(ixM^T, mom(1))/rho(ixM^T))
       local(3) = local(3) + sum(q(ixM^T)*ps(igrid)%w(ixM^T, mom(2))/rho(ixM^T))
       local(4) = local(4) + sum(q(ixM^T)*ps(igrid)%x(ixM^T, 1))
       local(5) = local(5) + sum(q(ixM^T)*ps(igrid)%x(ixM^T, 2))
    end do
    !add the sums of all MPI processes...each process gets the total
    call MPI_ALLREDUCE(local, sums, 5, MPI_DOUBLE_PRECISION, MPI_SUM, icomm, ierr)
  end subroutine cloud_moments

  !os
  !Called after each full time step (usr_process_adv_global). AMRVAC calls it before it
  !adds dt to global_time, so qt is the time at the start of the step and qt + dt is the time now.
  !Boosts all gas (ghost cells included) by -dv in z, so that the tracer-weighted mean v_z
  !in the grid frame becomes 0. The density, tracer and thermal pressure dont change.

  subroutine follow_cloud(iit, qt)
    use mod_global_parameters
    use mod_ghostcells_update, only: getbc
    integer, intent(in) :: iit
    double precision, intent(in) :: qt
    integer :: iigrid, igrid
    double precision :: sums(5), dv, target_vy

    !the step that just ended used the old frame velocity
    frame_y = frame_y + frame_vy*dt
    if (.not. track_frame) return

    call cloud_moments(sums)
    if (sums(1) <= smalldouble) &
       call mpistop('track_frame: no cloud material is left in the box')
   ! dv = tracer weighted mean v_z in the grid frame
    dv = sums(3)/sums(1)
    target_vy = frame_vy + dv

   !Count/Print when the relative wind changes sign (v_w - frame_vy)
   !the inlet moves to the other z face
    if ((v_w - frame_vy >= 0.0d0) .neqv. (v_w - target_vy >= 0.0d0)) then
       inlet_switches = inlet_switches + 1
       if (mype == 0) print *, 'Relative wind reversed: inlet switched at t =', qt + dt
    end if

    do iigrid = 1, igridstail
       igrid = igrids(iigrid)
            !Galilean boost: m_z -> m_z - rho*dv, e -> e - dv*m_z + 0.5*rho*dv**2.
            !Use old momentum for the energy update, so internal energy doesnt change
       ps(igrid)%w(ixG^T, e_) = ps(igrid)%w(ixG^T, e_) &
            - dv*ps(igrid)%w(ixG^T, mom(2)) + 0.5d0*ps(igrid)%w(ixG^T, rho_)*dv**2
       ps(igrid)%w(ixG^T, mom(2)) = ps(igrid)%w(ixG^T, mom(2)) &
            - ps(igrid)%w(ixG^T, rho_)*dv
    end do
    frame_vy = target_vy

    !Update the ghost cells (new inflow speed) before the regrid and the next time step.
    call getbc(qt + dt, dt, ps, iwstart, nwgc)
  end subroutine follow_cloud


  !Writes one row each dtsave_custom to history.csv
  !A new run overwrites the old file.
  ! Columns: time | cloud_weight = sums(1) | mean v_r, v_z, r, z in the grid frame 
  ! | frame_vy | frame_y | lab-frame mean v_z and z | inlet_switches
  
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
