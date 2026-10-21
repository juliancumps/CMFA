module mod_usr
  use mod_hd
  use mod_eos, only: eos
  use mod_physics, only: phys_write_info

  implicit none

  ! Input densities/velocities are in code units; temperatures are in K.
  double precision :: rho_CGM, rho_ICM,v_bg
  double precision :: T_CGM, T_ICM
  double precision :: log_T_CGM, log_T_ICM
  double precision :: r0_CGM, sigma_r_CGM
  double precision :: mach_ICM, cs_ICM, p_ICM
  logical :: track_bubble = .true., check_boost = .false.
  logical :: frame_restored = .false.
  double precision :: frame_vy = 0.d0, frame_y = 0.d0
  double precision :: boost_pressure_error = 0.d0
  integer :: inlet_switches = 0
  integer, parameter :: tracking_npar = 19
contains

  ! Smooth weight: approximately 0 inside the CGM and 1 in the ICM.
  elemental function S_tanh(radius) result(val)
    double precision, intent(in) :: radius
    double precision :: val

    val = 0.5d0 * (1.d0 + tanh((radius-r0_CGM)/sigma_r_CGM))
  end function S_tanh

  ! r and z are the two Cartesian code coordinates, centered on (0,0).
  ! Return T in K for an initially isobaric FI gas of fixed composition.
  ! Use the same density profile as initonegrid_usr, so rho*T is constant.
  elemental function temperature_dist(r,z) result(val)
    double precision, intent(in) :: r, z
    double precision :: val, radius, weight, rho_local

    radius = sqrt(r**2 + z**2)
    weight = S_tanh(radius)
    rho_local = rho_CGM + (rho_ICM-rho_CGM)*weight
    val = T_ICM*rho_ICM/rho_local
  end function temperature_dist

  subroutine usr_init()
    call set_coordinate_system('Cartesian_2D')

    ! CGS normalization: 1 kpc, 1e-4 hydrogen nuclei/cm^3, 100 km/s.
    unit_length        = 3.085677581d21
    unit_numberdensity = 1.d-4
    unit_velocity      = 1.d7

    usr_set_parameters => set_parameters_usr
    usr_init_one_grid  => initonegrid_usr
    usr_aux_output     => concentration_output
    usr_add_aux_names  => concentration_name
    usr_special_bc => inflow_boundary
    usr_process_global => restore_frame_once
    usr_process_adv_global => follow_bubble
    usr_write_analysis => bubble_history

    call hd_activate()
    phys_write_info => write_tracking_info
  end subroutine usr_init

  subroutine set_parameters_usr()
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    integer :: n, ios
    double precision :: cs_CGM
    namelist /bubble_list/ rho_CGM, rho_ICM, T_CGM, T_ICM, v_bg
    namelist /tracking_list/ track_bubble, check_boost

    ! Default bulk parameters; the transition is isobaric in this version.
    ! For fixed composition, rho_code = n_H / unit_numberdensity.
    rho_CGM = 1.d0
    rho_ICM = 1.d1
    T_CGM = 2.d6
    T_ICM = 2.d5
    v_bg = 0.5378634042250847d0  ! 53.7863404225 km/s, originally Mach 0.8.
    r0_CGM      = 3.d1
    sigma_r_CGM = 1.d0

    do n = 1, size(par_files)
      open(unitpar, file=trim(par_files(n)), status='old')
      read(unitpar, nml=bubble_list, iostat=ios)
      if (ios > 0) call mpistop('Invalid bubble_list in parameter file')
      ! Each namelist search must start at the beginning of the file.
      rewind(unitpar)
      read(unitpar, nml=tracking_list, iostat=ios)
      close(unitpar)
      if (ios > 0) call mpistop('Invalid tracking_list in parameter file')
    end do

    if (ndim /= 2 .or. ndir /= 2) call mpistop('Use setup.pl -d=2 -v=2')
    if (.not. hd_energy) call mpistop('This example requires hd_energy=T')
    if (eos%eos_type /= 'FI') call mpistop('This example uses eos_type=FI')
    if (SI_unit) call mpistop('This example specifies CGS units; use SI_unit=F')
    if (hd_n_tracer /= 1 .or. nwauxio /= 1) &
         call mpistop('Use hd_n_tracer=1 and nwauxio=1')
    if (.not.all(ieee_is_finite((/rho_CGM,rho_ICM,T_CGM,T_ICM,v_bg/)))) &
         call mpistop('bubble_list inputs must be finite')
    if (min(rho_CGM,rho_ICM,r0_CGM,sigma_r_CGM) <= 0.d0) &
         call mpistop('Densities, CGM radius and transition width must be positive')
    if (min(T_CGM,T_ICM) <= 0.d0) call mpistop('Temperatures must be positive')
    ! Both endpoint temperatures can be kept only if their pressures agree.
    ! This version rejects inconsistent inputs instead of ignoring T_CGM.
    if (abs(rho_CGM*T_CGM-rho_ICM*T_ICM) > &
         1.d-10*max(rho_CGM*T_CGM,rho_ICM*T_ICM)) then
      call mpistop('Isobaric FI setup requires rho_CGM*T_CGM = rho_ICM*T_ICM')
    end if
    log_T_CGM = log10(T_CGM)
    log_T_ICM = log10(T_ICM)

    if (hd_gravity.or.hd_radiative_cooling.or.hd_thermal_conduction.or.hd_viscosity) &
         call mpistop('Frame tracking here requires source-free ideal HD')
    if (reset_time.or.reset_it) call mpistop('Keep reset_time/reset_it=F for tracking')

    ! Keep the input lab-frame speed; Mach is a derived diagnostic.
    cs_ICM = sqrt(eos%gamma * 10.d0**log_T_ICM / unit_temperature)
    cs_CGM = sqrt(eos%gamma * 10.d0**log_T_CGM / unit_temperature)
    mach_ICM = abs(v_bg)/cs_ICM
    p_ICM = rho_ICM*10.d0**log_T_ICM/unit_temperature

    if (mype == 0) then
      print *, 'CGM/ICM temperatures [K]: ', 10.d0**log_T_CGM, 10.d0**log_T_ICM
      print *, 'CGM/ICM densities [code]: ', rho_CGM, rho_ICM
      print *, 'CGM radius and tanh scale [kpc]: ', r0_CGM, sigma_r_CGM
      print *, 'Density/temwperature units [g cm^-3, K]: ', unit_density, unit_temperature
      print *, 'ICM Mach and lab-frame y velocity [code]: ', mach_ICM, v_bg
      ! Nominal initial bulk states, not averages over the transition layer.
      ! FI composition: unit_numberdensity counts hydrogen nuclei.
      write(*,'(a)') 'Initial bulk states (lab frame, away from interface):'
      write(*,'(a)') 'Region | rho[g/cm3] | nH[cm^-3] | T[K] | '// &
           'cs[km/s] | vy_lab[km/s] | Mach_lab'
      write(*,'(a6,6(1x,es14.6))') 'CGM', &
           rho_CGM*unit_density,rho_CGM*unit_numberdensity, &
           10.d0**log_T_CGM,cs_CGM*unit_velocity/1.d5,0.d0,0.d0
      write(*,'(a6,6(1x,es14.6))') 'ICM', &
           rho_ICM*unit_density,rho_ICM*unit_numberdensity, &
           10.d0**log_T_ICM,cs_ICM*unit_velocity/1.d5, &
           v_bg*unit_velocity/1.d5,mach_ICM
      print *, 'Follow original bubble material in y: ', track_bubble
      print *, 'C1=0 inside initially, C1=1 outside; track rho*(1-C1)'
    end if
  end subroutine set_parameters_usr

  subroutine initonegrid_usr(ixI^L,ixO^L,w,x)
    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)
    double precision :: weight(ixI^S), temp_K(ixI^S), Rfactor(ixI^S)

    w(ixO^S,1:nw) = 0.d0

    weight(ixO^S) = S_tanh(sqrt(x(ixO^S,1)**2 + x(ixO^S,2)**2))
    temp_K(ixO^S) = temperature_dist(x(ixO^S,1),x(ixO^S,2))

    ! Keep the density profile used in temperature_dist.
    w(ixO^S,rho_) = rho_CGM + (rho_ICM-rho_CGM)*weight(ixO^S)
    ! Primitive velocities: stationary CGM, moving ICM, smooth interface.
    w(ixO^S,mom(2)) = v_bg*weight(ixO^S)
    w(ixO^S,mom(1)) = 0.d0

    ! The EOS uses T_code = p_code/(rho_code*Rfactor).
    ! FI has Rfactor=1 with the composition absorbed in unit_temperature.
    ! Our temperature profile gives p_code = rho_ICM*T_ICM/unit_temperature.
    call eos%get_Rfactor(w,x,ixI^L,ixO^L,Rfactor)
    w(ixO^S,p_) = w(ixO^S,rho_)*Rfactor(ixO^S)*temp_K(ixO^S)/unit_temperature

    ! add one tracer
    where (x(ixO^S,1)**2 + x(ixO^S,2)**2 <= r0_CGM**2)
      w(ixO^S,tracer(1)) = 0.d0
    elsewhere
      w(ixO^S,tracer(1)) = w(ixO^S,rho_)*1.d0
    endwhere
    !Convert to conserved quantities
    call eos%to_conserved(ixI^L,ixO^L,w,x)
  end subroutine initonegrid_usr

  subroutine concentration_output(ixI^L,ixO^L,w,x,normconv)
    integer, intent(in)          :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S,1:ndim)
    double precision            :: w(ixI^S,nw+nwauxio)
    double precision            :: normconv(0:nw+nwauxio)

    w(ixO^S,nw+1) = w(ixO^S,tracer(1))/w(ixO^S,rho_)
    normconv(nw+1) = 1.d0
  end subroutine concentration_output

  subroutine concentration_name(varnames)
    character(len=*) :: varnames

    varnames = 'bubble_C1'
  end subroutine concentration_name


  ! One y face is the ICM inlet; the opposite y face is zero-gradient.
  ! The inlet switches only if the tracked bubble overtakes the wind.
  subroutine inflow_boundary(qdt,qt,ixI^L,ixO^L,iB,w,x)
    integer, intent(in) :: ixI^L, ixO^L, iB
    double precision, intent(in) :: qdt, qt, x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)
    integer :: iy, interior_y
    logical :: is_inlet

    if (iB/=3.and.iB/=4) call mpistop('Use special only on the y faces')
    is_inlet=(iB==3.and.v_bg-frame_vy>=0.d0).or. &
         (iB==4.and.v_bg-frame_vy<0.d0)
    if (is_inlet) then
      w(ixO^S,1:nw) = 0.d0
      w(ixO^S,rho_) = rho_ICM
      w(ixO^S,mom(2)) = v_bg-frame_vy
      w(ixO^S,p_) = p_ICM
      w(ixO^S,tracer(1)) = rho_ICM
      call eos%to_conserved(ixI^L,ixO^L,w,x)
    else
      interior_y=merge(ixOmax2+1,ixOmin2-1,iB==3)
      do iy=ixOmin2,ixOmax2
        w(ixOmin1:ixOmax1,iy,1:nw)=w(ixOmin1:ixOmax1,interior_y,1:nw)
      end do
    end if
  end subroutine inflow_boundary

  ! Integrate owned leaf interiors, with each AMR level's actual cell area.
  ! C1 marks ICM, so bubble mass density is rho-rho*C1.
  subroutine tracer_moments(total_sum)
    double precision, intent(out) :: total_sum(5)
    integer :: iigrid, igrid, er
    double precision :: local_sum(5), area
    double precision :: q(ixG^T), rho(ixG^T)

    local_sum = 0.d0
    do iigrid=1,igridstail
      igrid=igrids(iigrid)
      area=rnode(rpdx1_,igrid)*rnode(rpdx2_,igrid)
      rho(ixM^T)=ps(igrid)%w(ixM^T,rho_)
      ! Bound the diagnostic weights only; never clip the evolved scalar.
      q(ixM^T)=max(0.d0,min(rho(ixM^T),rho(ixM^T)-ps(igrid)%w(ixM^T,tracer(1))))
      local_sum(1)=local_sum(1)+area*sum(q(ixM^T))
      local_sum(2)=local_sum(2)+area*sum(q(ixM^T)*ps(igrid)%w(ixM^T,mom(1))/rho(ixM^T))
      local_sum(3)=local_sum(3)+area*sum(q(ixM^T)*ps(igrid)%w(ixM^T,mom(2))/rho(ixM^T))
      local_sum(4)=local_sum(4)+area*sum(q(ixM^T)*ps(igrid)%x(ixM^T,1))
      local_sum(5)=local_sum(5)+area*sum(q(ixM^T)*ps(igrid)%x(ixM^T,2))
    end do
    call MPI_ALLREDUCE(local_sum,total_sum,5,MPI_DOUBLE_PRECISION,MPI_SUM,icomm,er)
  end subroutine tracer_moments

  ! Update the translating frame after each complete fluid time step.
  subroutine follow_bubble(iit,qt)
    use mod_ghostcells_update, only: getbc
    integer, intent(in) :: iit
    double precision, intent(in) :: qt
    integer :: iigrid, igrid, er
    double precision :: sums(5), dv, target_vy, err_local, err_global
    double precision :: internal_before(ixG^T), internal_after(ixG^T)

    ! The completed step used the previous frame velocity.
    frame_y=frame_y+frame_vy*dt
    if (.not.track_bubble) return
    call tracer_moments(sums)
    if (sums(1)<=smalldouble) call mpistop('No bubble material remains to track')
    target_vy=frame_vy+sums(3)/sums(1)
    if ((v_bg-frame_vy>=0.d0).neqv.(v_bg-target_vy>=0.d0)) then
      inlet_switches=inlet_switches+1
      if (mype==0) print *, 'Relative wind reversed; y inlet switched at t=', qt+dt
    end if
    dv=target_vy-frame_vy
    err_local=0.d0
    do iigrid=1,igridstail
      igrid=igrids(iigrid)
      if (check_boost) then
        internal_before(ixM^T)=ps(igrid)%w(ixM^T,e_)-0.5d0* &
             (ps(igrid)%w(ixM^T,mom(1))**2+ps(igrid)%w(ixM^T,mom(2))**2) &
             /ps(igrid)%w(ixM^T,rho_)
      end if
      ! Use OLD momentum in the energy update. Density and scalar stay fixed.
      ps(igrid)%w(ixG^T,e_)=ps(igrid)%w(ixG^T,e_)-dv*ps(igrid)%w(ixG^T,mom(2)) &
           +0.5d0*ps(igrid)%w(ixG^T,rho_)*dv**2
      ps(igrid)%w(ixG^T,mom(2))=ps(igrid)%w(ixG^T,mom(2))-ps(igrid)%w(ixG^T,rho_)*dv
      if (check_boost) then
        internal_after(ixM^T)=ps(igrid)%w(ixM^T,e_)-0.5d0* &
             (ps(igrid)%w(ixM^T,mom(1))**2+ps(igrid)%w(ixM^T,mom(2))**2) &
             /ps(igrid)%w(ixM^T,rho_)
        err_local=max(err_local,maxval(abs(internal_after(ixM^T)-internal_before(ixM^T)) &
             /max(abs(internal_before(ixM^T)),smalldouble)))
      end if
    end do
    frame_vy=target_vy
    if (check_boost) then
      call MPI_ALLREDUCE(err_local,err_global,1,MPI_DOUBLE_PRECISION,MPI_MAX,icomm,er)
      boost_pressure_error=max(boost_pressure_error,err_global)
      if (err_global>1.d-10) call mpistop('Frame boost changed thermal pressure')
    end if
    ! Update reservoir and other ghost states before CFL estimation/regridding.
    call getbc(qt+dt,dt,ps,iwstart,nwgc)
  end subroutine follow_bubble

  subroutine tracking_metadata(values,names)
    double precision, intent(out) :: values(tracking_npar)
    character(len=name_len), intent(out) :: names(tracking_npar)
    names(1)='gamma';           values(1)=eos%gamma
    names(2)='frame_vy';        values(2)=frame_vy
    names(3)='frame_y';         values(3)=frame_y
    names(4)='track_bubble';    values(4)=merge(1.d0,0.d0,track_bubble)
    names(5)='length_unit';     values(5)=unit_length
    names(6)='density_unit';    values(6)=unit_density
    names(7)='velocity_unit';   values(7)=unit_velocity
    names(8)='rho_CGM';         values(8)=rho_CGM
    names(9)='rho_ICM';         values(9)=rho_ICM
    names(10)='log_T_CGM';      values(10)=log_T_CGM
    names(11)='log_T_ICM';      values(11)=log_T_ICM
    names(12)='r0_CGM';         values(12)=r0_CGM
    names(13)='sigma_r_CGM';    values(13)=sigma_r_CGM
    names(14)='mach_ICM';       values(14)=mach_ICM
    names(15)='wind_speed';     values(15)=v_bg
    names(16)='boost_p_error';  values(16)=boost_pressure_error
    names(17)='inlet_switches';values(17)=dble(inlet_switches)
    names(18)='He_abundance';   values(18)=eos%He_abundance
    names(19)='tracking_format';values(19)=1.d0
  end subroutine tracking_metadata

  ! Store frame state in each DAT header, so a restart is self-contained.
  subroutine write_tracking_info(fh)
    integer, intent(in) :: fh
    double precision :: values(tracking_npar)
    character(len=name_len) :: names(tracking_npar)
    integer :: st(MPI_STATUS_SIZE), er
    call tracking_metadata(values,names)
    call MPI_FILE_WRITE(fh,tracking_npar,1,MPI_INTEGER,st,er)
    call MPI_FILE_WRITE(fh,values,tracking_npar,MPI_DOUBLE_PRECISION,st,er)
    call MPI_FILE_WRITE(fh,names,tracking_npar*name_len,MPI_CHARACTER,st,er)
  end subroutine write_tracking_info

  subroutine bubble_history()
    double precision :: sums(5), means(4), relative_vy
    character(len=std_len) :: filename
    logical :: exists
    logical, save :: first_call=.true.

    call tracer_moments(sums)
    means=0.d0
    if (sums(1)>smalldouble) means=sums(2:5)/sums(1)
    ! The wind-normalized diagnostic is undefined for a zero-speed reservoir.
    ! Record zero in that case; absolute velocities are still written below.
    relative_vy=0.d0
    if (v_bg/=0.d0) relative_vy=(v_bg-frame_vy-means(2))/v_bg
    if (mype==0) then
      filename=trim(base_filename)//'_history.csv'
      inquire(file=trim(filename),exist=exists)
      if (.not.exists.or.(first_call.and.restart_from_file==undefined)) then
        open(unitanalysis,file=trim(filename),status='replace')
        write(unitanalysis,'(a)') &
             'time,bubble_mass,vx_grid,vy_grid,x_grid,y_grid,relative_vy,'// &
             'frame_vy,frame_y,vy_lab,y_lab,wind_vy_grid,'// &
             'max_boost_pressure_error,inlet_switches'
        close(unitanalysis)
      end if
      open(unitanalysis,file=trim(filename),status='old',position='append')
      write(unitanalysis,'(es24.16,13(",",es24.16))') &
           global_time,sums(1),means,relative_vy,frame_vy,frame_y,means(2)+frame_vy, &
           means(4)+frame_y,v_bg-frame_vy,boost_pressure_error,dble(inlet_switches)
      close(unitanalysis)
    end if
    first_call=.false.
  end subroutine bubble_history

  ! The framework restores the fluid; this restores the translating frame
  ! BEFORE it applies boundary conditions. No external sidecar is needed.
  subroutine restore_frame_once(iit,qt)
    integer, intent(in) :: iit
    double precision, intent(in) :: qt
    integer :: iu, ios, version, h(9), iv(ndim), stagger, npar, i, j, er
    double precision :: snapshot_time, rv(ndim), restored(4), expected(tracking_npar)
    double precision, allocatable :: values(:)
    character(len=name_len), allocatable :: names(:), variable_names(:)
    character(len=name_len) :: geometry, physics, expected_names(tracking_npar)

    if (frame_restored) return
    if (restart_from_file /= undefined) then
      if (mype==0) then
        open(newunit=iu,file=trim(restart_from_file),status='old', &
             access='stream',form='unformatted',action='read',iostat=ios)
        if (ios/=0) call mpistop('Cannot read tracking restart metadata')
        read(iu,iostat=ios) version,h,snapshot_time
        if (ios/=0) call mpistop('Cannot read snapshot header')
        if (version/=5.or.h(3)/=nw.or.h(5)/=ndim) &
             call mpistop('Tracking restart requires matching version-5 HD data')
        if (h(9)/=iit.or.abs(snapshot_time-qt)>1.d-12*max(1.d0,abs(qt))) &
             call mpistop('Tracking restart time/iteration mismatch')
        read(iu) rv,rv,iv,iv
        read(iu) iv,geometry,stagger
        allocate(variable_names(h(3)))
        read(iu) variable_names,physics,npar
        if (npar<1.or.npar>1000) call mpistop('Invalid snapshot metadata count')
        allocate(values(npar),names(npar))
        read(iu,iostat=ios) values,names
        close(iu)
        if (ios/=0) call mpistop('Incomplete tracking snapshot metadata')
        call tracking_metadata(expected,expected_names)
        do i=1,tracking_npar
          j=findloc(names,expected_names(i),dim=1)
          if (j==0) call mpistop('Restart snapshot is missing frame metadata')
          if (i==2) then
            restored(1)=values(j)
          else if (i==3) then
            restored(2)=values(j)
          else if (i==16) then
            restored(3)=values(j)
          else if (i==17) then
            restored(4)=values(j)
          else if (abs(values(j)-expected(i))>1.d-12*max(abs(expected(i)),tiny(1.d0))) then
            print *, 'Changed restart parameter: ',trim(expected_names(i))
            call mpistop('Keep physical/tracking parameters unchanged on restart')
          end if
        end do
      end if
      call MPI_BCAST(restored,4,MPI_DOUBLE_PRECISION,0,icomm,er)
      frame_vy=restored(1)
      frame_y=restored(2)
      boost_pressure_error=restored(3)
      inlet_switches=nint(restored(4))
    end if
    frame_restored=.true.
  end subroutine restore_frame_once


end module mod_usr
