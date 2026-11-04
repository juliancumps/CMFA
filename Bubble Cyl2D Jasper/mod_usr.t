module mod_usr
  use mod_hd
  implicit none

  double precision :: frame_vy = 0.d0

  double precision :: mach_wx = 0.d0
  double precision :: mach_wy = 0.8d0
  double precision :: R_bubble = 0.3d0
  double precision :: rho_bg = 1d1
  double precision :: chi = 0.1d0
  double precision :: p_w = 10d0
  

contains

  subroutine usr_init()

    ! CGS normalization: 1 kpc, 1e-4 hydrogen nuclei/cm^3, 100 km/s.
    unit_length        = 3.085677581d21
    unit_numberdensity = 1.d-4
    unit_velocity      = 1.d7

    usr_set_parameters=> initglobaldata_usr
    usr_init_one_grid => initonegrid_usr
    usr_aux_output    => specialvar_output
    usr_add_aux_names => specialvarnames_output
    usr_special_bc    => jet_bc 
    usr_process_adv_global => frame_dragging

    call set_coordinate_system("cylindrical")
    call hd_activate()

  end subroutine usr_init

  subroutine initglobaldata_usr()
    use mod_global_parameters

    double precision :: tcc
    double precision :: vs, v_wx, v_wy

    vs = sqrt(eos%gamma * p_w / rho_bg)
    v_wx = mach_wx * vs
    v_wy = mach_wy * vs

    print *, '====================================='
    print * , 'chi = ', chi
    print * , 'R = ', R_bubble
    print *, 'tcc = ', sqrt(1 / chi) * R_bubble / v_wy
    print *, 'vs = ', vs
    print *, 'vx = ', v_wx
    print *, 'vy = ', v_wy
    print *, '====================================='
  end subroutine initglobaldata_usr

  subroutine initonegrid_usr(ixI^L,ixO^L,w,x)

    use mod_global_parameters
    
    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)

    double precision :: xc,yc,rcloud,delta
    double precision :: rho_cl
    double precision :: p0

    double precision :: rad(ixI^S)
    double precision :: profile(ixI^S)
    double precision :: vy(ixI^S), vx(ixI^S)

    double precision :: vs

    double precision :: v_wx
    double precision :: v_wy

    vs = sqrt(eos%gamma * p_w / rho_bg)
    v_wx = mach_wx * vs
    v_wy = mach_wy * vs

    xc=0d0
    yc=0.6d0

    rcloud = R_bubble
    delta=0.005d0

    rho_cl= rho_bg * chi

    p0=p_w

    rad(ixO^S)=dsqrt((x(ixO^S,1)-xc)**2 + &
                    (x(ixO^S,2)-yc)**2)

    profile(ixO^S)=0.5d0*(1.d0- &
        (2.d0/dpi)*datan((rad(ixO^S)-rcloud)/delta))

    w(ixO^S,rho_)=rho_bg+(rho_cl-rho_bg)*profile(ixO^S)
    w(ixO^S,tracer(1)) = profile(ixO^S)
    w(ixO^S,tracer(2)) = 1 - profile(ixO^S)

    vy(ixO^S)=v_wy*(1.d0-profile(ixO^S))
    vx(ixO^S)=v_wx*(1.d0-profile(ixO^S))

    w(ixO^S,mom(2))=vy(ixO^S)
    w(ixO^S,mom(1))=vx(ixO^S)

    w(ixO^S,p_)=p0

    call eos%to_conserved(ixI^L, ixO^L,w,x)
    
  end subroutine initonegrid_usr

  subroutine specialvar_output(ixI^L,ixO^L,w,x,normconv)
  ! this subroutine can be used in convert, to add auxiliary variables to the
  ! converted output file, for further analysis using tecplot, paraview, ....
  ! these auxiliary values need to be stored in the nw+1:nw+nwauxio slots
  !
  ! the array normconv can be filled in the (nw+1:nw+nwauxio) range with
  ! corresponding normalization values (default value 1)
    use mod_physics
    integer, intent(in)                :: ixI^L,ixO^L
    double precision, intent(in)       :: x(ixI^S,1:ndim)
    double precision                   :: w(ixI^S,nw+nwauxio)
    double precision                   :: normconv(0:nw+nwauxio)

    double precision                   :: tmp(ixI^S) 

    call hd_get_pthermal(w,x,ixI^L,ixO^L,tmp)
    ! output the temperature p/rho
    w(ixO^S,nw+1)=tmp(ixO^S)/w(ixO^S,rho_)

  end subroutine specialvar_output

  subroutine specialvarnames_output(varnames)
  ! newly added variables need to be concatenated with the w_names/primnames string
    character(len=*) :: varnames
    varnames='Te'

  end subroutine specialvarnames_output

  subroutine jet_bc(qdt,qt,ixI^L,ixO^L,iB,w,x)

    ! special boundary types, user defined
    use mod_global_parameters

    integer, intent(in) :: ixI^L, ixO^L, iB
    double precision, intent(in) :: qdt,qt, x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)
    integer :: ixOInt^L, ix2

    double precision :: vs

    double precision :: v_wx
    double precision :: v_wy

    vs = sqrt(eos%gamma * p_w / rho_bg)
    v_wx = mach_wx * vs
    v_wy = mach_wy * vs

   select case(iB)
     ! implementation of special bottom boundary
     case(3)
      ! extrapolate all primitives continuously, and in jet region: fix jet
      ixOInt^L=ixO^L;
      ixOIntmin2=ixOmax2+1
      ixOIntmax2=ixOmax2+1
      
      w(ixO^S,rho_)=rho_bg
      w(ixO^S,mom(2))=v_wy - frame_vy
      w(ixO^S,mom(1))=v_wx
      w(ixO^S,tracer(1)) = 0.d0
      w(ixO^S,tracer(2)) = 1.d0
      w(ixO^S,p_)=10.d0

      ! switch to conservative variables in internal zone
      call eos%to_conserved(ixI^L, ixO^L,w,x)

    case default
       call mpistop("Special boundary is not defined for this region")
    end select

  end subroutine jet_bc

  subroutine tracer_mom(total_sum)
    double precision, intent(out) :: total_sum(3)
    integer :: iigrid, igrid, er
    double precision :: local_sum(3), area
    double precision :: q(ixG^T), trac(ixG^T), rho(ixG^T), mom1(ixG^T), mom2(ixG^T)

    local_sum = 0.d0

    do iigrid = 1, igridstail
      igrid = igrids(iigrid)
      area = rnode(rpdx1_,igrid)*rnode(rpdx2_,igrid)
      rho(ixM^T) = ps(igrid)%w(ixM^T, rho_)
      trac(ixM^T) = ps(igrid)%w(ixM^T, tracer(1))
      mom1(ixM^T) = ps(igrid)%w(ixM^T, mom(1))
      mom2(ixM^T) = ps(igrid)%w(ixM^T, mom(2))
      q(ixM^T)=max(0.d0,min(rho(ixM^T),rho(ixM^T) * trac(ixM^T)))

      local_sum(1) = local_sum(1) + area*sum(q(ixM^T))
      local_sum(2) = local_sum(2) + area*sum(mom1(ixM^T) * q(ixM^T) / rho(ixM^T))
      local_sum(3) = local_sum(3) + area*sum(mom2(ixM^T) * q(ixM^T) / rho(ixM^T))
    end do
    call MPI_ALLREDUCE(local_sum,total_sum,3,MPI_DOUBLE_PRECISION,MPI_SUM,icomm,er)
  end subroutine tracer_mom

  subroutine frame_dragging(iit, qt)
    !Computes average velocity of bubble, then subtracts it from every cell
    use mod_ghostcells_update, only: getbc
    integer, intent(in)          :: iit  ! The current iteration / time step number
    double precision, intent(in) :: qt   ! The current physical simulation time
    integer :: iigrid, igrid, er
    double precision :: sums(3), dv, target_vy, err_local, err_global
    double precision :: internal_before(ixG^T), internal_after(ixG^T)

    call tracer_mom(sums)

    if (sums(1)<=smalldouble) call mpistop('No bubble material remains to track')

    target_vy=frame_vy + sums(3)/sums(1)
    dv=target_vy-frame_vy
    
    do iigrid=1,igridstail
      igrid=igrids(iigrid)
      ps(igrid)%w(ixG^T,e_)=ps(igrid)%w(ixG^T,e_)-dv*ps(igrid)%w(ixG^T,mom(2)) &
           +0.5d0*ps(igrid)%w(ixG^T,rho_)*dv**2
      ps(igrid)%w(ixG^T,mom(2))=ps(igrid)%w(ixG^T,mom(2))-ps(igrid)%w(ixG^T,rho_)*dv
    end do

    frame_vy = target_vy

    call getbc(qt+dt,dt,ps,iwstart,nwgc)

  end subroutine frame_dragging

end module mod_usr
