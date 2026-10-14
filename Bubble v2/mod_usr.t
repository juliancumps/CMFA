module mod_usr
  use mod_hd
  implicit none

contains

  subroutine usr_init()
    usr_init_one_grid => initonegrid_usr
    usr_aux_output    => specialvar_output
    usr_add_aux_names => specialvarnames_output
    usr_special_bc    => jet_bc 

    call set_coordinate_system("Cartesian")
    call hd_activate()

  end subroutine usr_init

  subroutine initonegrid_usr(ixI^L,ixO^L,w,x)

    use mod_global_parameters
    
    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)

    double precision :: xc,yc,rcloud,delta
    double precision :: rho_bg,rho_cl
    double precision :: p0,v0

    double precision :: rad(ixI^S)
    double precision :: profile(ixI^S)
    double precision :: vy(ixI^S)

    xc=1d0
    yc=0.5d0

    rcloud=0.15d0
    delta=0.05d0

    rho_bg=0.13d0
    rho_cl=0.01d0

    p0=10.d0
    v0=10.d0

    rad(ixO^S)=dsqrt((x(ixO^S,1)-xc)**2 + &
                    (x(ixO^S,2)-yc)**2)

    profile(ixO^S)=0.5d0*(1.d0- &
        (2.d0/dpi)*datan((rad(ixO^S)-rcloud)/delta))

    w(ixO^S,rho_)=rho_bg+(rho_cl-rho_bg)*profile(ixO^S)
    w(ixO^S,tracer(1)) = (rho_cl-rho_bg)*profile(ixO^S)

    vy(ixO^S)=v0*(1.d0-profile(ixO^S))

    w(ixO^S,mom(2))=w(ixO^S,rho_)*vy(ixO^S)
    w(ixO^S,mom(1))=0.d0

    w(ixO^S,p_)=p0
    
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

  subroutine jet_bc(qdt,qt,ixG^L,ixO^L,iB,w,x)

    ! special boundary types, user defined

    integer, intent(in) :: ixG^L, ixO^L, iB
    double precision, intent(in) :: qdt,qt, x(ixG^S,1:ndim)
    double precision, intent(inout) :: w(ixG^S,1:nw)
    integer :: ixOInt^L, ix2

   select case(iB)
     ! implementation of special bottom boundary
     case(3)
      ! extrapolate all primitives continuously, and in jet region: fix jet
      !
      ! first switch internal zone above boundary zone to primitive variables
      ixOInt^L=ixO^L;
      ixOIntmin2=ixOmax2+1
      ixOIntmax2=ixOmax2+1
      call eos%to_primitive(ixG^L,ixOInt^L,w,x)
      ! extrapolate primitives, first everywhere on boundary
      do ix2 = ixOmin2,ixOmax2
         w(ixOmin1:ixOmax1,ix2,rho_)  = w(ixOmin1:ixOmax1,ixOmax2+1,rho_)
         w(ixOmin1:ixOmax1,ix2,mom(1))= w(ixOmin1:ixOmax1,ixOmax2+1,mom(1))
         w(ixOmin1:ixOmax1,ix2,mom(2))= w(ixOmin1:ixOmax1,ixOmax2+1,mom(2))
         w(ixOmin1:ixOmax1,ix2,e_)    = w(ixOmin1:ixOmax1,ixOmax2+1,e_)
      enddo
      ! in jet zone: fix all primitives to the jet values
      where(dabs(x(ixO^S,1) - 1)<1d0)
          w(ixO^S,rho_)=0.13d0
          w(ixO^S,p_)=10.d0
          w(ixO^S,mom(2))=10.d0
          w(ixO^S,mom(1))=0.d0
      endwhere
      ! switch to conservative variables in internal zone
      call eos%to_conserved(ixG^L,ixOInt^L,w,x)
      ! switch to conservative variables in ghost cells
      call eos%to_conserved(ixG^L,ixO^L,w,x)

    case default
       call mpistop("Special boundary is not defined for this region")
    end select

  end subroutine jet_bc

end module mod_usr
