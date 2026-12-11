!=============================================================================
! 2.5D (axisymmetric) ram pressure stripping of a galaxy with ISM + CGM
! Ghosh, Dutta & Sharma 2024, MNRAS 531, 3445.   MPI-AMRVAC 3.3, ndim = 2
!
! Coordinates (R,z), velocities (vR,vz,vphi), d/dphi = 0. Wind blows to +z.
! Galaxy rest frame: the potential is fixed at (0,0).
! Code units: length = kpc, mass = Msun, pressure = 1e-24 dyn cm^-2.
!
! The equilibrium table (paper Sec. 2) is rebuilt in memory at every start,
! so it can never be stale with respect to the parameter file.
!=============================================================================
module mod_usr
  use mod_hd
  implicit none

  ! Galaxy (lengths in kpc, masses in Msun, G in cgs, T in K)
  double precision :: M_vir=1.d12, m_star=3.98d10, r_s=212.d0/12.d0
  double precision :: fc=1.6418724343846136d0, d_halo=6.d0, a_star=4.d0, b_star=0.2d0
  double precision :: G=6.6743d-8
  double precision :: T_ISM=1.d4, T_CGM=2.d6, T_ICM=1.d7
  double precision :: R0_ISM=25.d0, z0_ISM=0.2d0, sigma_R_ISM=1.d0, sigma_z_ISM=0.05d0
  double precision :: r0_CGM=190.8d0, sigma_r_CGM=10.d0, r200=212.d0
  double precision :: mu=0.6d0
  double precision :: rho00=1.18623740641d9   ! central density, code units (n = 80 cm^-3)

  ! ICM wind
  double precision :: v_rel=800.d0            ! km/s
  double precision :: n_icm=1.d-3             ! cm^-3 (n = rho/(mu mp))
  character(len=2) :: icm_mode='OG'           ! 'OG': T=T_ICM, 'PG': equilibrium p, 'EQ': unchanged

  ! Forced refinement (kpc). The disc box gets refine_max_level.
  double precision :: disc_R=28.d0, disc_z=2.d0
  double precision :: wake_R=40.d0, wake_zmin=-10.d0, wake_zmax=60.d0
  integer :: wake_level=4, outer_level=2

  ! Equilibrium table, z >= 0 only (the galaxy is mirror symmetric)
  double precision, parameter :: table_dx=0.0125d0, table_dxmax=1.d0
  double precision, allocatable :: Rt(:), Zt(:), lnP_t(:,:), T_t(:,:), vphi_t(:,:)

  ! Derived quantities in code units
  double precision :: G_code, cs2_per_K, rho_per_n, v_wind, rho_w, p_w, p_eq_out

contains

  subroutine usr_params_read(files)
    character(len=*), intent(in) :: files(:)
    integer :: n
    namelist /usr_list/ M_vir, m_star, r_s, fc, d_halo, a_star, b_star, G, &
         T_ISM, T_CGM, T_ICM, R0_ISM, z0_ISM, sigma_R_ISM, sigma_z_ISM, &
         r0_CGM, sigma_r_CGM, r200, mu, rho00, v_rel, n_icm, icm_mode, &
         disc_R, disc_z, wake_R, wake_zmin, wake_zmax, wake_level, outer_level
    do n = 1, size(files)
      open(unitpar, file=trim(files(n)), status='old')
      read(unitpar, usr_list, end=111)
111   close(unitpar)
    end do
  end subroutine usr_params_read

  subroutine usr_init()
    call usr_params_read(par_files)

    unit_length      = 3.0856775814913673d21                  ! kpc
    unit_density     = 1.988416d33/unit_length**3             ! Msun/kpc^3
    unit_pressure    = 1.d-24

    usr_set_parameters => initglobaldata_usr
    usr_init_one_grid  => initonegrid_usr
    usr_special_bc     => specialbound_usr
    usr_gravity        => gravity
    usr_refine_grid    => refine_regions
    usr_aux_output     => extra_var_output
    usr_add_aux_names  => extra_var_names
    usr_write_analysis => mass_history

    call set_coordinate_system('cylindrical_2.5D')
    call hd_activate()
  end subroutine usr_init

  subroutine initglobaldata_usr()
    G_code    = G*unit_mass*unit_time**2/unit_length**3
    cs2_per_K = kB_cgs/(mu*mp_cgs)/unit_velocity**2       ! p/rho per kelvin
    rho_per_n = mu*mp_cgs/unit_density                    ! rho per cm^-3
    v_wind    = v_rel*1.d5/unit_velocity

    call build_table()

    ! Equilibrium ICM pressure, taken far from the galaxy
    p_eq_out = exp(lnP_t(1,size(Zt)))
    select case (icm_mode)
    case ('OG')
      rho_w = n_icm*rho_per_n
      p_w   = rho_w*cs2_per_K*T_ICM
    case ('PG')
      rho_w = n_icm*rho_per_n
      p_w   = p_eq_out
    case ('EQ')
      p_w   = p_eq_out
      rho_w = p_w/(cs2_per_K*T_ICM)
    case default
      call mpistop('icm_mode must be OG, PG or EQ')
    end select

    if (mype == 0) then
      print '(a,es12.4,a)', ' unit_time        = ', unit_time/3.15576d13, ' Myr'
      print '(a,es12.4,a)', ' wind density     = ', rho_w/rho_per_n, ' cm^-3'
      print '(a,es12.4,a)', ' wind temperature = ', p_w/rho_w/cs2_per_K, ' K'
      print '(a,es12.4,a)', ' ram pressure     = ', &
           rho_w*v_wind**2*unit_pressure, ' dyn cm^-2'
    end if
  end subroutine initglobaldata_usr

  !---------------------------------------------------------------------------
  ! Temperature (paper Eqs. 7, 8) and gradients of 1/T
  !---------------------------------------------------------------------------
  subroutine temperature(R, z, T, dTinv_dR, dTinv_dz)
    double precision, intent(in)  :: R, z
    double precision, intent(out) :: T, dTinv_dR, dTinv_dz
    double precision :: dL, th_R, th_z, th_o, L_R, L_z, L, dL_dR, dL_dz
    double precision :: radius, jump, df

    dL   = log10(T_CGM) - log10(T_ISM)
    th_R = tanh((R-R0_ISM)/sigma_R_ISM)
    th_z = tanh((abs(z)-z0_ISM)/sigma_z_ISM)
    L_R  = log10(T_ISM) + dL*0.5d0*(1.d0+th_R)
    L_z  = log10(T_ISM) + dL*0.5d0*(1.d0+th_z)
    L     = max(L_R, L_z)
    dL_dR = 0.d0
    dL_dz = 0.d0
    if (L_R >= L_z) dL_dR = dL*0.5d0*(1.d0-th_R**2)/sigma_R_ISM
    if (L_z >  L_R .and. z /= 0.d0) &
         dL_dz = dL*0.5d0*(1.d0-th_z**2)/sigma_z_ISM*sign(1.d0,z)

    ! CGM -> ICM. Written additively so it does not depend on the unit of T.
    radius = sqrt(R**2+z**2)
    th_o = tanh((radius-r0_CGM)/sigma_r_CGM)
    jump = log10(T_ICM) - log10(T_CGM)
    L = L + jump*0.5d0*(1.d0+th_o)
    if (radius > 0.d0) then
      df = jump*0.5d0*(1.d0-th_o**2)/sigma_r_CGM/radius
      dL_dR = dL_dR + df*R
      dL_dz = dL_dz + df*z
    end if

    T = 10.d0**L
    dTinv_dR = -log(10.d0)*dL_dR/T
    dTinv_dz = -log(10.d0)*dL_dz/T
  end subroutine temperature

  !> grad(Phi) of the modified NFW halo + Miyamoto-Nagai disc (Eqs. 9, 10)
  elemental subroutine grad_phi(R, z, gR, gz)
    double precision, intent(in)  :: R, z
    double precision, intent(out) :: gR, gz
    double precision :: zb, mn, s, dm

    zb = sqrt(z**2+b_star**2)
    mn = G_code*m_star/(R**2+(a_star+zb)**2)**1.5d0
    s  = sqrt(R**2+z**2+d_halo**2)
    dm = G_code*M_vir/fc*(log(1.d0+s/r_s)/s**3 - 1.d0/(s**2*(r_s+s)))
    gR = R*(mn+dm)
    gz = z*(mn*(a_star+zb)/zb + dm)
  end subroutine grad_phi

  !---------------------------------------------------------------------------
  ! Equilibrium table
  !---------------------------------------------------------------------------
  subroutine make_axis(xuni, xmax, axis)
    double precision, intent(in) :: xuni, xmax
    double precision, allocatable, intent(out) :: axis(:)
    double precision :: tmp(20000), dx
    integer :: n

    n = 1
    tmp(1) = 0.d0
    dx = table_dx
    do while (tmp(n) < xmax)
      if (tmp(n) >= xuni) dx = min(1.02d0*dx, table_dxmax)
      tmp(n+1) = tmp(n) + dx
      n = n + 1
    end do
    axis = tmp(1:n)
  end subroutine make_axis

  subroutine build_table()
    integer :: i, j, nr, nz
    double precision, allocatable :: gR(:), gz(:), cs2(:), dTR(:), dTz(:), f(:)
    double precision, allocatable :: K(:,:), gz_cs2(:,:)
    double precision :: I_top, fl, fr, Kmin

    call make_axis(30.d0, max(xprobmax1,1.d0), Rt)
    call make_axis(4.d0, max(abs(xprobmin2),abs(xprobmax2)), Zt)
    nr = size(Rt)
    nz = size(Zt)
    allocate(lnP_t(nr,nz), T_t(nr,nz), vphi_t(nr,nz), K(nr,nz), gz_cs2(nr,nz))
    allocate(gR(nz), gz(nz), cs2(nz), dTR(nz), dTz(nz), f(nz))

    do i = 1, nr
      do j = 1, nz
        call temperature(Rt(i), Zt(j), T_t(i,j), dTR(j), dTz(j))
        call grad_phi(Rt(i), Zt(j), gR(j), gz(j))
        cs2(j) = cs2_per_K*T_t(i,j)
        gz_cs2(i,j) = gz(j)/cs2(j)
        f(j) = gR(j)*dTz(j) - gz(j)*dTR(j)
      end do
      ! v_phi^2/R = T int_{-inf}^{z} f dz (Eq. 6). f is odd in z, so this equals
      ! -T int_{z}^{inf} f dz, integrated from the top (no cancellation noise).
      I_top = 0.d0
      K(i,nz) = 0.d0
      do j = nz-1, 1, -1
        I_top = I_top + 0.5d0*(Zt(j+1)-Zt(j))*(f(j)+f(j+1))
        K(i,j) = -T_t(i,j)*I_top
      end do
    end do
    Kmin = minval(K)
    K = max(K, 0.d0)

    ! Radial balance in the midplane, starting from rho00 at the centre
    lnP_t(1,1) = log(rho00*cs2_per_K*T_t(1,1))
    do i = 2, nr
      call grad_phi(Rt(i-1), 0.d0, fl, fr)
      fl = (K(i-1,1)-fl)/(cs2_per_K*T_t(i-1,1))
      call grad_phi(Rt(i), 0.d0, fr, I_top)
      fr = (K(i,1)-fr)/(cs2_per_K*T_t(i,1))
      lnP_t(i,1) = lnP_t(i-1,1) + 0.5d0*(Rt(i)-Rt(i-1))*(fl+fr)
    end do
    ! Vertical balance
    do j = 2, nz
      lnP_t(:,j) = lnP_t(:,j-1) - 0.5d0*(Zt(j)-Zt(j-1))*(gz_cs2(:,j-1)+gz_cs2(:,j))
    end do

    do j = 1, nz
      vphi_t(:,j) = sqrt(Rt(:)*K(:,j))
    end do

    if (mype == 0) then
      print '(a,i0,a,i0)', ' equilibrium table: ', nr, ' x ', nz
      print '(a,f8.2,a)', ' max v_phi = ', maxval(vphi_t)*unit_velocity/1.d5, ' km/s'
      print '(a,es10.2,a,es10.2)', ' min v_phi^2/R before clipping = ', Kmin, &
           '   max = ', maxval(K)
    end if
  end subroutine build_table

  integer function bracket(axis, x) result(lo)
    double precision, intent(in) :: axis(:), x
    integer :: hi, mid
    lo = 1
    hi = size(axis)
    do while (hi-lo > 1)
      mid = (lo+hi)/2
      if (axis(mid) <= x) then
        lo = mid
      else
        hi = mid
      end if
    end do
  end function bracket

  !---------------------------------------------------------------------------
  ! Initial condition
  !---------------------------------------------------------------------------
  subroutine initonegrid_usr(ixI^L, ixO^L, w, x)
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)
    integer :: ix1, ix2, i, j, phase
    double precision :: R, z, a, b, c00, c10, c01, c11, T, p, rho, vphi, f, vz

    w(ixO^S,1:nw) = 0.d0
    do ix2 = ixOmin2, ixOmax2
      do ix1 = ixOmin1, ixOmax1
        R = abs(x(ix1,ix2,1))
        z = abs(x(ix1,ix2,2))
        i = bracket(Rt, R)
        j = bracket(Zt, z)
        a = (R-Rt(i))/(Rt(i+1)-Rt(i))
        b = (z-Zt(j))/(Zt(j+1)-Zt(j))
        c00 = (1.d0-a)*(1.d0-b)
        c10 = a*(1.d0-b)
        c01 = (1.d0-a)*b
        c11 = a*b
        T    = c00*T_t(i,j)+c10*T_t(i+1,j)+c01*T_t(i,j+1)+c11*T_t(i+1,j+1)
        p    = exp(c00*lnP_t(i,j)+c10*lnP_t(i+1,j) &
                  +c01*lnP_t(i,j+1)+c11*lnP_t(i+1,j+1))
        vphi = c00*vphi_t(i,j)+c10*vphi_t(i+1,j)+c01*vphi_t(i,j+1)+c11*vphi_t(i+1,j+1)
        rho  = p/(cs2_per_K*T)

        if (T < 3.d0*T_ISM) then
          phase = 1
        else if (T < T_ICM/3.d0) then
          phase = 2
        else
          phase = 3
        end if

        ! Wind: set in the ICM-temperature gas only, as in the authors' PLUTO
        ! init.c, so the initial CGM mass does not depend on n_icm
        f  = 0.5d0*(1.d0+tanh((sqrt(R**2+z**2)-r0_CGM)/sigma_r_CGM))
        vz = 0.d0
        if (T >= T_ICM/3.d0) then
          vz = f*v_wind
          if (icm_mode /= 'EQ') then
            rho = f*rho_w
            p   = f*p_w
          end if
        end if

        w(ix1,ix2,rho_)   = rho
        w(ix1,ix2,mom(2)) = vz
        w(ix1,ix2,mom(3)) = vphi
        w(ix1,ix2,p_)     = p
        ! AMRVAC advects tracers like a density: store rho*C, not C
        w(ix1,ix2,tracer(phase)) = rho
      end do
    end do

    call eos%to_conserved(ixI^L, ixO^L, w, x)
  end subroutine initonegrid_usr

  !> Wind inflow at the lower z face
  subroutine specialbound_usr(qdt, qt, ixI^L, ixO^L, iB, w, x)
    integer, intent(in) :: ixI^L, ixO^L, iB
    double precision, intent(in)    :: qdt, qt, x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)

    if (iB /= 3) call mpistop('only the lower z boundary is special')
    w(ixO^S,1:nw)   = 0.d0
    w(ixO^S,rho_)   = rho_w
    w(ixO^S,mom(2)) = v_wind
    w(ixO^S,p_)     = p_w
    w(ixO^S,tracer(3)) = rho_w
    call eos%to_conserved(ixI^L, ixO^L, w, x)
  end subroutine specialbound_usr

  subroutine gravity(ixI^L, ixO^L, wCT, x, gravity_field)
    integer, intent(in)           :: ixI^L, ixO^L
    double precision, intent(in)  :: x(ixI^S,1:ndim)
    double precision, intent(in)  :: wCT(ixI^S,1:nw)
    double precision, intent(out) :: gravity_field(ixI^S,ndim)
    double precision :: gR(ixI^S), gz(ixI^S)

    call grad_phi(x(ixI^S,1), x(ixI^S,2), gR, gz)
    gravity_field(ixI^S,1) = -gR
    gravity_field(ixI^S,2) = -gz
  end subroutine gravity

  !> Force resolution on the disc and wake, cap it elsewhere
  subroutine refine_regions(igrid, level, ixI^L, ixO^L, qt, w, x, refine, coarsen)
    integer, intent(in) :: igrid, level, ixI^L, ixO^L
    double precision, intent(in) :: qt, w(ixI^S,1:nw), x(ixI^S,1:ndim)
    integer, intent(inout) :: refine, coarsen
    double precision :: R1, z1, z2
    integer :: want

    R1 = rnode(rpxmin1_,igrid)
    z1 = rnode(rpxmin2_,igrid)
    z2 = rnode(rpxmax2_,igrid)

    if (R1 < disc_R .and. z1 < disc_z .and. z2 > -disc_z) then
      want = refine_max_level
    else if (R1 < wake_R .and. z1 < wake_zmax .and. z2 > wake_zmin) then
      want = min(wake_level, refine_max_level)
    else
      ! outside the boxes the error estimator decides, up to outer_level
      if (level >= outer_level) refine = -1
      if (level > outer_level) coarsen = 1
      return
    end if

    if (level < want) then
      refine = 1
      coarsen = -1
    else if (level == want) then
      refine = -1
      coarsen = -1
    end if
  end subroutine refine_regions

  subroutine extra_var_output(ixI^L, ixO^L, w, x, normconv)
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S,1:ndim)
    double precision :: w(ixI^S,nw+nwauxio)
    double precision :: normconv(0:nw+nwauxio)
    double precision :: wlocal(ixI^S,1:nw), pth(ixI^S)
    integer :: n

    wlocal(ixI^S,1:nw) = w(ixI^S,1:nw)
    call eos%get_thermal_pressure(wlocal, x, ixI^L, ixO^L, pth)
    w(ixO^S,nw+1) = w(ixO^S,rho_)/rho_per_n                  ! n [cm^-3]
    w(ixO^S,nw+2) = pth(ixO^S)/w(ixO^S,rho_)/cs2_per_K       ! T [K]
    do n = 1, 3
      w(ixO^S,nw+2+n) = w(ixO^S,tracer(n))/w(ixO^S,rho_)     ! concentrations
    end do
    normconv(nw+1:nw+5) = 1.d0
  end subroutine extra_var_output

  subroutine extra_var_names(varnames)
    character(len=*) :: varnames
    varnames = 'n_cm3 T_K C_ISM C_CGM C_ICM'
  end subroutine extra_var_names

  !> Paper Eq. 12: ISM mass in R<26, |z|<2 kpc and CGM mass in r<r200 [Msun]
  subroutine mass_history()
    integer :: iigrid, igrid, ix1, ix2, ierr
    double precision :: loc(2), tot(2), R, z, dV, t_Myr
    logical, save :: first = .true.
    logical :: exists
    character(len=std_len) :: filename

    loc = 0.d0
    do iigrid = 1, igridstail
      igrid = igrids(iigrid)
      do ix2 = ixMlo2, ixMhi2
        do ix1 = ixMlo1, ixMhi1
          R  = ps(igrid)%x(ix1,ix2,1)
          z  = ps(igrid)%x(ix1,ix2,2)
          dV = 2.d0*dpi*ps(igrid)%dvolume(ix1,ix2)   ! dvolume = R dR dz
          if (R <= 26.d0 .and. abs(z) <= 2.d0) &
               loc(1) = loc(1) + ps(igrid)%w(ix1,ix2,tracer(1))*dV
          if (R**2+z**2 <= r200**2) &
               loc(2) = loc(2) + ps(igrid)%w(ix1,ix2,tracer(2))*dV
        end do
      end do
    end do
    call MPI_ALLREDUCE(loc, tot, 2, MPI_DOUBLE_PRECISION, MPI_SUM, icomm, ierr)

    if (mype == 0) then
      t_Myr = global_time*unit_time/3.15576d13
      filename = trim(base_filename)//'_mass.csv'
      inquire(file=trim(filename), exist=exists)
      if (first .and. (restart_from_file == undefined .or. .not. exists)) then
        open(unitanalysis, file=trim(filename), status='replace')
        write(unitanalysis,'(a)') 'time_Myr,M_ISM_Msun,M_CGM_Msun'
      else
        open(unitanalysis, file=trim(filename), status='old', position='append')
      end if
      write(unitanalysis,'(f12.4,2(",",es16.8))') t_Myr, tot
      close(unitanalysis)
      print '(a,f9.2,a,es11.4,a,es11.4)', ' t[Myr]=', t_Myr, '  M_ISM=', tot(1), &
           '  M_CGM=', tot(2)
    end if
    first = .false.
  end subroutine mass_history
end module mod_usr
