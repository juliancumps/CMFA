!=============================================================================
! Lookup-table support for the rotating galaxy atmosphere.
!
! File and expression units are CGS:
!   coordinates       R, z              [cm]
!   temperature       T                 [K]
!   sound speed       cs2               [cm^2 s^-2]
!   density           rho               [g cm^-3]
!   velocity          vphi              [cm s^-1]
!   pressure          P                 [dyn cm^-2]
!   potential grad.   dphi_dR,dphi_dz   [cm s^-2]
!   inverse-T grad.   dTinv_dR,dTinv_dz [K^-1 cm^-1]
!
! The module is used only while MPI-AMRVAC constructs the initial condition.
!=============================================================================
module mod_galaxy_lookup
  use mod_global_parameters, only: ndim, mype
  use mod_comm_lib,         only: mpistop

  implicit none
  private

  integer, parameter :: table_version = 3

  character(len=8), parameter :: thermo_magic = 'AMVTHT03'
  character(len=8), parameter :: j_magic      = 'AMVJTB03'
  character(len=8), parameter :: hydro_magic  = 'AMVHYD03'

  !--------------------------------------------------------------------------
  ! Parameters used by the SymPy expressions.
  ! All dimensional values supplied here must be in CGS.
  ! These variables are public so mod_usr can include them in /usr_list/.
  !--------------------------------------------------------------------------

  ! Gravity parameters
  double precision, public :: r_s    = 1.0d0
  double precision, public :: G      = 1.0d0
  double precision, public :: M_vir  = 1.0d0
  double precision, public :: m_star = 1.0d0
  double precision, public :: fc     = 0.1d0
  double precision, public :: d_halo = 1.0d0
  double precision, public :: a_star = 0.1d0
  double precision, public :: b_star = 1.0d0

  ! Temperature parameters
  double precision, public :: T_CGM = 1.0d0
  double precision, public :: T_ICM = 1.0d0
  double precision, public :: T_ISM = 1.0d0

  ! Scale parameters
  double precision, public :: r0_CGM      = 1.0d0
  double precision, public :: R0_ISM      = 1.0d0
  double precision, public :: sigma_R_ISM = 1.0d0
  double precision, public :: sigma_r_CGM = 1.0d0
  double precision, public :: z0_ISM      = 1.0d0
  double precision, public :: sigma_z_ISM = 1.0d0

  double precision, public :: mu    = 0.6d0
  double precision, public :: rho00 = 1.0d0
  ! Physical constants in CGS
  double precision, public :: k_B = 1.380649d-16
  double precision, public :: mp  = 1.67262192369d-24

  ! Lookup coordinates and fields. Coordinates and values remain in CGS.
  double precision, allocatable, public :: Rgrid(:)
  double precision, allocatable, public :: Zgrid(:)

  double precision, allocatable, public :: T_tab(:,:)
  double precision, allocatable, public :: cs2_tab(:,:)
  double precision, allocatable, public :: dTinv_dR_tab(:,:)
  double precision, allocatable, public :: dTinv_dz_tab(:,:)
  double precision, allocatable, public :: dphi_dR_tab(:,:)
  double precision, allocatable, public :: dphi_dz_tab(:,:)
  double precision, allocatable, public :: J_tab(:,:)
  double precision, allocatable, public :: rho_tab(:,:)
  double precision, allocatable, public :: vphi_tab(:,:)
  double precision, allocatable, public :: P_tab(:,:)
  integer, allocatable, public :: trace_tab(:,:)

  public :: create_all_lookup_tables
  public :: thermo_grid_matches
  public :: read_thermo_table
  public :: read_J_table
  public :: read_hydro_table
  public :: allocate_lookup_storage
  public :: allocate_hydro_lookup_storage
  public :: validate_hydro_table
  public :: validate_loaded_tables
  public :: interpolate_hydro_block

contains

  ! Sign of value: +1, -1, or 0 for value = 0. Used for d|z|/dz in the
  ! temperature derivatives.
  pure double precision function safe_sign(value) result(sign_value)
    double precision, intent(in) :: value

    if (value > 0.0d0) then
      sign_value = 1.0d0
    else if (value < 0.0d0) then
      sign_value = -1.0d0
    else
      sign_value = 0.0d0
    end if
  end function safe_sign

  !============================================================================
  ! Expression evaluation
  !============================================================================

  ! Temperature T(R,z) of the model galaxy (equations 7 and 8 of the paper) and
  ! the derivatives d(1/T)/dR and d(1/T)/dz needed for the rotation curve.
  ! log10(T) goes from T_ISM in the disc to T_CGM in the halo through tanh
  ! steps in R and |z|, and from T_CGM to T_ICM through a tanh step in the
  ! spherical radius around r0_CGM.
  subroutine evaluate_temperature_and_derivatives( &
      R, z, T, dTinv_dR, dTinv_dz)

    double precision, intent(in) :: R
    double precision, intent(in) :: z

    double precision, intent(out) :: T
    double precision, intent(out) :: dTinv_dR
    double precision, intent(out) :: dTinv_dz

    double precision :: logT_ISM
    double precision :: logT_CGM
    double precision :: logT_ICM

    double precision :: argument_R
    double precision :: argument_z
    double precision :: argument_outer

    double precision :: tanh_R
    double precision :: tanh_z
    double precision :: tanh_outer

    double precision :: fraction_R
    double precision :: fraction_z
    double precision :: fraction_outer

    double precision :: derivative_fraction_R
    double precision :: derivative_fraction_z

    double precision :: radius
    double precision :: derivative_outer_R
    double precision :: derivative_outer_z

    double precision :: logT_R
    double precision :: logT_z
    double precision :: logT_galaxy
    double precision :: logT_total

    double precision :: derivative_logT_R_R
    double precision :: derivative_logT_z_z

    double precision :: derivative_logT_galaxy_R
    double precision :: derivative_logT_galaxy_z

    double precision :: derivative_logT_total_R
    double precision :: derivative_logT_total_z

    double precision :: outer_factor
    double precision :: outer_coefficient

    double precision :: branch_scale
    double precision :: branch_tolerance

    !===========================================================================
    ! Logarithmic temperatures
    !===========================================================================

    logT_ISM = log10(T_ISM)
    logT_CGM = log10(T_CGM)
    logT_ICM = log10(T_ICM)

    !===========================================================================
    ! ISM-to-CGM transitions
    !===========================================================================

    argument_R = &
        (R-R0_ISM)/sigma_R_ISM

    argument_z = &
        (abs(z)-z0_ISM)/sigma_z_ISM

    tanh_R = tanh(argument_R)
    tanh_z = tanh(argument_z)

    fraction_R = 0.5d0*(1.0d0+tanh_R)
    fraction_z = 0.5d0*(1.0d0+tanh_z)

    derivative_fraction_R = &
        0.5d0*(1.0d0-tanh_R**2) / &
        sigma_R_ISM

    derivative_fraction_z = &
        0.5d0*(1.0d0-tanh_z**2) * &
        safe_sign(z) / sigma_z_ISM

    logT_R = &
        logT_ISM + &
        (logT_CGM-logT_ISM)*fraction_R

    logT_z = &
        logT_ISM + &
        (logT_CGM-logT_ISM)*fraction_z

    derivative_logT_R_R = &
        (logT_CGM-logT_ISM)*derivative_fraction_R

    derivative_logT_z_z = &
        (logT_CGM-logT_ISM)*derivative_fraction_z

    !===========================================================================
    ! Equation 7: maximum of radial and vertical transition temperatures
    !
    ! logT_galaxy = 0.5*(logT_R + logT_z + abs(logT_R-logT_z))
    !              = max(logT_R,logT_z)
    !
    ! Use an explicit branch rather than differentiating ABS through a huge
    ! symbolic expression.
    !===========================================================================

    branch_scale = max( &
        1.0d0, abs(logT_R), abs(logT_z))

    branch_tolerance = &
        64.0d0*epsilon(1.0d0)*branch_scale

    if (logT_R > logT_z+branch_tolerance) then

      logT_galaxy = logT_R

      derivative_logT_galaxy_R = &
          derivative_logT_R_R

      derivative_logT_galaxy_z = 0.0d0

    else if (logT_z > logT_R+branch_tolerance) then

      logT_galaxy = logT_z

      derivative_logT_galaxy_R = 0.0d0

      derivative_logT_galaxy_z = &
          derivative_logT_z_z

    else

      ! The max function is not differentiable at an exact tie. The symmetric
      ! average is the centred limiting choice and avoids a grid-scale jump.
      logT_galaxy = 0.5d0*(logT_R+logT_z)

      derivative_logT_galaxy_R = &
          0.5d0*derivative_logT_R_R

      derivative_logT_galaxy_z = &
          0.5d0*derivative_logT_z_z

    end if

    !===========================================================================
    ! CGM-to-ICM spherical transition
    !===========================================================================

    radius = sqrt(R**2+z**2)

    argument_outer = &
        (radius-r0_CGM)/sigma_r_CGM

    tanh_outer = tanh(argument_outer)

    fraction_outer = &
        0.5d0*(1.0d0+tanh_outer)

    if (radius > 0.0d0) then

      derivative_outer_R = &
          0.5d0*(1.0d0-tanh_outer**2) * &
          R/(sigma_r_CGM*radius)

      derivative_outer_z = &
          0.5d0*(1.0d0-tanh_outer**2) * &
          z/(sigma_r_CGM*radius)

    else

      derivative_outer_R = 0.0d0
      derivative_outer_z = 0.0d0

    end if

    !===========================================================================
    ! Equation 8
    !===========================================================================

    outer_coefficient = &
        logT_ICM/logT_CGM-1.0d0

    outer_factor = &
        1.0d0 + &
        outer_coefficient*fraction_outer

    logT_total = &
        logT_galaxy*outer_factor

    derivative_logT_total_R = &
        outer_factor*derivative_logT_galaxy_R + &
        logT_galaxy*outer_coefficient*derivative_outer_R

    derivative_logT_total_z = &
        outer_factor*derivative_logT_galaxy_z + &
        logT_galaxy*outer_coefficient*derivative_outer_z

    !===========================================================================
    ! Convert log10(T) and its derivatives to T and derivatives of 1/T
    !
    ! If L = log10(T):
    !
    !     T = 10^L
    !     d(1/T)/dx = -ln(10)/T * dL/dx
    !===========================================================================

    T = 10.0d0**logT_total

    dTinv_dR = &
        -log(10.0d0) * &
        derivative_logT_total_R / T

    dTinv_dz = &
        -log(10.0d0) * &
        derivative_logT_total_z / T

  end subroutine evaluate_temperature_and_derivatives
  
  ! Radial derivative of the gravitational potential, dPhi/dR.
  ! MN: Miyamoto-Nagai stellar disc, Phi = -G M_star / sqrt(R^2 + (a_star +
  !     sqrt(z^2 + b_star^2))^2).
  ! DM: NFW dark matter halo, Phi = -G M_vir / fc * ln(1 + r/r_s) / r,
  !     with r = sqrt(R^2 + z^2 + d_halo^2) (d_halo softens the centre).
  ! The same formulas are used in the gravity routine of mod_usr.
  subroutine gravpot_der_R(R, z, dphi_dR)
    double precision, intent(in) :: R, Z
    double precision, intent(out) :: dphi_dR
    double precision :: dPhi_dR_MN, dPhi_dR_DM
    double precision :: factorMN, dist2, dist1, factorDM, radDist2, term1, term2


    factorMN = M_star * G
    dist2 = z**2.0d0 + b_star**2.0d0
    dist1 = R**2.0d0 + (a_star + sqrt(dist2))**2.0d0
    dPhi_dR_MN = R / dist1**(1.5d0)
    dPhi_dR_MN = dPhi_dR_MN * factorMN

    factorDM = G * M_vir / (fc * r_s)
    radDist2 = R**2.0d0 + z**2.0d0 + d_halo**2.0d0
    term1 = r_s * log(1.0d0 + sqrt(radDist2) / r_s) / radDist2**(1.5d0)
    term2 = 1.0d0 / (radDist2 * (1.0d0 + sqrt(radDist2) / r_s))
    dPhi_dR_DM = R * (term1 - term2)
    dPhi_dR_DM = dPhi_dR_DM * factorDM

    dphi_dR = dPhi_dR_DM + dPhi_dR_MN
  end subroutine gravpot_der_R

  ! Vertical derivative of the same potential, dPhi/dz.
  subroutine gravpot_der_z(R, z, dphi_dz)
    double precision, intent(in) :: R, Z
    double precision, intent(out) :: dphi_dz
    double precision :: dPhi_dz_MN, dPhi_dz_DM
    double precision :: factorMN, dist2, dist1, factorDM, radDist2, term1, term2

    factorMN = M_star * G
    dist2 = z**2.0d0 + b_star**2.0d0
    dist1 = R**2.0d0 + (a_star + sqrt(dist2))**2.0d0
    dPhi_dz_MN = z * (a_star + sqrt(dist2))
    dPhi_dz_MN = dPhi_dz_MN / (dist1**(1.5d0) * sqrt(dist2))
    dPhi_dz_MN = dPhi_dz_MN * factorMN

    factorDM = G * M_vir / (fc * r_s)
    radDist2 = R**2.0d0 + z**2.0d0 + d_halo**2.0d0
    term1 = r_s * log(1.0d0 + sqrt(radDist2) / r_s) / radDist2**(1.5d0)
    term2 = 1.0d0 / (radDist2 * (1.0d0 + sqrt(radDist2) / r_s))
    dPhi_dz_DM = z * (term1 - term2)
    dPhi_dz_DM = dPhi_dz_DM * factorDM

    dphi_dz = dPhi_dz_DM + dPhi_dz_MN
  end subroutine gravpot_der_z

  ! All thermodynamic quantities at one lookup point: T, the isothermal sound
  ! speed squared cs2 = k_B T / (mu mp), the derivatives of 1/T and the
  ! gradient of the potential. The commented SymPy expressions below are the
  ! original symbolic versions, kept for reference; the active code calls
  ! evaluate_temperature_and_derivatives and gravpot_der_R/z instead.
  subroutine evaluate_thermo_point(R, z, T, cs2, dTinv_dR, dTinv_dz, &
                                   dphi_dR, dphi_dz)
    double precision, intent(in)  :: R
    double precision, intent(in)  :: z
    double precision, intent(out) :: T
    double precision, intent(out) :: cs2
    double precision, intent(out) :: dTinv_dR
    double precision, intent(out) :: dTinv_dz
    double precision, intent(out) :: dphi_dR
    double precision, intent(out) :: dphi_dz
    double precision :: r_sqrt

    ! R and z are in cm. The module parameters above are directly available
    ! to every expression inserted here.

    ! === TEMPERATURE SYMPY EXPRESSION ===
    ! T = 10**(log((10.0d0**(2.0d0*abs(log(T_CGM**(0.21714724095162591d0*tanh((R &
    !              - R0_ISM)/sigma_R_ISM) + 0.21714724095162591d0*tanh((z0_ISM - abs &
    !              (z))/sigma_z_ISM))*T_ISM**(-0.21714724095162591d0*tanh((R - &
    !              R0_ISM)/sigma_R_ISM) - 0.21714724095162591d0*tanh((z0_ISM - abs(z &
    !              ))/sigma_z_ISM)))))*T_ISM**4*(T_CGM/T_ISM)**(tanh((R - R0_ISM)/ &
    !              sigma_R_ISM) - tanh((z0_ISM - abs(z))/sigma_z_ISM) + 2.0d0))**log &
    !              (T_CGM**0.10857362047581296d0*(T_CGM/T_ICM)**( &
    !              0.054286810237906478d0*tanh((r0_CGM - sqrt(R**2 + z**2))/ &
    !              sigma_r_CGM) - 0.054286810237906478d0)))/log(T_CGM))

    ! === CS2 SYMPY EXPRESSION ===
    call evaluate_temperature_and_derivatives( &
              R, z, T, dTinv_dR, dTinv_dz)
    cs2 = k_B * T / (mu * mp)

    ! === dTINV_DR SYMPY EXPRESSION ===
    ! dTinv_dR = -10**(-log((10.0d0**(2.0d0*abs(log(T_CGM**(0.21714724095162591d0* &
                  !  tanh((R - R0_ISM)/sigma_R_ISM) + 0.21714724095162591d0*tanh(( &
                  !  z0_ISM - abs(z))/sigma_z_ISM))*T_ISM**(-0.21714724095162591d0* &
                  !  tanh((R - R0_ISM)/sigma_R_ISM) - 0.21714724095162591d0*tanh(( &
                  !  z0_ISM - abs(z))/sigma_z_ISM)))))*T_ISM**4*(T_CGM/T_ISM)**(tanh(( &
                  !  R - R0_ISM)/sigma_R_ISM) - tanh((z0_ISM - abs(z))/sigma_z_ISM) + &
                  !  2.0d0))**log(T_CGM**0.10857362047581296d0*(T_CGM/T_ICM)**( &
                  !  0.054286810237906478d0*tanh((r0_CGM - sqrt(R**2 + z**2))/ &
                  !  sigma_r_CGM) - 0.054286810237906478d0)))/log(T_CGM))*(-1.0d0/ &
                  !  8.0d0*R*(T_CGM/T_ICM)**(1 - tanh((r0_CGM - sqrt(R**2 + z**2))/ &
                  !  sigma_r_CGM))*(T_CGM/T_ICM)**(tanh((r0_CGM - sqrt(R**2 + z**2))/ &
                  !  sigma_r_CGM) - 1)*(1 - tanh((r0_CGM - sqrt(R**2 + z**2))/ &
                  !  sigma_r_CGM)**2)*log(T_CGM/T_ICM)*log(10.0d0**(2.0d0*abs(log( &
                  !  T_CGM**(0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) + &
                  !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM))*T_ISM &
                  !  **(-0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) - &
                  !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM)))))* &
                  !  T_ISM**4*(T_CGM/T_ISM)**(tanh((R - R0_ISM)/sigma_R_ISM) - tanh(( &
                  !  z0_ISM - abs(z))/sigma_z_ISM) + 2.0d0))/(sigma_r_CGM*sqrt(R**2 + &
                  !  z**2)*2.3025850929940457d0) + 10**(-2*abs(log(T_CGM**( &
                  !  0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) + &
                  !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM))*T_ISM &
                  !  **(-0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) - &
                  !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM)))))*( &
                  !  T_CGM/T_ISM)**(-tanh((R - R0_ISM)/sigma_R_ISM) + tanh((z0_ISM - &
                  !  abs(z))/sigma_z_ISM) - 2)*(10**(2*abs(log(T_CGM**( &
                  !  0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) + &
                  !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM))*T_ISM &
                  !  **(-0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) - &
                  !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM)))))* &
                  !  T_ISM**4*(T_CGM/T_ISM)**(tanh((R - R0_ISM)/sigma_R_ISM) - tanh(( &
                  !  z0_ISM - abs(z))/sigma_z_ISM) + 2)*(1 - tanh((R - R0_ISM)/ &
                  !  sigma_R_ISM)**2)*log(T_CGM/T_ISM)/sigma_R_ISM + 2*10**(2*abs(log( &
                  !  T_CGM**(0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) + &
                  !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM))*T_ISM &
                  !  **(-0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) - &
                  !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM)))))* &
                  !  T_CGM**(-1.0d0/2.0d0*(tanh((R - R0_ISM)/sigma_R_ISM) + tanh(( &
                  !  z0_ISM - abs(z))/sigma_z_ISM))/2.3025850929940457d0)*T_ISM**4* &
                  !  T_ISM**((1.0d0/2.0d0)*(tanh((R - R0_ISM)/sigma_R_ISM) + tanh(( &
                  !  z0_ISM - abs(z))/sigma_z_ISM))/2.3025850929940457d0)*(T_CGM/T_ISM &
                  !  )**(tanh((R - R0_ISM)/sigma_R_ISM) - tanh((z0_ISM - abs(z))/ &
                  !  sigma_z_ISM) + 2)*((1.0d0/2.0d0)*T_CGM**((1.0d0/2.0d0)*(tanh((R - &
                  !  R0_ISM)/sigma_R_ISM) + tanh((z0_ISM - abs(z))/sigma_z_ISM))/ &
                  !  2.3025850929940457d0)*T_ISM**(-1.0d0/2.0d0*(tanh((R - R0_ISM)/ &
                  !  sigma_R_ISM) + tanh((z0_ISM - abs(z))/sigma_z_ISM))/ &
                  !  2.3025850929940457d0)*(1 - tanh((R - R0_ISM)/sigma_R_ISM)**2)*log &
                  !  (T_CGM)/(sigma_R_ISM*2.3025850929940457d0) - 1.0d0/2.0d0*T_CGM** &
                  !  ((1.0d0/2.0d0)*(tanh((R - R0_ISM)/sigma_R_ISM) + tanh((z0_ISM - &
                  !  abs(z))/sigma_z_ISM))/2.3025850929940457d0)*T_ISM**(-1.0d0/2.0d0* &
                  !  (tanh((R - R0_ISM)/sigma_R_ISM) + tanh((z0_ISM - abs(z))/ &
                  !  sigma_z_ISM))/2.3025850929940457d0)*(1 - tanh((R - R0_ISM)/ &
                  !  sigma_R_ISM)**2)*log(T_ISM)/(sigma_R_ISM*2.3025850929940457d0))* &
                  !  2.3025850929940457d0*merge(0d0, safe_sign( &
                  !  log(T_CGM**(0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) &
                  ! + 0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM))* &
                  ! T_ISM**(-0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) - &
                  ! 0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM)))), abs &
                  ! (log(T_CGM**(0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM &
                  ! ) + 0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM))* &
                  ! T_ISM**(-0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) - &
                  ! 0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM)))) <= epsilon(1.0d0)&
                  ! ))*log(T_CGM**0.10857362047581296d0*(T_CGM/T_ICM)**( &
                  !  0.054286810237906478d0*tanh((r0_CGM - sqrt(R**2 + z**2))/ &
                  !  sigma_r_CGM) - 0.054286810237906478d0))/T_ISM**4)* &
                  !  2.3025850929940457d0/log(T_CGM)


    ! === dTINV_DZ SYMPY EXPRESSION ===
    ! dTinv_dz = -10**(-log((10.0d0**(2.0d0*abs(log(T_CGM**(0.21714724095162591d0* &
                    !  tanh((R - R0_ISM)/sigma_R_ISM) + 0.21714724095162591d0*tanh(( &
                    !  z0_ISM - abs(z))/sigma_z_ISM))*T_ISM**(-0.21714724095162591d0* &
                    !  tanh((R - R0_ISM)/sigma_R_ISM) - 0.21714724095162591d0*tanh(( &
                    !  z0_ISM - abs(z))/sigma_z_ISM)))))*T_ISM**4*(T_CGM/T_ISM)**(tanh(( &
                    !  R - R0_ISM)/sigma_R_ISM) - tanh((z0_ISM - abs(z))/sigma_z_ISM) + &
                    !  2.0d0))**log(T_CGM**0.10857362047581296d0*(T_CGM/T_ICM)**( &
                    !  0.054286810237906478d0*tanh((r0_CGM - sqrt(R**2 + z**2))/ &
                    !  sigma_r_CGM) - 0.054286810237906478d0)))/log(T_CGM))*(-1.0d0/ &
                    !  8.0d0*z*(T_CGM/T_ICM)**(1 - tanh((r0_CGM - sqrt(R**2 + z**2))/ &
                    !  sigma_r_CGM))*(T_CGM/T_ICM)**(tanh((r0_CGM - sqrt(R**2 + z**2))/ &
                    !  sigma_r_CGM) - 1)*(1 - tanh((r0_CGM - sqrt(R**2 + z**2))/ &
                    !  sigma_r_CGM)**2)*log(T_CGM/T_ICM)*log(10.0d0**(2.0d0*abs(log( &
                    !  T_CGM**(0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) + &
                    !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM))*T_ISM &
                    !  **(-0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) - &
                    !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM)))))* &
                    !  T_ISM**4*(T_CGM/T_ISM)**(tanh((R - R0_ISM)/sigma_R_ISM) - tanh(( &
                    !  z0_ISM - abs(z))/sigma_z_ISM) + 2.0d0))/(sigma_r_CGM*sqrt(R**2 + &
                    !  z**2)*2.3025850929940457d0) + 10**(-2*abs(log(T_CGM**( &
                    !  0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) + &
                    !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM))*T_ISM &
                    !  **(-0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) - &
                    !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM)))))*( &
                    !  T_CGM/T_ISM)**(-tanh((R - R0_ISM)/sigma_R_ISM) + tanh((z0_ISM - &
                    !  abs(z))/sigma_z_ISM) - 2)*(10**(2*abs(log(T_CGM**( &
                    !  0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) + &
                    !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM))*T_ISM &
                    !  **(-0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) - &
                    !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM)))))* &
                    !  T_ISM**4*(T_CGM/T_ISM)**(tanh((R - R0_ISM)/sigma_R_ISM) - tanh(( &
                    !  z0_ISM - abs(z))/sigma_z_ISM) + 2)*(1 - tanh((z0_ISM - abs(z))/ &
                    !  sigma_z_ISM)**2)*log(T_CGM/T_ISM)*safe_sign(z) &
                    !  /sigma_z_ISM + 2*10**(2*abs(log(T_CGM**( &
                    !  0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) + &
                    !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM))*T_ISM &
                    !  **(-0.21714724095162591d0*tanh((R - R0_ISM)/sigma_R_ISM) - &
                    !  0.21714724095162591d0*tanh((z0_ISM - abs(z))/sigma_z_ISM)))))* &
                    !  T_CGM**(-1.0d0/2.0d0*(tanh((R - R0_ISM)/sigma_R_ISM) + tanh(( &
                    !  z0_ISM - abs(z))/sigma_z_ISM))/2.3025850929940457d0)*T_ISM**4* &
                    !  T_ISM**((1.0d0/2.0d0)*(tanh((R - R0_ISM)/sigma_R_ISM) + tanh(( &
                    !  z0_ISM - abs(z))/sigma_z_ISM))/2.3025850929940457d0)*(T_CGM/T_ISM &
                    !  )**(tanh((R - R0_ISM)/sigma_R_ISM) - tanh((z0_ISM - abs(z))/ &
                    !  sigma_z_ISM) + 2)*(-1.0d0/2.0d0*T_CGM**((1.0d0/2.0d0)*(tanh((R - &
                    !  R0_ISM)/sigma_R_ISM) + tanh((z0_ISM - abs(z))/sigma_z_ISM))/ &
                    !  2.3025850929940457d0)*T_ISM**(-1.0d0/2.0d0*(tanh((R - R0_ISM)/ &
                    !  sigma_R_ISM) + tanh((z0_ISM - abs(z))/sigma_z_ISM))/ &
                    !  2.3025850929940457d0)*(1 - tanh((z0_ISM - abs(z))/sigma_z_ISM)**2 &
                    !  )*log(T_CGM)*safe_sign(z)/( &
                    !  sigma_z_ISM*2.3025850929940457d0) + (1.0d0/2.0d0)*T_CGM**((1.0d0/ &
                    !  2.0d0)*(tanh((R - R0_ISM)/sigma_R_ISM) + tanh((z0_ISM - abs(z))/ &
                    !  sigma_z_ISM))/2.3025850929940457d0)*T_ISM**(-1.0d0/2.0d0*(tanh((R &
                    !  - R0_ISM)/sigma_R_ISM) + tanh((z0_ISM - abs(z))/sigma_z_ISM))/ &
                    !  2.3025850929940457d0)*(1 - tanh((z0_ISM - abs(z))/sigma_z_ISM)**2 &
                    !  )*log(T_ISM)*safe_sign(z)/( &
                    !  sigma_z_ISM*2.3025850929940457d0))*2.3025850929940457d0*merge( &
                    !  0d0, safe_sign(log(T_CGM**(0.21714724095162591d0*tanh((R - &
                    ! R0_ISM)/sigma_R_ISM) + 0.21714724095162591d0*tanh((z0_ISM - abs(z &
                    ! ))/sigma_z_ISM))*T_ISM**(-0.21714724095162591d0*tanh((R - R0_ISM) &
                    ! /sigma_R_ISM) - 0.21714724095162591d0*tanh((z0_ISM - abs(z))/ &
                    ! sigma_z_ISM)))), abs(log(T_CGM**(0.21714724095162591d0*tanh((R - &
                    ! R0_ISM)/sigma_R_ISM) + 0.21714724095162591d0*tanh((z0_ISM - abs(z &
                    !  ))/sigma_z_ISM))*T_ISM**(-0.21714724095162591d0*tanh((R - R0_ISM) &
                    !  /sigma_R_ISM) - 0.21714724095162591d0*tanh((z0_ISM - abs(z))/ &
                    !  sigma_z_ISM)))) <= epsilon(1.0d0)))*log(T_CGM**0.10857362047581296d0*(T_CGM/ &
                    !  T_ICM)**(0.054286810237906478d0*tanh((r0_CGM - sqrt(R**2 + z**2)) &
                    !  /sigma_r_CGM) - 0.054286810237906478d0))/T_ISM**4)* &
                    !  2.3025850929940457d0/log(T_CGM)

    ! if (R**2 + z**2 == 0) then
    !   dTinv_dR = 0
    !   dTinv_dz = 0
    ! end if

    ! r_sqrt = sqrt(R**2 + d_halo**2 + z**2)

    ! === DPHI_DR SYMPY EXPRESSION ===
    ! dphi_dR = G*M_star*R/(R**2 + (a_star + sqrt(b_star**2 + z**2))**2)**(1.5d0) + G &
    !              *M_vir*R*log(1.0d0 + r_sqrt/r_s)/(fc*r_sqrt**(3.0d0)) - G*M_vir*R/(fc*(r_s + &
    !              r_sqrt)*r_sqrt**2)

    ! === DPHI_DZ SYMPY EXPRESSION ===
    ! dphi_dz = G*M_star*z*(a_star + sqrt(b_star**2 + z**2))/((R**2 + (a_star + sqrt(b_star**2 + &
    !              z**2))**2)**(1.5d0)*sqrt(b_star**2 + z**2)) + G*M_vir*z*log( &
    !              1.0d0 + r_sqrt/r_s)/(fc*r_sqrt**3.0d0) - G*M_vir*z/(fc*(r_s + r_sqrt)*r_sqrt**2)

    call gravpot_der_R(R, z, dphi_dR)
    call gravpot_der_z(R, z, dphi_dz)
  end subroutine evaluate_thermo_point

  !============================================================================
  ! Table construction
  !============================================================================

  ! Builds the equilibrium of the rotating galaxy on the (R,z) lookup grid and
  ! writes three files (only rank 0 does this):
  !   thermo table: T, cs2, d(1/T)/dR, d(1/T)/dz, dPhi/dR, dPhi/dz
  !   J table:      K = vphi^2/R, from the baroclinic condition
  !                 K = T * integral( dPhi/dR d(1/T)/dz - dPhi/dz d(1/T)/dR ) dz
  !   hydro table:  rho, vphi, P and the tracer label (1 ISM, 2 CGM, 3 ICM)
  ! The pressure follows from hydrostatic equilibrium with rotation:
  !   d ln P/dR = (vphi^2/R - dPhi/dR) / cs2  in the midplane, starting from
  !              rho = rho00 at R(reference_R_index),
  !   d ln P/dz = -dPhi/dz / cs2             up and down from the midplane.
  ! All integrals use the trapezoidal rule.
  subroutine create_all_lookup_tables(thermo_file, j_file, hydro_file, &
                                      R, Z, reference_R_index)
    character(len=*), intent(in) :: thermo_file
    character(len=*), intent(in) :: j_file
    character(len=*), intent(in) :: hydro_file
    double precision, intent(in) :: R(:)
    double precision, intent(in) :: Z(:)
    integer, intent(in)          :: reference_R_index

    integer :: i, j
    integer :: nr, nz
    integer :: midplane_index

    double precision :: dR, dZ
    double precision :: f_left, f_right

    double precision, allocatable :: T(:,:)
    double precision, allocatable :: cs2(:,:)
    double precision, allocatable :: dTinv_dR(:,:)
    double precision, allocatable :: dTinv_dz(:,:)
    double precision, allocatable :: dphi_dR(:,:)
    double precision, allocatable :: dphi_dz(:,:)
    double precision, allocatable :: integrand(:,:)
    double precision, allocatable :: K(:,:)
    double precision, allocatable :: logP_midplane(:)
    double precision, allocatable :: logP(:,:)
    double precision, allocatable :: rho(:,:)
    double precision, allocatable :: vphi(:,:)
    double precision, allocatable :: P(:,:)
    integer, allocatable :: trace(:,:)

    if (mype /= 0) return

    call validate_axes(R, Z, 'create_all_lookup_tables')

    nr = size(R)
    nz = size(Z)

    if (reference_R_index < 1 .or. reference_R_index > nr) then
      call mpistop('create_all_lookup_tables: invalid reference_R_index')
    end if

    if (rho00 <= 0.0d0) then
      call mpistop('create_all_lookup_tables: rho00 must be positive')
    end if

    write(*,'(a,es24.16)') 'G used in lookup      = ', G
    write(*,'(a,es24.16)') 'M_vir used in lookup  = ', M_vir
    write(*,'(a,es24.16)') 'M_star used in lookup = ', M_star
    write(*,'(a,es24.16)') 'r_s used in lookup    = ', r_s
    write(*,'(a,es24.16)') 'fc used in lookup     = ', fc
    write(*,'(a,es24.16)') 'd_halo used in lookup = ', d_halo

    allocate(T(nr,nz), cs2(nr,nz))
    allocate(dTinv_dR(nr,nz), dTinv_dz(nr,nz))
    allocate(dphi_dR(nr,nz), dphi_dz(nr,nz))

    do j = 1, nz
      do i = 1, nr
        call evaluate_thermo_point( &
             R(i), Z(j), T(i,j), cs2(i,j), &
             dTinv_dR(i,j), dTinv_dz(i,j), &
             dphi_dR(i,j), dphi_dz(i,j))
      end do
    end do

    if (minval(cs2) <= 0.0d0) then
      call mpistop('create_all_lookup_tables: cs2 must be positive; insert SymPy expressions')
    end if

    call write_thermo_table(thermo_file, R, Z, T, cs2, &
                            dTinv_dR, dTinv_dz, dphi_dR, dphi_dz)

    ! K is integrated over the complete global lookup Z range for every R.
    allocate(integrand(nr,nz), K(nr,nz))
    if (mype == 0) then
      write(*,'(a,es24.16)') 'minimum T = ', minval(T)
      write(*,'(a,es24.16)') 'maximum T = ', maxval(T)
      write(*,'(a,es24.16)') 'T range   = ', maxval(T)-minval(T)

      write(*,'(a,es24.16)') &
          'relative T range = ', &
          (maxval(T)-minval(T)) / &
          max(maxval(abs(T)), tiny(1.0d0))
    end if
    if (mype == 0) then
      write(*,'(a,es24.16)') &
          'min dTinv_dR = ', minval(dTinv_dR)
      write(*,'(a,es24.16)') &
          'max dTinv_dR = ', maxval(dTinv_dR)
      write(*,'(a,es24.16)') &
          'max |dTinv_dR| = ', maxval(abs(dTinv_dR))
      write(*,'(a,i0)') &
          'nonzero dTinv_dR cells = ', count(dTinv_dR /= 0.0d0)

      write(*,'(a,es24.16)') &
          'min dTinv_dz = ', minval(dTinv_dz)
      write(*,'(a,es24.16)') &
          'max dTinv_dz = ', maxval(dTinv_dz)
      write(*,'(a,es24.16)') &
          'max |dTinv_dz| = ', maxval(abs(dTinv_dz))
      write(*,'(a,i0)') &
          'nonzero dTinv_dz cells = ', count(dTinv_dz /= 0.0d0)

      write(*,'(a,es24.16)') &
          'max |dphi_dR| = ', maxval(abs(dphi_dR))
      write(*,'(a,i0)') &
          'nonzero dphi_dR cells = ', count(dphi_dR /= 0.0d0)

      write(*,'(a,es24.16)') &
          'max |dphi_dz| = ', maxval(abs(dphi_dz))
      write(*,'(a,i0)') &
          'nonzero dphi_dz cells = ', count(dphi_dz /= 0.0d0)

      write(*,'(a,es24.16)') &
          'max |dphi_dR*dTinv_dz| = ', &
          maxval(abs(dphi_dR*dTinv_dz))
      write(*,'(a,i0)') &
          'nonzero first-product cells = ', &
          count(dphi_dR*dTinv_dz /= 0.0d0)

      write(*,'(a,es24.16)') &
          'max |dphi_dz*dTinv_dR| = ', &
          maxval(abs(dphi_dz*dTinv_dR))
      write(*,'(a,i0)') &
          'nonzero second-product cells = ', &
          count(dphi_dz*dTinv_dR /= 0.0d0)
    end if

    ! Baroclinic integrand. Integrating it along z gives vphi^2/R (times T).
    integrand = dphi_dR*dTinv_dz - dphi_dz*dTinv_dR

    if (mype == 0) then
      write(*,'(a,es24.16)') &
          'min J integrand = ', minval(integrand)

      write(*,'(a,es24.16)') &
          'max J integrand = ', maxval(integrand)

      write(*,'(a,es24.16)') &
          'max |J integrand| = ', maxval(abs(integrand))

      write(*,'(a,i0)') &
          'nonzero J-integrand cells = ', count(integrand /= 0.0d0)
    end if

    K(:,1) = 0.0d0

    do j = 2, nz
      dZ = Z(j) - Z(j-1)
      K(:,j) = K(:,j-1) + 0.5d0*dZ * &
               (integrand(:,j-1) + integrand(:,j))
    end do

    if (mype == 0) then
      write(*,'(a,es24.16)') &
          'raw integral minimum = ', minval(K)

      write(*,'(a,es24.16)') &
          'raw integral maximum = ', maxval(K)

      write(*,'(a,es24.16)') &
          'raw integral max abs = ', maxval(abs(K))
    end if

    K = T*K

    if (mype == 0) then
      write(*,'(a,es24.16)') &
          'final J minimum = ', minval(K)

      write(*,'(a,es24.16)') &
          'final J maximum = ', maxval(K)

      write(*,'(a,es24.16)') &
          'final J max abs = ', maxval(abs(K))

      write(*,'(a,i0)') &
          'nonzero final J cells = ', count(K /= 0.0d0)
    end if

    call write_J_table(j_file, R, Z, K)

    ! The radial pressure integral is evaluated over the complete R axis.
    ! The vertical pressure integral is evaluated upward and downward from
    ! the lookup coordinate nearest z=0 over the complete Z axis.
    midplane_index = minloc(abs(Z), dim=1)

    allocate(logP_midplane(nr), logP(nr,nz))
    allocate(rho(nr,nz), vphi(nr,nz), P(nr,nz), trace(nr,nz))

    ! Start of the midplane integration: rho = rho00 at the reference radius.
    logP_midplane(reference_R_index) = &
         log(rho00*cs2(reference_R_index,midplane_index))

    print *, "Radial coordinate of reference index: ", R(reference_R_index)

    do i = reference_R_index + 1, nr
      dR = R(i) - R(i-1)

      f_left = (K(i-1,midplane_index) - dphi_dR(i-1,midplane_index)) / &
               cs2(i-1,midplane_index)
      f_right = (K(i,midplane_index) - dphi_dR(i,midplane_index)) / &
                cs2(i,midplane_index)

      logP_midplane(i) = logP_midplane(i-1) + &
                         0.5d0*dR*(f_left + f_right)
    end do

    do i = reference_R_index - 1, 1, -1
      print *, "second loop"
      dR = R(i+1) - R(i)

      f_left = (K(i,midplane_index) - dphi_dR(i,midplane_index)) / &
               cs2(i,midplane_index)
      f_right = (K(i+1,midplane_index) - dphi_dR(i+1,midplane_index)) / &
                cs2(i+1,midplane_index)

      logP_midplane(i) = logP_midplane(i+1) - &
                         0.5d0*dR*(f_left + f_right)
    end do

    logP(:,midplane_index) = logP_midplane

    do j = midplane_index + 1, nz
      dZ = Z(j) - Z(j-1)

      do i = 1, nr
        f_left  = -dphi_dz(i,j-1)/cs2(i,j-1)
        f_right = -dphi_dz(i,j  )/cs2(i,j  )

        logP(i,j) = logP(i,j-1) + 0.5d0*dZ*(f_left + f_right)
      end do
    end do

    do j = midplane_index - 1, 1, -1
      dZ = Z(j+1) - Z(j)

      do i = 1, nr
        f_left  = -dphi_dz(i,j  )/cs2(i,j  )
        f_right = -dphi_dz(i,j+1)/cs2(i,j+1)

        logP(i,j) = logP(i,j+1) - 0.5d0*dZ*(f_left + f_right)
      end do
    end do

    ! Density from the isothermal equation of state, rotation from K, and the
    ! tracer label from the temperature: below 3 T_ISM is disc gas, below
    ! T_ICM/3 is halo gas, everything hotter is ICM.
    P   = exp(logP)
    rho = P/cs2

    do j = 1, nz
      do i = 1, nr
        vphi(i,j) = sqrt(max(0.0d0, R(i)*K(i,j)))
        if (T(i,j) < 3.0d0 * T_ISM) then
          trace(i,j) = 1 !ISM
        else if (T(i,j) < T_ICM / 3.0d0) then
          trace(i,j) = 2 !CGM
        else
          trace(i,j) = 3 !ICM
        end if
      end do
    end do

    call write_hydro_table(hydro_file, R, Z, rho, vphi, P, trace)

    deallocate(T, cs2, dTinv_dR, dTinv_dz, dphi_dR, dphi_dz)
    deallocate(integrand, K, logP_midplane, logP, rho, vphi, P, trace)
  end subroutine create_all_lookup_tables

  !============================================================================
  ! File output
  !============================================================================

  ! Each table file has a header (magic label, version, nr, nz), then the R
  ! and z axes, then the values. Writes the thermo table.
  subroutine write_thermo_table(filename, R, Z, T, cs2, dTinv_dR, &
                                dTinv_dz, dphi_dR, dphi_dz)
    character(len=*), intent(in) :: filename
    double precision, intent(in) :: R(:), Z(:)
    double precision, intent(in) :: T(:,:), cs2(:,:)
    double precision, intent(in) :: dTinv_dR(:,:), dTinv_dz(:,:)
    double precision, intent(in) :: dphi_dR(:,:), dphi_dz(:,:)

    integer :: unit, ios
    print *, "Creating thermo table"
    open(newunit=unit, file=trim(filename), status='replace', &
         action='write', access='stream', form='unformatted', iostat=ios)

    if (ios /= 0) call mpistop('cannot create '//trim(filename))

    write(unit) thermo_magic, table_version, size(R), size(Z)
    write(unit) R, Z
    write(unit) T, cs2, dTinv_dR, dTinv_dz, dphi_dR, dphi_dz
    close(unit)
  end subroutine write_thermo_table

  ! Writes the rotation table K = vphi^2/R (header, axes, values).
  subroutine write_J_table(filename, R, Z, K)
    character(len=*), intent(in) :: filename
    double precision, intent(in) :: R(:), Z(:), K(:,:)

    integer :: unit, ios

    print *, "Creating J table"

    open(newunit=unit, file=trim(filename), status='replace', &
         action='write', access='stream', form='unformatted', iostat=ios)

    if (ios /= 0) call mpistop('cannot create '//trim(filename))

    write(unit) j_magic, table_version, size(R), size(Z)
    write(unit) R, Z
    write(unit) K
    close(unit)
  end subroutine write_J_table

  ! Writes the table used for the initial condition: rho, vphi, P and the
  ! tracer label.
  subroutine write_hydro_table(filename, R, Z, rho, vphi, P, trace)
    character(len=*), intent(in) :: filename
    double precision, intent(in) :: R(:), Z(:)
    double precision, intent(in) :: rho(:,:), vphi(:,:), P(:,:)
    integer, intent(in) :: trace(:,:)

    integer :: unit, ios

    print *, "Creating hydro table"

    open(newunit=unit, file=trim(filename), status='replace', &
         action='write', access='stream', form='unformatted', iostat=ios)

    if (ios /= 0) call mpistop('cannot create '//trim(filename))

    write(unit) hydro_magic, table_version, size(R), size(Z)
    write(unit) R, Z
    write(unit) rho, vphi, P, trace
    close(unit)
  end subroutine write_hydro_table

  !============================================================================
  ! File input and validation
  !============================================================================

  ! True if the existing thermo table was made on exactly this R,z grid, so
  ! the old tables can be reused instead of being recomputed.
  logical function thermo_grid_matches(filename, R, Z) result(matches)
    character(len=*), intent(in) :: filename
    double precision, intent(in) :: R(:), Z(:)

    character(len=8) :: magic
    integer :: unit, ios, version, nr, nz
    double precision :: tolerance_R, tolerance_Z
    double precision, allocatable :: file_R(:), file_Z(:)

    matches = .false.

    open(newunit=unit, file=trim(filename), status='old', &
         action='read', access='stream', form='unformatted', iostat=ios)
    if (ios /= 0) return

    read(unit, iostat=ios) magic, version, nr, nz

    if (ios /= 0 .or. magic /= thermo_magic .or. &
        version /= table_version .or. nr /= size(R) .or. nz /= size(Z)) then
      close(unit)
      return
    end if

    allocate(file_R(nr), file_Z(nz))
    read(unit, iostat=ios) file_R, file_Z
    close(unit)

    if (ios == 0) then
      tolerance_R = 64.0d0*epsilon(1.0d0)*max(1.0d0, maxval(abs(R)))
      tolerance_Z = 64.0d0*epsilon(1.0d0)*max(1.0d0, maxval(abs(Z)))

      matches = maxval(abs(file_R-R)) <= tolerance_R .and. &
                maxval(abs(file_Z-Z)) <= tolerance_Z
    end if

    deallocate(file_R, file_Z)
  end function thermo_grid_matches

  ! Opens a lookup file and checks its label (magic) and version, so an old
  ! or wrong file is never used. Returns the open unit and the table size.
  subroutine read_table_header(filename, expected_magic, unit, nr, nz)
    character(len=*), intent(in)  :: filename
    character(len=*), intent(in)  :: expected_magic
    integer, intent(out)          :: unit, nr, nz

    character(len=8) :: magic
    integer :: ios, version

    open(newunit=unit, file=trim(filename), status='old', &
         action='read', access='stream', form='unformatted', iostat=ios)

    if (ios /= 0) call mpistop('cannot open '//trim(filename))

    read(unit, iostat=ios) magic, version, nr, nz

    if (ios /= 0 .or. magic /= expected_magic .or. version /= table_version) then
      call mpistop('invalid or incompatible lookup header in '//trim(filename))
    end if
  end subroutine read_table_header

  ! Stores the R and z axes read from a file in Rgrid and Zgrid.
  subroutine replace_axes(R, Z)
    double precision, intent(in) :: R(:), Z(:)

    if (allocated(Rgrid)) deallocate(Rgrid)
    if (allocated(Zgrid)) deallocate(Zgrid)

    allocate(Rgrid(size(R)), Zgrid(size(Z)))
    Rgrid = R
    Zgrid = Z
  end subroutine replace_axes

  ! The three routines below read the thermo, J and hydro tables into the
  ! module arrays. Only the hydro table is needed to start the run.
  subroutine read_thermo_table(filename)
    character(len=*), intent(in) :: filename

    integer :: unit, ios, nr, nz
    double precision, allocatable :: R(:), Z(:)

    call read_table_header(filename, thermo_magic, unit, nr, nz)

    allocate(R(nr), Z(nz))
    read(unit) R, Z
    call replace_axes(R, Z)

    allocate(T_tab(nr,nz), cs2_tab(nr,nz))
    allocate(dTinv_dR_tab(nr,nz), dTinv_dz_tab(nr,nz))
    allocate(dphi_dR_tab(nr,nz), dphi_dz_tab(nr,nz))

    read(unit, iostat=ios) T_tab, cs2_tab, dTinv_dR_tab, &
                            dTinv_dz_tab, dphi_dR_tab, dphi_dz_tab
    close(unit)

    if (ios /= 0) call mpistop('truncated table: '//trim(filename))

    deallocate(R, Z)
  end subroutine read_thermo_table

  subroutine read_J_table(filename)
    character(len=*), intent(in) :: filename

    integer :: unit, ios, nr, nz
    double precision, allocatable :: R(:), Z(:)

    call read_table_header(filename, j_magic, unit, nr, nz)

    allocate(R(nr), Z(nz))
    read(unit) R, Z
    call replace_axes(R, Z)

    allocate(J_tab(nr,nz))
    read(unit, iostat=ios) J_tab
    close(unit)

    if (ios /= 0) call mpistop('truncated table: '//trim(filename))

    deallocate(R, Z)
  end subroutine read_J_table

  subroutine read_hydro_table(filename)
    character(len=*), intent(in) :: filename

    integer :: unit, ios, nr, nz
    double precision, allocatable :: R(:), Z(:)

    call read_table_header(filename, hydro_magic, unit, nr, nz)

    allocate(R(nr), Z(nz))
    read(unit) R, Z
    call replace_axes(R, Z)

    allocate(rho_tab(nr,nz), vphi_tab(nr,nz), P_tab(nr,nz), trace_tab(nr, nz))
    read(unit, iostat=ios) rho_tab, vphi_tab, P_tab, trace_tab
    close(unit)

    if (ios /= 0) call mpistop('truncated table: '//trim(filename))

    deallocate(R, Z)
  end subroutine read_hydro_table

  ! Allocates all lookup arrays (used when every table is read).
  subroutine allocate_lookup_storage(nr, nz)
    integer, intent(in) :: nr, nz

    allocate(Rgrid(nr), Zgrid(nz))
    allocate(T_tab(nr,nz), cs2_tab(nr,nz))
    allocate(dTinv_dR_tab(nr,nz), dTinv_dz_tab(nr,nz))
    allocate(dphi_dR_tab(nr,nz), dphi_dz_tab(nr,nz))
    allocate(J_tab(nr,nz))
    allocate(rho_tab(nr,nz), vphi_tab(nr,nz), P_tab(nr,nz), trace_tab(nr, nz))
  end subroutine allocate_lookup_storage

  ! Allocates only the arrays of the hydro table (used on the MPI ranks that
  ! receive the table from rank 0).
  subroutine allocate_hydro_lookup_storage(nr, nz)
    integer, intent(in) :: nr
    integer, intent(in) :: nz

    allocate(Rgrid(nr))
    allocate(Zgrid(nz))

    allocate(rho_tab(nr,nz))
    allocate(vphi_tab(nr,nz))
    allocate(P_tab(nr,nz))
    allocate(trace_tab(nr, nz))
  end subroutine allocate_hydro_lookup_storage

  ! Checks that the axes increase and that cs2, rho and P are positive.
  subroutine validate_loaded_tables()
    call validate_axes(Rgrid, Zgrid, 'lookup tables')

    if (minval(cs2_tab) <= 0.0d0) call mpistop('lookup table contains non-positive cs2')
    if (minval(rho_tab) <= 0.0d0) call mpistop('lookup table contains non-positive rho')
    if (minval(P_tab) <= 0.0d0) call mpistop('lookup table contains non-positive pressure')
  end subroutine validate_loaded_tables

  ! Checks the hydro table after reading: arrays allocated, sizes consistent,
  ! all values finite, rho and P positive and vphi not negative.
  subroutine validate_hydro_table()
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    ! Coordinate arrays
    if (.not. allocated(Rgrid)) then
      call mpistop('validate_hydro_table: Rgrid is not allocated')
    end if

    if (.not. allocated(Zgrid)) then
      call mpistop('validate_hydro_table: Zgrid is not allocated')
    end if

    call validate_axes(Rgrid, Zgrid, 'hydro lookup table')

    ! Hydro fields
    if (.not. allocated(rho_tab)) then
      call mpistop('validate_hydro_table: rho_tab is not allocated')
    end if

    if (.not. allocated(vphi_tab)) then
      call mpistop('validate_hydro_table: vphi_tab is not allocated')
    end if

    if (.not. allocated(P_tab)) then
      call mpistop('validate_hydro_table: P_tab is not allocated')
    end if

    if (.not. allocated(trace_tab)) then
      call mpistop('validate_hydro_table: trace_tab is not allocated')
    end if

    ! Dimensions
    if (size(rho_tab,1) /= size(Rgrid) .or. &
        size(rho_tab,2) /= size(Zgrid)) then
      call mpistop( &
          'validate_hydro_table: rho_tab dimensions do not match axes')
    end if

    if (size(vphi_tab,1) /= size(Rgrid) .or. &
        size(vphi_tab,2) /= size(Zgrid)) then
      call mpistop( &
          'validate_hydro_table: vphi_tab dimensions do not match axes')
    end if

    if (size(P_tab,1) /= size(Rgrid) .or. &
        size(P_tab,2) /= size(Zgrid)) then
      call mpistop( &
          'validate_hydro_table: P_tab dimensions do not match axes')
    end if

    ! Finite values
    if (.not. all(ieee_is_finite(rho_tab))) then
      call mpistop('hydro lookup table contains non-finite rho')
    end if

    if (.not. all(ieee_is_finite(vphi_tab))) then
      call mpistop('hydro lookup table contains non-finite vphi')
    end if

    if (.not. all(ieee_is_finite(P_tab))) then
      call mpistop('hydro lookup table contains non-finite pressure')
    end if

    ! Physical values
    if (minval(rho_tab) <= 0.0d0) then
      call mpistop('hydro lookup table contains non-positive rho')
    end if

    if (minval(P_tab) <= 0.0d0) then
      call mpistop('hydro lookup table contains non-positive pressure')
    end if

    if (minval(vphi_tab) < 0.0d0) then
      call mpistop('hydro lookup table contains negative vphi')
    end if
  end subroutine validate_hydro_table

  ! Checks that both axes have at least two points and strictly increase.
  subroutine validate_axes(R, Z, caller)
    double precision, intent(in) :: R(:), Z(:)
    character(len=*), intent(in) :: caller

    integer :: i

    if (size(R) < 2 .or. size(Z) < 2) then
      call mpistop(trim(caller)//': each lookup axis needs at least two points')
    end if

    do i = 2, size(R)
      if (R(i) <= R(i-1)) call mpistop(trim(caller)//': R axis is not increasing')
    end do

    do i = 2, size(Z)
      if (Z(i) <= Z(i-1)) call mpistop(trim(caller)//': z axis is not increasing')
    end do
  end subroutine validate_axes

  !============================================================================
  ! Bilinear interpolation
  !============================================================================

  ! Index i with axis(i) <= coordinate < axis(i+1), found by bisection.
  ! Points outside the axis use the first or last interval.
  integer function bracket_index(axis, coordinate) result(index)
    double precision, intent(in) :: axis(:)
    double precision, intent(in) :: coordinate

    integer :: lower, upper, middle

    if (coordinate <= axis(1)) then
      index = 1
      return
    end if

    if (coordinate >= axis(size(axis))) then
      index = size(axis)-1
      return
    end if

    lower = 1
    upper = size(axis)

    do while (upper-lower > 1)
      middle = (lower+upper)/2

      if (axis(middle) <= coordinate) then
        lower = middle
      else
        upper = middle
      end if
    end do

    index = lower
  end function bracket_index

  ! Bilinear interpolation of a lookup field at (R,z).
  double precision function bilinear_interpolate(R, Z, field) result(value)
    double precision, intent(in) :: R, Z
    double precision, intent(in) :: field(:,:)

    integer :: i, j
    double precision :: weight_R, weight_Z

    i = bracket_index(Rgrid, R)
    j = bracket_index(Zgrid, Z)

    weight_R = (R-Rgrid(i))/(Rgrid(i+1)-Rgrid(i))
    weight_Z = (Z-Zgrid(j))/(Zgrid(j+1)-Zgrid(j))

    value = (1.0d0-weight_R)*(1.0d0-weight_Z)*field(i,j)     + &
             weight_R       *(1.0d0-weight_Z)*field(i+1,j)   + &
            (1.0d0-weight_R)*weight_Z       *field(i,j+1)   + &
             weight_R       *weight_Z       *field(i+1,j+1)
  end function bilinear_interpolate

  ! Tracer label at (R,z), taken from the nearest lookup point (a label cannot
  ! be averaged).
  integer function trace_interpolate(R, Z, trace) result(value)
    double precision, intent(in) :: R, Z
    integer, intent(in) :: trace(:,:)

    integer :: i, j
    i = bracket_index(Rgrid, R)
    j = bracket_index(Zgrid, Z)
    if (abs(Rgrid(i) - R) <= abs(Rgrid(i+1) - R)) then
      if (abs(Zgrid(j) - Z) <= abs(Zgrid(j+1) - Z)) then
        value = trace(i, j)
      else
        value = trace(i, j+1)
      end if
    else
      if (abs(Zgrid(j) - Z) <= abs(Zgrid(j+1) - Z)) then
        value = trace(i+1, j)
      else 
        value = trace(i+1, j+1)
      end if
    end if
  end function trace_interpolate

  ! Fills rho, vphi, P and the tracer label for every cell centre of one
  ! AMRVAC block by interpolating the hydro table.
  subroutine interpolate_hydro_block(ixI^L, ixO^L, x, rho, vphi, P, trace)
    integer, intent(in) :: ixI^L, ixO^L

    double precision, intent(in) :: x(ixI^S,1:ndim)

    double precision, intent(out) :: rho(ixI^S)
    double precision, intent(out) :: vphi(ixI^S)
    double precision, intent(out) :: P(ixI^S)
    ! double precision, intent(out) :: cs2(ixI^S)
    integer, intent(out) :: trace(ixI^S)

    integer :: ix1, ix2, ix3
    double precision :: R_cgs, Z_cgs
    

    ! cylindrical_3D coordinate order for this setup: (R,z,phi).
    do ix3 = ixOmin3, ixOmax3
      do ix2 = ixOmin2, ixOmax2
        do ix1 = ixOmin1, ixOmax1
          R_cgs = x(ix1,ix2,ix3,1)
          Z_cgs = x(ix1,ix2,ix3,2)

          rho(ix1,ix2,ix3) = &
               bilinear_interpolate(R_cgs, Z_cgs, rho_tab)
          vphi(ix1,ix2,ix3) = &
               bilinear_interpolate(R_cgs, Z_cgs, vphi_tab)
          P(ix1,ix2,ix3) = &
               bilinear_interpolate(R_cgs, Z_cgs, P_tab)
          trace(ix1, ix2, ix3) = trace_interpolate(R_cgs, Z_cgs, trace_tab)
          ! cs2(ix1,ix2,ix3) = &
          !      bilinear_interpolate(R_cgs, Z_cgs, cs2_tab)
        end do
      end do
    end do
  end subroutine interpolate_hydro_block

end module mod_galaxy_lookup
!=============================================================================
! MPI-AMRVAC user module for lookup-table initialization of a rotating galaxy.
!
! cylindrical_3D ordering used by this setup:
!   coordinates: (R,z,phi)
!   velocities:  (vR,vz,vphi)
!
! Lookup files contain CGS quantities. AMRVAC coordinates are converted to CGS
! before interpolation, and interpolated primitive variables are converted back
! to code units before hd_to_conserved is called.
!
! Physical setup (Ghosh, Dutta & Sharma 2024, MNRAS 531, 3445):
!   a rotating ISM disc (T_ISM) inside a hot, non-rotating CGM (T_CGM), held
!   by the gravity of a stellar disc (Miyamoto-Nagai) and a dark matter halo
!   (NFW). We work in the rest frame of the galaxy, so the ICM (T_ICM) enters
!   as a wind along +z with speed v_rel and number density number_density_w.
!
! Order of operations:
!   1. usr_init reads /usr_list/, sets the units and registers the user
!      routines below.
!   2. initglobaldata_usr converts the parameters to code units, creates the
!      lookup tables if needed (create_all_lookup_tables) and sends them to
!      every MPI rank.
!   3. initonegrid_usr interpolates the tables onto each block and blends the
!      galaxy into the wind outside r0_CGM.
!   4. During the run: gravity is the external potential, specialbound_usr
!      feeds the wind in at the lower z boundary, and disc_refine_grid
!      controls where the mesh is refined.
!
! Tracers: tracer(1) = ISM, tracer(2) = CGM, tracer(3) = ICM. Each stores
! rho times the mass fraction of that gas, so it is advected like a density.
!=============================================================================
module mod_usr
  use mod_hd
  use mod_galaxy_lookup

  implicit none

  integer, parameter :: filename_length = 512

  ! Lookup-file paths
  character(len=filename_length) :: thermo_table_file = 'thermo_table.bin'
  character(len=filename_length) :: J_table_file      = 'J_table.bin'
  character(len=filename_length) :: hydro_table_file  = 'hydro_table.bin'

  ! Lookup-grid prescription
  integer :: table_nR = 2048
  integer :: table_nZ = 2049

  character(len=16) :: R_table_spacing = 'power'
  character(len=16) :: Z_table_spacing = 'asinh'

  double precision :: R_table_stretch = 2.0d0
  double precision :: Z_table_stretch = 10.0d0

  ! R index at which rho(R,z=0)=rho00 fixes the hydrostatic normalization.
  integer :: hydro_reference_R_index = 1

  ! User-specified AMRVAC normalization units, all in CGS.
  double precision :: usr_unit_length        = 1.0d0  ! cm
  double precision :: usr_unit_mass = 1.0d0  ! g
  double precision :: usr_unit_temperature   = 1.0d0  ! K
  double precision :: usr_unit_pressure   = 1.0d0 

  logical :: tables_loaded = .false.

  ! Frame tracking 
  ! The grid moves in +z at frame_vz (lab frame). frame_z is the distance the
  ! grid moved. Lab-frame vz = grid vz + frame_vz (vr, vphi does not change)
  logical :: track_frame = .false.   ! off: the galaxy stays fixed in its own potential (as in the paper)
  double precision :: frame_vz = 0.0d0
  double precision :: frame_z = 0.0d0
  integer :: inlet_switches = 0

  ! user parameters (read from &usr_list) 
  double precision :: v_rel = 1.0d0   ! wind speed
  double precision :: number_density_w = 1.0d0 ! wind number density
  logical :: wind_everywhere = .true. ! .true. : wind fills the box at t=0 (as in the paper)

  ! Disc-only refinement (read from &usr_list).
  ! With disc_refine = .true., blocks that reach into the box R < disc_Rmax,
  ! |z| < disc_zmax are forced up to disc_level and kept there; every other
  ! block is capped at outside_max_level (the usual Lohner criterion still
  ! decides where to refine below that cap). Lengths are in code units (kpc).
  ! With disc_refine = .false. refinement works exactly as before.
  logical :: disc_refine = .false.
  integer :: disc_level = 5
  integer :: outside_max_level = 4
  double precision :: disc_Rmax = 26.0d0
  double precision :: disc_zmax = 2.0d0

  ! Wind reference state in AMRVAC code units.
  double precision :: rho_w = 0.0d0
  double precision :: p_w   = 0.0d0
  double precision :: v_w   = 0.0d0

contains

  !============================================================================
  ! Parameter input and AMRVAC registration
  !============================================================================

  ! Reads the user parameters from the /usr_list/ namelist in the .par file(s).
  subroutine usr_params_read(files)
    character(len=*), intent(in) :: files(:)

    integer :: n

    namelist /usr_list/ &
         v_rel, number_density_w, wind_everywhere, track_frame, &
         thermo_table_file, J_table_file, hydro_table_file, &
         table_nR, table_nZ, &
         R_table_spacing, Z_table_spacing, &
         R_table_stretch, Z_table_stretch, &
         hydro_reference_R_index, &
         usr_unit_length, usr_unit_mass, usr_unit_temperature, usr_unit_pressure, &
         r_s, G, M_vir, m_star, fc, d_halo, a_star, b_star, &
         T_CGM, T_ICM, T_ISM, &
         r0_CGM, R0_ISM, sigma_R_ISM, sigma_r_CGM, &
         z0_ISM, sigma_z_ISM, mu, rho00, k_B, mp, &
         disc_refine, disc_level, outside_max_level, disc_Rmax, disc_zmax

    do n = 1, size(files)
      open(unitpar, file=trim(files(n)), status='old')
      read(unitpar, usr_list, end=111)
111   close(unitpar)
    end do
  end subroutine usr_params_read

  ! Called once by AMRVAC at start-up: reads the parameters, sets the units
  ! (kpc, solar mass, K and 1e-24 dyn/cm^2 in our .par files), connects the
  ! user routines to AMRVAC and selects 3D cylindrical coordinates (R,z,phi).
  subroutine usr_init()
    use mpi
    call usr_params_read(par_files)

    call validate_user_parameters()

    ! These must be set before hd_activate so AMRVAC derives
    ! unit_velocity and unit_pressure from the requested normalization.
    unit_length        = usr_unit_length
    unit_density       = usr_unit_mass / usr_unit_length**3
    unit_temperature   = usr_unit_temperature
    unit_pressure      = usr_unit_pressure

    usr_set_parameters     => initglobaldata_usr
    usr_init_one_grid      => initonegrid_usr
    usr_special_bc         => specialbound_usr
    usr_aux_output         => extra_var_output
    usr_add_aux_names      => extra_var_names_output
    usr_process_adv_global => follow_cloud
    usr_write_analysis     => cloud_history
    usr_gravity            => gravity
    usr_refine_grid        => disc_refine_grid

    call set_coordinate_system('cylindrical_3D')
    call hd_activate()

    if (mype == 0) then
      write(*,'(a)') 'Units immediately after hd_activate:'
      write(*,'(a,es24.16)') '  unit_length      = ', unit_length
      write(*,'(a,es24.16)') '  unit_density     = ', unit_density
      write(*,'(a,es24.16)') '  unit_temperature = ', unit_temperature
      write(*,'(a,es24.16)') '  unit_mass        = ', unit_mass
      write(*,'(a,es24.16)') '  unit_time        = ', unit_time
      write(*,'(a,es24.16)') '  unit_velocity    = ', unit_velocity
      write(*,'(a,es24.16)') '  unit_pressure    = ', unit_pressure
    end if
  end subroutine usr_init

  ! Stops the run early if a unit or table size in the .par file is invalid.
  subroutine validate_user_parameters()
    if (usr_unit_length      <= 0.0d0 .or. &
        usr_unit_mass        <= 0.0d0 .or. &
        usr_unit_temperature <= 0.0d0) then
      call mpistop('all normalization units must be positive')
    end if

    if (table_nR < 2 .or. table_nZ < 2) then
      call mpistop('table_nR and table_nZ must both be at least 2')
    end if

    if (mu <= 0.0d0) call mpistop('mu must be positive')
    if (rho00 <= 0.0d0) call mpistop('rho00 must be positive')
  end subroutine validate_user_parameters

 !Special z boundaries. The relative wind (v_w - frame_vz) enters at the lower z face if it is >= 0, and at the upper z face if it is < 0.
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

    is_inlet = (iB == 3 .and. v_rel - frame_vz >= 0.0d0) .or. &
               (iB == 4 .and. v_rel - frame_vz <  0.0d0)

    if (is_inlet) then
       w(ixO^S, rho_) = rho_w
       w(ixO^S, mom(1)) = 0.0d0
       w(ixO^S, mom(2)) = v_rel - frame_vz
       w(ixO^S, mom(3)) = 0.0d0   !now for 3d. inflow has v_phi = 0
       w(ixO^S, p_) = p_w
       if (hd_n_tracer >= 3) then 
        w(ixO^S, tracer(1)) = 0.0d0
        w(ixO^S, tracer(2)) = 0.0d0
        w(ixO^S, tracer(3)) = rho_w
       call eos%to_conserved(ixI^L, ixO^L, w, x)
      end if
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

  ! Names of the extra output variables above, in the same order.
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
    double precision :: sums(5), dv, target_vz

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
               'frame_vz,frame_z,vy_lab,y_lab,inlet_switches'
       else
          open(unitanalysis, file=trim(filename), status='old', position='append')
       end if
       write(unitanalysis,'(es24.16,10(",",es24.16))') global_time, sums(1), mean, &
            frame_vz, frame_z, mean(2) + frame_vz, mean(4) + frame_z, dble(inlet_switches)
       close(unitanalysis)
    end if
    first_call = .false.
  end subroutine cloud_history

  ! External gravity used during the run: g = -grad Phi, with the same
  ! stellar disc (MN) and dark matter halo (DM) potential as gravpot_der_R/z.
  ! x(:,1) = R and x(:,2) = z. The potential is axisymmetric, so g_phi = 0.
  subroutine gravity(ixI^L,ixO^L,wCT,x,gravity_field)
    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(in)    :: wCT(ixI^S,1:nw)
    double precision, intent(out)   :: gravity_field(ixI^S,ndim)

    double precision                ::dphi_R(ixI^S), dphi_z(ixI^S)
    double precision :: dPhi_dR_MN(ixI^S), dPhi_dR_DM(ixI^S)
    double precision :: factorMN, dist2_R(ixI^S), dist1_R(ixI^S), factorDM, radDist2_R(ixI^S), term1_R(ixI^S), term2_R(ixI^S)

    double precision :: dPhi_dz_MN(ixI^S), dPhi_dz_DM(ixI^S)
    double precision :: dist2_z(ixI^S), dist1_z(ixI^S), radDist2_z(ixI^S), term1_z(ixI^S), term2_z(ixI^S)

    factorMN = M_star * G
    factorDM = G * M_vir / (fc * r_s)

    !dR
    dist2_R(ixI^S) = x(ixI^S,2)**2.0d0 + b_star**2.0d0
    dist1_R(ixI^S) = x(ixI^S,1)**2.0d0 + (a_star + sqrt(dist2_R(ixI^S)))**2.0d0
    dPhi_dR_MN(ixI^S) = x(ixI^S,1) / dist1_R(ixI^S)**(1.5d0)
    dPhi_dR_MN(ixI^S) = dPhi_dR_MN(ixI^S) * factorMN

    radDist2_R(ixI^S) = x(ixI^S,1)**2.0d0 + x(ixI^S,2)**2.0d0 + d_halo**2.0d0
    term1_R(ixI^S) = r_s * log(1.0d0 + sqrt(radDist2_R(ixI^S)) / r_s) / radDist2_R(ixI^S)**(1.5d0)
    term2_R(ixI^S) = 1.0d0 / (radDist2_R(ixI^S) * (1.0d0 + sqrt(radDist2_R(ixI^S)) / r_s))
    dPhi_dR_DM(ixI^S) = x(ixI^S,1) * (term1_R(ixI^S) - term2_R(ixI^S))
    dPhi_dR_DM(ixI^S) = dPhi_dR_DM(ixI^S) * factorDM

    !dz
    dist2_z(ixI^S) = x(ixI^S,2)**2.0d0 + b_star**2.0d0
    dist1_z(ixI^S) = x(ixI^S,1)**2.0d0 + (a_star + sqrt(dist2_z(ixI^S)))**2.0d0
    dPhi_dz_MN(ixI^S) = x(ixI^S,2) * (a_star + sqrt(dist2_z(ixI^S)))
    dPhi_dz_MN(ixI^S) = dPhi_dz_MN(ixI^S) / (dist1_z(ixI^S)**(1.5d0) * sqrt(dist2_z(ixI^S)))
    dPhi_dz_MN(ixI^S) = dPhi_dz_MN(ixI^S) * factorMN

    radDist2_z(ixI^S) = x(ixI^S,1)**2.0d0 + x(ixI^S,2)**2.0d0 + d_halo**2.0d0
    term1_z(ixI^S) = r_s * log(1.0d0 + sqrt(radDist2_z(ixI^S)) / r_s) / radDist2_z(ixI^S)**(1.5d0)
    term2_z(ixI^S) = 1.0d0 / (radDist2_z(ixI^S) * (1.0d0 + sqrt(radDist2_z(ixI^S)) / r_s))
    dPhi_dz_DM(ixI^S) = x(ixI^S,2) * (term1_z(ixI^S) - term2_z(ixI^S))
    dPhi_dz_DM(ixI^S) = dPhi_dz_DM(ixI^S) * factorDM

    dphi_R(ixI^S) = dPhi_dR_DM(ixI^S) + dPhi_dR_MN(ixI^S)
   
    dphi_z(ixI^S) = dPhi_dz_DM(ixI^S) + dPhi_dz_MN(ixI^S)

    gravity_field(ixI^S,1) = -dphi_R(ixI^S)
    gravity_field(ixI^S,2) = -dphi_z(ixI^S)
    gravity_field(ixI^S,3) = 0.0d0
  end subroutine gravity

  !============================================================================
  ! Full-domain lookup-grid construction
  !============================================================================

  ! Lookup axes covering the whole AMRVAC domain (xprobmin/xprobmax).
  subroutine build_full_domain_axes(R, Z)
    double precision, allocatable, intent(out) :: R(:)
    double precision, allocatable, intent(out) :: Z(:)

    allocate(R(table_nR), Z(table_nZ))

    call make_axis(xprobmin1, xprobmax1, R_table_spacing, &
                   R_table_stretch, R, 'R')

    ! cylindrical_3D ordering for this setup is (R,z,phi), so z is direction 2.
    call make_axis(xprobmin2, xprobmax2, Z_table_spacing, &
                   Z_table_stretch, Z, 'z')

    ! Mesh bounds are in code units; all lookup coordinates are stored in cm.
    R = R
    Z = Z
  end subroutine build_full_domain_axes

  ! Builds one lookup axis between xmin and xmax with the spacing chosen in
  ! the .par file: 'linear', 'log', 'power', 'asinh', 'sinh', or 'paper'.
  ! 'paper' copies the grid of Ghosh et al. (2024), see below; our .par files
  ! use 'paper' for both R and z.
  subroutine make_axis(xmin, xmax, spacing, stretch, axis, label)
    double precision, intent(in)  :: xmin, xmax
    double precision, intent(in)  :: stretch
    character(len=*), intent(in)  :: spacing
    character(len=*), intent(in)  :: label
    double precision, intent(out) :: axis(:)

    integer :: i, n
    double precision :: s, eta
    double precision :: center, half_width, denominator

    n = size(axis)

    if (n < 2 .or. xmax <= xmin) then
      call mpistop('invalid '//trim(label)//' lookup axis')
    end if

    select case (trim(adjustl(spacing)))

    case ('linear')
      do i = 1, n
        s = dble(i-1)/dble(n-1)
        axis(i) = xmin + s*(xmax-xmin)
      end do

    case ('log')
      if (xmin <= 0.0d0) then
        call mpistop(trim(label)//' logarithmic axis requires xmin > 0')
      end if

      do i = 1, n
        s = dble(i-1)/dble(n-1)
        axis(i) = exp(log(xmin) + s*log(xmax/xmin))
      end do

    case ('power')
      if (stretch <= 0.0d0) then
        call mpistop(trim(label)//' power stretch must be positive')
      end if

      do i = 1, n
        s = dble(i-1)/dble(n-1)
        axis(i) = xmin + (xmax-xmin)*s**stretch
      end do

    case ('asinh')
      if (stretch <= 0.0d0) then
        call mpistop(trim(label)//' asinh stretch must be positive')
      end if

      center      = 0.5d0*(xmin+xmax)
      half_width  = 0.5d0*(xmax-xmin)
      denominator = asinh(stretch)

      do i = 1, n
        eta = -1.0d0 + 2.0d0*dble(i-1)/dble(n-1)
        axis(i) = center + half_width*asinh(stretch*eta)/denominator
      end do

    case ('sinh')

      if (stretch <= 0.0d0) then
        call mpistop( &
            trim(label)//' sinh stretch must be positive')
      end if

      center      = 0.5d0*(xmin+xmax)
      half_width  = 0.5d0*(xmax-xmin)
      denominator = sinh(stretch)

      do i = 1, n
        eta = -1.0d0 + 2.0d0*dble(i-1)/dble(n-1)

        axis(i) = center + half_width * &
            sinh(stretch*eta)/denominator
      end do

    case ('paper')

      select case (trim(adjustl(label)))

      case ('R', 'r')
        call make_paper_radial_axis(axis, R_table_stretch)

      case ('z', 'Z')
        call make_paper_vertical_axis(axis, Z_table_stretch)

      case default
        call mpistop( &
            'paper spacing is implemented only for R and z')
      end select

    case default
      call mpistop('unknown '//trim(label)//' spacing mode: '//trim(spacing))
    end select
  end subroutine make_axis

  ! For 'paper' spacing, the stretch parameter is the number of lookup points
  ! per paper cell. It must be an integer >= 1.
  integer function get_oversampling_factor( &
      stretch, axis_name) result(factor)

    double precision, intent(in) :: stretch
    character(len=*), intent(in) :: axis_name

    double precision :: tolerance

    tolerance = 64.0d0*epsilon(1.0d0) * &
        max(1.0d0, abs(stretch))

    if (stretch < 1.0d0) then
      call mpistop( &
          trim(axis_name)// &
          ' paper-grid oversampling factor must be at least 1')
    end if

    factor = nint(stretch)

    if (abs(stretch-dble(factor)) > tolerance) then
      call mpistop( &
          trim(axis_name)// &
          ' paper-grid oversampling factor must be an integer')
    end if
  end function get_oversampling_factor

  ! Radial axis of the paper: 600 uniform cells (50 pc) from R = 0.1 to 30 kpc,
  ! then 220 geometrically stretched cells out to 240 kpc. Each cell is split
  ! into 'oversampling' lookup points.
  subroutine make_paper_radial_axis(axis, oversampling)
    double precision, intent(out) :: axis(:)
    double precision, intent(in)  :: oversampling

    integer, parameter :: base_uniform_cells   = 600
    integer, parameter :: base_stretched_cells = 220

    double precision, parameter :: R_begin       = 0.1d0
    double precision, parameter :: R_uniform_end = 30.0d0
    double precision, parameter :: R_end         = 240.0d0

    integer :: factor
    integer :: n_uniform_cells
    integer :: n_stretched_cells

    integer :: i
    integer :: stretched_index
    integer :: interface_index

    double precision :: dR_uniform
    double precision :: stretch_ratio
    double precision :: cell_width
    double precision :: stretched_length

    factor = get_oversampling_factor( &
        oversampling, 'radial')

    n_uniform_cells = &
        factor*base_uniform_cells

    n_stretched_cells = &
        factor*base_stretched_cells

    if (size(axis) /= &
        n_uniform_cells+n_stretched_cells+1) then

      if (mype == 0) then
        write(*,'(a,i0)') &
            'Paper radial oversampling factor: ', factor

        write(*,'(a,i0)') &
            'Required table_nR: ', &
            n_uniform_cells+n_stretched_cells+1

        write(*,'(a,i0)') &
            'Provided table_nR: ', size(axis)
      end if

      call mpistop( &
          'table_nR is inconsistent with paper-grid oversampling')
    end if

    !===========================================================================
    ! Uniform inner radial region: 0.1 to 30 kpc
    !===========================================================================

    dR_uniform = &
        (R_uniform_end-R_begin) / &
        dble(n_uniform_cells)

    do i = 1, n_uniform_cells+1
      axis(i) = &
          R_begin+dble(i-1)*dR_uniform
    end do

    interface_index = n_uniform_cells+1

    !===========================================================================
    ! Geometrically stretched outer region: 30 to 240 kpc
    !
    ! Oversampling increases the number of cells while preserving the same
    ! physical interval. The ratio is therefore recalculated.
    !===========================================================================

    stretched_length = R_end-R_uniform_end

    stretch_ratio = solve_geometric_ratio( &
        dR_uniform, &
        n_stretched_cells, &
        stretched_length)

    do stretched_index = 1, n_stretched_cells
      cell_width = &
          dR_uniform*stretch_ratio**stretched_index

      i = interface_index+stretched_index

      axis(i) = axis(i-1)+cell_width
    end do

    ! Remove accumulated roundoff at the outer endpoint.
    axis(size(axis)) = R_end

    if (mype == 0) then
      write(*,'(a)') &
          'Paper-like radial lookup axis:'

      write(*,'(a,i0)') &
          '  oversampling factor: ', factor

      write(*,'(a,i0)') &
          '  uniform cells: ', n_uniform_cells

      write(*,'(a,i0)') &
          '  stretched cells: ', n_stretched_cells

      write(*,'(a,i0)') &
          '  coordinate points: ', size(axis)

      write(*,'(a,es16.8)') &
          '  uniform width [kpc]: ', dR_uniform

      write(*,'(a,es16.8)') &
          '  geometric ratio: ', stretch_ratio

      write(*,'(a,es16.8)') &
          '  first stretched width [kpc]: ', &
          axis(interface_index+1)-axis(interface_index)

      write(*,'(a,es16.8)') &
          '  last stretched width [kpc]: ', &
          axis(size(axis))-axis(size(axis)-1)

      write(*,'(a,2(es16.8,1x))') &
          '  radial extent [kpc]: ', &
          axis(1), axis(size(axis))
    end if
  end subroutine make_paper_radial_axis

  ! Vertical axis of the paper: 160 uniform cells (50 pc) for |z| < 4 kpc,
  ! and 240 geometrically stretched cells on each side out to |z| = 240 kpc.
  ! Each cell is split into 'oversampling' lookup points.
  subroutine make_paper_vertical_axis(axis, oversampling)
    double precision, intent(out) :: axis(:)
    double precision, intent(in)  :: oversampling

    integer, parameter :: base_uniform_cells       = 160
    integer, parameter :: base_stretched_cells_side = 240

    double precision, parameter :: Z_disc = 4.0d0
    double precision, parameter :: Z_end  = 240.0d0

    integer :: factor
    integer :: n_uniform_cells
    integer :: n_stretched_cells_side

    integer :: i
    integer :: offset
    integer :: stretched_index

    integer :: lower_interface_index
    integer :: upper_interface_index
    integer :: centre_index

    double precision :: dZ_uniform
    double precision :: stretch_ratio
    double precision :: cell_width
    double precision :: stretched_length

    factor = get_oversampling_factor( &
        oversampling, 'vertical')

    n_uniform_cells = &
        factor*base_uniform_cells

    n_stretched_cells_side = &
        factor*base_stretched_cells_side

    if (size(axis) /= &
        n_uniform_cells + &
        2*n_stretched_cells_side + 1) then

      if (mype == 0) then
        write(*,'(a,i0)') &
            'Paper vertical oversampling factor: ', factor

        write(*,'(a,i0)') &
            'Required table_nZ: ', &
            n_uniform_cells + &
            2*n_stretched_cells_side + 1

        write(*,'(a,i0)') &
            'Provided table_nZ: ', size(axis)
      end if

      call mpistop( &
          'table_nZ is inconsistent with paper-grid oversampling')
    end if

    !===========================================================================
    ! Central uniform region: -4 to +4 kpc
    !===========================================================================

    dZ_uniform = &
        2.0d0*Z_disc/dble(n_uniform_cells)

    lower_interface_index = &
        n_stretched_cells_side+1

    upper_interface_index = &
        lower_interface_index+n_uniform_cells

    centre_index = &
        lower_interface_index+n_uniform_cells/2

    do offset = 0, n_uniform_cells
      i = lower_interface_index+offset

      axis(i) = &
          -Z_disc+dble(offset)*dZ_uniform
    end do

    ! Force the central coordinate to exactly zero.
    axis(centre_index) = 0.0d0

    !===========================================================================
    ! Upper stretched region: +4 to +240 kpc
    !
    ! Recalculate the ratio after oversampling so this region still ends at
    ! exactly +240 kpc.
    !===========================================================================

    stretched_length = Z_end-Z_disc

    stretch_ratio = solve_geometric_ratio( &
        dZ_uniform, &
        n_stretched_cells_side, &
        stretched_length)

    do stretched_index = 1, n_stretched_cells_side
      cell_width = &
          dZ_uniform*stretch_ratio**stretched_index

      i = upper_interface_index+stretched_index

      axis(i) = axis(i-1)+cell_width
    end do

    !===========================================================================
    ! Lower stretched region
    !
    ! Mirror the upper side to guarantee exact vertical symmetry.
    !===========================================================================

    do i = 1, n_stretched_cells_side
      axis(i) = -axis(size(axis)-i+1)
    end do

    axis(1)          = -Z_end
    axis(size(axis)) =  Z_end

    if (mype == 0) then
      write(*,'(a)') &
          'Paper-like vertical lookup axis:'

      write(*,'(a,i0)') &
          '  oversampling factor: ', factor

      write(*,'(a,i0)') &
          '  central uniform cells: ', n_uniform_cells

      write(*,'(a,i0)') &
          '  stretched cells per side: ', &
          n_stretched_cells_side

      write(*,'(a,i0)') &
          '  coordinate points: ', size(axis)

      write(*,'(a,es16.8)') &
          '  uniform width ', dZ_uniform

      write(*,'(a,es16.8)') &
          '  geometric ratio: ', stretch_ratio

      write(*,'(a,es16.8)') &
          '  first upper stretched width ', &
          axis(upper_interface_index+1) - &
          axis(upper_interface_index)

      write(*,'(a,es16.8)') &
          '  last upper stretched width ', &
          axis(size(axis))-axis(size(axis)-1)

      write(*,'(a,2(es16.8,1x))') &
          '  vertical extent ', &
          axis(1), axis(size(axis))

      write(*,'(a,es16.8)') &
          '  central coordinate ', &
          axis(centre_index)
    end if
  end subroutine make_paper_vertical_axis

  ! Finds the growth factor between neighbouring stretched cells, so that the
  ! stretched cells starting from uniform_width cover target_length exactly.
  double precision function solve_geometric_ratio( &
      uniform_width, number_stretched_cells, target_length) &
      result(ratio)

    double precision, intent(in) :: uniform_width
    double precision, intent(in) :: target_length

    integer, intent(in) :: number_stretched_cells

    integer :: iteration

    double precision :: lower_ratio
    double precision :: upper_ratio
    double precision :: middle_ratio
    double precision :: represented_length

    if (uniform_width <= 0.0d0) then
      call mpistop( &
          'solve_geometric_ratio: uniform width must be positive')
    end if

    if (number_stretched_cells < 1) then
      call mpistop( &
          'solve_geometric_ratio: at least one cell is required')
    end if

    if (target_length <= &
        uniform_width*dble(number_stretched_cells)) then
      call mpistop( &
          'solve_geometric_ratio: target does not require stretching')
    end if

    lower_ratio = 1.0d0
    upper_ratio = 2.0d0

    ! Increase the upper bracket until it spans the requested length.
    do
      represented_length = geometric_stretched_length( &
          uniform_width, upper_ratio, &
          number_stretched_cells)

      if (represented_length >= target_length) exit

      upper_ratio = 2.0d0*upper_ratio

      if (upper_ratio > 100.0d0) then
        call mpistop( &
            'solve_geometric_ratio: failed to bracket ratio')
      end if
    end do

    ! Bisection is extremely robust for this monotonic equation.
    do iteration = 1, 200
      middle_ratio = 0.5d0*(lower_ratio+upper_ratio)

      represented_length = geometric_stretched_length( &
          uniform_width, middle_ratio, &
          number_stretched_cells)

      if (represented_length < target_length) then
        lower_ratio = middle_ratio
      else
        upper_ratio = middle_ratio
      end if

      if (upper_ratio-lower_ratio <= &
          32.0d0*epsilon(1.0d0)*middle_ratio) exit
    end do

    ratio = 0.5d0*(lower_ratio+upper_ratio)
  end function solve_geometric_ratio

  ! Total length of number_stretched_cells cells, each 'ratio' times wider
  ! than the previous one, starting from uniform_width.
  double precision function geometric_stretched_length( &
      uniform_width, ratio, number_stretched_cells) &
      result(length)

    double precision, intent(in) :: uniform_width
    double precision, intent(in) :: ratio

    integer, intent(in) :: number_stretched_cells

    integer :: k

    double precision :: cell_width

    length = 0.0d0
    cell_width = uniform_width

    do k = 1, number_stretched_cells
      cell_width = cell_width*ratio
      length = length+cell_width
    end do
  end function geometric_stretched_length

  !============================================================================
  ! File creation, loading and MPI distribution
  !============================================================================

  ! Rank 0 reuses the lookup files if all three exist and were made on the
  ! same grid; otherwise it builds them again. The other ranks wait.
  subroutine ensure_lookup_files()
    use mpi

    logical :: thermo_exists, J_exists, hydro_exists
    logical :: grid_matches, regenerate
    integer :: ierrmpi

    double precision, allocatable :: R(:), Z(:)

    if (mype == 0) then
      call build_full_domain_axes(R, Z)

      inquire(file=trim(thermo_table_file), exist=thermo_exists)
      inquire(file=trim(J_table_file),      exist=J_exists)
      inquire(file=trim(hydro_table_file),  exist=hydro_exists)

      grid_matches = .false.
      if (thermo_exists) then
        grid_matches = thermo_grid_matches(trim(thermo_table_file), R, Z)
      end if

      regenerate = .not. (thermo_exists .and. J_exists .and. &
                          hydro_exists .and. grid_matches)

      if (regenerate) then
        if (hydro_reference_R_index < 1 .or. &
            hydro_reference_R_index > size(R)) then
          call mpistop('hydro_reference_R_index is outside Rgrid')
        end if

        write(*,'(a)') 'Generating the complete lookup-table dependency chain.'
        write(*,'(a,2(es16.8,1x))') '  R domain [cm]: ', R(1), R(size(R))
        write(*,'(a,2(es16.8,1x))') '  z domain [cm]: ', Z(1), Z(size(Z))

        call create_all_lookup_tables( &
             trim(thermo_table_file), trim(J_table_file), &
             trim(hydro_table_file), R, Z, hydro_reference_R_index)
      else
        write(*,'(a)') 'Using existing lookup tables.'
      end if

      deallocate(R, Z)
    end if

    ! No rank may read the files before rank zero has finished closing them.
    call MPI_BARRIER(icomm, ierrmpi)
    if (ierrmpi /= MPI_SUCCESS) then
      call mpistop('MPI barrier failed after lookup-table creation')
    end if
  end subroutine ensure_lookup_files

  ! Called once by AMRVAC before the grid is built. Converts the physical
  ! parameters to code units, makes sure the lookup tables exist, reads the
  ! hydro table on rank 0, sends it to all ranks and sets the wind state.
  subroutine initglobaldata_usr()
    use mpi


    integer :: nr, nz, table_size
    integer :: ierrmpi
    double precision :: memory_mib

    if (mype == 0) then
      write(*,'(a)') 'Units at start of initglobaldata_usr:'
      write(*,'(a,es24.16)') '  unit_length      = ', unit_length
      write(*,'(a,es24.16)') '  unit_density     = ', unit_density
      write(*,'(a,es24.16)') '  unit_temperature = ', unit_temperature
      write(*,'(a,es24.16)') '  unit_mass        = ', unit_mass
      write(*,'(a,es24.16)') '  unit_time        = ', unit_time
      write(*,'(a,es24.16)') '  unit_velocity    = ', unit_velocity
      write(*,'(a,es24.16)') '  unit_pressure    = ', unit_pressure
    end if

    if (disc_refine) then
      if (disc_level > refine_max_level .or. outside_max_level > disc_level .or. &
          outside_max_level < 1 .or. disc_Rmax <= 0.0d0 .or. disc_zmax <= 0.0d0) then
        call mpistop('disc_refine: need 1 <= outside_max_level <= disc_level <= refine_max_level, '// &
                     'and positive disc_Rmax, disc_zmax')
      end if
      if (mype == 0) then
        write(*,'(a,i0,a,f8.2,a,f8.2,a,i0)') 'Disc refinement: level ', disc_level, &
             ' for R < ', disc_Rmax, ', |z| < ', disc_zmax, '; elsewhere max level ', outside_max_level
      end if
    end if

    if (tables_loaded) return
    ! Convert the constants, the wind speed (km/s) and the temperatures to code
    ! units. The lookup tables are then built directly in code units.
    G = G * unit_mass * unit_time**2 / unit_length**3
    k_B = k_B * unit_temperature * unit_time**2 / (unit_length**2 * unit_mass) 
    mp = mp / unit_mass
    v_rel = v_rel * 1.0d5 / unit_velocity
    rho_w = number_density_w * unit_length**3 * mu * mp
    T_CGM = T_CGM / unit_temperature
    T_ISM = T_ISM / unit_temperature
    T_ICM = T_ICM / unit_temperature

    call ensure_lookup_files()

    nr = 0
    nz = 0

    if (mype == 0) then
      ! call read_thermo_table(trim(thermo_table_file))

      ! call read_J_table(trim(J_table_file))
      call read_hydro_table(trim(hydro_table_file))
      nr = size(Rgrid)
      nz = size(Zgrid)
      call validate_hydro_table()
    end if

    call MPI_BCAST(nr, 1, MPI_INTEGER, 0, icomm, ierrmpi)
    if (ierrmpi /= MPI_SUCCESS) call mpistop('failed to broadcast table_nR')

    call MPI_BCAST(nz, 1, MPI_INTEGER, 0, icomm, ierrmpi)
    if (ierrmpi /= MPI_SUCCESS) call mpistop('failed to broadcast table_nZ')

    table_size = nr*nz

    if (mype /= 0) call allocate_hydro_lookup_storage(nr, nz)

    call broadcast_double_array(Rgrid, nr, 'Rgrid')
    call broadcast_double_array(Zgrid, nz, 'Zgrid')
    ! call broadcast_double_array(T_tab, table_size, 'T_tab')
    ! call broadcast_double_array(cs2_tab, table_size, 'cs2_tab')
    ! call broadcast_double_array(dTinv_dR_tab, table_size, 'dTinv_dR_tab')
    ! call broadcast_double_array(dTinv_dz_tab, table_size, 'dTinv_dz_tab')
    ! call broadcast_double_array(dphi_dR_tab, table_size, 'dphi_dR_tab')
    ! call broadcast_double_array(dphi_dz_tab, table_size, 'dphi_dz_tab')
    ! call broadcast_double_array(J_tab, table_size, 'J_tab')
    call broadcast_double_array(rho_tab, table_size, 'rho_tab')
    call broadcast_double_array(vphi_tab, table_size, 'vphi_tab')
    call broadcast_double_array(P_tab, table_size, 'P_tab')
    call broadcast_integer_array(trace_tab, table_size, 'trace')

    call validate_hydro_table()

    call set_wind_state_from_lower_boundary()

    tables_loaded = .true.

    if (mype == 0) then
      memory_mib = 8.0d0*dble(2*nr + 10*table_size)/1024.0d0**2

      write(*,'(a,i0,a,i0)') 'Lookup dimensions: ', nr, ' x ', nz
      write(*,'(a,f12.2,a)') 'Lookup memory per rank: ', memory_mib, ' MiB'
    end if
  end subroutine initglobaldata_usr

  ! Sends a real array from rank 0 to all MPI ranks.
  subroutine broadcast_double_array(array, count, label)
    use mpi

    double precision, intent(inout) :: array(*)
    integer, intent(in)             :: count
    character(len=*), intent(in)    :: label

    integer :: ierrmpi

    call MPI_BCAST(array, count, MPI_DOUBLE_PRECISION, 0, icomm, ierrmpi)

    if (ierrmpi /= MPI_SUCCESS) then
      call mpistop('failed to broadcast '//trim(label))
    end if
  end subroutine broadcast_double_array

  ! Sends an integer array from rank 0 to all MPI ranks.
  subroutine broadcast_integer_array(array, count, label)
    use mpi

    integer, intent(inout) :: array(*)
    integer, intent(in) :: count

    character(len=*), intent(in) :: label

    integer :: ierrmpi

    call MPI_BCAST( &
        array, count, MPI_INTEGER, 0, icomm, ierrmpi)

    if (ierrmpi /= MPI_SUCCESS) then
      call mpistop( &
          'failed to broadcast '//trim(label))
    end if
  end subroutine broadcast_integer_array

  !============================================================================
  ! Per-block initial condition
  !============================================================================

  ! Stops the run if a block has cell centres outside the lookup table, where
  ! the interpolation would not be valid.
  subroutine assert_block_inside_lookup(ixI^L, ixO^L, x)
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S,1:ndim)

    double precision :: tolerance_R, tolerance_Z
    double precision :: block_R_min, block_R_max
    double precision :: block_Z_min, block_Z_max

    block_R_min = minval(x(ixO^S,1))
    block_R_max = maxval(x(ixO^S,1))
    block_Z_min = minval(x(ixO^S,2))
    block_Z_max = maxval(x(ixO^S,2))

    tolerance_R = 64.0d0*epsilon(1.0d0)*max(1.0d0, maxval(abs(Rgrid)))
    tolerance_Z = 64.0d0*epsilon(1.0d0)*max(1.0d0, maxval(abs(Zgrid)))

    if (block_R_min < Rgrid(1)-tolerance_R .or. &
        block_R_max > Rgrid(size(Rgrid))+tolerance_R .or. &
        block_Z_min < Zgrid(1)-tolerance_Z .or. &
        block_Z_max > Zgrid(size(Zgrid))+tolerance_Z) then
      call mpistop('AMRVAC cell centre lies outside the lookup-table domain')
    end if
  end subroutine assert_block_inside_lookup

  ! Initial condition for one block. Inside r0_CGM the gas is the rotating
  ! galaxy in equilibrium (interpolated from the hydro table). Outside it, a
  ! tanh step of width sigma_r_CGM blends density and velocity into the wind:
  ! rho -> rho_w and vz -> v_rel. The pressure is rho * cs2 from the table, so
  ! the temperature profile of the paper is kept. Each tracer gets rho in the
  ! cells with its label and 0 elsewhere.
  subroutine initonegrid_usr(ixI^L, ixO^L, w, x)
    use, intrinsic :: ieee_arithmetic
    integer, intent(in) :: ixI^L, ixO^L

    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)

    double precision :: rho(ixI^S)
    double precision :: vphi(ixI^S)
    double precision :: P(ixI^S)
    double precision :: cs2(ixI^S)
    double precision :: r(ixI^S), wind(ixI^S)
    integer :: trace(ixI^S)

    if (.not. tables_loaded) then
      call mpistop('initonegrid_usr: lookup tables have not been loaded')
    end if

    call assert_block_inside_lookup(ixI^L, ixO^L, x)

    call interpolate_hydro_block( &
         ixI^L, ixO^L, x, &
         rho, vphi, P, trace)


    if (.not. all(ieee_is_finite(rho(ixO^S)))) then
      call mpistop("NaN rho after interpolation")
    end if

    if (.not. all(ieee_is_finite(P(ixO^S)))) then
      call mpistop("NaN P after interpolation")
    end if

    if (.not. all(ieee_is_finite(vphi(ixO^S)))) then
      call mpistop("NaN vphi after interpolation")
    end if

    ! Spherical radius and the wind velocity: 0 in the halo, v_rel outside r0_CGM.
    r(ixI^S) = sqrt(x(ixI^S, 1)**2 + x(ixI^S, 2)**2)
    wind(ixI^S) = v_rel * 0.5d0 * (1.0d0 + tanh((r(ixI^S) - r0_CGM) / sigma_r_CGM))
    ! rho and P are interpolated on ixO only, so cs2 is computed on ixO only.
    cs2(ixO^S) = P(ixO^S) / rho(ixO^S)

    ! Initialize all primitive slots, including tracers, deterministically.
    w(ixO^S,1:nw) = 0.0d0

    ! All arrays on the right-hand side use the same ixO range as the left-hand side.
    w(ixO^S,rho_) = rho(ixO^S) * (1.0d0 - 0.5d0 * (1.0d0 + tanh((r(ixO^S) - r0_CGM) / sigma_r_CGM))) +&
                        0.5d0 * (1.0d0 + tanh((r(ixO^S) - r0_CGM) / sigma_r_CGM)) * rho_w

    ! cylindrical_3D vector order for this setup: (vR,vz,vphi).
    w(ixO^S,mom(1)) = 0.0d0
    w(ixO^S,mom(2)) = wind(ixO^S)
    w(ixO^S,mom(3)) = vphi(ixO^S)

    ! Use the pressure stored in the coupled hydrostatic table.
    w(ixO^S,p_) = (rho(ixO^S) * (1.0d0 - 0.5d0 * (1.0d0 + tanh((r(ixO^S) - r0_CGM) / sigma_r_CGM))) +&
                        0.5d0 * (1.0d0 + tanh((r(ixO^S) - r0_CGM) / sigma_r_CGM)) * rho_w)*cs2(ixO^S)

    w(ixO^S, tracer(1)) = 0.0d0
    w(ixO^S, tracer(2)) = 0.0d0
    w(ixO^S, tracer(3)) = 0.0d0

    where (trace(ixO^S) == 1)
      w(ixO^S, tracer(1)) = w(ixO^S,rho_)
    elsewhere (trace(ixO^S) == 2)
      w(ixO^S, tracer(2)) = w(ixO^S,rho_)
    elsewhere (trace(ixO^S) == 3)
      w(ixO^S, tracer(3)) = w(ixO^S,rho_)
    end where

    call hd_to_conserved(ixI^L, ixO^L, w, x)
  end subroutine initonegrid_usr

  !============================================================================
  ! Disc-only refinement: disc_level inside the disc box, at most
  ! outside_max_level everywhere else. AMRVAC calls this for every block each
  ! time it checks refinement. refine = 1 forces refinement, refine = -1
  ! forbids it, coarsen = -1 forbids coarsening; 0 leaves it to the Lohner
  ! estimator. x(:,1) = R and x(:,2) = z (cylindrical_3D, code units = kpc).
  !============================================================================
  subroutine disc_refine_grid(igrid, level, ixI^L, ixO^L, qt, w, x, refine, coarsen)
    integer, intent(in)          :: igrid, level, ixI^L, ixO^L
    double precision, intent(in) :: qt, w(ixI^S,1:nw), x(ixI^S,1:ndim)
    integer, intent(inout)       :: refine, coarsen

    if (.not. disc_refine) return

    if (any(x(ixO^S,1) < disc_Rmax .and. abs(x(ixO^S,2)) < disc_zmax)) then
      ! Block reaches into the disc box: climb to disc_level and stay there.
      if (level < disc_level) then
        refine = 1
      else
        refine = -1
      end if
      coarsen = -1
    else
      ! Outside the disc box: never go above outside_max_level.
      if (level >= outside_max_level) refine = -1
    end if
  end subroutine disc_refine_grid

  ! Pressure of the incoming wind: the wind density rho_w (from
  ! number_density_w) times the sound speed squared of the lookup point at the
  ! lower z boundary, where the gas is at T_ICM. This puts the wind in pressure
  ! balance with the ICM around the galaxy.
  subroutine set_wind_state_from_lower_boundary()
    integer :: boundary_R_index
    integer :: boundary_Z_index

    double precision :: rho_w_lookup
    double precision :: p_w_lookup
    double precision :: cs2_lookup

    ! The lower vertical lookup boundary is the first Zgrid point.
    boundary_Z_index = 1

    ! Sample the scalar wind state at the same radial index used to normalize
    ! the hydrostatic atmosphere.
    boundary_R_index = hydro_reference_R_index

    if (.not. allocated(Rgrid)) then
      call mpistop( &
          'set_wind_state_from_lower_boundary: Rgrid is not allocated')
    end if

    if (.not. allocated(Zgrid)) then
      call mpistop( &
          'set_wind_state_from_lower_boundary: Zgrid is not allocated')
    end if

    if (.not. allocated(rho_tab)) then
      call mpistop( &
          'set_wind_state_from_lower_boundary: rho_tab is not allocated')
    end if

    if (.not. allocated(P_tab)) then
      call mpistop( &
          'set_wind_state_from_lower_boundary: P_tab is not allocated')
    end if

    if (.not. allocated(trace_tab)) then
      call mpistop( &
          'set_wind_state_from_lower_boundary: trace_tab is not allocated')
    end if

    if (boundary_R_index < 1 .or. &
        boundary_R_index > size(Rgrid)) then
      call mpistop( &
          'hydro_reference_R_index is outside the lookup-table R axis')
    end if

    ! The lookup tables are stored in CGS.
    rho_w_lookup = rho_tab(boundary_R_index, boundary_Z_index)
    p_w_lookup   = P_tab(boundary_R_index, boundary_Z_index)
    cs2_lookup   = p_w_lookup / rho_w_lookup

    if (rho_w_lookup <= 0.0d0) then
      call mpistop( &
          'non-positive density at the lower lookup boundary')
    end if

    if (p_w_lookup <= 0.0d0) then
      call mpistop( &
          'non-positive pressure at the lower lookup boundary')
    end if

    ! Convert the CGS boundary state to AMRVAC code units.
    ! rho_w = rho_w_lookup
    p_w   = rho_w * cs2_lookup

    ! v_rel is assumed to already be expressed in AMRVAC code units here.
    v_w = v_rel

    if (mype == 0) then
      write(*,'(a)') 'Wind state sampled from the lower lookup boundary:'

      write(*,'(a,i0)') &
          '  radial lookup index: ', boundary_R_index

      write(*,'(a,es16.8)') &
          '  R [cm]: ', Rgrid(boundary_R_index)

      write(*,'(a,es16.8)') &
          '  z [cm]: ', Zgrid(boundary_Z_index)

      write(*,'(a,es16.8)') &
          '  rho_w [code units]: ', rho_w

      write(*,'(a,es16.8)') &
          '  rho_w_lookup [code units]: ', rho_w_lookup

      write(*,'(a,es16.8)') &
          '  p_w [code units]: ', p_w

      write(*,'(a,es16.8)') &
          '  v_w = v_rel [code units]: ', v_w
    end if
  end subroutine set_wind_state_from_lower_boundary

end module mod_usr
