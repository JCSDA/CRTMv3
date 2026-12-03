!
! test_Angstrom
!
! Test program for the CRTM two-channel column aerosol Angstrom exponent
! functions (CRTM_Angstrom_Module: CRTM_Angstrom, _TL, _AD).
!
! For sensor channels c1, c2 with column AODs T1, T2 and central
! wavelengths lambda1, lambda2,
!   alpha = -ln(T1/T2) / D,   D = ln(lambda1/lambda2)
! CRTM_Angstrom computes alpha from the RTSolution of a CRTM_AOD call, given
! the sensor id and the two sensor channel numbers. Its Jacobian needs one
! CRTM_AOD_K call: CRTM_Angstrom_AD with Angstrom_AD = 1 sets the K-matrix
! INPUT weights
!   RTSolution_K(l1)%Layer_Optical_Depth = -1/(T1*D)
!   RTSolution_K(l2)%Layer_Optical_Depth = +1/(T2*D)
! (l1, l2 = RTSolution indices of c1, c2) and then
!   d(alpha)/dx = Atmosphere_K(l1) + Atmosphere_K(l2)
!
! Usage: test_Angstrom <Sensor_Id> <channel_1> <channel_2>
! The two channels of the pair are sensor channel numbers given by the
! user. ChannelInfo is subset to them (CRTM_ChannelInfo_Subset) right after
! CRTM_Init, so every CRTM_AOD, _TL and _K call
! computes only them.
!
! Checks (all must hold to round-off unless stated):
!   1. direct Jacobian vs the column AOD Jacobian combination
!        (K_AOD(l2)/T2 - K_AOD(l1)/T1)/D
!   2. Euler: alpha is unchanged by a common scaling of all concentrations,
!        so SUM_n SUM_k c(n,k)*dalpha/dc(n,k) = 0
!   3. TL/AD consistency: CRTM_AOD_TL + CRTM_Angstrom_TL vs <K, dx>, with
!      concentration and relative humidity perturbations
!   4. TL vs a central finite difference of CRTM_AOD + CRTM_Angstrom,
!      concentration perturbation only (relative tolerance 1e-5)
!
! The forward checks (formula, channel swap, invalid calls, channel subset,
! aerosol-free profile, saved results) are in
! test/mains/regression/forward/test_Angstrom.
!

PROGRAM test_Angstrom

  ! ============================================================================
  ! **** ENVIRONMENT SETUP FOR RTM USAGE ****
  !
  ! Module usage
  USE CRTM_Module
  USE CRTM_SpcCoeff, ONLY: SC
  ! Disable all implicit typing
  IMPLICIT NONE
  ! ============================================================================


  ! ----------
  ! Parameters
  ! ----------
  CHARACTER(*), PARAMETER :: PROGRAM_NAME      = 'test_Angstrom'
  CHARACTER(*), PARAMETER :: COEFFICIENTS_PATH = './testinput/'

  ! ============================================================================
  ! 0. **** SOME SET UP PARAMETERS FOR THIS TEST ****
  !
  ! Profile dimensions...
  INTEGER, PARAMETER :: N_PROFILES  = 2
  INTEGER, PARAMETER :: N_LAYERS    = 92
  INTEGER, PARAMETER :: N_ABSORBERS = 2
  INTEGER, PARAMETER :: N_CLOUDS    = 0
  INTEGER, PARAMETER :: N_AEROSOLS  = 3
  ! ...but only ONE Sensor at a time
  INTEGER, PARAMETER :: N_SENSORS = 1
  ! Perturbation: species factors and finite-difference step
  REAL(fp), PARAMETER :: SPEC_FAC(N_AEROSOLS) = (/ 1.0_fp, -0.5_fp, 0.3_fp /)
  REAL(fp), PARAMETER :: FD_STEP = 1.0e-4_fp
  ! ============================================================================

  ! ---------
  ! Variables
  ! ---------
  CHARACTER(256) :: Message
  CHARACTER(256) :: Version
  CHARACTER(256) :: Sensor_Id
  CHARACTER(256) :: Arg
  INTEGER  :: ia, Arg_Status
  INTEGER  :: Error_Status
  INTEGER  :: Allocate_Status
  INTEGER  :: n_Channels
  INTEGER  :: l, m, n, nL, i_pass
  LOGICAL  :: all_ok
  INTEGER  :: l1, l2, sch(2), idx(2)
  REAL(fp) :: lambda(2), D, T1, T2, fd_val
  REAL(fp) :: max_diff, max_ref, e_sum, e_abs
  REAL(fp) :: ang(N_PROFILES), ang_TL(N_PROFILES), ang_AD(N_PROFILES)
  REAL(fp) :: ang_p(N_PROFILES), ang_m(N_PROFILES)
  LOGICAL  :: ang_valid(N_PROFILES)


  ! ============================================================================
  ! 1. **** DEFINE THE CRTM INTERFACE STRUCTURES ****
  !
  TYPE(CRTM_ChannelInfo_type)             :: ChannelInfo(N_SENSORS)
  ! Forward
  TYPE(CRTM_Atmosphere_type)              :: Atm(N_PROFILES)
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: RTSolution(:,:)
  ! Perturbed forward (finite difference)
  TYPE(CRTM_Atmosphere_type)              :: Atm_P(N_PROFILES)
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: RTSolution_P(:,:)
  ! Tangent-linear
  TYPE(CRTM_Atmosphere_type)              :: Atm_TL(N_PROFILES)
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: RTSolution_TL(:,:)
  ! K-matrix: column AOD Jacobian (reference) and Angstrom Jacobian
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: RTSolution_K(:,:)
  TYPE(CRTM_Atmosphere_type), ALLOCATABLE :: Atmosphere_AOD_K(:,:)
  TYPE(CRTM_Atmosphere_type), ALLOCATABLE :: Atmosphere_ANG_K(:,:)
  ! ...d(alpha)/dx: direct (sum of the two channels) and from K_AOD
  TYPE(CRTM_Atmosphere_type)              :: Atmosphere_ANG_Sum_K(N_PROFILES)
  TYPE(CRTM_Atmosphere_type)              :: Atmosphere_ANG_Ref_K(N_PROFILES)
  ! ============================================================================

  IF ( COMMAND_ARGUMENT_COUNT() /= 3 ) THEN
    WRITE(*,*) TRIM(PROGRAM_NAME)//': ERROR, three command-line arguments required '// &
               '(sensor id, channel 1, channel 2), returning'
    STOP 1
  END IF
  CALL GET_COMMAND_ARGUMENT(1, Sensor_Id)
  Sensor_Id = ADJUSTL(Sensor_Id)
  DO ia = 1, 2
    CALL GET_COMMAND_ARGUMENT(ia+1, Arg)
    READ( Arg, *, IOSTAT=Arg_Status ) sch(ia)
    IF ( Arg_Status /= 0 ) THEN
      WRITE(*,*) TRIM(PROGRAM_NAME)//': ERROR, invalid channel number "'//TRIM(Arg)//'", returning'
      STOP 1
    END IF
  END DO

  CALL CRTM_Version( Version )
  CALL Program_Message( PROGRAM_NAME, &
    'Test program for the CRTM aerosol Angstrom exponent functions.', &
    'CRTM Version: '//TRIM(Version) )
  WRITE( *,'(//5x,"Running CRTM for ",a," sensor...")' ) TRIM(PROGRAM_NAME)//'_'//TRIM(Sensor_Id)


  ! ============================================================================
  ! 2. **** INITIALIZE THE CRTM ****
  !
  WRITE( *,'(/5x,"Initializing the CRTM...")' )
  Error_Status = CRTM_Init( (/Sensor_Id/), &
                            ChannelInfo, &
                            Aerosol_Model = 'GOCART-GEOS5', &
                            AerosolCoeff_Format = 'netCDF', &
                            AerosolCoeff_File = 'AerosolCoeff.GOCART-GEOS5.nc4', &
                            File_Path=COEFFICIENTS_PATH)
  IF ( Error_Status /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error initializing CRTM', FAILURE )
    STOP 1
  END IF

  ! 2b. Process only the two Angstrom channels
  ! --------------------------------------------
  ! Every CRTM_AOD call below then computes these two channels only.
  Error_Status = CRTM_ChannelInfo_Subset( ChannelInfo(1), Channel_Subset = sch )
  IF ( Error_Status /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_ChannelInfo_Subset', FAILURE )
    STOP 1
  END IF
  n_Channels = CRTM_ChannelInfo_n_Channels(ChannelInfo(1))
  IF ( n_Channels /= 2 ) THEN
    WRITE( Message,'("Channel subset has ",i0," channels, expected 2")' ) n_Channels
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF
  WRITE( *,'(/5x,"Processing ",i0," channels of ",a,":",2(1x,i0))' ) &
         n_Channels, TRIM(Sensor_Id), CRTM_ChannelInfo_Channels(ChannelInfo(1))
  ! ============================================================================


  ! ============================================================================
  ! 3. **** ALLOCATE STRUCTURES AND LOAD THE INPUT DATA ****
  !
  ALLOCATE( RTSolution( n_Channels, N_PROFILES ), &
            RTSolution_P( n_Channels, N_PROFILES ), &
            RTSolution_TL( n_Channels, N_PROFILES ), &
            RTSolution_K( n_Channels, N_PROFILES ), &
            Atmosphere_AOD_K( n_Channels, N_PROFILES ), &
            Atmosphere_ANG_K( n_Channels, N_PROFILES ), &
            STAT = Allocate_Status )
  IF ( Allocate_Status /= 0 ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error allocating structure arrays', FAILURE )
    STOP 1
  END IF
  CALL CRTM_Atmosphere_Create( Atm, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
  CALL CRTM_Atmosphere_Create( Atmosphere_AOD_K, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
  CALL CRTM_Atmosphere_Create( Atmosphere_ANG_K, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
  CALL CRTM_RTSolution_Create( RTSolution   , N_LAYERS )
  CALL CRTM_RTSolution_Create( RTSolution_P , N_LAYERS )
  CALL CRTM_RTSolution_Create( RTSolution_TL, N_LAYERS )
  CALL CRTM_RTSolution_Create( RTSolution_K , N_LAYERS )
  IF ( ANY(.NOT. CRTM_Atmosphere_Associated(Atm))              .OR. &
       ANY(.NOT. CRTM_Atmosphere_Associated(Atmosphere_AOD_K)) .OR. &
       ANY(.NOT. CRTM_Atmosphere_Associated(Atmosphere_ANG_K)) .OR. &
       ANY(.NOT. CRTM_RTSolution_Associated(RTSolution))       .OR. &
       ANY(.NOT. CRTM_RTSolution_Associated(RTSolution_P))     .OR. &
       ANY(.NOT. CRTM_RTSolution_Associated(RTSolution_TL))    .OR. &
       ANY(.NOT. CRTM_RTSolution_Associated(RTSolution_K)) ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error allocating CRTM structures', FAILURE )
    STOP 1
  END IF

  CALL Load_Atm_Data()
  ! ============================================================================


  ! ============================================================================
  ! 4. **** FORWARD: AOD AND ANGSTROM EXPONENT ****
  !
  ! 4a. Layer AODs for the two channels
  ! -----------------------------------
  Error_Status = CRTM_AOD( Atm, ChannelInfo, RTSolution )
  IF ( Error_Status /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_AOD', FAILURE )
    STOP 1
  END IF
  ! ...RTSolution must hold exactly the two Angstrom channels
  DO m = 1, N_PROFILES
    IF ( SIZE(RTSolution,1) /= 2 .OR. &
         .NOT. ( ANY(RTSolution(:,m)%Sensor_Channel == sch(1)) .AND. &
                 ANY(RTSolution(:,m)%Sensor_Channel == sch(2)) ) ) THEN
      CALL Display_Message( PROGRAM_NAME, 'RTSolution does not hold exactly the two Angstrom channels', FAILURE )
      STOP 1
    END IF
  END DO

  ! 4b. RTSolution rows and wavelengths of the channel pair
  ! -------------------------------------------------------
  l1  = RTS_Row( sch(1) )
  l2  = RTS_Row( sch(2) )
  lambda = (/ Channel_Wavelength(sch(1)), Channel_Wavelength(sch(2)) /)   ! nm
  D = LOG( lambda(1) / lambda(2) )
  WRITE( *,'(/5x,"Angstrom exponent, ",a," channels ",i0," (",f0.1," nm) and ",i0," (",f0.1," nm)")' ) &
         TRIM(Sensor_Id), sch(1), lambda(1), sch(2), lambda(2)

  ! 4c. Angstrom exponent
  ! ---------------------
  Error_Status = CRTM_Angstrom( TRIM(Sensor_Id), sch, RTSolution, ang, Valid=ang_valid )
  IF ( Error_Status /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_Angstrom', FAILURE )
    STOP 1
  END IF
  DO m = 1, N_PROFILES
    WRITE( *,'(7x,"Profile ",i0,": AOD1 = ",es12.5,", AOD2 = ",es12.5,", Angstrom = ",f9.5,", valid = ",l1)' ) &
           m, SUM(RTSolution(l1,m)%Layer_Optical_Depth), SUM(RTSolution(l2,m)%Layer_Optical_Depth), &
           ang(m), ang_valid(m)
  END DO
  IF ( .NOT. ALL(ang_valid) ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Angstrom exponent undefined for a test profile', FAILURE )
    STOP 1
  END IF

  ! ============================================================================


  ! ============================================================================
  ! 5. **** K-MATRIX: JACOBIAN OF THE ANGSTROM EXPONENT ****
  !
  ! 5a. Reference: column AOD Jacobians, RTSolution_K%Layer_Optical_Depth = 1
  ! --------------------------------------------------------------------------
  DO m = 1, N_PROFILES
    DO l = 1, n_Channels
      CALL CRTM_RTSolution_Zero( RTSolution_K(l,m) )
      RTSolution_K(l,m)%Layer_Optical_Depth = ONE
    END DO
  END DO
  CALL CRTM_Atmosphere_Zero( Atmosphere_AOD_K )
  Error_Status = CRTM_AOD_K( Atm, RTSolution_K, ChannelInfo, RTSolution, Atmosphere_AOD_K )
  IF ( Error_Status /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_AOD_K (column AOD)', FAILURE )
    STOP 1
  END IF

  ! 5b. Angstrom Jacobian: K-matrix INPUT weights from the adjoint, then K
  ! ------------------------------------------------------------------------
  CALL CRTM_RTSolution_Zero( RTSolution_K )
  ang_AD = ONE
  Error_Status = CRTM_Angstrom_AD( TRIM(Sensor_Id), sch, RTSolution, ang_AD, RTSolution_K, &
                                   RTSolution_Index=idx )
  IF ( Error_Status /= SUCCESS .OR. ANY(idx /= (/l1,l2/)) ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_Angstrom_AD', FAILURE )
    STOP 1
  END IF
  CALL CRTM_Atmosphere_Zero( Atmosphere_ANG_K )
  Error_Status = CRTM_AOD_K( Atm, RTSolution_K, ChannelInfo, RTSolution, Atmosphere_ANG_K )
  IF ( Error_Status /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_AOD_K (Angstrom)', FAILURE )
    STOP 1
  END IF

  ! 5c. Checks 1 and 2: direct vs K_AOD combination, and Euler
  ! ------------------------------------------------------------
  max_diff = ZERO
  max_ref  = ZERO
  all_ok   = .TRUE.
  WRITE( *,'(/7x,"Profile",5x,"Angstrom",4x,"Euler sum",4x,"Euler |terms|")' )
  DO m = 1, N_PROFILES
    nL = Atm(m)%n_Layers
    T1 = SUM(RTSolution(l1,m)%Layer_Optical_Depth(1:nL))
    T2 = SUM(RTSolution(l2,m)%Layer_Optical_Depth(1:nL))
    CALL Linear_Combination( ONE, Atmosphere_ANG_K(l1,m), ONE, Atmosphere_ANG_K(l2,m), &
                             Atmosphere_ANG_Sum_K(m), nL )
    CALL Linear_Combination( -ONE/(T1*D), Atmosphere_AOD_K(l1,m), ONE/(T2*D), Atmosphere_AOD_K(l2,m), &
                             Atmosphere_ANG_Ref_K(m), nL )
    ASSOCIATE( k_dir => Flat(Atmosphere_ANG_Sum_K(m), nL), k_ref => Flat(Atmosphere_ANG_Ref_K(m), nL) )
      max_diff = MAX( max_diff, MAXVAL(ABS(k_dir - k_ref)) )
      max_ref  = MAX( max_ref,  MAXVAL(ABS(k_ref)) )
    END ASSOCIATE
    CALL Compute_Euler_Sum( Atmosphere_ANG_Sum_K(m), m, nL, e_sum, e_abs )
    WRITE( *,'(7x,i7,3es13.4)' ) m, ang(m), e_sum, e_abs
    IF ( ABS(e_sum) > 1.0e-8_fp * MAX(e_abs, TINY(ONE)) ) all_ok = .FALSE.
  END DO
  IF ( .NOT. all_ok ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Angstrom Euler check failed', FAILURE )
    STOP 1
  END IF
  CALL Report_Check( 'K_Angstrom direct  vs K_AOD combination     ', max_diff, max_ref )
  ! ============================================================================


  ! ============================================================================
  ! 6. **** TANGENT-LINEAR: TL/AD AND FINITE-DIFFERENCE CHECKS ****
  !
  ! Perturbation dx: concentrations c(n,k)*SPEC_FAC(n), plus (pass 1 only)
  ! a relative humidity perturbation. RH is left out of the finite
  ! difference because the LUT is piecewise linear in RH.
  !   Pass 1, check 3: alpha_TL(dx) = <dalpha/dx, dx>
  !   Pass 2, check 4: alpha_TL(dc) = [alpha(x+h*dc) - alpha(x-h*dc)]/(2h)
  DO i_pass = 1, 2
    DO m = 1, N_PROFILES
      nL = Atm(m)%n_Layers
      Atm_TL(m) = Atm(m)
      CALL CRTM_Atmosphere_Zero( Atm_TL(m) )
      DO n = 1, N_AEROSOLS
        Atm_TL(m)%Aerosol(n)%Concentration(1:nL) = Atm(m)%Aerosol(n)%Concentration(1:nL) * SPEC_FAC(n)
      END DO
      IF ( i_pass == 1 ) Atm_TL(m)%Relative_Humidity(1:nL) = 0.5_fp
    END DO
    Error_Status = CRTM_AOD_TL( Atm, Atm_TL, ChannelInfo, RTSolution, RTSolution_TL )
    IF ( Error_Status /= SUCCESS ) THEN
      CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_AOD_TL', FAILURE )
      STOP 1
    END IF
    Error_Status = CRTM_Angstrom_TL( TRIM(Sensor_Id), sch, RTSolution, RTSolution_TL, ang_TL )
    IF ( Error_Status /= SUCCESS ) THEN
      CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_Angstrom_TL', FAILURE )
      STOP 1
    END IF

    IF ( i_pass == 1 ) THEN
      DO m = 1, N_PROFILES
        nL = Atm(m)%n_Layers
        e_sum = SUM( Atmosphere_ANG_Sum_K(m)%Relative_Humidity(1:nL) * Atm_TL(m)%Relative_Humidity(1:nL) )
        e_abs = SUM( ABS(Atmosphere_ANG_Sum_K(m)%Relative_Humidity(1:nL) * Atm_TL(m)%Relative_Humidity(1:nL)) )
        DO n = 1, N_AEROSOLS
          e_sum = e_sum + SUM( Atmosphere_ANG_Sum_K(m)%Aerosol(n)%Concentration(1:nL) * &
                               Atm_TL(m)%Aerosol(n)%Concentration(1:nL) )
          e_abs = e_abs + SUM( ABS(Atmosphere_ANG_Sum_K(m)%Aerosol(n)%Concentration(1:nL) * &
                                   Atm_TL(m)%Aerosol(n)%Concentration(1:nL)) )
        END DO
        CALL Report_Check( 'Angstrom TL vs <K,dx>                       ', ABS(ang_TL(m) - e_sum), e_abs )
      END DO
    ELSE
      CALL FD_Angstrom( +FD_STEP, ang_p )
      CALL FD_Angstrom( -FD_STEP, ang_m )
      DO m = 1, N_PROFILES
        fd_val = (ang_p(m) - ang_m(m)) / (2.0_fp*FD_STEP)
        WRITE( *,'(7x,"Profile ",i0,": Angstrom TL = ",es14.6,", FD = ",es14.6,", rel diff = ",es10.3)' ) &
               m, ang_TL(m), fd_val, ABS(ang_TL(m)-fd_val)/MAX(ABS(fd_val),TINY(ONE))
        IF ( ABS(ang_TL(m)-fd_val) > 1.0e-5_fp * MAX(ABS(fd_val), 1.0e-6_fp) ) THEN
          CALL Display_Message( PROGRAM_NAME, 'Angstrom TL vs finite difference check failed', FAILURE )
          STOP 1
        END IF
      END DO
    END IF
  END DO
  ! ============================================================================


  ! ============================================================================
  ! 7. **** DESTROY THE CRTM AND CLEAN UP ****
  !
  WRITE( *, '( /5x, "Destroying the CRTM..." )' )
  Error_Status = CRTM_Destroy( ChannelInfo )
  IF ( Error_Status /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error destroying CRTM', FAILURE )
    STOP 1
  END IF
  CALL CRTM_Atmosphere_Destroy(Atmosphere_ANG_Sum_K)
  CALL CRTM_Atmosphere_Destroy(Atmosphere_ANG_Ref_K)
  CALL CRTM_Atmosphere_Destroy(Atmosphere_ANG_K)
  CALL CRTM_Atmosphere_Destroy(Atmosphere_AOD_K)
  CALL CRTM_Atmosphere_Destroy(Atm_TL)
  CALL CRTM_Atmosphere_Destroy(Atm_P)
  CALL CRTM_Atmosphere_Destroy(Atm)
  CALL CRTM_RTSolution_Destroy(RTSolution_K)
  CALL CRTM_RTSolution_Destroy(RTSolution_TL)
  CALL CRTM_RTSolution_Destroy(RTSolution_P)
  CALL CRTM_RTSolution_Destroy(RTSolution)
  DEALLOCATE( RTSolution, RTSolution_P, RTSolution_TL, RTSolution_K, &
              Atmosphere_AOD_K, Atmosphere_ANG_K, STAT = Allocate_Status )
  ! ============================================================================

CONTAINS

  ! Row of RTSolution (first profile) that holds sensor channel ch.
  FUNCTION RTS_Row( ch ) RESULT( row )
    INTEGER, INTENT(IN) :: ch
    INTEGER :: row
    DO row = 1, SIZE(RTSolution,1)
      IF ( RTSolution(row,1)%Sensor_Channel == ch ) RETURN
    END DO
    WRITE( Message,'("Channel ",i0," of ",a," is not in RTSolution")' ) ch, TRIM(Sensor_Id)
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END FUNCTION RTS_Row


  ! Central wavelength [nm] of sensor channel ch, from the SpcCoeff data.
  FUNCTION Channel_Wavelength( ch ) RESULT( wavelength )
    INTEGER, INTENT(IN) :: ch
    REAL(fp) :: wavelength
    INTEGER  :: lc
    ASSOCIATE( S => SC(ChannelInfo(1)%Sensor_Index) )
      DO lc = 1, SIZE(S%Sensor_Channel)
        IF ( S%Sensor_Channel(lc) == ch ) THEN
          wavelength = 1.0e7_fp / S%Wavenumber(lc)
          RETURN
        END IF
      END DO
    END ASSOCIATE
    WRITE( Message,'("Channel ",i0," of ",a," is not in the SpcCoeff data")' ) ch, TRIM(Sensor_Id)
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END FUNCTION Channel_Wavelength


  ! Angstrom exponent for the state Atm + h*dc, with dc the concentration
  ! perturbation in Atm_TL.
  SUBROUTINE FD_Angstrom( h, alpha )
    REAL(fp), INTENT(IN)  :: h
    REAL(fp), INTENT(OUT) :: alpha(:)
    INTEGER :: mm, na, nLL
    DO mm = 1, N_PROFILES
      nLL = Atm(mm)%n_Layers
      Atm_P(mm) = Atm(mm)
      DO na = 1, N_AEROSOLS
        Atm_P(mm)%Aerosol(na)%Concentration(1:nLL) = Atm(mm)%Aerosol(na)%Concentration(1:nLL) + &
                                                     h * Atm_TL(mm)%Aerosol(na)%Concentration(1:nLL)
      END DO
    END DO
    Error_Status = CRTM_AOD( Atm_P, ChannelInfo, RTSolution_P )
    IF ( Error_Status /= SUCCESS ) THEN
      CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_AOD (finite difference)', FAILURE )
      STOP 1
    END IF
    Error_Status = CRTM_Angstrom( TRIM(Sensor_Id), sch, RTSolution_P, alpha )
    IF ( Error_Status /= SUCCESS ) THEN
      CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_Angstrom (finite difference)', FAILURE )
      STOP 1
    END IF
  END SUBROUTINE FD_Angstrom


  ! KOut = a*KA + b*KB for every K-matrix field: concentration, effective
  ! radius and variance of each species, and relative humidity.
  SUBROUTINE Linear_Combination( a, KA, b, KB, KOut, nL )
    REAL(fp),                   INTENT(IN)     :: a, b
    TYPE(CRTM_Atmosphere_type), INTENT(IN)     :: KA, KB
    TYPE(CRTM_Atmosphere_type), INTENT(IN OUT) :: KOut
    INTEGER,                    INTENT(IN)     :: nL
    INTEGER :: na
    KOut = KA   ! Copies the structure metadata (types, dimensions)
    DO na = 1, KA%n_Aerosols
      KOut%Aerosol(na)%Concentration(1:nL)      = a*KA%Aerosol(na)%Concentration(1:nL) + &
                                                  b*KB%Aerosol(na)%Concentration(1:nL)
      KOut%Aerosol(na)%Effective_Radius(1:nL)   = a*KA%Aerosol(na)%Effective_Radius(1:nL) + &
                                                  b*KB%Aerosol(na)%Effective_Radius(1:nL)
      KOut%Aerosol(na)%Effective_Variance(1:nL) = a*KA%Aerosol(na)%Effective_Variance(1:nL) + &
                                                  b*KB%Aerosol(na)%Effective_Variance(1:nL)
    END DO
    KOut%Relative_Humidity(1:nL) = a*KA%Relative_Humidity(1:nL) + b*KB%Relative_Humidity(1:nL)
  END SUBROUTINE Linear_Combination


  ! All K-matrix fields of K as one vector, for comparisons.
  FUNCTION Flat( K, nL ) RESULT( v )
    TYPE(CRTM_Atmosphere_type), INTENT(IN) :: K
    INTEGER,                    INTENT(IN) :: nL
    REAL(fp), ALLOCATABLE :: v(:)
    INTEGER :: na
    v = K%Relative_Humidity(1:nL)
    DO na = 1, K%n_Aerosols
      v = [ v, K%Aerosol(na)%Concentration(1:nL), &
               K%Aerosol(na)%Effective_Radius(1:nL), &
               K%Aerosol(na)%Effective_Variance(1:nL) ]
    END DO
  END FUNCTION Flat


  ! Euler sum SUM_n SUM_k c(n,k)*K%Aerosol(n)%Concentration(k) and the sum of
  ! the absolute values of its terms, for profile m.
  SUBROUTINE Compute_Euler_Sum( K, m, nL, total, total_abs )
    TYPE(CRTM_Atmosphere_type), INTENT(IN)  :: K
    INTEGER,                    INTENT(IN)  :: m, nL
    REAL(fp),                   INTENT(OUT) :: total, total_abs
    INTEGER :: na
    total     = ZERO
    total_abs = ZERO
    DO na = 1, Atm(m)%n_Aerosols
      total     = total     + SUM(    Atm(m)%Aerosol(na)%Concentration(1:nL) * K%Aerosol(na)%Concentration(1:nL)  )
      total_abs = total_abs + SUM(ABS(Atm(m)%Aerosol(na)%Concentration(1:nL) * K%Aerosol(na)%Concentration(1:nL)))
    END DO
  END SUBROUTINE Compute_Euler_Sum


  ! Print a comparison and stop if the difference exceeds round-off.
  SUBROUTINE Report_Check( label, diff, ref )
    CHARACTER(*), INTENT(IN) :: label
    REAL(fp),     INTENT(IN) :: diff, ref
    WRITE( *,'(7x,a,"max diff = ",es11.4,", term size = ",es11.4,", ratio = ",es11.4)' ) &
           label, diff, ref, diff/MAX(ref,TINY(ref))
    IF ( ref <= ZERO .OR. diff > 1.0e-10_fp * ref ) THEN
      Message = 'Check failed: '//TRIM(label)
      CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
      STOP 1
    END IF
  END SUBROUTINE Report_Check

  INCLUDE 'Load_Atm_Data.inc'

END PROGRAM test_Angstrom
