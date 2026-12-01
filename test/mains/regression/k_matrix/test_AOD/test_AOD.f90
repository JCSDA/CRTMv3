!
! test_AOD
!
! Test program for the CRTM Aerosol Optical Depth (AOD) K-matrix function.
!
! Three worked examples show how to obtain observation Jacobians for
! assimilation with CRTM_AOD_K; the Jacobians of examples 1 and 2 are also
! compared with saved results. In each case the scalar to be differentiated is selected by
! the K-matrix INPUT weights in RTSolution_K, and the Jacobian is returned in
! the K-matrix OUTPUT Atmosphere_K (concentration, effective radius,
! effective variance and relative humidity, per species and layer).
!
!   1. Column AOD Jacobian, d(AOD)/dx (sections 5-6). AOD = SUM(tau_k), so
!        RTSolution_K%Layer_Optical_Depth(k)   = 1
!        RTSolution_K%Single_Scatter_Albedo(k) = 0
!      AOD is proportional to the concentrations, so the test also checks
!      SUM_n SUM_k c(n,k)*dAOD/dc(n,k) = AOD (Euler's theorem).
!
!   2. Column single-scattering albedo Jacobian, d(SSA_col)/dx (section 9).
!      With layer optical depth tau_k and SSA w_k from a forward call,
!        T     = SUM(tau_k),  w_col = SUM(tau_k*w_k)/T
!        RTSolution_K%Layer_Optical_Depth(k)   = (w_k - w_col)/T
!        RTSolution_K%Single_Scatter_Albedo(k) = tau_k/T
!      The Jacobian is returned in Atmosphere_SSA_K. Since the column SSA does
!      not change when all concentrations are scaled together, the test
!      also checks SUM_n SUM_k c(n,k)*dSSA/dc(n,k) = 0 (Euler's theorem).
!
!   3. All Jacobians from one pair of common K-matrix inputs (section 10).
!      In the AOD path a state variable in layer k only changes that layer's
!      optical depth tau_k and scattering aerosol optical depth (SAOD)
!      saod_k = tau_k*w_k. So the column AOD and SAOD Jacobians,
!        K_AOD  = d(AOD)/dx    (example 1: Layer_Optical_Depth   = 1,
!                                          Single_Scatter_Albedo = 0)
!        K_SAOD = d(SAOD)/dx   (Layer_Optical_Depth   = w_k,
!                               Single_Scatter_Albedo = tau_k)
!      give the Jacobian of every column quantity built from tau and saod as
!      a linear combination, with no further CRTM calls. With T = AOD,
!      S = SAOD, A = AAOD = T - S and w_col = S/T:
!        K_AAOD = K_AOD - K_SAOD
!        K_SSA  = (K_SAOD - w_col*K_AOD)/T
!               = (A*K_AOD - T*K_AAOD)/T**2   (the same, from the AOD and
!                                              AAOD Jacobians only)
!      The test checks Euler's theorem for all four, and compares the
!      derived SSA and AAOD Jacobians with direct single-observable
!      CRTM_AOD_K results (example 2, and a direct AAOD call with
!        Layer_Optical_Depth = 1 - w_k, Single_Scatter_Albedo = -tau_k)
!      to round-off. The direct calls are references only.
!

PROGRAM test_AOD

  ! ============================================================================
  ! **** ENVIRONMENT SETUP FOR RTM USAGE ****
  !
  ! Module usage
  USE CRTM_Module
  USE File_Utility, ONLY: File_Exists
  ! Disable all implicit typing
  IMPLICIT NONE
  ! ============================================================================


  ! ----------
  ! Parameters
  ! ----------
  CHARACTER(*), PARAMETER :: PROGRAM_NAME   = 'test_AOD'
  CHARACTER(*), PARAMETER :: COEFFICIENTS_PATH = './testinput/'
  CHARACTER(*), PARAMETER :: RESULTS_PATH = './results/k_matrix/'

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
  ! ============================================================================

  ! ---------
  ! Variables
  ! ---------
  CHARACTER(256) :: Message
  CHARACTER(256) :: Version
  CHARACTER(256) :: Sensor_Id
  CHARACTER(256) :: AerosolCoeff_File
  INTEGER :: Error_Status
  INTEGER :: Allocate_Status
  INTEGER :: n_Channels
  INTEGER :: l, m
  LOGICAL :: has_new_coeff
  LOGICAL :: has_old_coeff
  ! Declarations for the column AOD and SSA Jacobian examples
  INTEGER  :: n, nL
  REAL(fp) :: tau_col, ssa_col, euler_sum, euler_abs
  REAL(fp) :: daod_dlnc(N_AEROSOLS), dssa_dlnc(N_AEROSOLS)
  LOGICAL  :: euler_ok
  ! Declarations for the common-input example
  REAL(fp) :: saod_col, aaod_col
  REAL(fp) :: max_diff(3), max_ref(3), e_val(4), e_sum(4), e_abs(4)
  LOGICAL  :: all_ok


  ! ============================================================================
  ! 1. **** DEFINE THE CRTM INTERFACE STRUCTURES ****
  !
  TYPE(CRTM_ChannelInfo_type)             :: ChannelInfo(N_SENSORS)

  ! Define the FORWARD variables
  TYPE(CRTM_Atmosphere_type)              :: Atm(N_PROFILES)
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: RTSolution(:,:)

  ! Define the K-MATRIX variables
  TYPE(CRTM_Atmosphere_type), ALLOCATABLE :: Atmosphere_AOD_K(:,:)
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: RTSolution_K(:,:)
  ! ...K-matrix output for the column SSA Jacobian example
  TYPE(CRTM_Atmosphere_type), ALLOCATABLE :: Atmosphere_SSA_K(:,:)
  ! ...K-matrix output for the scattering AOD (SAOD) Jacobian K_SAOD
  TYPE(CRTM_Atmosphere_type), ALLOCATABLE :: Atmosphere_SAOD_K(:,:)
  ! ...Jacobians derived from K_AOD and K_SAOD (no CRTM call)
  TYPE(CRTM_Atmosphere_type), ALLOCATABLE :: Atmosphere_AAOD_K(:,:)      ! AAOD
  TYPE(CRTM_Atmosphere_type), ALLOCATABLE :: Atmosphere_SSA_Pair_K(:,:)  ! SSA from K_AOD, K_SAOD
  TYPE(CRTM_Atmosphere_type), ALLOCATABLE :: Atmosphere_SSA_AAOD_K(:,:)  ! SSA from AOD, AAOD
  ! ...Reference: direct column AAOD Jacobian from its own CRTM_AOD_K call
  TYPE(CRTM_Atmosphere_type), ALLOCATABLE :: Atmosphere_AAOD_Ref_K(:,:)
  ! ============================================================================

  !First, make sure the right number of inputs have been provided
  IF(COMMAND_ARGUMENT_COUNT().NE.1)THEN
     WRITE(*,*) TRIM(PROGRAM_NAME)//': ERROR, ONLY one command-line argument required, returning'
     STOP 1
  ENDIF
  CALL GET_COMMAND_ARGUMENT(1,Sensor_Id)   !read in the value

  ! Program header
  ! --------------
  CALL CRTM_Version( Version )
  CALL Program_Message( PROGRAM_NAME, &
    'Test program for the CRTM Aerosol Optical Depth (AOD) K-matrix function.', &
    'CRTM Version: '//TRIM(Version) )


  ! Get sensor id from user
  ! -----------------------
  Sensor_Id = ADJUSTL(Sensor_Id)
  WRITE( *,'(//5x,"Running CRTM for ",a," sensor...")' ) TRIM(PROGRAM_NAME)//'_'//TRIM(Sensor_Id)



  ! ============================================================================
  ! 2. **** INITIALIZE THE CRTM ****
  !
  ! 2a. Initialise for the requested sensor
  ! ---------------------------------------
  WRITE( *,'(/5x,"Initializing the CRTM...")' )
  has_new_coeff = File_Exists(COEFFICIENTS_PATH//'AerosolCoeff.GOCART-GEOS5.BRC.kb.v2.nc')
  has_old_coeff = File_Exists(COEFFICIENTS_PATH//'AerosolCoeff.GOCART-GEOS5.nc4')
  IF ( has_new_coeff ) THEN
    AerosolCoeff_File = 'AerosolCoeff.GOCART-GEOS5.BRC.kb.v2.nc'
  ELSE
    AerosolCoeff_File = 'AerosolCoeff.GOCART-GEOS5.nc4'
  END IF
  Error_Status = CRTM_Init( (/Sensor_Id/), &
                            ChannelInfo, &
                            Aerosol_Model = 'GOCART-GEOS5', &
                            AerosolCoeff_Format = 'netCDF', &
                            AerosolCoeff_File = TRIM(AerosolCoeff_File), &
                            File_Path=COEFFICIENTS_PATH)
  IF ( Error_Status /= SUCCESS .AND. has_old_coeff .AND. TRIM(AerosolCoeff_File) /= 'AerosolCoeff.GOCART-GEOS5.nc4' ) THEN
    AerosolCoeff_File = 'AerosolCoeff.GOCART-GEOS5.nc4'
    Error_Status = CRTM_Init( (/Sensor_Id/), &
                              ChannelInfo, &
                              Aerosol_Model = 'GOCART-GEOS5', &
                              AerosolCoeff_Format = 'netCDF', &
                              AerosolCoeff_File = TRIM(AerosolCoeff_File), &
                              File_Path=COEFFICIENTS_PATH)
  END IF
  IF ( Error_Status /= SUCCESS ) THEN
    Message = 'Error initializing CRTM'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF

  ! 2b. Determine the total number of channels
  !     for which the CRTM was initialized
  ! ------------------------------------------
  n_Channels = CRTM_ChannelInfo_n_Channels(ChannelInfo(1))
  ! ============================================================================




  ! ============================================================================
  ! 3. **** ALLOCATE STRUCTURE ARRAYS ****
  !
  ! 3a. Allocate the ARRAYS
  ! -----------------------
  ALLOCATE( RTSolution( n_Channels, N_PROFILES ), &
            Atmosphere_AOD_K( n_Channels, N_PROFILES ), &
            RTSolution_K( n_Channels, N_PROFILES ), &
            Atmosphere_SSA_K( n_Channels, N_PROFILES ), &
            Atmosphere_SAOD_K( n_Channels, N_PROFILES ), &
            Atmosphere_AAOD_K( n_Channels, N_PROFILES ), &
            Atmosphere_SSA_Pair_K( n_Channels, N_PROFILES ), &
            Atmosphere_SSA_AAOD_K( n_Channels, N_PROFILES ), &
            Atmosphere_AAOD_Ref_K( n_Channels, N_PROFILES ), &
            STAT = Allocate_Status )
  IF ( Allocate_Status /= 0 ) THEN
    Message = 'Error allocating structure arrays'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF

  ! 3b. Allocate the STRUCTURES
  ! ---------------------------
  ! The INPUT structures
  ! ...Forward variables
  CALL CRTM_Atmosphere_Create( Atm, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
  IF ( ANY(.NOT. CRTM_Atmosphere_Associated(Atm)) ) THEN
    Message = 'Error allocating CRTM Atmosphere forward structure'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF
  ! ...K-matrix variables
  CALL CRTM_RTSolution_Create( RTSolution_K, N_LAYERS )
  IF ( ANY(.NOT. CRTM_RTSolution_Associated(RTSolution_K)) ) THEN
    Message = 'Error allocating CRTM RTSolution K-matrix structure'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF
  ! The OUTPUT structures
  ! ...Forward variables
  CALL CRTM_RTSolution_Create( RTSolution, N_LAYERS )
  IF ( ANY(.NOT. CRTM_RTSolution_Associated(RTSolution)) ) THEN
    Message = 'Error allocating CRTM RTSolution forward structure'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF
  ! ...K-matrix variables
  CALL CRTM_Atmosphere_Create( Atmosphere_AOD_K, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
  CALL CRTM_Atmosphere_Create( Atmosphere_SSA_K, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
  CALL CRTM_Atmosphere_Create( Atmosphere_SAOD_K, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
  CALL CRTM_Atmosphere_Create( Atmosphere_AAOD_K, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
  CALL CRTM_Atmosphere_Create( Atmosphere_SSA_Pair_K, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
  CALL CRTM_Atmosphere_Create( Atmosphere_SSA_AAOD_K, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
  CALL CRTM_Atmosphere_Create( Atmosphere_AAOD_Ref_K, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
  IF ( ANY(.NOT. CRTM_Atmosphere_Associated(Atmosphere_AOD_K)) .OR. &
       ANY(.NOT. CRTM_Atmosphere_Associated(Atmosphere_SSA_K)) .OR. &
       ANY(.NOT. CRTM_Atmosphere_Associated(Atmosphere_SAOD_K)) .OR. &
       ANY(.NOT. CRTM_Atmosphere_Associated(Atmosphere_AAOD_K)) .OR. &
       ANY(.NOT. CRTM_Atmosphere_Associated(Atmosphere_SSA_Pair_K)) .OR. &
       ANY(.NOT. CRTM_Atmosphere_Associated(Atmosphere_SSA_AAOD_K)) .OR. &
       ANY(.NOT. CRTM_Atmosphere_Associated(Atmosphere_AAOD_Ref_K)) ) THEN
    Message = 'Error allocating CRTM Atmosphere K-matrix structure'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF
  ! ============================================================================




  ! ============================================================================
  ! 4. **** ASSIGN INPUT DATA ****
  !
  CALL Load_Atm_Data()
  ! ============================================================================




  ! ============================================================================
  ! 5. **** EXAMPLE 1: COLUMN AOD JACOBIAN -- INITIALIZE THE K-MATRIX ARGUMENTS ****
  !
  ! 5a. Zero the K-matrix OUTPUT structures (CRTM_AOD_K accumulates)
  ! -----------------------------------------------------------------
  CALL CRTM_Atmosphere_Zero( Atmosphere_AOD_K )

  ! 5b. Set the K-matrix INPUT weights for the column AOD
  ! ------------------------------------------------------
  !   AOD = SUM_k tau_k, so
  !   d(AOD)/d(tau_k) = 1   -> RTSolution_K%Layer_Optical_Depth
  !   d(AOD)/d(w_k)   = 0   -> RTSolution_K%Single_Scatter_Albedo
  ! No forward call is needed first: the weights do not depend on the state.
  DO m = 1, N_PROFILES
    DO l = 1, n_Channels
      CALL CRTM_RTSolution_Zero( RTSolution_K(l,m) )
      RTSolution_K(l,m)%Layer_Optical_Depth   = ONE
      RTSolution_K(l,m)%Single_Scatter_Albedo = ZERO
    END DO
  END DO
  ! ============================================================================




  ! ============================================================================
  ! 6. **** CALL THE CRTM AOD K-MATRIX FUNCTION ****
  !
  Error_Status = CRTM_AOD_K( Atm         , &
                             RTSolution_K, &
                             ChannelInfo , &
                             RTSolution  , &
                             Atmosphere_AOD_K  )
  IF ( Error_Status /= SUCCESS ) THEN
    Message = 'Error in CRTM AOD K-Matrix function'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF
  ! Atmosphere_AOD_K(l,m)%Aerosol(n)%Concentration(k) = d(AOD)/d(c(n,k))
  ! for channel l and profile m (similarly Effective_Radius, Effective_Variance
  ! and Relative_Humidity). CRTM_AOD_K also returns the forward layer optical
  ! depth and SSA in RTSolution.

  ! 6b. Summarise the Jacobian and check Euler's theorem
  ! ------------------------------------------------------
  ! dAOD/dln(c_n) = SUM_k c(n,k)*dAOD/dc(n,k) is the change in column AOD for
  ! a 100% (fractional) increase of species n in every layer, i.e. the part
  ! of the column AOD due to species n. Because the AOD is proportional to
  ! the concentrations, these must sum to the column AOD over species.
  WRITE( *,'(/5x,"Column AOD Jacobian summary: dAOD/dln(c) per aerosol species")' )
  euler_ok = .TRUE.
  DO m = 1, N_PROFILES
    WRITE( *,'(/7x,"Profile ",i0," for ",a)' ) m, TRIM(Sensor_Id)
    WRITE( *,'(7x,"Channel",7x,"AOD_col",3(4x,"type ",i3))' ) (Atm(m)%Aerosol(n)%Type, n=1,N_AEROSOLS)
    nL = Atm(m)%n_Layers
    DO l = 1, n_Channels
      DO n = 1, N_AEROSOLS
        daod_dlnc(n) = SUM( Atm(m)%Aerosol(n)%Concentration(1:nL) * &
                            Atmosphere_AOD_K(l,m)%Aerosol(n)%Concentration(1:nL) )
      END DO
      tau_col = SUM(RTSolution(l,m)%Layer_Optical_Depth(1:nL))
      WRITE( *,'(7x,i7,1x,es13.5,3es12.4)' ) RTSolution(l,m)%Sensor_Channel, tau_col, daod_dlnc
      IF ( ABS(SUM(daod_dlnc) - tau_col) > 1.0e-10_fp * MAX(tau_col, TINY(tau_col)) ) THEN
        WRITE( Message,'("AOD Euler check failed for channel ",i0,", profile ",i0,": ",2es13.5)' ) &
               RTSolution(l,m)%Sensor_Channel, m, SUM(daod_dlnc), tau_col
        CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
        euler_ok = .FALSE.
      END IF
    END DO
  END DO
  IF ( .NOT. euler_ok ) STOP 1
  ! ============================================================================




  ! ============================================================================
  ! 7. **** OUTPUT THE RESULTS TO SCREEN ****
  !
  DO m = 1, N_PROFILES
    WRITE( *,'(//7x,"Profile ",i0," output for ",a )') m, TRIM(PROGRAM_NAME)//'_'//TRIM(Sensor_Id)
    DO l = 1, n_Channels
      WRITE( *, '(/5x,"Channel ",i0," results")') RTSolution(l,m)%Sensor_Channel
      ! FWD output
      WRITE( *, '(/3x,"FORWARD OUTPUT")')
      CALL CRTM_RTSolution_Inspect(RTSolution(l,m))
      ! K-MATRIX output
      WRITE( *, '(/3x,"K-MATRIX OUTPUT")')
      CALL CRTM_Atmosphere_Inspect(Atmosphere_AOD_K(l,m))
    END DO
  END DO
  ! ============================================================================

  ! ============================================================================
  ! 8. **** COMPARE Atmosphere_AOD_K RESULTS TO SAVED VALUES ****
  !
  CALL Compare_With_Saved( Atmosphere_AOD_K, 'Atmosphere.bin', 'AOD' )
  ! ============================================================================




  ! ============================================================================
  ! 9. **** EXAMPLE 2: COLUMN SINGLE-SCATTERING ALBEDO (SSA) JACOBIAN ****
  !
  ! 9a. Forward call: layer optical depth tau_k and SSA w_k
  ! ---------------------------------------------------------
  ! The weights for the column SSA depend on the state, so tau_k and w_k are
  ! needed first. The RTSolution returned by the AOD CRTM_AOD_K call in
  ! section 6 already holds them, so for AOD + SSA together two CRTM_AOD_K
  ! calls are enough; the explicit forward call is shown here for clarity.
  Error_Status = CRTM_AOD( Atm, ChannelInfo, RTSolution )
  IF ( Error_Status /= SUCCESS ) THEN
    Message = 'Error in CRTM AOD forward function'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF

  ! 9b. Set the K-matrix INPUT weights for the column SSA
  ! -------------------------------------------------------
  !   d(w_col)/d(tau_k) = (w_k - w_col)/T   -> RTSolution_K%Layer_Optical_Depth
  !   d(w_col)/d(w_k)   = tau_k/T           -> RTSolution_K%Single_Scatter_Albedo
  DO m = 1, N_PROFILES
    nL = Atm(m)%n_Layers
    DO l = 1, n_Channels
      CALL CRTM_RTSolution_Zero( RTSolution_K(l,m) )
      ASSOCIATE( tau => RTSolution(l,m)%Layer_Optical_Depth(1:nL), &
                 w   => RTSolution(l,m)%Single_Scatter_Albedo(1:nL) )
        tau_col = SUM(tau)
        IF ( tau_col <= ZERO ) CYCLE   ! Aerosol-free: the Jacobian is zero
        ssa_col = SUM(tau*w) / tau_col
        RTSolution_K(l,m)%Layer_Optical_Depth(1:nL)   = (w - ssa_col) / tau_col
        RTSolution_K(l,m)%Single_Scatter_Albedo(1:nL) = tau / tau_col
      END ASSOCIATE
    END DO
  END DO

  ! 9c. Zero the K-matrix OUTPUT (CRTM_AOD_K accumulates) and call it
  ! -------------------------------------------------------------------
  CALL CRTM_Atmosphere_Zero( Atmosphere_SSA_K )
  Error_Status = CRTM_AOD_K( Atm             , &
                             RTSolution_K    , &
                             ChannelInfo     , &
                             RTSolution      , &
                             Atmosphere_SSA_K  )
  IF ( Error_Status /= SUCCESS ) THEN
    Message = 'Error in CRTM AOD K-Matrix function (column SSA)'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF
  ! Atmosphere_SSA_K(l,m)%Aerosol(n)%Concentration(k) = d(SSA_col)/d(c(n,k))
  ! for channel l and profile m (similarly Effective_Radius, Effective_Variance
  ! and Relative_Humidity).

  ! 9d. Summarise the Jacobian and check Euler's theorem
  ! ------------------------------------------------------
  ! dSSA/dln(c_n) = SUM_k c(n,k)*dSSA/dc(n,k) is the change in column SSA for
  ! a 100% (fractional) increase of species n in every layer: positive for
  ! species brighter than the column mean, negative for darker ones. Because
  ! the column SSA is unchanged by a common scaling of all species, these
  ! must sum to zero over species.
  WRITE( *,'(/5x,"Column SSA Jacobian summary: dSSA/dln(c) per aerosol species")' )
  euler_ok = .TRUE.
  DO m = 1, N_PROFILES
    WRITE( *,'(/7x,"Profile ",i0," for ",a)' ) m, TRIM(Sensor_Id)
    WRITE( *,'(7x,"Channel",7x,"SSA_col",3(4x,"type ",i3))' ) (Atm(m)%Aerosol(n)%Type, n=1,N_AEROSOLS)
    nL = Atm(m)%n_Layers
    DO l = 1, n_Channels
      euler_sum = ZERO
      euler_abs = ZERO
      DO n = 1, N_AEROSOLS
        dssa_dlnc(n) = SUM( Atm(m)%Aerosol(n)%Concentration(1:nL) * &
                            Atmosphere_SSA_K(l,m)%Aerosol(n)%Concentration(1:nL) )
        euler_sum = euler_sum + dssa_dlnc(n)
        euler_abs = euler_abs + ABS(dssa_dlnc(n))
      END DO
      tau_col = SUM(RTSolution(l,m)%Layer_Optical_Depth(1:nL))
      ssa_col = ZERO
      IF ( tau_col > ZERO ) ssa_col = SUM(RTSolution(l,m)%Layer_Optical_Depth(1:nL) * &
                                          RTSolution(l,m)%Single_Scatter_Albedo(1:nL)) / tau_col
      WRITE( *,'(7x,i7,1x,es13.5,3es12.4)' ) RTSolution(l,m)%Sensor_Channel, ssa_col, dssa_dlnc
      IF ( ABS(euler_sum) > 1.0e-8_fp * MAX(euler_abs, TINY(euler_abs)) ) THEN
        WRITE( Message,'("Euler check failed for channel ",i0,", profile ",i0,": sum = ",es13.5)' ) &
               RTSolution(l,m)%Sensor_Channel, m, euler_sum
        CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
        euler_ok = .FALSE.
      END IF
    END DO
  END DO
  IF ( .NOT. euler_ok ) STOP 1

  ! 9e. Compare with the saved column SSA Jacobian
  ! ------------------------------------------------
  CALL Compare_With_Saved( Atmosphere_SSA_K, 'SSA.Atmosphere.bin', 'column SSA' )
  ! ============================================================================




  ! ============================================================================
  ! 10. **** EXAMPLE 3: ALL JACOBIANS FROM ONE PAIR OF COMMON K-MATRIX INPUTS ****
  !
  ! In the AOD path every state variable in layer k (concentration, effective
  ! radius and variance of each species, relative humidity) only changes that
  ! layer's tau_k and saod_k = tau_k*w_k. So for any column quantity f(tau,saod),
  !   df/dx(n,k) = (df/dtau_k) * K_AOD(n,k) + (df/dsaod_k) * K_SAOD(n,k)
  ! where K_AOD(n,k) = d(tau_k)/dx(n,k) and K_SAOD(n,k) = d(saod_k)/dx(n,k)
  ! are the column AOD and SAOD Jacobians. For column sums df/dtau_k and
  ! df/dsaod_k are the same for every layer, so each Jacobian is a linear
  ! combination a*K_AOD + b*K_SAOD with column coefficients a and b. K_AOD
  ! is example 1 (Atmosphere_AOD_K); one more CRTM_AOD_K call gives K_SAOD.

  ! 10a. Set the K-matrix INPUT weights for the column scattering AOD (SAOD)
  ! ------------------------------------------------------------------------
  !   S = SUM_k saod_k = SUM_k tau_k*w_k, so
  !   dS/d(tau_k) = w_k     -> RTSolution_K%Layer_Optical_Depth
  !   dS/d(w_k)   = tau_k   -> RTSolution_K%Single_Scatter_Albedo
  ! RTSolution holds the forward tau_k and w_k from the earlier calls.
  DO m = 1, N_PROFILES
    nL = Atm(m)%n_Layers
    DO l = 1, n_Channels
      CALL CRTM_RTSolution_Zero( RTSolution_K(l,m) )
      RTSolution_K(l,m)%Layer_Optical_Depth(1:nL)   = RTSolution(l,m)%Single_Scatter_Albedo(1:nL)
      RTSolution_K(l,m)%Single_Scatter_Albedo(1:nL) = RTSolution(l,m)%Layer_Optical_Depth(1:nL)
    END DO
  END DO

  ! 10b. Zero the K-matrix OUTPUT and call CRTM_AOD_K for K_SAOD
  ! -------------------------------------------------------------
  CALL CRTM_Atmosphere_Zero( Atmosphere_SAOD_K )
  Error_Status = CRTM_AOD_K( Atm              , &
                             RTSolution_K     , &
                             ChannelInfo      , &
                             RTSolution       , &
                             Atmosphere_SAOD_K  )
  IF ( Error_Status /= SUCCESS ) THEN
    Message = 'Error in CRTM AOD K-Matrix function (scattering AOD)'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF
  ! Atmosphere_SAOD_K(l,m)%Aerosol(n)%Concentration(k) = d(saod_k)/d(c(n,k))

  ! 10c. Derive all Jacobians as linear combinations (no further CRTM calls)
  ! -------------------------------------------------------------------------
  !   K_AOD  : Atmosphere_AOD_K      (as is, example 1)
  !   K_SAOD : Atmosphere_SAOD_K     (as is, 10b)
  !   K_AAOD : Atmosphere_AAOD_K     = 1*K_AOD - 1*K_SAOD
  !   K_SSA  : Atmosphere_SSA_Pair_K = (-w_col/T)*K_AOD + (1/T)*K_SAOD
  !            Atmosphere_SSA_AAOD_K = (A/T**2)*K_AOD - (1/T)*K_AAOD
  !            (the second form needs only the AOD and AAOD Jacobians)
  DO m = 1, N_PROFILES
    nL = Atm(m)%n_Layers
    DO l = 1, n_Channels
      CALL Column_Values( l, m, nL )
      CALL Linear_Combination( ONE, Atmosphere_AOD_K(l,m), -ONE, Atmosphere_SAOD_K(l,m), &
                               Atmosphere_AAOD_K(l,m), nL )
      IF ( tau_col > ZERO ) THEN
        CALL Linear_Combination( -ssa_col/tau_col, Atmosphere_AOD_K(l,m), ONE/tau_col, Atmosphere_SAOD_K(l,m), &
                                 Atmosphere_SSA_Pair_K(l,m), nL )
        CALL Linear_Combination( aaod_col/tau_col**2, Atmosphere_AOD_K(l,m), -ONE/tau_col, Atmosphere_AAOD_K(l,m), &
                                 Atmosphere_SSA_AAOD_K(l,m), nL )
      ELSE
        ! Aerosol-free column: SSA undefined, Jacobian zero
        CALL Linear_Combination( ZERO, Atmosphere_AOD_K(l,m), ZERO, Atmosphere_SAOD_K(l,m), &
                                 Atmosphere_SSA_Pair_K(l,m), nL )
        CALL Linear_Combination( ZERO, Atmosphere_AOD_K(l,m), ZERO, Atmosphere_SAOD_K(l,m), &
                                 Atmosphere_SSA_AAOD_K(l,m), nL )
      END IF
    END DO
  END DO

  ! 10d. Summarise and check Euler's theorem for all four Jacobians
  ! ----------------------------------------------------------------
  ! SUM_n SUM_k c(n,k)*dF/dc(n,k) must equal F for the column sums AOD, SAOD
  ! and AAOD (proportional to the concentrations), and 0 for the SSA (a
  ! ratio of two such sums).
  WRITE( *,'(/5x,"Example 3: column values and Euler sums SUM c*dF/dc")' )
  all_ok = .TRUE.
  DO m = 1, N_PROFILES
    WRITE( *,'(/7x,"Profile ",i0," for ",a)' ) m, TRIM(Sensor_Id)
    WRITE( *,'(7x,"Channel",9x,"AOD",8x,"SAOD",8x,"AAOD",9x,"SSA",4x,"Euler AOD",3x,"Euler SAOD",3x,"Euler AAOD",4x,"Euler SSA")' )
    nL = Atm(m)%n_Layers
    DO l = 1, n_Channels
      CALL Column_Values( l, m, nL )
      e_val = (/ tau_col, saod_col, aaod_col, ZERO /)
      CALL Compute_Euler_Sum( Atmosphere_AOD_K(l,m)         , m, nL, e_sum(1), e_abs(1) )
      CALL Compute_Euler_Sum( Atmosphere_SAOD_K(l,m)    , m, nL, e_sum(2), e_abs(2) )
      CALL Compute_Euler_Sum( Atmosphere_AAOD_K(l,m)    , m, nL, e_sum(3), e_abs(3) )
      CALL Compute_Euler_Sum( Atmosphere_SSA_Pair_K(l,m), m, nL, e_sum(4), e_abs(4) )
      WRITE( *,'(7x,i7,8es12.4)' ) RTSolution(l,m)%Sensor_Channel, tau_col, saod_col, aaod_col, ssa_col, e_sum
      IF ( ANY( ABS(e_sum - e_val) > 1.0e-8_fp * MAX(e_abs, TINY(ONE)) ) ) THEN
        WRITE( Message,'("Example 3 Euler check failed for channel ",i0,", profile ",i0)' ) &
               RTSolution(l,m)%Sensor_Channel, m
        CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
        all_ok = .FALSE.
      END IF
    END DO
  END DO
  IF ( .NOT. all_ok ) STOP 1

  ! 10e. Verify against direct single-observable CRTM_AOD_K results
  ! ----------------------------------------------------------------
  ! References only; not needed in practice. The SSA reference is
  ! example 2 (Atmosphere_SSA_K). The AAOD reference is a direct call with
  !   dA/d(tau_k) = 1 - w_k   -> RTSolution_K%Layer_Optical_Depth
  !   dA/d(w_k)   = -tau_k    -> RTSolution_K%Single_Scatter_Albedo
  DO m = 1, N_PROFILES
    nL = Atm(m)%n_Layers
    DO l = 1, n_Channels
      CALL CRTM_RTSolution_Zero( RTSolution_K(l,m) )
      RTSolution_K(l,m)%Layer_Optical_Depth(1:nL)   = ONE - RTSolution(l,m)%Single_Scatter_Albedo(1:nL)
      RTSolution_K(l,m)%Single_Scatter_Albedo(1:nL) = -RTSolution(l,m)%Layer_Optical_Depth(1:nL)
    END DO
  END DO
  CALL CRTM_Atmosphere_Zero( Atmosphere_AAOD_Ref_K )
  Error_Status = CRTM_AOD_K( Atm                  , &
                             RTSolution_K         , &
                             ChannelInfo          , &
                             RTSolution           , &
                             Atmosphere_AAOD_Ref_K  )
  IF ( Error_Status /= SUCCESS ) THEN
    Message = 'Error in CRTM AOD K-Matrix function (column AAOD reference)'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF

  ! The derived Jacobians are differences of larger terms, so the round-off
  ! tolerance is relative to the size of those terms:
  !   K_AAOD             : |K_AOD| + |K_SAOD|
  !   K_SSA (AOD, SAOD)  : (|K_SAOD| + |w_col*K_AOD|)/T
  !   K_SSA (AOD, AAOD)  : (|A*K_AOD| + |T*K_AAOD|)/T**2
  max_diff = ZERO
  max_ref  = ZERO
  DO m = 1, N_PROFILES
    nL = Atm(m)%n_Layers
    DO l = 1, n_Channels
      CALL Column_Values( l, m, nL )
      ASSOCIATE( k_aod => Flat(Atmosphere_AOD_K(l,m), nL), k_saod => Flat(Atmosphere_SAOD_K(l,m), nL), &
                 k_aaod => Flat(Atmosphere_AAOD_K(l,m), nL) )
        max_diff(1) = MAX( max_diff(1), MAXVAL(ABS( k_aaod - Flat(Atmosphere_AAOD_Ref_K(l,m), nL) )) )
        max_ref(1)  = MAX( max_ref(1),  MAXVAL( ABS(k_aod) + ABS(k_saod) ) )
        IF ( tau_col > ZERO ) THEN
          max_diff(2) = MAX( max_diff(2), MAXVAL(ABS( Flat(Atmosphere_SSA_Pair_K(l,m), nL) - &
                                                      Flat(Atmosphere_SSA_K(l,m), nL) )) )
          max_ref(2)  = MAX( max_ref(2),  MAXVAL( (ABS(k_saod) + ABS(ssa_col*k_aod))/tau_col ) )
          max_diff(3) = MAX( max_diff(3), MAXVAL(ABS( Flat(Atmosphere_SSA_AAOD_K(l,m), nL) - &
                                                      Flat(Atmosphere_SSA_K(l,m), nL) )) )
          max_ref(3)  = MAX( max_ref(3),  MAXVAL( (ABS(aaod_col*k_aod) + ABS(tau_col*k_aaod))/tau_col**2 ) )
        END IF
      END ASSOCIATE
    END DO
  END DO
  CALL Report_Check( 'K_AAOD = K_AOD - K_SAOD   vs direct AAOD call   ', max_diff(1), max_ref(1) )
  CALL Report_Check( 'K_SSA from K_AOD, K_SAOD  vs direct SSA (ex. 2) ', max_diff(2), max_ref(2) )
  CALL Report_Check( 'K_SSA from K_AOD, K_AAOD  vs direct SSA (ex. 2) ', max_diff(3), max_ref(3) )
  ! ============================================================================
  ! 11. **** DESTROY THE CRTM ****
  !
  WRITE( *, '( /5x, "Destroying the CRTM..." )' )
  Error_Status = CRTM_Destroy( ChannelInfo )
  IF ( Error_Status /= SUCCESS ) THEN
    Message = 'Error destroying CRTM'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF
  ! ============================================================================

  ! ============================================================================
  ! 12. **** CLEAN UP ****
  !
  ! 12a. Deallocate the structures
  ! ------------------------------
  CALL CRTM_Atmosphere_Destroy(Atmosphere_SSA_K)
  CALL CRTM_Atmosphere_Destroy(Atmosphere_SAOD_K)
  CALL CRTM_Atmosphere_Destroy(Atmosphere_AAOD_K)
  CALL CRTM_Atmosphere_Destroy(Atmosphere_SSA_Pair_K)
  CALL CRTM_Atmosphere_Destroy(Atmosphere_SSA_AAOD_K)
  CALL CRTM_Atmosphere_Destroy(Atmosphere_AAOD_Ref_K)
  CALL CRTM_Atmosphere_Destroy(Atmosphere_AOD_K)
  CALL CRTM_RTSolution_Destroy(RTSolution_K)
  CALL CRTM_RTSolution_Destroy(RTSolution)
  CALL CRTM_Atmosphere_Destroy(Atm)

  ! 12b. Deallocate the arrays
  ! --------------------------
  DEALLOCATE(RTSolution, RTSolution_K, &
             Atmosphere_AOD_K, Atmosphere_SSA_K, Atmosphere_SAOD_K, Atmosphere_AAOD_K, &
             Atmosphere_SSA_Pair_K, Atmosphere_SSA_AAOD_K, Atmosphere_AAOD_Ref_K, &
             STAT = Allocate_Status)
  ! ============================================================================

CONTAINS

  ! ------------------------------------------------------------------
  ! Example 3 helpers
  ! ------------------------------------------------------------------

  ! Column AOD (tau_col), SAOD (saod_col), AAOD (aaod_col) and SSA (ssa_col)
  ! for channel l, profile m, from the forward layer values in RTSolution.
  SUBROUTINE Column_Values( l, m, nL )
    INTEGER, INTENT(IN) :: l, m, nL
    tau_col  = SUM(RTSolution(l,m)%Layer_Optical_Depth(1:nL))
    saod_col = SUM(RTSolution(l,m)%Layer_Optical_Depth(1:nL) * RTSolution(l,m)%Single_Scatter_Albedo(1:nL))
    aaod_col = tau_col - saod_col
    ssa_col  = ZERO
    IF ( tau_col > ZERO ) ssa_col = saod_col / tau_col
  END SUBROUTINE Column_Values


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


  ! Print a derived-vs-direct comparison and stop if it exceeds round-off.
  SUBROUTINE Report_Check( label, diff, ref )
    CHARACTER(*), INTENT(IN) :: label
    REAL(fp),     INTENT(IN) :: diff, ref
    WRITE( *,'(7x,a,"max diff = ",es11.4,", term size = ",es11.4,", ratio = ",es11.4)' ) &
           label, diff, ref, diff/MAX(ref,TINY(ref))
    IF ( ref <= ZERO .OR. diff > 1.0e-10_fp * ref ) THEN
      Message = 'Example 3 check failed: '//TRIM(label)
      CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
      STOP 1
    END IF
  END SUBROUTINE Report_Check


  ! Compare a K-matrix Atmosphere structure with the saved results in
  ! RESULTS_PATH//'test_AOD_<sensor>.'//Suffix, creating the file if it does
  ! not exist. On a mismatch the current results are written to the working
  ! directory and the program stops.
  SUBROUTINE Compare_With_Saved( Atm_K_Calc, Suffix, Label )
    TYPE(CRTM_Atmosphere_type), INTENT(IN) :: Atm_K_Calc(:,:)
    CHARACTER(*),               INTENT(IN) :: Suffix, Label
    TYPE(CRTM_Atmosphere_type), ALLOCATABLE :: atm_k(:,:)
    CHARACTER(256) :: atmk_File
    INTEGER :: n_l, n_m

    WRITE( *, '( /5x, "Comparing calculated ",a," Jacobians with saved ones..." )' ) TRIM(Label)

    ! Create the output file if it does not exist
    atmk_File = RESULTS_PATH//TRIM(PROGRAM_NAME)//'_'//TRIM(Sensor_Id)//'.'//TRIM(Suffix)
    IF ( .NOT. File_Exists(atmk_File) ) THEN
      Message = TRIM(Label)//' Atmosphere_K save file does not exist. Creating...'
      CALL Display_Message( PROGRAM_NAME, Message, INFORMATION )
      Error_Status = CRTM_Atmosphere_WriteFile( atmk_File, Atm_K_Calc, Quiet=.TRUE. )
      IF ( Error_Status /= SUCCESS ) THEN
        Message = 'Error creating '//TRIM(Label)//' Atmosphere_K save file'
        CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
        STOP 1
      END IF
    END IF

    ! Inquire the saved file and compare the dimensions
    Error_Status = CRTM_Atmosphere_InquireFile( atmk_File, &
                                                n_Channels = n_l, &
                                                n_Profiles = n_m )
    IF ( Error_Status /= SUCCESS ) THEN
      Message = 'Error inquiring '//TRIM(Label)//' Atmosphere_K save file'
      CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
      STOP 1
    END IF
    IF ( n_l /= SIZE(Atm_K_Calc,DIM=1) .OR. n_m /= SIZE(Atm_K_Calc,DIM=2) ) THEN
      Message = 'Dimensions of saved '//TRIM(Label)//' data different from that calculated!'
      CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
      STOP 1
    END IF

    ! Read the saved data
    Error_Status = CRTM_Atmosphere_ReadFile( atmk_File, atm_k, Quiet=.TRUE. )
    IF ( Error_Status /= SUCCESS ) THEN
      Message = 'Error reading '//TRIM(Label)//' Atmosphere_K save file'
      CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
      STOP 1
    END IF

    ! Compare the Jacobians
    IF ( ALL(CRTM_Atmosphere_Compare(Atm_K_Calc, atm_k)) ) THEN
      Message = TRIM(Label)//' Atmosphere_K Jacobians are the same!'
      CALL Display_Message( PROGRAM_NAME, Message, INFORMATION )
    ELSE
      Message = TRIM(Label)//' Atmosphere_K Jacobians are different!'
      CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
      ! Write the current results to file
      atmk_File = TRIM(PROGRAM_NAME)//'_'//TRIM(Sensor_Id)//'.'//TRIM(Suffix)
      Error_Status = CRTM_Atmosphere_WriteFile( atmk_File, Atm_K_Calc, Quiet=.TRUE. )
      IF ( Error_Status /= SUCCESS ) THEN
        Message = 'Error creating temporary '//TRIM(Label)//' Atmosphere_K save file for failed comparison'
        CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
      END IF
      STOP 1
    END IF

    CALL CRTM_Atmosphere_Destroy( atm_k )
    DEALLOCATE( atm_k )
  END SUBROUTINE Compare_With_Saved

  INCLUDE 'Load_Atm_Data.inc'

END PROGRAM test_AOD
