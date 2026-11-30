!
! test_AOD
!
! Test program for the CRTM Aerosol Optical Depth (AOD) K-matrix function.
!
! Two Jacobians are computed with CRTM_AOD_K and compared with saved results.
! Both are worked examples of how to obtain observation Jacobians for
! assimilation. In each case the scalar to be differentiated is selected by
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
!      The Jacobian is returned in Atmosphere_K. Since the column SSA does
!      not change when all concentrations are scaled together, the test
!      also checks SUM_n SUM_k c(n,k)*dSSA/dc(n,k) = 0 (Euler's theorem).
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


  ! ============================================================================
  ! 1. **** DEFINE THE CRTM INTERFACE STRUCTURES ****
  !
  TYPE(CRTM_ChannelInfo_type)             :: ChannelInfo(N_SENSORS)

  ! Define the FORWARD variables
  TYPE(CRTM_Atmosphere_type)              :: Atm(N_PROFILES)
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: RTSolution(:,:)

  ! Define the K-MATRIX variables
  TYPE(CRTM_Atmosphere_type), ALLOCATABLE :: Atmosphere_K(:,:)
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: RTSolution_K(:,:)
  ! ...K-matrix output for the column SSA Jacobian example
  TYPE(CRTM_Atmosphere_type), ALLOCATABLE :: Atmosphere_SSA_K(:,:)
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
            Atmosphere_K( n_Channels, N_PROFILES ), &
            RTSolution_K( n_Channels, N_PROFILES ), &
            Atmosphere_SSA_K( n_Channels, N_PROFILES ), &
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
  CALL CRTM_Atmosphere_Create( Atmosphere_K, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
  CALL CRTM_Atmosphere_Create( Atmosphere_SSA_K, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
  IF ( ANY(.NOT. CRTM_Atmosphere_Associated(Atmosphere_K)) .OR. &
       ANY(.NOT. CRTM_Atmosphere_Associated(Atmosphere_SSA_K)) ) THEN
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
  CALL CRTM_Atmosphere_Zero( Atmosphere_K )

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
                             Atmosphere_K  )
  IF ( Error_Status /= SUCCESS ) THEN
    Message = 'Error in CRTM AOD K-Matrix function'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF
  ! Atmosphere_K(l,m)%Aerosol(n)%Concentration(k) = d(AOD)/d(c(n,k))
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
                            Atmosphere_K(l,m)%Aerosol(n)%Concentration(1:nL) )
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
      CALL CRTM_Atmosphere_Inspect(Atmosphere_K(l,m))
    END DO
  END DO
  ! ============================================================================

  ! ============================================================================
  ! 8. **** COMPARE Atmosphere_K RESULTS TO SAVED VALUES ****
  !
  CALL Compare_With_Saved( Atmosphere_K, 'Atmosphere.bin', 'AOD' )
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
  ! 10. **** DESTROY THE CRTM ****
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
  ! 11. **** CLEAN UP ****
  !
  ! 11a. Deallocate the structures
  ! ------------------------------
  CALL CRTM_Atmosphere_Destroy(Atmosphere_SSA_K)
  CALL CRTM_Atmosphere_Destroy(Atmosphere_K)
  CALL CRTM_RTSolution_Destroy(RTSolution_K)
  CALL CRTM_RTSolution_Destroy(RTSolution)
  CALL CRTM_Atmosphere_Destroy(Atm)

  ! 11b. Deallocate the arrays
  ! --------------------------
  DEALLOCATE(RTSolution, RTSolution_K, &
             Atmosphere_K, Atmosphere_SSA_K, &
             STAT = Allocate_Status)
  ! ============================================================================

CONTAINS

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
