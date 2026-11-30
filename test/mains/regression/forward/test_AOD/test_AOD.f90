!
! test_AOD
!
! Test program for the CRTM Aerosol Optical Depth (AOD) Forward function.
!
! Checks the layer optical depth and layer single-scattering albedo
! returned by CRTM_AOD (SSA bounds, and SSA == 0 where tau == 0), prints
! the column AOD, SSA and AAOD per channel, and compares the RTSolution
! (including Single_Scatter_Albedo) with the saved results.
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
  CHARACTER(*), PARAMETER :: RESULTS_PATH = './results/forward/'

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
  ! Declarations for the single-scattering albedo checks
  LOGICAL  :: ssa_ok
  REAL(fp) :: col_aod, col_ssa, col_aaod
  ! Declarations for RTSolution comparison
  INTEGER :: n_l, n_m
  CHARACTER(256) :: rts_File
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: rts(:,:)


  ! ============================================================================
  ! 1. **** DEFINE THE CRTM INTERFACE STRUCTURES ****
  !
  TYPE(CRTM_ChannelInfo_type)             :: ChannelInfo(N_SENSORS)
  TYPE(CRTM_Atmosphere_type)              :: Atm(N_PROFILES)
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: RTSolution(:,:)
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
    'Test program for the CRTM Aerosol Optical Depth (AOD) Forward function.', &
    'CRTM Version: '//TRIM(Version) )


  ! Get sensor id from user
  ! -----------------------
  Sensor_Id = ADJUSTL(Sensor_Id)
  WRITE( *,'(//5x,"Running CRTM for ",a," sensor...")' ) TRIM(Sensor_Id)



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
  ALLOCATE( RTSolution( n_Channels, N_PROFILES ), STAT=Allocate_Status )
  IF ( Allocate_Status /= 0 ) THEN
    Message = 'Error allocating structure arrays'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF

  ! 3b. Allocate the STRUCTURES
  ! ---------------------------
  ! The input structure
  CALL CRTM_Atmosphere_Create( Atm, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
  IF ( ANY(.NOT. CRTM_Atmosphere_Associated(Atm)) ) THEN
    Message = 'Error allocating CRTM Atmosphere structures'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF
  ! The output structure
  CALL CRTM_RTSolution_Create( RTSolution, N_LAYERS )
  IF ( ANY(.NOT. CRTM_RTSolution_Associated(RTSolution)) ) THEN
    Message = 'Error allocating CRTM RTSolution structures'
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
  ! 5. **** CALL THE CRTM AOD MODEL ****
  !
  Error_Status = CRTM_AOD( Atm        , &
                           ChannelInfo, &
                           RTSolution   )
  IF ( Error_Status /= SUCCESS ) THEN
    Message = 'Error in CRTM AOD Model'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF
  ! ============================================================================




  ! ============================================================================
  ! 5b. **** CHECK THE LAYER SINGLE-SCATTERING ALBEDO ****
  !
  ! CRTM_AOD returns the layer aerosol single-scattering albedo (SSA),
  ! w_k = bs_k/tau_k, in RTSolution%Single_Scatter_Albedo. Check that it is
  ! physically valid, then report the column quantities derived from it:
  !   column AOD   T     = SUM(tau_k)
  !   column SSA   w_col = SUM(tau_k*w_k) / T
  !   column AAOD        = SUM(tau_k*(1-w_k)) = T*(1-w_col)
  ! The SSA values themselves are also compared with the saved results in
  ! section 8 (RTSolution save files include Single_Scatter_Albedo).
  WRITE( *,'(/5x,"Checking the layer single-scattering albedo...")' )
  ssa_ok = .TRUE.
  DO m = 1, N_PROFILES
    DO l = 1, n_Channels
      ASSOCIATE( tau => RTSolution(l,m)%Layer_Optical_Depth, &
                 ssa => RTSolution(l,m)%Single_Scatter_Albedo )
        ! ...0 <= SSA <= 1
        IF ( ANY(ssa < ZERO) .OR. ANY(ssa > ONE) ) THEN
          WRITE( Message,'("SSA outside [0,1] for channel ",i0,", profile ",i0)' ) &
                 RTSolution(l,m)%Sensor_Channel, m
          CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
          ssa_ok = .FALSE.
        END IF
        ! ...SSA == 0 in aerosol-free layers
        IF ( ANY(tau == ZERO .AND. ssa /= ZERO) ) THEN
          WRITE( Message,'("Nonzero SSA where tau == 0 for channel ",i0,", profile ",i0)' ) &
                 RTSolution(l,m)%Sensor_Channel, m
          CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
          ssa_ok = .FALSE.
        END IF
        ! ...an aerosol-laden channel must give some scattering
        IF ( SUM(tau) > ZERO .AND. ALL(ssa == ZERO) ) THEN
          WRITE( Message,'("SSA is zero in every layer for channel ",i0,", profile ",i0)' ) &
                 RTSolution(l,m)%Sensor_Channel, m
          CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
          ssa_ok = .FALSE.
        END IF
      END ASSOCIATE
    END DO
  END DO
  IF ( .NOT. ssa_ok ) STOP 1

  ! Column summary
  DO m = 1, N_PROFILES
    WRITE( *,'(/7x,"Profile ",i0," column aerosol optical properties for ",a)' ) m, TRIM(Sensor_Id)
    WRITE( *,'(7x,"Channel",9x,"AOD",9x,"SSA",8x,"AAOD")' )
    DO l = 1, n_Channels
      col_aod  = SUM(RTSolution(l,m)%Layer_Optical_Depth)
      col_aaod = SUM(RTSolution(l,m)%Layer_Optical_Depth * (ONE - RTSolution(l,m)%Single_Scatter_Albedo))
      col_ssa  = ZERO
      IF ( col_aod > ZERO ) &
        col_ssa = SUM(RTSolution(l,m)%Layer_Optical_Depth * RTSolution(l,m)%Single_Scatter_Albedo) / col_aod
      WRITE( *,'(7x,i7,3es12.4)' ) RTSolution(l,m)%Sensor_Channel, col_aod, col_ssa, col_aaod
    END DO
  END DO
  ! ============================================================================




  ! ============================================================================
  ! 6. **** OUTPUT THE RESULTS TO SCREEN ****
  !
  DO m = 1, N_PROFILES
    WRITE( *,'(//7x,"Profile ",i0," output for ",a )') m, TRIM(Sensor_Id)
    DO l = 1, n_Channels
      WRITE( *, '(/5x,"Channel ",i0," results")') RTSolution(l,m)%Sensor_Channel
      CALL CRTM_RTSolution_Inspect(RTSolution(l,m))
    END DO
  END DO
  ! ============================================================================

  ! ============================================================================
  ! 8. **** COMPARE RTSolution RESULTS TO SAVED VALUES ****
  !
  WRITE( *, '( /5x, "Comparing calculated results with saved ones..." )' )

  ! 8a. Create the output file if it does not exist
  ! -----------------------------------------------
  ! ...Generate a filename
  rts_File = RESULTS_PATH//TRIM(PROGRAM_NAME)//'_'//TRIM(Sensor_Id)//'.RTSolution.bin'
  ! ...Check if the file exists
  IF ( .NOT. File_Exists(rts_File) ) THEN
    Message = 'RTSolution save file does not exist. Creating...'
    CALL Display_Message( PROGRAM_NAME, Message, INFORMATION )
    ! ...File not found, so write RTSolution structure to file
    Error_Status = CRTM_RTSolution_WriteFile( rts_File, RTSolution, Quiet=.TRUE. )
    IF ( Error_Status /= SUCCESS ) THEN
      Message = 'Error creating RTSolution save file'
      CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
      STOP 1
    END IF
  END IF

  ! 8b. Inquire the saved file
  ! --------------------------
  Error_Status = CRTM_RTSolution_InquireFile( rts_File, &
                                              n_Channels = n_l, &
                                              n_Profiles = n_m )
  IF ( Error_Status /= SUCCESS ) THEN
    Message = 'Error inquiring RTSolution save file'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF

  ! 8c. Compare the dimensions
  ! --------------------------
  IF ( n_l /= n_Channels .OR. n_m /= N_PROFILES ) THEN
    Message = 'Dimensions of saved data different from that calculated!'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF

  ! 8d. Allocate the structure to read in saved data
  ! ------------------------------------------------
  ALLOCATE( rts( n_l, n_m ), STAT=Allocate_Status )
  IF ( Allocate_Status /= 0 ) THEN
    Message = 'Error allocating RTSolution saved data array'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF

  ! 8e. Read the saved data
  ! -----------------------
  Error_Status = CRTM_RTSolution_ReadFile( rts_File, rts, Quiet=.TRUE. )
  IF ( Error_Status /= SUCCESS ) THEN
    Message = 'Error reading RTSolution save file'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF

  ! 8f. Compare the structures
  ! --------------------------
  IF ( ALL(CRTM_RTSolution_Compare(RTSolution, rts)) ) THEN
    Message = 'RTSolution results are the same!'
    CALL Display_Message( PROGRAM_NAME, Message, INFORMATION )
  ELSE
    Message = 'RTSolution results are different!'
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    ! Write the current RTSolution results to file
    rts_File = TRIM(PROGRAM_NAME)//'_'//TRIM(Sensor_Id)//'.RTSolution.bin'
    Error_Status = CRTM_RTSolution_WriteFile( rts_File, RTSolution, Quiet=.TRUE. )
    IF ( Error_Status /= SUCCESS ) THEN
      Message = 'Error creating temporary RTSolution save file for failed comparison'
      CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    END IF
    STOP 1
  END IF
  ! ============================================================================

  ! ============================================================================
  ! 7. **** DESTROY THE CRTM ****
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
  ! 9. **** CLEAN UP ****
  !
  ! 9a. Deallocate the structures
  ! -----------------------------
  CALL CRTM_RTSolution_Destroy(RTSolution)
  CALL CRTM_Atmosphere_Destroy(Atm)

  ! 9b. Deallocate the arrays
  ! -------------------------
  DEALLOCATE(RTSolution, rts, STAT=Allocate_Status)
  ! ============================================================================

CONTAINS

  INCLUDE 'Load_Atm_Data.inc'

END PROGRAM test_AOD
