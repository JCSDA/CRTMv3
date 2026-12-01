!
! test_Angstrom
!
! Forward test program for the CRTM two-channel column aerosol Angstrom
! exponent (CRTM_Angstrom_Module: CRTM_Angstrom).
!
! For sensor channels c1, c2 with column AODs T1, T2 and central
! wavelengths lambda1, lambda2,
!   alpha = -ln(T1/T2) / D,   D = ln(lambda1/lambda2)
! CRTM_Angstrom computes alpha from the RTSolution of a CRTM_AOD call, given
! the sensor id and the two sensor channel numbers.
!
! Channel pair: the test uses the sensor channels nearest to 440 and 670 nm,
! or to 3900 and 11000 nm for infrared-only sensors (no channel within 10%
! of 440 nm). Users pass their own pair.
!
! Checks:
!   1. alpha vs an independent evaluation of -ln(T1/T2)/D
!   2. alpha is unchanged when the two channels are swapped
!   3. invalid calls fail: same channel twice, a channel not in the sensor,
!      an unknown sensor id
!   4. channel subset: CRTM_AOD run on only the two channels
!      (CRTM_ChannelInfo_Subset) gives the same alpha as the full run
!   5. aerosol-free profile: alpha = 0 and Valid = .FALSE. for that profile,
!      the other profile is unchanged
!   6. alpha vs the saved results (created on the first run)
! Checks 1, 2, 4 and 5 must hold to round-off; check 6 to a relative
! difference of 1e-12.
!
! The Jacobian, TL/AD and finite-difference checks are in
! test/mains/regression/k_matrix/test_Angstrom.
!

PROGRAM test_Angstrom

  ! ============================================================================
  ! **** ENVIRONMENT SETUP FOR RTM USAGE ****
  !
  ! Module usage
  USE CRTM_Module
  USE CRTM_SpcCoeff, ONLY: SC
  USE File_Utility,  ONLY: File_Exists
  ! Disable all implicit typing
  IMPLICIT NONE
  ! ============================================================================


  ! ----------
  ! Parameters
  ! ----------
  CHARACTER(*), PARAMETER :: PROGRAM_NAME      = 'test_Angstrom'
  CHARACTER(*), PARAMETER :: COEFFICIENTS_PATH = './testinput/'
  CHARACTER(*), PARAMETER :: RESULTS_PATH      = './results/forward/'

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
  ! Target wavelengths [nm] for the test's channel pair
  REAL(fp), PARAMETER :: VIS_WAVELENGTHS(2) = (/  440.0_fp,   670.0_fp /)
  REAL(fp), PARAMETER :: IR_WAVELENGTHS(2)  = (/ 3900.0_fp, 11000.0_fp /)
  ! Relative tolerance for the comparison with the saved results
  REAL(fp), PARAMETER :: SAVED_TOLERANCE = 1.0e-12_fp
  ! ============================================================================

  ! ---------
  ! Variables
  ! ---------
  CHARACTER(256) :: Message
  CHARACTER(256) :: Version
  CHARACTER(256) :: Sensor_Id
  CHARACTER(512) :: ang_File
  INTEGER  :: Error_Status
  INTEGER  :: Allocate_Status
  INTEGER  :: IO_Status, fid
  INTEGER  :: n_Channels, n_Subset
  INTEGER  :: m, n, nL, m_saved
  LOGICAL  :: all_ok
  INTEGER  :: l1, l2, sch(2), sch_saved(2)
  REAL(fp) :: wl(2), lambda(2), D, T1, T2
  REAL(fp) :: ang(N_PROFILES), ang_chk(N_PROFILES), ang_saved(N_PROFILES)
  LOGICAL  :: ang_valid(N_PROFILES)


  ! ============================================================================
  ! 1. **** DEFINE THE CRTM INTERFACE STRUCTURES ****
  !
  TYPE(CRTM_ChannelInfo_type)             :: ChannelInfo(N_SENSORS)
  TYPE(CRTM_Atmosphere_type)              :: Atm(N_PROFILES)
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: RTSolution(:,:)
  ! Channel-subset run
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: RTSolution_S(:,:)
  ! Aerosol-free profile run
  TYPE(CRTM_Atmosphere_type)              :: Atm_Z(N_PROFILES)
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: RTSolution_Z(:,:)
  ! ============================================================================

  IF ( COMMAND_ARGUMENT_COUNT() /= 1 ) THEN
    WRITE(*,*) TRIM(PROGRAM_NAME)//': ERROR, ONLY one command-line argument required, returning'
    STOP 1
  END IF
  CALL GET_COMMAND_ARGUMENT(1, Sensor_Id)
  Sensor_Id = ADJUSTL(Sensor_Id)

  CALL CRTM_Version( Version )
  CALL Program_Message( PROGRAM_NAME, &
    'Forward test program for the CRTM aerosol Angstrom exponent.', &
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
  n_Channels = CRTM_ChannelInfo_n_Channels(ChannelInfo(1))
  ! ============================================================================


  ! ============================================================================
  ! 3. **** ALLOCATE STRUCTURES AND LOAD THE INPUT DATA ****
  !
  ALLOCATE( RTSolution( n_Channels, N_PROFILES ), &
            RTSolution_Z( n_Channels, N_PROFILES ), &
            STAT = Allocate_Status )
  IF ( Allocate_Status /= 0 ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error allocating structure arrays', FAILURE )
    STOP 1
  END IF
  CALL CRTM_Atmosphere_Create( Atm, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
  CALL CRTM_RTSolution_Create( RTSolution  , N_LAYERS )
  CALL CRTM_RTSolution_Create( RTSolution_Z, N_LAYERS )
  IF ( ANY(.NOT. CRTM_Atmosphere_Associated(Atm))        .OR. &
       ANY(.NOT. CRTM_RTSolution_Associated(RTSolution)) .OR. &
       ANY(.NOT. CRTM_RTSolution_Associated(RTSolution_Z)) ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error allocating CRTM structures', FAILURE )
    STOP 1
  END IF

  CALL Load_Atm_Data()
  ! ============================================================================


  ! ============================================================================
  ! 4. **** AOD AND ANGSTROM EXPONENT ****
  !
  ! 4a. Layer AODs for all channels
  ! -------------------------------
  Error_Status = CRTM_AOD( Atm, ChannelInfo, RTSolution )
  IF ( Error_Status /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_AOD', FAILURE )
    STOP 1
  END IF

  ! 4b. Choose the channel pair (users pass their own)
  ! ----------------------------------------------------
  wl = VIS_WAVELENGTHS
  IF ( ABS(Channel_Wavelength(Nearest_RTS_Index(VIS_WAVELENGTHS(1)))/VIS_WAVELENGTHS(1) - ONE) > 0.1_fp ) &
    wl = IR_WAVELENGTHS
  l1  = Nearest_RTS_Index( wl(1) )
  l2  = Nearest_RTS_Index( wl(2) )
  sch = (/ RTSolution(l1,1)%Sensor_Channel, RTSolution(l2,1)%Sensor_Channel /)
  lambda = (/ Channel_Wavelength(l1), Channel_Wavelength(l2) /)   ! nm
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
  ! 5. **** CHECKS ****
  !
  WRITE( *,'(/5x,"Checks")' )

  ! 5a. Check 1: independent evaluation of the formula
  ! ----------------------------------------------------
  DO m = 1, N_PROFILES
    nL = Atm(m)%n_Layers
    T1 = SUM(RTSolution(l1,m)%Layer_Optical_Depth(1:nL))
    T2 = SUM(RTSolution(l2,m)%Layer_Optical_Depth(1:nL))
    ang_chk(m) = -LOG(T1/T2) / D
  END DO
  CALL Report_Check( 'Angstrom vs -ln(T1/T2)/ln(lambda1/lambda2)  ', &
                     MAXVAL(ABS(ang - ang_chk)), MAXVAL(ABS(ang_chk)) )

  ! 5b. Check 2: swapping the two channels gives the same alpha
  ! -------------------------------------------------------------
  Error_Status = CRTM_Angstrom( TRIM(Sensor_Id), sch(2:1:-1), RTSolution, ang_chk )
  IF ( Error_Status /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_Angstrom (swapped channels)', FAILURE )
    STOP 1
  END IF
  CALL Report_Check( 'Angstrom (c1,c2) vs (c2,c1)                 ', &
                     MAXVAL(ABS(ang - ang_chk)), MAXVAL(ABS(ang)) )

  ! 5c. Check 3: invalid calls must fail (the error messages are expected)
  ! ------------------------------------------------------------------------
  WRITE( *,'(7x,"Expected failures follow:")' )
  all_ok = .TRUE.
  Error_Status = CRTM_Angstrom( TRIM(Sensor_Id), (/sch(1),sch(1)/), RTSolution, ang_chk )
  IF ( Error_Status == SUCCESS ) all_ok = .FALSE.     ! same channel twice
  Error_Status = CRTM_Angstrom( TRIM(Sensor_Id), (/sch(1),99999/), RTSolution, ang_chk )
  IF ( Error_Status == SUCCESS ) all_ok = .FALSE.     ! channel not in the sensor
  Error_Status = CRTM_Angstrom( 'no_such_sensor', sch, RTSolution, ang_chk )
  IF ( Error_Status == SUCCESS ) all_ok = .FALSE.     ! sensor not loaded
  IF ( .NOT. all_ok ) THEN
    CALL Display_Message( PROGRAM_NAME, 'An invalid CRTM_Angstrom call did not fail', FAILURE )
    STOP 1
  END IF
  WRITE( *,'(7x,"Expected failures done.")' )

  ! 5d. Check 4: CRTM_AOD on the two channels only
  ! ------------------------------------------------
  ! The subset RTSolution rows follow the sensor channel order, not the
  ! order of sch; CRTM_Angstrom finds them by channel number.
  Error_Status = CRTM_ChannelInfo_Subset( ChannelInfo(1), Channel_Subset = sch )
  IF ( Error_Status /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_ChannelInfo_Subset', FAILURE )
    STOP 1
  END IF
  n_Subset = CRTM_ChannelInfo_n_Channels(ChannelInfo(1))
  IF ( n_Subset /= 2 ) THEN
    WRITE( Message,'("Channel subset has ",i0," channels, expected 2")' ) n_Subset
    CALL Display_Message( PROGRAM_NAME, Message, FAILURE )
    STOP 1
  END IF
  ALLOCATE( RTSolution_S( n_Subset, N_PROFILES ), STAT = Allocate_Status )
  IF ( Allocate_Status /= 0 ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error allocating subset RTSolution', FAILURE )
    STOP 1
  END IF
  CALL CRTM_RTSolution_Create( RTSolution_S, N_LAYERS )
  Error_Status = CRTM_AOD( Atm, ChannelInfo, RTSolution_S )
  IF ( Error_Status /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_AOD (channel subset)', FAILURE )
    STOP 1
  END IF
  Error_Status = CRTM_Angstrom( TRIM(Sensor_Id), sch, RTSolution_S, ang_chk )
  IF ( Error_Status /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_Angstrom (channel subset)', FAILURE )
    STOP 1
  END IF
  CALL Report_Check( 'Angstrom 2-channel subset vs all channels   ', &
                     MAXVAL(ABS(ang - ang_chk)), MAXVAL(ABS(ang)) )
  ! ...restore all channels
  Error_Status = CRTM_ChannelInfo_Subset( ChannelInfo(1), Reset = .TRUE. )
  IF ( Error_Status /= SUCCESS .OR. CRTM_ChannelInfo_n_Channels(ChannelInfo(1)) /= n_Channels ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error resetting the channel subset', FAILURE )
    STOP 1
  END IF

  ! 5e. Check 5: aerosol-free second profile
  ! ------------------------------------------
  Atm_Z = Atm
  DO n = 1, Atm_Z(N_PROFILES)%n_Aerosols
    Atm_Z(N_PROFILES)%Aerosol(n)%Concentration = ZERO
  END DO
  Error_Status = CRTM_AOD( Atm_Z, ChannelInfo, RTSolution_Z )
  IF ( Error_Status /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_AOD (aerosol-free profile)', FAILURE )
    STOP 1
  END IF
  Error_Status = CRTM_Angstrom( TRIM(Sensor_Id), sch, RTSolution_Z, ang_chk, Valid=ang_valid )
  IF ( Error_Status /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error in CRTM_Angstrom (aerosol-free profile)', FAILURE )
    STOP 1
  END IF
  WRITE( *,'(7x,"Aerosol-free profile ",i0,": Angstrom = ",f9.5,", valid = ",l1)' ) &
         N_PROFILES, ang_chk(N_PROFILES), ang_valid(N_PROFILES)
  IF ( ang_valid(N_PROFILES) .OR. ang_chk(N_PROFILES) /= ZERO .OR. &
       .NOT. ALL(ang_valid(1:N_PROFILES-1)) ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Aerosol-free profile check failed', FAILURE )
    STOP 1
  END IF
  CALL Report_Check( 'Angstrom other profiles, aerosol-free run   ', &
                     MAXVAL(ABS(ang(1:N_PROFILES-1) - ang_chk(1:N_PROFILES-1))), &
                     MAXVAL(ABS(ang(1:N_PROFILES-1))) )
  ! ============================================================================


  ! ============================================================================
  ! 6. **** COMPARE THE ANGSTROM EXPONENTS TO SAVED VALUES ****
  !
  WRITE( *, '( /5x, "Comparing calculated results with saved ones..." )' )
  ang_File = RESULTS_PATH//TRIM(PROGRAM_NAME)//'_'//TRIM(Sensor_Id)//'.Angstrom.txt'

  ! 6a. Create the file if it does not exist
  ! ----------------------------------------
  IF ( .NOT. File_Exists(ang_File) ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Angstrom save file does not exist. Creating...', INFORMATION )
    CALL Write_Angstrom( ang_File )
  END IF

  ! 6b. Read and compare
  ! --------------------
  OPEN( NEWUNIT=fid, FILE=TRIM(ang_File), STATUS='OLD', ACTION='READ', IOSTAT=IO_Status )
  IF ( IO_Status == 0 ) READ( fid, *, IOSTAT=IO_Status ) m_saved, sch_saved
  IF ( IO_Status == 0 ) THEN
    IF ( m_saved /= N_PROFILES .OR. ANY(sch_saved /= sch) ) IO_Status = -1
  END IF
  IF ( IO_Status == 0 ) READ( fid, *, IOSTAT=IO_Status ) ang_saved
  CLOSE( fid )
  IF ( IO_Status /= 0 ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Error reading, or dimensions/channels differ in, '// &
                          TRIM(ang_File), FAILURE )
    STOP 1
  END IF
  DO m = 1, N_PROFILES
    WRITE( *,'(7x,"Profile ",i0,": Angstrom = ",es24.16,", saved = ",es24.16)' ) m, ang(m), ang_saved(m)
  END DO
  IF ( ALL( ABS(ang - ang_saved) <= SAVED_TOLERANCE * MAX(ABS(ang_saved), ONE) ) ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Angstrom results are the same!', INFORMATION )
  ELSE
    CALL Display_Message( PROGRAM_NAME, 'Angstrom results are different!', FAILURE )
    ! Write the current results to the working directory
    CALL Write_Angstrom( TRIM(PROGRAM_NAME)//'_'//TRIM(Sensor_Id)//'.Angstrom.txt' )
    STOP 1
  END IF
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
  CALL CRTM_Atmosphere_Destroy(Atm_Z)
  CALL CRTM_Atmosphere_Destroy(Atm)
  CALL CRTM_RTSolution_Destroy(RTSolution_Z)
  CALL CRTM_RTSolution_Destroy(RTSolution_S)
  CALL CRTM_RTSolution_Destroy(RTSolution)
  DEALLOCATE( RTSolution, RTSolution_S, RTSolution_Z, STAT = Allocate_Status )
  ! ============================================================================

CONTAINS

  ! Central wavelength [nm] of processed channel ln of the (single) sensor.
  FUNCTION Channel_Wavelength( ln ) RESULT( wavelength )
    INTEGER, INTENT(IN) :: ln
    REAL(fp) :: wavelength
    INTEGER  :: lc, count
    wavelength = ZERO
    count = 0
    DO lc = 1, ChannelInfo(1)%n_Channels
      IF ( .NOT. ChannelInfo(1)%Process_Channel(lc) ) CYCLE
      count = count + 1
      IF ( count == ln ) THEN
        wavelength = 1.0e7_fp / SC(ChannelInfo(1)%Sensor_Index)%Wavenumber(ChannelInfo(1)%Channel_Index(lc))
        RETURN
      END IF
    END DO
  END FUNCTION Channel_Wavelength


  ! RTSolution channel index whose central wavelength is nearest, in
  ! ln(lambda), to the target wavelength lambda_t [nm].
  FUNCTION Nearest_RTS_Index( lambda_t ) RESULT( ln_best )
    REAL(fp), INTENT(IN) :: lambda_t
    INTEGER  :: ln_best
    REAL(fp) :: dist, best
    INTEGER  :: ln
    ln_best = 1
    best    = HUGE(best)
    DO ln = 1, n_Channels
      dist = ABS( LOG(Channel_Wavelength(ln)/lambda_t) )
      IF ( dist < best ) THEN
        best    = dist
        ln_best = ln
      END IF
    END DO
  END FUNCTION Nearest_RTS_Index


  ! Write the number of profiles, the channel pair and the Angstrom
  ! exponents to a text file.
  SUBROUTINE Write_Angstrom( filename )
    CHARACTER(*), INTENT(IN) :: filename
    INTEGER :: wid, ios
    OPEN( NEWUNIT=wid, FILE=TRIM(filename), STATUS='REPLACE', ACTION='WRITE', IOSTAT=ios )
    IF ( ios == 0 ) WRITE( wid, '(i0,2(1x,i0))', IOSTAT=ios ) N_PROFILES, sch
    IF ( ios == 0 ) WRITE( wid, '(*(es24.16))', IOSTAT=ios ) ang
    CLOSE( wid )
    IF ( ios /= 0 ) THEN
      CALL Display_Message( PROGRAM_NAME, 'Error writing '//TRIM(filename), FAILURE )
      STOP 1
    END IF
  END SUBROUTINE Write_Angstrom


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
