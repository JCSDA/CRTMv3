!
! CRTM_Angstrom_Module
!
! Module containing the two-channel column aerosol Angstrom exponent
! functions (FWD/TL/AD), computed from the layer aerosol optical depths
! returned by the CRTM AOD functions.
!
! The module only needs the loaded SpcCoeff data (for the channel central
! wavelengths) and the RTSolution structures. The user passes the sensor
! id and the two sensor channel numbers of the pair; the matching
! RTSolution entries are found from their Sensor_Id and Sensor_Channel
! components, which CRTM_AOD (and _TL/_AD/_K) set.
!
!
! CREATION HISTORY:
!       Written by:     Cheng Dang, 01-Dec-2026
!                       dangch@ucar.edu
!

MODULE CRTM_Angstrom_Module

  ! ------------
  ! Module usage
  ! ------------
  USE Type_Kinds,             ONLY: fp
  USE Message_Handler,        ONLY: SUCCESS, FAILURE, Display_Message
  USE CRTM_Parameters,        ONLY: ZERO
  USE CRTM_SpcCoeff,          ONLY: SC, &
                                    CRTM_SpcCoeff_IsLoaded, &
                                    SpcCoeff_IsMicrowaveSensor
  USE CRTM_RTSolution_Define, ONLY: CRTM_RTSolution_type, &
                                    CRTM_RTSolution_Associated


  ! -----------------------
  ! Disable implicit typing
  ! -----------------------
  IMPLICIT NONE


  ! ------------
  ! Visibilities
  ! ------------
  ! Everything private by default
  PRIVATE
  ! Public procedures
  PUBLIC :: CRTM_Angstrom
  PUBLIC :: CRTM_Angstrom_TL
  PUBLIC :: CRTM_Angstrom_AD


  ! -----------------
  ! Module parameters
  ! -----------------
  ! Column AOD at or below which the Angstrom exponent is treated as
  ! undefined (returned as zero, with zero TL/AD)
  REAL(fp), PARAMETER, PUBLIC :: ANGSTROM_AOD_THRESHOLD = 1.0e-10_fp
  ! Message string length
  INTEGER, PARAMETER :: ML = 256


CONTAINS


!--------------------------------------------------------------------------------
!:sdoc+:
!
! NAME:
!       CRTM_Angstrom
!
! PURPOSE:
!       Function that calculates the two-channel column aerosol Angstrom
!       exponent from the layer aerosol optical depths in RTSolution, as
!       returned by CRTM_AOD (or CRTM_AOD_TL/_AD/_K).
!
!       For the sensor channels c1 and c2 with central wavelengths lambda1
!       and lambda2, and column AODs T_i = SUM_k tau_i(k),
!         Angstrom = -ln(T1/T2) / ln(lambda1/lambda2)
!       The wavelengths are taken from the SpcCoeff central wavenumbers,
!       lambda = 1/nu, so ln(lambda1/lambda2) = ln(nu2/nu1).
!
! CALLING SEQUENCE:
!       Error_Status = CRTM_Angstrom( Sensor_Id      , &
!                                     Sensor_Channels, &
!                                     RTSolution     , &
!                                     Angstrom       , &
!                                     Valid = Valid    )
!
! INPUTS:
!       Sensor_Id:        Sensor id of the channel pair, as used in CRTM_Init
!                         (e.g. 'v.abi_g18'). The sensor's SpcCoeff must be
!                         loaded.
!                         UNITS:      N/A
!                         TYPE:       CHARACTER(*)
!                         DIMENSION:  Scalar
!                         ATTRIBUTES: INTENT(IN)
!
!       Sensor_Channels:  The two sensor channel numbers (c1, c2) of the pair,
!                         e.g. (/1, 2/) for ABI 0.47 and 0.64 um. Both must
!                         have been processed in the AOD call that filled
!                         RTSolution.
!                         UNITS:      N/A
!                         TYPE:       INTEGER
!                         DIMENSION:  Rank-1 (2)
!                         ATTRIBUTES: INTENT(IN)
!
!       RTSolution:       Structure returned by CRTM_AOD (or _TL/_AD/_K)
!                         holding the layer aerosol optical depths. The
!                         column AOD is SUM(Layer_Optical_Depth), so any
!                         layers beyond the Atmosphere n_Layers must be zero
!                         (as set by CRTM_RTSolution_Create/_Zero).
!                         UNITS:      N/A
!                         TYPE:       CRTM_RTSolution_type
!                         DIMENSION:  Rank-2 (n_Channels x n_Profiles)
!                         ATTRIBUTES: INTENT(IN)
!
! OUTPUTS:
!       Angstrom:         Column Angstrom exponent for each profile. Set to
!                         zero where it is undefined: either column AOD at
!                         or below ANGSTROM_AOD_THRESHOLD, or a profile with
!                         no RTSolution output (e.g. skipped in CRTM_AOD).
!                         UNITS:      N/A
!                         TYPE:       REAL(fp)
!                         DIMENSION:  Rank-1 (n_Profiles)
!                         ATTRIBUTES: INTENT(OUT)
!
! OPTIONAL OUTPUTS:
!       Valid:            .TRUE. where the Angstrom exponent is defined.
!                         UNITS:      N/A
!                         TYPE:       LOGICAL
!                         DIMENSION:  Rank-1 (n_Profiles)
!                         ATTRIBUTES: INTENT(OUT), OPTIONAL
!
! FUNCTION RESULT:
!       Error_Status:     SUCCESS or FAILURE (SpcCoeff not loaded, unknown
!                         sensor or channel, microwave sensor, the same
!                         channel or wavelength twice, or a channel not
!                         found in a filled RTSolution profile).
!                         UNITS:      N/A
!                         TYPE:       INTEGER
!                         DIMENSION:  Scalar
!
! COMMENTS:
!       The Jacobian of the Angstrom exponent is obtained with
!       CRTM_Angstrom_AD followed by CRTM_AOD_AD or CRTM_AOD_K. See
!       CRTM_Angstrom_AD.
!
!:sdoc-:
!--------------------------------------------------------------------------------

  FUNCTION CRTM_Angstrom( &
    Sensor_Id      , &  ! Input
    Sensor_Channels, &  ! Input, 2
    RTSolution     , &  ! Input, L x M
    Angstrom       , &  ! Output, M
    Valid          ) &  ! Optional output, M
  RESULT( Error_Status )
    ! Arguments
    CHARACTER(*)              , INTENT(IN)  :: Sensor_Id
    INTEGER                   , INTENT(IN)  :: Sensor_Channels(2)
    TYPE(CRTM_RTSolution_type), INTENT(IN)  :: RTSolution(:,:)
    REAL(fp)                  , INTENT(OUT) :: Angstrom(:)
    LOGICAL,          OPTIONAL, INTENT(OUT) :: Valid(:)
    ! Function result
    INTEGER :: Error_Status
    ! Local parameters
    CHARACTER(*), PARAMETER :: ROUTINE_NAME = 'CRTM_Angstrom'
    ! Local variables
    REAL(fp) :: D, T1, T2
    INTEGER  :: l(2), m
    LOGICAL  :: filled

    Angstrom = ZERO
    IF ( PRESENT(Valid) ) Valid = .FALSE.

    Error_Status = Angstrom_Setup( ROUTINE_NAME, Sensor_Id, Sensor_Channels, RTSolution, SIZE(Angstrom), D )
    IF ( Error_Status /= SUCCESS ) RETURN
    IF ( PRESENT(Valid) ) THEN
      IF ( SIZE(Valid) /= SIZE(Angstrom) ) THEN
        Error_Status = FAILURE
        CALL Display_Message( ROUTINE_NAME, 'Valid and Angstrom sizes differ', Error_Status )
        RETURN
      END IF
    END IF

    DO m = 1, SIZE(Angstrom)
      Error_Status = Find_Pair( ROUTINE_NAME, Sensor_Id, Sensor_Channels, RTSolution(:,m), m, l, filled )
      IF ( Error_Status /= SUCCESS ) RETURN
      IF ( .NOT. filled ) CYCLE
      T1 = SUM( RTSolution(l(1),m)%Layer_Optical_Depth )
      T2 = SUM( RTSolution(l(2),m)%Layer_Optical_Depth )
      IF ( T1 <= ANGSTROM_AOD_THRESHOLD .OR. T2 <= ANGSTROM_AOD_THRESHOLD ) CYCLE
      Angstrom(m) = -LOG( T1/T2 ) / D
      IF ( PRESENT(Valid) ) Valid(m) = .TRUE.
    END DO

  END FUNCTION CRTM_Angstrom


!--------------------------------------------------------------------------------
!:sdoc+:
!
! NAME:
!       CRTM_Angstrom_TL
!
! PURPOSE:
!       Function that calculates the tangent-linear of the two-channel column
!       aerosol Angstrom exponent (see CRTM_Angstrom),
!         Angstrom_TL = -( T1_TL/T1 - T2_TL/T2 ) / ln(lambda1/lambda2)
!
! CALLING SEQUENCE:
!       Error_Status = CRTM_Angstrom_TL( Sensor_Id      , &
!                                        Sensor_Channels, &
!                                        RTSolution     , &
!                                        RTSolution_TL  , &
!                                        Angstrom_TL      )
!
! INPUTS:
!       Sensor_Id, Sensor_Channels, RTSolution:
!                         As for CRTM_Angstrom.
!
!       RTSolution_TL:    Structure returned by CRTM_AOD_TL holding the
!                         tangent-linear layer aerosol optical depths.
!                         UNITS:      N/A
!                         TYPE:       CRTM_RTSolution_type
!                         DIMENSION:  Same as RTSolution
!                         ATTRIBUTES: INTENT(IN)
!
! OUTPUTS:
!       Angstrom_TL:      Tangent-linear column Angstrom exponent. Zero where
!                         the exponent is undefined.
!                         UNITS:      N/A
!                         TYPE:       REAL(fp)
!                         DIMENSION:  Rank-1 (n_Profiles)
!                         ATTRIBUTES: INTENT(OUT)
!
! FUNCTION RESULT:
!       Error_Status:     SUCCESS or FAILURE.
!
!:sdoc-:
!--------------------------------------------------------------------------------

  FUNCTION CRTM_Angstrom_TL( &
    Sensor_Id      , &  ! Input
    Sensor_Channels, &  ! Input, 2
    RTSolution     , &  ! FWD Input, L x M
    RTSolution_TL  , &  ! TL  Input, L x M
    Angstrom_TL    ) &  ! TL  Output, M
  RESULT( Error_Status )
    ! Arguments
    CHARACTER(*)              , INTENT(IN)  :: Sensor_Id
    INTEGER                   , INTENT(IN)  :: Sensor_Channels(2)
    TYPE(CRTM_RTSolution_type), INTENT(IN)  :: RTSolution(:,:)
    TYPE(CRTM_RTSolution_type), INTENT(IN)  :: RTSolution_TL(:,:)
    REAL(fp)                  , INTENT(OUT) :: Angstrom_TL(:)
    ! Function result
    INTEGER :: Error_Status
    ! Local parameters
    CHARACTER(*), PARAMETER :: ROUTINE_NAME = 'CRTM_Angstrom_TL'
    ! Local variables
    REAL(fp) :: D, T1, T2, T1_TL, T2_TL
    INTEGER  :: l(2), m
    LOGICAL  :: filled

    Angstrom_TL = ZERO

    Error_Status = Angstrom_Setup( ROUTINE_NAME, Sensor_Id, Sensor_Channels, RTSolution, SIZE(Angstrom_TL), D )
    IF ( Error_Status /= SUCCESS ) RETURN
    Error_Status = Check_Shape( ROUTINE_NAME, RTSolution, RTSolution_TL )
    IF ( Error_Status /= SUCCESS ) RETURN

    DO m = 1, SIZE(Angstrom_TL)
      Error_Status = Find_Pair( ROUTINE_NAME, Sensor_Id, Sensor_Channels, RTSolution(:,m), m, l, filled )
      IF ( Error_Status /= SUCCESS ) RETURN
      IF ( .NOT. filled ) CYCLE
      Error_Status = Check_Layers( ROUTINE_NAME, RTSolution(l,m), RTSolution_TL(l,m) )
      IF ( Error_Status /= SUCCESS ) RETURN
      T1 = SUM( RTSolution(l(1),m)%Layer_Optical_Depth )
      T2 = SUM( RTSolution(l(2),m)%Layer_Optical_Depth )
      IF ( T1 <= ANGSTROM_AOD_THRESHOLD .OR. T2 <= ANGSTROM_AOD_THRESHOLD ) CYCLE
      T1_TL = SUM( RTSolution_TL(l(1),m)%Layer_Optical_Depth )
      T2_TL = SUM( RTSolution_TL(l(2),m)%Layer_Optical_Depth )
      Angstrom_TL(m) = -( T1_TL/T1 - T2_TL/T2 ) / D
    END DO

  END FUNCTION CRTM_Angstrom_TL


!--------------------------------------------------------------------------------
!:sdoc+:
!
! NAME:
!       CRTM_Angstrom_AD
!
! PURPOSE:
!       Function that calculates the adjoint of the two-channel column
!       aerosol Angstrom exponent (see CRTM_Angstrom) with respect to the
!       layer aerosol optical depths of the two channels,
!         T1_AD = -Angstrom_AD / ( T1 * ln(lambda1/lambda2) )
!         T2_AD = +Angstrom_AD / ( T2 * ln(lambda1/lambda2) )
!       added to every layer of RTSolution_AD%Layer_Optical_Depth of the
!       RTSolution entries (l1, l2) holding the two channels.
!
!       Jacobian of the Angstrom exponent:
!       1. Call CRTM_AOD (or use the RTSolution from a previous CRTM_AOD_K).
!       2. Zero RTSolution_K and call this function with Angstrom_AD = 1 and
!          RTSolution_AD => RTSolution_K.
!       3. Call CRTM_AOD_K with that RTSolution_K. Then
!            d(Angstrom)/dx = Atmosphere_K(l1,m) + Atmosphere_K(l2,m)
!          where (l1, l2) is returned in RTSolution_Index. All other
!          channels of Atmosphere_K are zero, so summing Atmosphere_K over
!          all channels gives the same result.
!       With CRTM_AOD_AD instead of CRTM_AOD_K the two channel
!       contributions are summed into Atmosphere_AD(m) directly.
!
! CALLING SEQUENCE:
!       Error_Status = CRTM_Angstrom_AD( Sensor_Id                         , &
!                                        Sensor_Channels                   , &
!                                        RTSolution                        , &
!                                        Angstrom_AD                       , &
!                                        RTSolution_AD                     , &
!                                        RTSolution_Index = RTSolution_Index )
!
! INPUTS:
!       Sensor_Id, Sensor_Channels, RTSolution:
!                         As for CRTM_Angstrom.
!
!       Angstrom_AD:      Adjoint of the column Angstrom exponent.
!                         UNITS:      N/A
!                         TYPE:       REAL(fp)
!                         DIMENSION:  Rank-1 (n_Profiles)
!                         ATTRIBUTES: INTENT(IN)
!
! OUTPUTS:
!       RTSolution_AD:    Adjoint layer aerosol optical depths, the
!                         Layer_Optical_Depth INPUT of CRTM_AOD_AD/_K. Only
!                         Layer_Optical_Depth of entries l1 and l2 is
!                         changed; it is ACCUMULATED, so zero it first unless
!                         combining with other adjoint inputs. Nothing is
!                         added where the exponent is undefined.
!                         UNITS:      N/A
!                         TYPE:       CRTM_RTSolution_type
!                         DIMENSION:  Same as RTSolution
!                         ATTRIBUTES: INTENT(IN OUT)
!
! OPTIONAL OUTPUTS:
!       RTSolution_Index: The RTSolution channel indices (l1, l2) of the two
!                         sensor channels, from the first filled profile
!                         (0 if none). In CRTM_AOD these are the same for
!                         every profile.
!                         UNITS:      N/A
!                         TYPE:       INTEGER
!                         DIMENSION:  Rank-1 (2)
!                         ATTRIBUTES: INTENT(OUT), OPTIONAL
!
! FUNCTION RESULT:
!       Error_Status:     SUCCESS or FAILURE.
!
!:sdoc-:
!--------------------------------------------------------------------------------

  FUNCTION CRTM_Angstrom_AD( &
    Sensor_Id       , &  ! Input
    Sensor_Channels , &  ! Input, 2
    RTSolution      , &  ! FWD Input, L x M
    Angstrom_AD     , &  ! AD  Input, M
    RTSolution_AD   , &  ! AD  Output, L x M
    RTSolution_Index) &  ! Optional output, 2
  RESULT( Error_Status )
    ! Arguments
    CHARACTER(*)              , INTENT(IN)     :: Sensor_Id
    INTEGER                   , INTENT(IN)     :: Sensor_Channels(2)
    TYPE(CRTM_RTSolution_type), INTENT(IN)     :: RTSolution(:,:)
    REAL(fp)                  , INTENT(IN)     :: Angstrom_AD(:)
    TYPE(CRTM_RTSolution_type), INTENT(IN OUT) :: RTSolution_AD(:,:)
    INTEGER,          OPTIONAL, INTENT(OUT)    :: RTSolution_Index(2)
    ! Function result
    INTEGER :: Error_Status
    ! Local parameters
    CHARACTER(*), PARAMETER :: ROUTINE_NAME = 'CRTM_Angstrom_AD'
    ! Local variables
    REAL(fp) :: D, T1, T2, T1_AD, T2_AD
    INTEGER  :: l(2), m
    LOGICAL  :: filled

    IF ( PRESENT(RTSolution_Index) ) RTSolution_Index = 0

    Error_Status = Angstrom_Setup( ROUTINE_NAME, Sensor_Id, Sensor_Channels, RTSolution, SIZE(Angstrom_AD), D )
    IF ( Error_Status /= SUCCESS ) RETURN
    Error_Status = Check_Shape( ROUTINE_NAME, RTSolution, RTSolution_AD )
    IF ( Error_Status /= SUCCESS ) RETURN

    DO m = 1, SIZE(Angstrom_AD)
      Error_Status = Find_Pair( ROUTINE_NAME, Sensor_Id, Sensor_Channels, RTSolution(:,m), m, l, filled )
      IF ( Error_Status /= SUCCESS ) RETURN
      IF ( .NOT. filled ) CYCLE
      IF ( PRESENT(RTSolution_Index) ) THEN
        IF ( ALL(RTSolution_Index == 0) ) RTSolution_Index = l
      END IF
      Error_Status = Check_Layers( ROUTINE_NAME, RTSolution(l,m), RTSolution_AD(l,m) )
      IF ( Error_Status /= SUCCESS ) RETURN
      T1 = SUM( RTSolution(l(1),m)%Layer_Optical_Depth )
      T2 = SUM( RTSolution(l(2),m)%Layer_Optical_Depth )
      IF ( T1 <= ANGSTROM_AOD_THRESHOLD .OR. T2 <= ANGSTROM_AOD_THRESHOLD ) CYCLE
      T1_AD = -Angstrom_AD(m) / ( T1 * D )
      T2_AD =  Angstrom_AD(m) / ( T2 * D )
      ! T_i = SUM_k tau_i(k), so every layer receives T_i_AD
      RTSolution_AD(l(1),m)%Layer_Optical_Depth = RTSolution_AD(l(1),m)%Layer_Optical_Depth + T1_AD
      RTSolution_AD(l(2),m)%Layer_Optical_Depth = RTSolution_AD(l(2),m)%Layer_Optical_Depth + T2_AD
    END DO

  END FUNCTION CRTM_Angstrom_AD


!################################################################################
!##                                                                            ##
!##                        ## PRIVATE MODULE ROUTINES ##                       ##
!##                                                                            ##
!################################################################################

  ! --------------------------------------------------------------------
  ! Checks shared by CRTM_Angstrom(_TL/_AD) that do not depend on the
  ! profile: the sensor and its two channels are found in the loaded
  ! SpcCoeff data, and D = ln(lambda1/lambda2) = ln(nu2/nu1) is returned.
  ! --------------------------------------------------------------------
  FUNCTION Angstrom_Setup( Routine_Name, Sensor_Id, Sensor_Channels, RTSolution, n_Profiles, D ) &
  RESULT( Error_Status )
    CHARACTER(*)              , INTENT(IN)  :: Routine_Name
    CHARACTER(*)              , INTENT(IN)  :: Sensor_Id
    INTEGER                   , INTENT(IN)  :: Sensor_Channels(2)
    TYPE(CRTM_RTSolution_type), INTENT(IN)  :: RTSolution(:,:)
    INTEGER                   , INTENT(IN)  :: n_Profiles
    REAL(fp)                  , INTENT(OUT) :: D
    INTEGER :: Error_Status
    CHARACTER(ML) :: Message
    REAL(fp) :: nu(2)
    INTEGER  :: n, i, j, is

    Error_Status = FAILURE
    D = ZERO

    IF ( SIZE(RTSolution,2) /= n_Profiles ) THEN
      CALL Display_Message( Routine_Name, 'RTSolution profile dimension and output size differ', Error_Status )
      RETURN
    END IF
    IF ( Sensor_Channels(1) == Sensor_Channels(2) ) THEN
      CALL Display_Message( Routine_Name, 'The two Sensor_Channels must differ', Error_Status )
      RETURN
    END IF
    IF ( .NOT. CRTM_SpcCoeff_IsLoaded() ) THEN
      CALL Display_Message( Routine_Name, 'SpcCoeff data not loaded (call CRTM_Init first)', Error_Status )
      RETURN
    END IF

    ! Find the sensor
    is = 0
    DO n = 1, SIZE(SC)
      IF ( TRIM(ADJUSTL(SC(n)%Sensor_Id)) == TRIM(ADJUSTL(Sensor_Id)) ) THEN
        is = n
        EXIT
      END IF
    END DO
    IF ( is == 0 ) THEN
      Message = 'Sensor '//TRIM(ADJUSTL(Sensor_Id))//' not found in the loaded SpcCoeff data'
      CALL Display_Message( Routine_Name, Message, Error_Status )
      RETURN
    END IF
    IF ( SpcCoeff_IsMicrowaveSensor(SC(is)) ) THEN
      Message = 'Sensor '//TRIM(ADJUSTL(Sensor_Id))//' is a microwave sensor; aerosols are not modelled there'
      CALL Display_Message( Routine_Name, Message, Error_Status )
      RETURN
    END IF

    ! Find the two channels and their central wavenumbers
    DO i = 1, 2
      nu(i) = ZERO
      DO j = 1, SC(is)%n_Channels
        IF ( SC(is)%Sensor_Channel(j) == Sensor_Channels(i) ) THEN
          nu(i) = REAL(SC(is)%Wavenumber(j), fp)
          EXIT
        END IF
      END DO
      IF ( nu(i) <= ZERO ) THEN
        WRITE( Message,'("Channel ",i0," of ",a," not found (or non-positive wavenumber)")' ) &
               Sensor_Channels(i), TRIM(ADJUSTL(Sensor_Id))
        CALL Display_Message( Routine_Name, Message, Error_Status )
        RETURN
      END IF
    END DO
    IF ( nu(1) == nu(2) ) THEN
      CALL Display_Message( Routine_Name, 'The two channels have the same central wavelength', Error_Status )
      RETURN
    END IF

    D = LOG( nu(2) / nu(1) )
    Error_Status = SUCCESS
  END FUNCTION Angstrom_Setup


  ! --------------------------------------------------------------------
  ! RTSolution channel indices l(1:2) of the two sensor channels for one
  ! profile, matched on the Sensor_Id and Sensor_Channel components.
  ! filled = .FALSE. (with SUCCESS) if the profile holds no output at all
  ! (all Sensor_Channel zero, e.g. skipped in CRTM_AOD); a filled profile
  ! without either channel is an error.
  ! --------------------------------------------------------------------
  FUNCTION Find_Pair( Routine_Name, Sensor_Id, Sensor_Channels, RTS, m, l, filled ) RESULT( Error_Status )
    CHARACTER(*)              , INTENT(IN)  :: Routine_Name
    CHARACTER(*)              , INTENT(IN)  :: Sensor_Id
    INTEGER                   , INTENT(IN)  :: Sensor_Channels(2)
    TYPE(CRTM_RTSolution_type), INTENT(IN)  :: RTS(:)
    INTEGER                   , INTENT(IN)  :: m
    INTEGER                   , INTENT(OUT) :: l(2)
    LOGICAL                   , INTENT(OUT) :: filled
    INTEGER :: Error_Status
    CHARACTER(ML) :: Message
    INTEGER :: i, ln

    Error_Status = SUCCESS
    l = 0
    filled = ANY( RTS%Sensor_Channel /= 0 )
    IF ( .NOT. filled ) RETURN

    DO i = 1, 2
      DO ln = 1, SIZE(RTS)
        IF ( RTS(ln)%Sensor_Channel == Sensor_Channels(i) .AND. &
             TRIM(ADJUSTL(RTS(ln)%Sensor_Id)) == TRIM(ADJUSTL(Sensor_Id)) ) THEN
          l(i) = ln
          EXIT
        END IF
      END DO
      IF ( l(i) == 0 ) THEN
        Error_Status = FAILURE
        WRITE( Message,'("Channel ",i0," of ",a," not in RTSolution for profile #",i0)' ) &
               Sensor_Channels(i), TRIM(ADJUSTL(Sensor_Id)), m
        CALL Display_Message( Routine_Name, Message, Error_Status )
        RETURN
      END IF
      IF ( .NOT. CRTM_RTSolution_Associated(RTS(l(i))) ) THEN
        Error_Status = FAILURE
        WRITE( Message,'("RTSolution(",i0,",",i0,") is not allocated")' ) l(i), m
        CALL Display_Message( Routine_Name, Message, Error_Status )
        RETURN
      END IF
    END DO
  END FUNCTION Find_Pair


  ! TL/AD RTSolution must have the same shape as the FWD one
  FUNCTION Check_Shape( Routine_Name, RTSolution, RTSolution_P ) RESULT( Error_Status )
    CHARACTER(*)              , INTENT(IN) :: Routine_Name
    TYPE(CRTM_RTSolution_type), INTENT(IN) :: RTSolution(:,:)
    TYPE(CRTM_RTSolution_type), INTENT(IN) :: RTSolution_P(:,:)
    INTEGER :: Error_Status
    Error_Status = SUCCESS
    IF ( ANY( SHAPE(RTSolution_P) /= SHAPE(RTSolution) ) ) THEN
      Error_Status = FAILURE
      CALL Display_Message( Routine_Name, 'TL/AD and FWD RTSolution shapes differ', Error_Status )
    END IF
  END FUNCTION Check_Shape


  ! The TL/AD entries of the pair must be allocated with the FWD layer size
  FUNCTION Check_Layers( Routine_Name, RTS, RTS_P ) RESULT( Error_Status )
    CHARACTER(*)              , INTENT(IN) :: Routine_Name
    TYPE(CRTM_RTSolution_type), INTENT(IN) :: RTS(2), RTS_P(2)
    INTEGER :: Error_Status
    INTEGER :: i
    Error_Status = SUCCESS
    DO i = 1, 2
      IF ( .NOT. CRTM_RTSolution_Associated(RTS_P(i)) ) THEN
        Error_Status = FAILURE
        CALL Display_Message( Routine_Name, 'TL/AD RTSolution not allocated', Error_Status )
        RETURN
      END IF
      IF ( SIZE(RTS_P(i)%Layer_Optical_Depth) /= SIZE(RTS(i)%Layer_Optical_Depth) ) THEN
        Error_Status = FAILURE
        CALL Display_Message( Routine_Name, 'TL/AD and FWD RTSolution layer dimensions differ', Error_Status )
        RETURN
      END IF
    END DO
  END FUNCTION Check_Layers

END MODULE CRTM_Angstrom_Module
