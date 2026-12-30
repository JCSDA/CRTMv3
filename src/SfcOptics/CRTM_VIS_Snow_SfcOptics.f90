!
! CRTM_VIS_Snow_SfcOptics
!
! Module to compute the surface optical properties for SNOW surfaces at
! visible frequencies required for determining the SNOW surface
! contribution to the radiative transfer.
!
!
! CREATION HISTORY:
!       Written by:     Paul van Delst, 31-Jan-2012
!                       paul.vandelst@noaa.gov
!

MODULE CRTM_VIS_Snow_SfcOptics

  ! -----------------
  ! Environment setup
  ! -----------------
  ! Module use
  USE Type_Kinds               , ONLY: fp
  USE Message_Handler          , ONLY: SUCCESS, FAILURE, WARNING, Display_Message
  USE Spectral_Units_Conversion, ONLY: Inverse_cm_to_Micron
  USE CRTM_Parameters          , ONLY: ZERO, ONE, MAX_N_ANGLES
  USE CRTM_SpcCoeff            , ONLY: SC
  USE CRTM_Surface_Define      , ONLY: CRTM_Surface_type
  USE CRTM_GeometryInfo_Define , ONLY: CRTM_GeometryInfo_type
  USE CRTM_SfcOptics_Define    , ONLY: CRTM_SfcOptics_type
  USE CRTM_SEcategory          , ONLY: SEVar_type => iVar_type, &
                                       SEcategory_Emissivity
  USE CRTM_VISsnowCoeff        , ONLY: CRTM_VISsnowCoeff_IsLoaded, &
                                       CRTM_VISsnowCoeff_SE_IsLoaded, &
                                       VISsnowC, &
                                       VISsnowC_SE
  USE CRTM_VISsnowRF           , ONLY: VISsnowVar_type => iVar_type, &
                                       CRTM_Compute_VISsnowRF, &
                                       CRTM_Compute_VISsnowRF_TL, &
                                       CRTM_Compute_VISsnowRF_AD, &
                                       CRTM_VISsnowRF_Clamped_Axes

  ! Disable implicit typing
  IMPLICIT NONE


  ! ------------
  ! Visibilities
  ! ------------
  ! Everything private by default
  PRIVATE
  ! Data types
  PUBLIC :: iVar_SE_type, iVar_type
  ! Science routines
  PUBLIC :: Compute_VIS_Snow_SfcOptics
  PUBLIC :: Compute_VIS_Snow_SfcOptics_TL
  PUBLIC :: Compute_VIS_Snow_SfcOptics_AD


  ! -----------------
  ! Module parameters
  ! -----------------
  ! Message string length
  INTEGER, PARAMETER :: ML = 256

  ! One-time warning when a SNICAR lookup clamps the snow state to the table
  ! edge (same pattern as the PARMIO clamp warning in CRTM_MW_Water_SfcOptics).
  ! The table covers grain size 30 to 2000 um, depth 20 to 1000 mm and
  ! density 100 to 500 kg/m^3, which real scenes exceed (snowpacks deeper
  ! than 1 m), and a density left in the pre-v3.2.0 g/cm^3 unit lands far
  ! below the table. The interpolation clamps such inputs, which is
  ! otherwise silent. Latched, because this runs for every channel of every
  ! profile; only the first clamp in the process is reported. The angle
  ! axis is not checked: the RT quadrature angles routinely exceed the
  ! table's 75 degrees.
  LOGICAL, SAVE :: VISsnowRF_Clamp_Warn_Pending = .TRUE.


  ! --------------------------------------
  ! Structure definition to hold forward
  ! variables across FWD, TL, and AD calls
  ! --------------------------------------
  TYPE :: iVar_SE_type
    PRIVATE
    TYPE(SEVar_type) :: sevar
  END TYPE iVar_SE_type

  TYPE :: iVar_type
    PRIVATE
    TYPE(VISsnowVar_type) :: vissnowvar
  END TYPE iVar_type


CONTAINS


!----------------------------------------------------------------------------------
!:sdoc+:
!
! NAME:
!       Compute_VIS_Snow_SfcOptics
!
! PURPOSE:
!       Function to compute the surface emissivity and reflectivity at UV/visible
!       frequencies over a snow surface.
!
! CALLING SEQUENCE:
!       Error_Status = Compute_VIS_Snow_SfcOptics(
!                        Surface      , &
!                        SensorIndex  , &
!                        Channel_Index, &
!                        SfcOptics    , &
!                        iVar           )
!
! INPUTS:
!       Surface:         CRTM_Surface structure containing the surface state
!                        data.
!                        UNITS:      N/A
!                        TYPE:       CRTM_Surface_type
!                        DIMENSION:  Scalar
!                        ATTRIBUTES: INTENT(IN)
!
!       SensorIndex:     Channel index id. This is a unique index associated
!                        with a (supported) sensor channel used to access the
!                        shared coefficient data.
!                        UNITS:      N/A
!                        TYPE:       INTEGER
!                        DIMENSION:  Scalar
!                        ATTRIBUTES: INTENT(IN)
!
!       Channel_Index:   Channel index id. This is a unique index associated
!                        with a (supported) sensor channel used to access the
!                        shared coefficient data.
!                        UNITS:      N/A
!                        TYPE:       INTEGER
!                        DIMENSION:  Scalar
!                        ATTRIBUTES: INTENT(IN)
!
! OUTPUTS:
!       SfcOptics:       CRTM_SfcOptics structure containing the surface
!                        optical properties required for the radiative
!                        transfer calculation. On input the Angle component
!                        is assumed to contain data.
!                        UNITS:      N/A
!                        TYPE:       CRTM_SfcOptics_type
!                        DIMENSION:  Scalar
!                        ATTRIBUTES: INTENT(IN OUT)
!
!       iVar:            Structure containing internal variables required for
!                        subsequent tangent-linear or adjoint model calls.
!                        The contents of this structure are NOT accessible
!                        outside of the module containing this procedure.
!                        UNITS:      N/A
!                        TYPE:       iVar_type
!                        DIMENSION:  Scalar
!                        ATTRIBUTES: INTENT(OUT)
!
! FUNCTION RESULT:
!       Error_Status:    The return value is an integer defining the error status.
!                        The error codes are defined in the Message_Handler module.
!                        If == SUCCESS the computation was sucessful
!                           == FAILURE an unrecoverable error occurred
!                        UNITS:      N/A
!                        TYPE:       INTEGER
!                        DIMENSION:  Scalar
!
! COMMENTS:
!       Note the INTENT on the output SfcOptics argument is IN OUT rather
!       than just OUT as it is assumed to contain some data upon input.
!
!:sdoc-:
!----------------------------------------------------------------------------------

  FUNCTION Compute_VIS_Snow_SfcOptics( &
    Surface     , &  ! Input
    SensorIndex , &  ! Input
    ChannelIndex, &  ! Input
    SfcOptics   , &  ! Output
    iVar_SE     , &  ! Internal variable output
    iVar        ) &  ! Internal variable output
  RESULT( err_stat )
    ! Arguments
    TYPE(CRTM_Surface_type),   INTENT(IN)     :: Surface
    INTEGER,                   INTENT(IN)     :: SensorIndex
    INTEGER,                   INTENT(IN)     :: ChannelIndex
    TYPE(CRTM_SfcOptics_type), INTENT(IN OUT) :: SfcOptics
    TYPE(iVar_SE_type),        INTENT(IN OUT) :: iVar_SE
    TYPE(iVar_type),           INTENT(IN OUT) :: iVar
    ! Function result
    INTEGER :: err_stat
    ! Local parameters
    CHARACTER(*), PARAMETER :: ROUTINE_NAME = 'Compute_VIS_Snow_SfcOptics'
    ! Local variables
    CHARACTER(ML) :: msg
    CHARACTER(512) :: Clamped_Axes
    INTEGER  :: j, nZ
    REAL(fp) :: frequency, emissivity
    LOGICAL  :: isSEcategory, isVISsnowC


    ! Set up
    err_stat = SUCCESS
    frequency = SC(SensorIndex)%Wavenumber(ChannelIndex)
    ! ...Short name for angle dimensions
    nZ = SfcOptics%n_Angles
    ! ...Check the required coefficient data is loaded
    isSEcategory = CRTM_VISsnowCoeff_SE_IsLoaded()
    isVISsnowC   = CRTM_VISsnowCoeff_IsLoaded()


    ! Compute Lambertian surface emissivity
    IF ( isSEcategory ) THEN
      err_stat = SEcategory_Emissivity( &
                  VISsnowC_SE      , &  ! Input
                  frequency        , &  ! Input
                  Surface%Snow_Type, &  ! Input
                  emissivity       , &  ! Output
                  iVar_SE%sevar         )  ! Internal variable output
      IF ( err_stat /= SUCCESS ) THEN
        msg = 'Error occurred in SEcategory_Emissivity()'
        CALL Display_Message( ROUTINE_NAME, msg, err_stat ); RETURN
      END IF

      ! Solar direct component
      SfcOptics%Direct_Reflectivity(:,1) = ONE - emissivity

      ! Fill the return emissivity and reflectivity arrays
      SfcOptics%Emissivity(1:SfcOptics%n_Angles,1) = emissivity
      DO j = 1, SfcOptics%n_Angles
        SfcOptics%Reflectivity(1:SfcOptics%n_Angles,1,j,1) = (ONE - SfcOptics%Emissivity(j,1))*SfcOptics%Weight(j)
      END DO
    
    ELSE IF ( isVISsnowC ) THEN
      ! The SNICAR LUT axes use the Surface structure units: no conversion.
      err_stat = CRTM_Compute_VISsnowRF( &
                  VISsnowC                      , &  ! Input
                  Surface%Snow_Grain_Size       , &  ! Input, um
                  Surface%Snow_Depth            , &  ! Input, mm
                  Surface%Snow_Density          , &  ! Input, kg/m^3
                  frequency                     , &  ! Input
                  SfcOptics%Angle(1:nZ)         , &  ! Input
                  iVar%vissnowvar               , &  ! Internal variable output
                  SfcOptics%Direct_Reflectivity(1:nZ,1)   )  ! Output
      IF ( err_stat /= SUCCESS ) THEN
        msg = 'Error occurred in CRTM_Compute_VISsnowRF()'
        CALL Display_Message( ROUTINE_NAME, msg, err_stat ); RETURN
      END IF

      ! Report the first clamp of the snow state to the table edge
      IF ( VISsnowRF_Clamp_Warn_Pending ) THEN
        Clamped_Axes = CRTM_VISsnowRF_Clamped_Axes( &
                         VISsnowC, iVar%vissnowvar, &
                         Surface%Snow_Grain_Size, Surface%Snow_Depth, Surface%Snow_Density )
        IF ( LEN_TRIM(Clamped_Axes) > 0 ) THEN
          VISsnowRF_Clamp_Warn_Pending = .FALSE.
          CALL Display_Message( ROUTINE_NAME, &
            'SNICAR lookup clamped to the table edge on: '//TRIM(Clamped_Axes)//&
            '. Reflectance there is evaluated at the table edge, not at the '//&
            'requested value, and the Jacobian with respect to a clamped input '//&
            'is zero. Only the first occurrence is reported.', WARNING )
        END IF
      END IF
      
      DO j = 1, SfcOptics%n_Angles
        SfcOptics%Reflectivity(1:SfcOptics%n_Angles,1,j,1) = SfcOptics%Direct_Reflectivity(j,1)*SfcOptics%Weight(j)
      END DO

      ! Cheng: is this needed?
      ! Fill the return emissivity arrays
      SfcOptics%Emissivity(1:SfcOptics%n_Angles,1) = ONE - SfcOptics%Direct_Reflectivity(1:nZ,1)

    ELSE
      ! Neither table is loaded: returning SUCCESS here would hand the caller
      ! whatever SfcOptics already held, with no message at any point.
      err_stat = FAILURE
      msg = 'No visible snow reflectance data loaded (neither SEcategory nor VISsnowCoeff)'
      CALL Display_Message( ROUTINE_NAME, msg, err_stat )
    END IF

  END FUNCTION Compute_VIS_Snow_SfcOptics


!----------------------------------------------------------------------------------
!:sdoc+:
!
! NAME:
!       Compute_VIS_Snow_SfcOptics_TL
!
! PURPOSE:
!       Function to compute the tangent-linear surface emissivity and
!       reflectivity at UV/visible frequencies over a snow surface.
!
!       This function is a wrapper for third party code.
!
!       NB: CURRENTLY THIS IS A STUB FUNCTION AS THERE ARE NO TL
!           COMPONENTS IN THE VIS SNOW SFCOPTICS COMPUTATIONS.
!
! CALLING SEQUENCE:
!       Error_Status = Compute_VIS_Snow_SfcOptics_TL( SfcOptics_TL )
!
! OUTPUTS:
!       SfcOptics_TL:    CRTM_SfcOptics structure containing the tangent-linear
!                        surface optical properties required for the tangent-
!                        linear radiative transfer calculation.
!                        UNITS:      N/A
!                        TYPE:       CRTM_SfcOptics_type
!                        DIMENSION:  Scalar
!                        ATTRIBUTES: INTENT(IN OUT)
!
! FUNCTION RESULT:
!       Error_Status:    The return value is an integer defining the error status.
!                        The error codes are defined in the Message_Handler module.
!                        If == SUCCESS the computation was sucessful
!                           == FAILURE an unrecoverable error occurred
!                        UNITS:      N/A
!                        TYPE:       INTEGER
!                        DIMENSION:  Scalar
!
! COMMENTS:
!       Note the INTENT on the output SfcOptics_TL argument is IN OUT rather
!       than just OUT as it may be defined upon input.
!
!:sdoc-:
!----------------------------------------------------------------------------------

  FUNCTION Compute_VIS_Snow_SfcOptics_TL( &
    SfcOptics_TL ) &  ! Output
  RESULT( err_stat )
    ! Arguments
    TYPE(CRTM_SfcOptics_type), INTENT(IN OUT) :: SfcOptics_TL
    ! Function result
    INTEGER :: err_stat
    ! Local parameters
    CHARACTER(*), PARAMETER :: ROUTINE_NAME = 'Compute_VIS_Snow_SfcOptics_TL'
    ! Local variables


    ! Set up
    err_stat = SUCCESS


    ! Compute the tangent-linear surface optical parameters
    ! ***No TL models yet, so default TL output is zero***
    SfcOptics_TL%Reflectivity        = ZERO
    SfcOptics_TL%Direct_Reflectivity = ZERO
    SfcOptics_TL%Emissivity          = ZERO

  END FUNCTION Compute_VIS_Snow_SfcOptics_TL


!----------------------------------------------------------------------------------
!:sdoc+:
!
! NAME:
!       Compute_VIS_Snow_SfcOptics_AD
!
! PURPOSE:
!       Function to compute the adjoint surface emissivity and
!       reflectivity at UW/visible frequencies over a snow surface.
!
!       This function is a wrapper for third party code.
!
!       NB: CURRENTLY THIS IS A STUB FUNCTION AS THERE ARE NO AD
!           COMPONENTS IN THE VIS SNOW SFCOPTICS COMPUTATIONS.
!
! CALLING SEQUENCE:
!       Error_Status = Compute_VIS_Snow_SfcOptics_AD( SfcOptics_AD )
!
! INPUTS:
!       SfcOptics_AD:    Structure containing the adjoint surface optical
!                        properties required for the adjoint radiative
!                        transfer calculation.
!                        *** COMPONENTS MODIFIED UPON OUTPUT ***
!                        UNITS:      N/A
!                        TYPE:       CRTM_SfcOptics_type
!                        DIMENSION:  Scalar
!                        ATTRIBUTES: INTENT(IN OUT)
!
! FUNCTION RESULT:
!       Error_Status:    The return value is an integer defining the error status.
!                        The error codes are defined in the Message_Handler module.
!                        If == SUCCESS the computation was sucessful
!                           == FAILURE an unrecoverable error occurred
!                        UNITS:      N/A
!                        TYPE:       INTEGER
!                        DIMENSION:  Scalar
!
! COMMENTS:
!       Note the INTENT on the input adjoint arguments are IN OUT regardless
!       of their specification as "input" or "output". This is because these
!       arguments may contain information on input, or need to be zeroed on
!       output (or both).
!
!:sdoc-:
!----------------------------------------------------------------------------------

  FUNCTION Compute_VIS_Snow_SfcOptics_AD( &
    SfcOptics_AD ) &  ! Input
  RESULT( err_stat )
    ! Arguments
    TYPE(CRTM_SfcOptics_type), INTENT(IN OUT) :: SfcOptics_AD
    ! Function result
    INTEGER :: err_stat
    ! Local parameters
    CHARACTER(*), PARAMETER :: ROUTINE_NAME = 'Compute_VIS_Snow_SfcOptics_AD'
    ! Local variables


    ! Set up
    err_stat = SUCCESS


    ! Compute the adjoint surface optical parameters
    ! ***No AD models yet, so there is no impact on AD result***
    SfcOptics_AD%Reflectivity        = ZERO
    SfcOptics_AD%Direct_Reflectivity = ZERO
    SfcOptics_AD%Emissivity          = ZERO

  END FUNCTION Compute_VIS_Snow_SfcOptics_AD

END MODULE CRTM_VIS_Snow_SfcOptics
