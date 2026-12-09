!
! test_MW_Water_Reflection_Convention
!
! Pins, through the model, the transmittance convention of the microwave
! water-surface reflection correction (FASTEM-4/5/6, and PARMIO at or above
! 200 GHz):
!
!   the regression is evaluated at the SLANT surface-to-space transmittance
!   T_s = T_v**(1/cos_z), where T_v is the VERTICAL total transmittance the
!   model modules carry, and cos_z is the cosine of the angle the correction
!   is evaluated at.
!
! test_Reflection_Correction_Slant checks the routine in isolation with
! synthetic coefficients. This test checks what the model hands to it, against
! a witness that does not call Reflection_Correction: the regression is
! re-implemented below (Witness) from the loaded coefficients.
!
! Part A, backends called directly at 65 deg with a supplied T_v. Pins the
! cosine:
!   * FASTEM, n_Angles = 1 : the stream's own angle (65 deg);
!   * FASTEM, n_Angles > 1 : the 60 deg cap (cos_z_mod);
!   * PARMIO, any n_Angles : the stream's own angle, uncapped.
!
! Part B, CRTM_Forward, clear sky over ocean, on channels with a pure V or H
! polarisation (gmi_gpm for FASTEM, ici_metop-sg-b1 at 243 GHz for PARMIO), at
! 30, 52.8 and 65 deg. The modifier the model applied is
! Surface_Reflectivity / (1 - Surface_Emissivity). The expected one is the
! witness at T_v = EXP(-SUM(Layer_Optical_Depth)), the model's own vertical
! optical depth. Pins that the caller passes the vertical total transmittance
! (a caller passing the slant value would be converted twice) and that the
! convention is slant.
!
! Tolerances. Part A compares like with like and closes to rounding. In Part B
! T_v is rebuilt from the output optical depths and the modifier closes to
! about 5e-8; the tolerance is 1e-6. The vertical convention differs from the
! slant one by 1e-3 to 1e-1 on the channels counted as discriminating, and
! each backend must have at least one such channel, so the test cannot pass
! with nothing to distinguish.
!
! STOP 0 on success, STOP 1 on failure.
!
! CREATION HISTORY:
!       Written by:     Benjamin Johnson, 09-Dec-2026
!

PROGRAM test_MW_Water_Reflection_Convention

  USE CRTM_Module
  USE CRTM_MWwaterCoeff, ONLY: MWwaterC
  USE CRTM_PARMIOCoeff,  ONLY: PARMIOC, CRTM_PARMIOCoeff_IsLoaded
  USE CRTM_SpcCoeff,     ONLY: SC
  USE SensorInfo_Parameters, ONLY: VL_POLARIZATION, HL_POLARIZATION
  USE CRTM_FastemX,      ONLY: Fastem_iVar => iVar_type, Compute_FastemX
  USE CRTM_PARMIO,       ONLY: Parmio_iVar => iVar_type, Compute_PARMIO
  USE Slope_Variance,    ONLY: SV_iVar => iVar_type, Compute_Slope_Variance
  IMPLICIT NONE

  CHARACTER(*), PARAMETER :: PROGRAM_NAME = 'test_MW_Water_Reflection_Convention'
  CHARACTER(*), PARAMETER :: PATH = './testinput/'
  INTEGER,      PARAMETER :: N_SENSORS = 2
  CHARACTER(*), PARAMETER :: SENSOR_ID(N_SENSORS) = [ 'gmi_gpm        ', 'ici_metop-sg-b1' ]
  REAL(fp),     PARAMETER :: PARMIO_FREQ = 200.0_fp   ! GHz, the FASTEM/PARMIO dispatch frequency

  INTEGER,  PARAMETER :: N_PROFILES = 2, N_LAYERS = 92, N_ABSORBERS = 2, N_CLOUDS = 0, N_AEROSOLS = 0
  REAL(fp), PARAMETER :: SST = 288.0_fp, SSS = 33.0_fp, WIND = 7.0_fp

  ! Part A
  REAL(fp), PARAMETER :: ZA_A = 65.0_fp, ZA_CAP = 60.0_fp, TV_A = 0.7_fp
  REAL(fp), PARAMETER :: FREQ_FASTEM = 36.5_fp, FREQ_PARMIO = 243.2_fp
  REAL(fp), PARAMETER :: TOL_A = 1.0e-10_fp
  REAL(fp), PARAMETER :: CAP_MIN_DIFF = 1.0e-2_fp   ! 60 and 65 deg witnesses must differ by this (V or H)
  ! Part B
  INTEGER,  PARAMETER :: N_ZEN = 3
  REAL(fp), PARAMETER :: ZEN(N_ZEN) = [ 30.0_fp, 52.8_fp, 65.0_fp ]
  REAL(fp), PARAMETER :: TV_LO = 0.05_fp, TV_HI = 0.99_fp   ! channels with an active correction
  REAL(fp), PARAMETER :: TOL_B = 1.0e-6_fp
  REAL(fp), PARAMETER :: DISCRIMINATING = 1.0e-3_fp         ! slant minus vertical convention

  TYPE(CRTM_ChannelInfo_type) :: ChannelInfo(N_SENSORS)
  TYPE(CRTM_Geometry_type)    :: Geometry(N_PROFILES)
  TYPE(CRTM_Atmosphere_type)  :: Atm(N_PROFILES)
  TYPE(CRTM_Surface_type)     :: Sfc(N_PROFILES)
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: RTS(:,:)
  INTEGER  :: err, n_Channels
  LOGICAL  :: ok

  ok = .TRUE.

  err = CRTM_Init( SENSOR_ID, ChannelInfo, File_Path=PATH, Quiet=.TRUE. )
  IF ( err /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'CRTM_Init failed', FAILURE ); STOP 1
  END IF
  IF ( .NOT. CRTM_PARMIOCoeff_IsLoaded() ) THEN
    CALL Display_Message( PROGRAM_NAME, 'PARMIO LUT not loaded; cannot test the PARMIO path', FAILURE ); STOP 1
  END IF

  CALL Part_A()
  CALL Part_B()

  err = CRTM_Destroy( ChannelInfo )

  IF ( ok ) THEN
    WRITE(*,'(/a)') ' PASS: the MW water reflection correction is evaluated at the slant transmittance.'
    STOP 0
  ELSE
    WRITE(*,'(/a)') ' FAIL: MW water reflection correction convention test failed.'
    STOP 1
  END IF

CONTAINS

  ! The reflection-correction regression, written out independently of
  ! Reflection_Correction_Module: modifiers for V and H at slant transmittance
  ! ts, evaluated at cosine cz. (Deblonde 2000, Eq. A.5 to A.9, in the FASTEM
  ! predictor form; the slope variance is the model's.)
  SUBROUTINE Witness( freq, cz, ws, ts, rmod )
    REAL(fp), INTENT(IN)  :: freq, cz, ws, ts
    REAL(fp), INTENT(OUT) :: rmod(2)
    TYPE(SV_iVar) :: sv
    REAL(fp) :: variance, od, lod, zx(7), rough
    INTEGER  :: i, p
    CALL Compute_Slope_Variance( freq, ws, sv, variance )
    od  = -LOG(ts) * cz
    lod = LOG(od)
    zx(1) = ONE
    zx(2) = variance
    zx(4) = ONE / cz
    zx(3) = zx(2) * zx(4)
    zx(5) = zx(3) * zx(3)
    zx(6) = zx(4) * zx(4)
    zx(7) = zx(2) * zx(2)
    DO p = 1, 2
      rough = ONE
      DO i = 1, 7
        rough = rough + zx(i) * ( MWwaterC%RCCoeff%C(1,i,p) + lod*MWwaterC%RCCoeff%C(2,i,p) + &
                                  lod*lod*MWwaterC%RCCoeff%C(3,i,p) )
      END DO
      rmod(p) = (ONE - ts**rough) / (ONE - ts)
    END DO
  END SUBROUTINE Witness

  ! --------------------------------------------------------------------------
  ! Part A: the cosine each backend converts and evaluates at
  ! --------------------------------------------------------------------------
  SUBROUTINE Part_A()
    TYPE(Fastem_iVar) :: fvar
    TYPE(Parmio_iVar) :: pvar
    REAL(fp) :: emis(4), refl(4), w65(2), w60(2), c65, c60
    INTEGER  :: na

    c65 = COS(ZA_A*DEGREES_TO_RADIANS); c60 = COS(ZA_CAP*DEGREES_TO_RADIANS)
    WRITE(*,'(/a,f5.1,a,f4.2)') ' Part A: backends called directly at ',ZA_A,' deg, vertical transmittance ',TV_A

    ! FASTEM
    CALL Witness( FREQ_FASTEM, c65, WIND, TV_A**(ONE/c65), w65 )
    CALL Witness( FREQ_FASTEM, c60, WIND, TV_A**(ONE/c60), w60 )
    WRITE(*,'(3x,a,2es11.3)') 'witness at 65 deg minus witness at 60 deg, V and H: ', w65 - w60
    IF ( .NOT. ( MAXVAL( ABS(w65 - w60) ) > CAP_MIN_DIFF ) ) THEN
      WRITE(*,'(a)') ' FAIL: the 60 and 65 deg witnesses are too close to tell the FASTEM cap'; ok = .FALSE.
    END IF
    WRITE(*,'(a)') '   backend  n_Angles  expected angle   max |modifier - witness|'
    DO na = 1, 4, 3
      emis = ZERO; refl = ZERO
      CALL Compute_FastemX( MWwaterC, FREQ_FASTEM, na, ZA_A, SST, SSS, WIND, fvar, emis, refl, Transmittance=TV_A )
      IF ( na == 1 ) THEN
        CALL Compare_A( 'FASTEM', na, ZA_A,   emis, refl, w65 )
      ELSE
        CALL Compare_A( 'FASTEM', na, ZA_CAP, emis, refl, w60 )
      END IF
    END DO

    ! PARMIO: uncapped for any n_Angles
    CALL Witness( FREQ_PARMIO, c65, WIND, TV_A**(ONE/c65), w65 )
    CALL Witness( FREQ_PARMIO, c60, WIND, TV_A**(ONE/c60), w60 )
    WRITE(*,'(3x,a,2es11.3)') 'witness at 65 deg minus witness at 60 deg, V and H: ', w65 - w60
    IF ( .NOT. ( MAXVAL( ABS(w65 - w60) ) > CAP_MIN_DIFF ) ) THEN
      WRITE(*,'(a)') ' FAIL: the 60 and 65 deg witnesses are too close to tell a PARMIO cap'; ok = .FALSE.
    END IF
    WRITE(*,'(a)') '   backend  n_Angles  expected angle   max |modifier - witness|'
    DO na = 1, 4, 3
      emis = ZERO; refl = ZERO
      CALL Compute_PARMIO( PARMIOC, FREQ_PARMIO, na, ZA_A, SST, SSS, WIND, pvar, emis, refl, Transmittance=TV_A )
      CALL Compare_A( 'PARMIO', na, ZA_A, emis, refl, w65 )
    END DO
  END SUBROUTINE Part_A

  SUBROUTINE Compare_A( tag, na, za_expected, e, r, w )
    CHARACTER(*), INTENT(IN) :: tag
    INTEGER,      INTENT(IN) :: na
    REAL(fp),     INTENT(IN) :: za_expected, e(:), r(:), w(2)
    REAL(fp) :: d
    d = MAXVAL( ABS( r(1:2)/(ONE - e(1:2)) - w ) )
    WRITE(*,'(3x,a,i8,f14.1,es22.3)') tag, na, za_expected, d
    IF ( .NOT. ( d < TOL_A ) ) THEN
      WRITE(*,'(a,a,a,i0,a,2es14.6,a,2es14.6)') ' FAIL: ',tag,' n_Angles=',na,' modifier ', &
        r(1:2)/(ONE - e(1:2)),' expected ',w
      ok = .FALSE.
    END IF
  END SUBROUTINE Compare_A

  ! --------------------------------------------------------------------------
  ! Part B: what CRTM_Forward hands to the correction
  ! --------------------------------------------------------------------------
  SUBROUTINE Part_B()
    INTEGER  :: m, n, l, ln, iz, p, n_checked(2), n_discr(2), ib
    REAL(fp) :: cz, tv, freq, w(2), w_vert(2), modm, d, worst(2)
    CHARACTER(6), PARAMETER :: BACKEND(2) = [ 'FASTEM', 'PARMIO' ]

    n_Channels = SUM( CRTM_ChannelInfo_n_Channels(ChannelInfo) )
    ALLOCATE( RTS(n_Channels, N_PROFILES) )
    CALL CRTM_Atmosphere_Create( Atm, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
    CALL CRTM_RTSolution_Create( RTS, N_LAYERS )
    IF ( ANY(.NOT. CRTM_Atmosphere_Associated(Atm)) .OR. ANY(.NOT. CRTM_RTSolution_Associated(RTS)) ) THEN
      CALL Display_Message( PROGRAM_NAME, 'Allocation failed', FAILURE ); STOP 1
    END IF
    CALL Load_Atm_Data()
    DO m = 1, N_PROFILES
      Sfc(m)%Land_Coverage  = ZERO; Sfc(m)%Water_Coverage = ONE
      Sfc(m)%Snow_Coverage  = ZERO; Sfc(m)%Ice_Coverage   = ZERO
      Sfc(m)%Water_Temperature = SST; Sfc(m)%Salinity = SSS
      Sfc(m)%Wind_Speed = WIND; Sfc(m)%Wind_Direction = ZERO
    END DO

    n_checked = 0; n_discr = 0; worst = ZERO
    WRITE(*,'(/a)') ' Part B: CRTM_Forward, clear sky over ocean, pure V or H channels'
    DO iz = 1, N_ZEN
      cz = COS(ZEN(iz)*DEGREES_TO_RADIANS)
      CALL CRTM_Geometry_SetValue( Geometry, Sensor_Zenith_Angle=ZEN(iz), Sensor_Scan_Angle=ZEN(iz) )
      err = CRTM_Forward( Atm, Sfc, Geometry, ChannelInfo, RTS )
      IF ( err /= SUCCESS ) THEN
        CALL Display_Message( PROGRAM_NAME, 'CRTM_Forward failed', FAILURE ); STOP 1
      END IF
      DO m = 1, N_PROFILES
        ln = 0
        DO n = 1, N_SENSORS
          DO l = 1, ChannelInfo(n)%n_Channels
            ln = ln + 1
            IF ( SC(n)%Polarization(l) == VL_POLARIZATION ) THEN
              p = 1
            ELSE IF ( SC(n)%Polarization(l) == HL_POLARIZATION ) THEN
              p = 2
            ELSE
              CYCLE
            END IF
            tv = EXP( -SUM(RTS(ln,m)%Layer_Optical_Depth) )
            IF ( tv < TV_LO .OR. tv > TV_HI ) CYCLE
            freq = SC(n)%Frequency(l)
            ib = 1; IF ( freq >= PARMIO_FREQ ) ib = 2
            CALL Witness( freq, cz, WIND, tv**(ONE/cz), w )   ! slant convention
            CALL Witness( freq, cz, WIND, tv, w_vert )        ! vertical convention
            modm = RTS(ln,m)%Surface_Reflectivity / (ONE - RTS(ln,m)%Surface_Emissivity)
            d = ABS( modm - w(p) )
            n_checked(ib) = n_checked(ib) + 1
            worst(ib) = MAX( worst(ib), d )
            IF ( ABS( w(p) - w_vert(p) ) > DISCRIMINATING ) n_discr(ib) = n_discr(ib) + 1
            IF ( .NOT. ( d < TOL_B ) ) THEN
              WRITE(*,'(a,a,a,f5.1,a,i0,a,f8.3,a,es14.6,a,es14.6,a,es14.6)') ' FAIL: ',BACKEND(ib),' zen=',ZEN(iz), &
                ' profile ',m,' ',freq,' GHz: modifier ',modm,', slant witness ',w(p),', vertical witness ',w_vert(p)
              ok = .FALSE.
            END IF
          END DO
        END DO
      END DO
    END DO

    DO ib = 1, 2
      WRITE(*,'(3x,a,": ",i0," channel cases checked, ",i0," discriminating, max |modifier - witness| ",es10.3)') &
        BACKEND(ib), n_checked(ib), n_discr(ib), worst(ib)
      IF ( n_discr(ib) < 1 ) THEN
        WRITE(*,'(a,a,a)') ' FAIL: no ',BACKEND(ib),' channel case distinguishes the slant from the vertical convention'
        ok = .FALSE.
      END IF
    END DO

    CALL CRTM_Atmosphere_Destroy( Atm )
    DEALLOCATE( RTS )
  END SUBROUTINE Part_B

  INCLUDE 'Load_Atm_Data.inc'

END PROGRAM test_MW_Water_Reflection_Convention
