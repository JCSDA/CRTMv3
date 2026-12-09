!
! test_Grazing_SfcOptics
!
! Regression test for the catastrophic-reflectivity guard in the microwave
! water-surface optics: CRTM_FastemX and CRTM_PARMIO.
!
! Both backends derive V/H reflectivity by applying a polynomial reflection
! correction to the bare (1 - emissivity). That polynomial is fit for typical
! view angles; at the near-grazing Gaussian quadrature angles the scattering RT
! uses, and at high frequency, it extrapolates to a wildly non-physical
! reflectivity (~1e35) that blows the adding-doubling radiance up to ~ -1e15 K.
! Both backends now clamp grossly out-of-range reflectivity to the bare
! (1 - emissivity), which is physical by construction.
!
! This test drives each backend DIRECTLY at a sweep of grazing zenith angles at
! 325 GHz (where the uncaught correction blows up) and asserts:
!   * the returned reflectivity stays within the guard band [R_LO,R_HI]
!     -- i.e. no blow-up; this fails if the clamp is removed (raw ~1e35),
!   * the guard actually fired, checked against an independent witness: the
!     test calls Reflection_Correction itself to get the unclamped value
!     Mod*(1 - emissivity). Where that is outside the guard band the returned
!     reflectivity must be the bare (1 - emissivity) fall-back; where it is
!     inside the band the returned value must be the unclamped one, untouched.
!     Each backend must need the guard for at least one (angle, polarisation).
!     (Comparing the output with (1 - emissivity) alone is not enough: it also
!     matches whenever the modifier is 1, as it is on the slant-transmittance
!     floor, with the guard idle.)
!   * emissivity is physical.
! It also checks a non-grazing view angle, where the reflectivity must be
! physical [0,1] (normal behaviour preserved).
!
! Note on n_Angles: FASTEM caps its correction angle at 60 deg when n_Angles>1,
! so in the real (multi-stream) RT it is protected at grazing; its catastrophic
! regime is only reachable at n_Angles==1, which this test uses to exercise the
! FASTEM guard. PARMIO has no such cap and blows up at grazing in the real RT
! (the bug that produced -1e15 K AWS 325 GHz TBs).
!
! STOP 0 on success, STOP 1 on failure.
!
! CREATION HISTORY:
!       Written by:     Benjamin Johnson, 06-Jun-2026
!

PROGRAM test_Grazing_SfcOptics

  USE CRTM_Module
  USE CRTM_MWwaterCoeff, ONLY: MWwaterC
  USE CRTM_PARMIOCoeff,  ONLY: PARMIOC, CRTM_PARMIOCoeff_IsLoaded
  USE CRTM_FastemX,      ONLY: Fastem_iVar => iVar_type, Compute_FastemX
  USE CRTM_PARMIO,       ONLY: Parmio_iVar => iVar_type, Compute_PARMIO
  USE Reflection_Correction_Module, ONLY: RC_iVar => iVar_type, Reflection_Correction
  IMPLICIT NONE

  CHARACTER(*), PARAMETER :: PROGRAM_NAME = 'test_Grazing_SfcOptics'
  CHARACTER(*), PARAMETER :: PATH   = './testinput/'
  CHARACTER(*), PARAMETER :: SENSOR = 'mwr_aws'

  ! Surface state + the high frequency that drives the correction out of range
  REAL(fp), PARAMETER :: FREQ  = 325.0_fp        ! GHz
  REAL(fp), PARAMETER :: SST   = 290.0_fp        ! K
  REAL(fp), PARAMETER :: SSS   = 33.0_fp         ! psu
  REAL(fp), PARAMETER :: WIND  = 6.0_fp          ! m/s
  ! Vertical surface-to-space transmittance (enables the correction). The
  ! correction converts it to the slant path at each angle. At T = 0.5 the
  ! V-polarisation correction leaves the guard band at 84 and 86 deg in both
  ! backends, while H stays inside it, so the guard is exercised per
  ! polarisation. (At T = 0.1 the slant value is on its floor at these angles,
  ! the modifier is 1, and the guard is never needed below 88 deg.)
  REAL(fp), PARAMETER :: TRANS = 0.5_fp
  ! Guard band -- must match R_PHYS_LO/R_PHYS_HI in CRTM_FastemX / CRTM_PARMIO
  REAL(fp), PARAMETER :: R_LO  = -0.5_fp, R_HI = 1.5_fp
  REAL(fp), PARAMETER :: FB_TOL = 1.0e-12_fp     ! match tolerance, clamped or untouched
  ! Grazing-angle sweep (up to ~86 deg, the largest quadrature angle the
  ! scattering RT actually uses) + one well-behaved view angle. 82 deg is below
  ! the blow-up threshold (guard idle); 84-86 deg trigger it on V.
  INTEGER,  PARAMETER :: NANG = 3
  REAL(fp), PARAMETER :: ZA(NANG) = (/ 82.0_fp, 84.0_fp, 86.0_fp /)
  REAL(fp), PARAMETER :: ZA_VIEW = 50.0_fp

  TYPE(CRTM_ChannelInfo_type) :: chinfo(1)
  TYPE(Fastem_iVar) :: fvar
  TYPE(Parmio_iVar) :: pvar
  TYPE(RC_iVar)     :: rcvar
  REAL(fp) :: emis(4), refl(4), rmod(2)
  INTEGER  :: err, i
  LOGICAL  :: ok, fastem_fired, parmio_fired

  ok = .TRUE.; fastem_fired = .FALSE.; parmio_fired = .FALSE.

  ! Load the MW-water surface coefficients (FASTEM always; PARMIO LUT if staged)
  err = CRTM_Init( (/ SENSOR /), chinfo, File_Path=PATH, Quiet=.TRUE. )
  IF ( err /= SUCCESS ) THEN
    CALL Display_Message( PROGRAM_NAME, 'CRTM_Init failed', FAILURE ); STOP 1
  END IF
  IF ( .NOT. CRTM_PARMIOCoeff_IsLoaded() ) THEN
    CALL Display_Message( PROGRAM_NAME, 'PARMIO LUT not loaded; cannot test PARMIO path', FAILURE )
    STOP 1
  END IF

  ! --------------------------------------------------------------------------
  ! Grazing-angle sweep -- both backends must stay bounded; the guard must fire
  ! --------------------------------------------------------------------------
  WRITE(*,'(/a)') ' Grazing-angle reflectivity guard (325 GHz, ocean):'
  WRITE(*,'(a)')  '   backend  za      Rv          Rh        unclamped Rv, Rh        guard needed V H'
  DO i = 1, NANG
    ! Witness: the reflection-correction modifiers both backends apply at this
    ! angle (same coefficients, frequency, cosine, wind and transmittance)
    CALL Reflection_Correction( MWwaterC%RCCoeff, FREQ, COS(ZA(i)*DEGREES_TO_RADIANS), WIND, TRANS, &
                                rmod(1), rmod(2), rcvar )
    ! FASTEM (n_Angles=1 bypasses the 60-deg correction-angle cap)
    emis = ZERO; refl = ZERO
    CALL Compute_FastemX( MWwaterC, FREQ, 1, ZA(i), SST, SSS, WIND, fvar, &
                          emis, refl, Transmittance=TRANS )
    CALL Check( 'FASTEM', ZA(i), emis, refl, rmod, fastem_fired )

    ! PARMIO at the same angle (no grazing cap; blows up in the real RT)
    emis = ZERO; refl = ZERO
    CALL Compute_PARMIO( PARMIOC, FREQ, 1, ZA(i), SST, SSS, WIND, pvar, &
                         emis, refl, Transmittance=TRANS )
    CALL Check( 'PARMIO', ZA(i), emis, refl, rmod, parmio_fired )
  END DO

  ! --------------------------------------------------------------------------
  ! Well-behaved view angle -- reflectivity must be physical [0,1]
  ! --------------------------------------------------------------------------
  emis = ZERO; refl = ZERO
  CALL Compute_FastemX( MWwaterC, FREQ, 1, ZA_VIEW, SST, SSS, WIND, fvar, &
                        emis, refl, Transmittance=TRANS )
  IF ( ANY(refl(1:2) < ZERO) .OR. ANY(refl(1:2) > ONE) ) THEN
    WRITE(*,'(a,2es12.3)') ' FAIL: FASTEM view-angle reflectivity not physical: ', refl(1:2); ok=.FALSE.
  END IF
  emis = ZERO; refl = ZERO
  CALL Compute_PARMIO( PARMIOC, FREQ, 1, ZA_VIEW, SST, SSS, WIND, pvar, &
                       emis, refl, Transmittance=TRANS )
  IF ( ANY(refl(1:2) < ZERO) .OR. ANY(refl(1:2) > ONE) ) THEN
    WRITE(*,'(a,2es12.3)') ' FAIL: PARMIO view-angle reflectivity not physical: ', refl(1:2); ok=.FALSE.
  END IF

  ! --------------------------------------------------------------------------
  ! The guard must have actually fired for both backends (else the test is not
  ! exercising the catastrophic regime).
  ! --------------------------------------------------------------------------
  IF ( .NOT. fastem_fired ) THEN
    WRITE(*,'(a)') ' FAIL: FASTEM reflectivity guard never needed at grazing (test does not reach the regime)'; ok=.FALSE.
  END IF
  IF ( .NOT. parmio_fired ) THEN
    WRITE(*,'(a)') ' FAIL: PARMIO reflectivity guard never needed at grazing (test does not reach the regime)'; ok=.FALSE.
  END IF

  err = CRTM_Destroy( chinfo )

  IF ( ok ) THEN
    WRITE(*,'(/a)') ' PASS: grazing-angle reflectivity guard holds for FASTEM and PARMIO.'
    STOP 0
  ELSE
    WRITE(*,'(/a)') ' FAIL: grazing-angle reflectivity guard test failed.'
    STOP 1
  END IF

CONTAINS

  ! Assert reflectivity bounded (guard band) and emissivity physical, and check
  ! the guard against the witness: with rmod the unclamped modifiers, the
  ! unclamped reflectivity is rmod*(1 - emissivity). Out of band, the output
  ! must be the bare (1 - emissivity) fall-back; in band, the output must be
  ! the unclamped value. `fired` is set when the guard was needed and engaged.
  SUBROUTINE Check( tag, za_deg, e, r, rm, fired )
    CHARACTER(*), INTENT(IN)    :: tag
    REAL(fp),     INTENT(IN)    :: za_deg, e(:), r(:), rm(:)
    LOGICAL,      INTENT(INOUT) :: fired
    REAL(fp) :: raw(2), bare
    LOGICAL  :: needed(2)
    INTEGER  :: p
    CHARACTER(1), PARAMETER :: POL(2) = (/ 'V', 'H' /)
    raw = rm(1:2) * (ONE - e(1:2))
    DO p = 1, 2
      ! The negated form also counts a NaN or infinite witness as out of band
      needed(p) = .NOT. ( raw(p) >= R_LO .AND. raw(p) <= R_HI )
      IF ( needed(p) ) THEN
        bare = MIN( MAX( ONE - e(p), ZERO ), ONE )
        IF ( ABS(r(p) - bare) < FB_TOL ) THEN
          fired = .TRUE.
        ELSE
          WRITE(*,'(a,a,a,a,a,f5.1,a,es12.3,a,es12.3)') ' FAIL: ',tag,' ',POL(p),' not clamped at za=',za_deg, &
            ' : returned ',r(p),', unclamped ',raw(p)
          ok = .FALSE.
        END IF
      ELSE
        IF ( .NOT. ( ABS(r(p) - raw(p)) < FB_TOL ) ) THEN
          WRITE(*,'(a,a,a,a,a,f5.1,a,es12.3,a,es12.3)') ' FAIL: ',tag,' ',POL(p),' in-band value altered at za=',za_deg, &
            ' : returned ',r(p),', unclamped ',raw(p)
          ok = .FALSE.
        END IF
      END IF
    END DO
    IF ( .NOT. ALL( r(1:2) >= R_LO .AND. r(1:2) <= R_HI ) ) THEN
      WRITE(*,'(a,a,a,f5.1,a,2es12.3)') ' FAIL: ',tag,' reflectivity out of band at za=',za_deg,' : ',r(1:2)
      ok = .FALSE.
    END IF
    IF ( .NOT. ALL( e(1:2) >= ZERO .AND. e(1:2) <= ONE ) ) THEN
      WRITE(*,'(a,a,a,f5.1,a,2es12.3)') ' FAIL: ',tag,' emissivity not physical at za=',za_deg,' : ',e(1:2)
      ok = .FALSE.
    END IF
    WRITE(*,'(3x,a,2x,f5.1,2es12.3,2x,2es12.3,6x,2l2)') tag, za_deg, r(1:2), raw, needed
  END SUBROUTINE Check

END PROGRAM test_Grazing_SfcOptics
