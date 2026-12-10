!
! test_Nalli2_IRwater_Jacobian
!
! Exercises the temperature-dependent infrared sea surface emissivity table
! Nalli2.IRwater.EmisCoeff.nc (selected with CRTM_Init(IRwaterCoeff_File=...)).
! Nalli2 adds a water temperature dimension (19 nodes, 270 to 306 K), so the
! emissivity is interpolated in four dimensions and Water_Temperature gains an
! emissivity term in the tangent-linear, adjoint and K-matrix models. Before
! this test only a file I/O test touched the table.
!
! Checks, hirs4_metop-a over sea water at night:
!   1. The emissivity depends on Water_Temperature with Nalli2 and does not with
!      the default Nalli table (proves the four-dimensional path is active).
!   2. K-matrix dTb/dWater_Temperature equals a central finite difference of the
!      forward model. The tolerance is a fraction of an emissivity scale,
!      dTb/de * de/dT, not of the total Jacobian: the emissivity contribution
!      is of order 1% of the total, so a tolerance on the total could not see
!      it. The scale is an upper bound on that contribution. dTb/de is taken
!      from RTSolution_K%Surface_Emissivity, which holds the reflectivity
!      fixed, while over water the reflectivity falls as the emissivity rises;
!      the net contribution is about 0.25 to 0.95 of the scale (hirs4_metop-a).
!   3. K-matrix dTb/dWind_Speed equals a central finite difference.
!   4. The tangent-linear model agrees with the K-matrix for Water_Temperature.
!   5. Outside the table range the forward clamps to the table edge, the
!      Jacobian of the clamped input is zero, and the Jacobian of the other,
!      in-range, input is still correct. (Before the fix that accompanies this
!      test the tangent-linear and adjoint dropped the whole emissivity
!      derivative when either input was out of range.)
!
! Water temperatures are placed inside table intervals (nodes every 2 K),
! including the first and last interval where the interpolation stencil is
! one-sided. Winds and the off-nadir angle are placed between table nodes.
!
! Exit status: STOP 0 = success, STOP 1 = failure.
!
PROGRAM test_Nalli2_IRwater_Jacobian

  USE CRTM_Module
  IMPLICIT NONE

  CHARACTER(*), PARAMETER :: PROGRAM_NAME      = 'test_Nalli2_IRwater_Jacobian'
  CHARACTER(*), PARAMETER :: COEFFICIENTS_PATH = './testinput/'
  CHARACTER(*), PARAMETER :: SENSOR_ID         = 'hirs4_metop-a'
  CHARACTER(*), PARAMETER :: FILE_NALLI        = 'Nalli.IRwater.EmisCoeff.nc'
  CHARACTER(*), PARAMETER :: FILE_NALLI2       = 'Nalli2.IRwater.EmisCoeff.nc'
  INTEGER,  PARAMETER :: N_PROFILES  = 2   ! matches Load_Atm_Data.inc
  INTEGER,  PARAMETER :: N_LAYERS    = 92
  INTEGER,  PARAMETER :: N_ABSORBERS = 2
  INTEGER,  PARAMETER :: N_CLOUDS    = 0
  INTEGER,  PARAMETER :: N_AEROSOLS  = 0
  INTEGER,  PARAMETER :: N_SENSORS   = 1
  REAL(fp), PARAMETER :: SOURCE_ZENITH = 120.0_fp   ! night: no solar term at 3.7 um
  REAL(fp), PARAMETER :: SALINITY0     = 33.0_fp

  ! Case grid
  INTEGER,  PARAMETER :: N_SST = 3, N_WIND = 2, N_ZEN = 2
  REAL(fp), PARAMETER :: SST(N_SST)   = [ 271.0_fp, 287.3_fp, 305.0_fp ]
  REAL(fp), PARAMETER :: WIND(N_WIND) = [ 3.7_fp, 13.4_fp ]
  REAL(fp), PARAMETER :: ZEN(N_ZEN)   = [ 0.0_fp, 47.0_fp ]
  REAL(fp), PARAMETER :: SCAN(N_ZEN)  = [ 0.0_fp, 40.4_fp ]

  ! Finite-difference steps and tolerances
  REAL(fp), PARAMETER :: DTS = 1.0e-2_fp        ! K
  REAL(fp), PARAMETER :: DWS = 1.0e-2_fp        ! m/s
  REAL(fp), PARAMETER :: TOL_ABS       = 1.0e-6_fp   ! K/K, finite-difference noise floor
  REAL(fp), PARAMETER :: TOL_FRAC_TERM = 2.0e-2_fp   ! fraction of the emissivity scale
  REAL(fp), PARAMETER :: TOL_FRAC_WIND = 2.0e-2_fp   ! fraction of the wind Jacobian
  REAL(fp), PARAMETER :: TOL_TL        = 1.0e-9_fp   ! TL against K-matrix
  REAL(fp), PARAMETER :: DEDT_ACTIVE   = 1.0e-5_fp   ! 1/K: Nalli2 must exceed this somewhere
  REAL(fp), PARAMETER :: DEDT_ZERO     = 1.0e-12_fp  ! 1/K: Nalli must stay below this
  REAL(fp), PARAMETER :: TERM_ACTIVE   = 1.0e-4_fp   ! K/K: emissivity scale counted as exercised
  REAL(fp), PARAMETER :: WIND_ACTIVE   = 1.0e-4_fp   ! K/(m/s): wind Jacobian counted as exercised

  CHARACTER(256) :: Message, Version
  INTEGER :: Error_Status, Alloc_Status, n_Channels
  LOGICAL :: failed
  TYPE(CRTM_ChannelInfo_type) :: ChannelInfo(N_SENSORS)
  TYPE(CRTM_Geometry_type)    :: Geometry(N_PROFILES)
  TYPE(CRTM_Atmosphere_type)  :: Atm(N_PROFILES), Atm_TL(N_PROFILES)
  TYPE(CRTM_Surface_type)     :: Sfc(N_PROFILES), Sfc_TL(N_PROFILES)
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: RTSolution(:,:), RTSolution_K(:,:), RTSolution_TL(:,:)
  TYPE(CRTM_RTSolution_type), ALLOCATABLE :: RTS_p(:,:), RTS_m(:,:)
  TYPE(CRTM_Atmosphere_type), ALLOCATABLE :: Atmosphere_K(:,:)
  TYPE(CRTM_Surface_type),    ALLOCATABLE :: Surface_K(:,:)
  REAL(fp) :: max_dedt_nalli, max_dedt_nalli2
  INTEGER  :: n_term_active, n_wind_active
  REAL(fp) :: worst_ts, worst_ws, worst_tl, worst_ts_rel

  CALL CRTM_Version( Version )
  CALL Program_Message( PROGRAM_NAME, &
    'Validate the Nalli2 IR water emissivity temperature and wind Jacobians vs finite differences.', &
    'CRTM Version: '//TRIM(Version) )

  failed = .FALSE.

  ! ---- Default table: emissivity must not depend on water temperature ----
  CALL Setup( FILE_NALLI )
  CALL Emissivity_Temperature_Dependence( max_dedt_nalli )
  CALL Teardown()

  ! ---- Nalli2: all checks ----
  CALL Setup( FILE_NALLI2 )
  CALL Emissivity_Temperature_Dependence( max_dedt_nalli2 )
  n_term_active = 0; n_wind_active = 0
  CALL Jacobian_Checks()
  CALL Edge_Probes()
  CALL Clamp_Check()
  CALL Teardown()

  WRITE(*,'(/5x,"max |d(emissivity)/d(Water_Temperature)| (1/K): Nalli ",es10.3,"   Nalli2 ",es10.3)') &
    max_dedt_nalli, max_dedt_nalli2
  IF ( max_dedt_nalli > DEDT_ZERO ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Nalli emissivity depends on Water_Temperature; expected none', FAILURE )
    failed = .TRUE.
  END IF
  IF ( max_dedt_nalli2 < DEDT_ACTIVE ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Nalli2 emissivity shows no Water_Temperature dependence; '//&
                          'the four-dimensional path is not active', FAILURE )
    failed = .TRUE.
  END IF
  WRITE(*,'(5x,"points with an active emissivity scale: ",i0,"   with an active wind Jacobian: ",i0)') &
    n_term_active, n_wind_active
  IF ( n_term_active < 1 .OR. n_wind_active < 1 ) THEN
    CALL Display_Message( PROGRAM_NAME, 'Emissivity term or wind Jacobian never exercised; test not meaningful', FAILURE )
    failed = .TRUE.
  END IF

  IF ( failed ) THEN
    CALL Display_Message( PROGRAM_NAME, 'FAILED: Nalli2 IR water Jacobians', FAILURE )
    STOP 1
  ELSE
    CALL Display_Message( PROGRAM_NAME, 'PASSED: Nalli2 IR water Jacobians match finite differences', INFORMATION )
    STOP 0
  END IF

CONTAINS

  SUBROUTINE Setup( IRwater_File )
    CHARACTER(*), INTENT(IN) :: IRwater_File
    WRITE(*,'(/5x,"IRwaterCoeff_File = ",a)') IRwater_File
    Error_Status = CRTM_Init( (/SENSOR_ID/), ChannelInfo, File_Path=COEFFICIENTS_PATH, &
                              IRwaterCoeff_File=IRwater_File, Quiet=.TRUE. )
    IF ( Error_Status /= SUCCESS ) THEN
      CALL Display_Message( PROGRAM_NAME, 'Error initializing CRTM with '//IRwater_File, FAILURE ); STOP 1
    END IF
    n_Channels = SUM(CRTM_ChannelInfo_n_Channels(ChannelInfo))
    ALLOCATE( RTSolution(n_Channels,N_PROFILES), RTSolution_K(n_Channels,N_PROFILES), &
              RTSolution_TL(n_Channels,N_PROFILES), &
              Atmosphere_K(n_Channels,N_PROFILES), Surface_K(n_Channels,N_PROFILES), &
              RTS_p(n_Channels,N_PROFILES), RTS_m(n_Channels,N_PROFILES), STAT=Alloc_Status )
    IF ( Alloc_Status /= 0 ) THEN
      CALL Display_Message( PROGRAM_NAME, 'Error allocating arrays', FAILURE ); STOP 1
    END IF
    CALL CRTM_Atmosphere_Create( Atm,          N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
    CALL CRTM_Atmosphere_Create( Atm_TL,       N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
    CALL CRTM_Atmosphere_Create( Atmosphere_K, N_LAYERS, N_ABSORBERS, N_CLOUDS, N_AEROSOLS )
    CALL CRTM_RTSolution_Create( RTSolution,    N_LAYERS )
    CALL CRTM_RTSolution_Create( RTSolution_K,  N_LAYERS )
    CALL CRTM_RTSolution_Create( RTSolution_TL, N_LAYERS )
    CALL CRTM_RTSolution_Create( RTS_p,         N_LAYERS )
    CALL CRTM_RTSolution_Create( RTS_m,         N_LAYERS )
    CALL Load_Atm_Data()
  END SUBROUTINE Setup

  SUBROUTINE Teardown()
    Error_Status = CRTM_Destroy( ChannelInfo )
    IF ( Error_Status /= SUCCESS ) THEN
      CALL Display_Message( PROGRAM_NAME, 'Error destroying CRTM', FAILURE ); STOP 1
    END IF
    CALL CRTM_Atmosphere_Destroy( Atm )
    CALL CRTM_Atmosphere_Destroy( Atm_TL )
    CALL CRTM_Atmosphere_Destroy( Atmosphere_K )
    DEALLOCATE( RTSolution, RTSolution_K, RTSolution_TL, Atmosphere_K, Surface_K, RTS_p, RTS_m )
  END SUBROUTINE Teardown

  ! Every surface input set explicitly: 100% sea water.
  SUBROUTINE Set_Scene( ts, ws, izen )
    REAL(fp), INTENT(IN) :: ts, ws
    INTEGER,  INTENT(IN) :: izen
    INTEGER :: mm
    DO mm = 1, N_PROFILES
      Sfc(mm)%Water_Coverage    = 1.0_fp
      Sfc(mm)%Land_Coverage     = 0.0_fp
      Sfc(mm)%Snow_Coverage     = 0.0_fp
      Sfc(mm)%Ice_Coverage      = 0.0_fp
      Sfc(mm)%Water_Type        = 1          ! SEA_WATER
      Sfc(mm)%Water_Temperature = ts
      Sfc(mm)%Wind_Speed        = ws
      Sfc(mm)%Wind_Direction    = 0.0_fp
      Sfc(mm)%Salinity          = SALINITY0
    END DO
    CALL CRTM_Geometry_SetValue( Geometry, Sensor_Zenith_Angle=ZEN(izen), Sensor_Scan_Angle=SCAN(izen), &
                                 Source_Zenith_Angle=SOURCE_ZENITH )
  END SUBROUTINE Set_Scene

  SUBROUTINE Run_Forward( RTS, label )
    TYPE(CRTM_RTSolution_type), INTENT(IN OUT) :: RTS(:,:)
    CHARACTER(*),               INTENT(IN)     :: label
    INTEGER :: stat
    stat = CRTM_Forward( Atm, Sfc, Geometry, ChannelInfo, RTS )
    IF ( stat /= SUCCESS ) THEN
      CALL Display_Message( PROGRAM_NAME, 'Error in CRTM Forward ('//label//')', FAILURE ); STOP 1
    END IF
  END SUBROUTINE Run_Forward

  ! Largest finite-difference d(emissivity)/d(Water_Temperature) over the case grid.
  SUBROUTINE Emissivity_Temperature_Dependence( max_dedt )
    REAL(fp), INTENT(OUT) :: max_dedt
    INTEGER :: it, iz
    max_dedt = ZERO
    DO iz = 1, N_ZEN
      DO it = 1, N_SST
        CALL Set_Scene( SST(it) + DTS, WIND(1), iz ); CALL Run_Forward( RTS_p, 'e Ts+' )
        CALL Set_Scene( SST(it) - DTS, WIND(1), iz ); CALL Run_Forward( RTS_m, 'e Ts-' )
        max_dedt = MAX( max_dedt, &
                        MAXVAL(ABS(RTS_p%Surface_Emissivity - RTS_m%Surface_Emissivity))/(2.0_fp*DTS) )
      END DO
    END DO
  END SUBROUTINE Emissivity_Temperature_Dependence

  SUBROUTINE Jacobian_Checks()
    INTEGER :: it, iw, iz

    worst_ts = ZERO; worst_ws = ZERO; worst_tl = ZERO; worst_ts_rel = ZERO
    WRITE(*,'(/5x,a)') 'In-range cases. Per case: largest |K - FD| over channels and profiles.'
    WRITE(*,'(5x,a)')  '   SST    wind   zen   max|dTs err|  max|e scale|  max|dWs err|  max|dWs|      max|TL-K|'
    DO iz = 1, N_ZEN
      DO iw = 1, N_WIND
        DO it = 1, N_SST
          CALL Case_Jacobians( SST(it), WIND(iw), iz, .TRUE. )
        END DO
      END DO
    END DO
    WRITE(*,'(/5x,"worst |K - FD| dTb/dTs: ",es10.3," K/K (",es9.2," of the emissivity scale there)")') &
      worst_ts, worst_ts_rel
    WRITE(*,'(5x,"worst |K - FD| dTb/dWs: ",es10.3," K/(m/s);  worst |TL - K|: ",es10.3," K/K")') worst_ws, worst_tl
  END SUBROUTINE Jacobian_Checks

  ! Out-of-range inputs. The forward clamps the out-of-range input to the
  ! table edge, so its finite difference is zero and so must be its Jacobian,
  ! while the in-range input keeps its full Jacobian.
  SUBROUTINE Edge_Probes()
    WRITE(*,'(/5x,a)') 'Out-of-range cases. Same columns.'
    WRITE(*,'(5x,a)')  '   SST    wind   zen   max|dTs err|  max|e scale|  max|dWs err|  max|dWs|      max|TL-K|'
    CALL Case_Jacobians( 310.0_fp, WIND(2), 2, .TRUE. )   ! SST above the table, wind in range
    CALL Case_Jacobians( 267.0_fp, WIND(2), 2, .TRUE. )   ! SST below the table, wind in range
    CALL Case_Jacobians( SST(2),  25.0_fp, 2, .TRUE. )   ! wind above the table, SST in range
    CALL Case_Jacobians( 310.0_fp, 25.0_fp, 2, .TRUE. )   ! both out of range
  END SUBROUTINE Edge_Probes

  SUBROUTINE Case_Jacobians( ts, ws, izen, enforce )
      REAL(fp), INTENT(IN) :: ts, ws
      INTEGER,  INTENT(IN) :: izen
      LOGICAL,  INTENT(IN) :: enforce
      INTEGER  :: l, m, stat
      REAL(fp) :: k_ts, k_ws, fd_ts, fd_ws, dedt, term, tl_ts, tol
      REAL(fp) :: c_ts, c_term, c_ws, c_wsmag, c_tl
      REAL(fp), ALLOCATABLE :: fdts(:,:), fdws(:,:), de(:,:)

      ALLOCATE( fdts(n_Channels,N_PROFILES), fdws(n_Channels,N_PROFILES), de(n_Channels,N_PROFILES) )

      ! Finite differences
      CALL Set_Scene( ts + DTS, ws, izen ); CALL Run_Forward( RTS_p, 'Ts+' )
      CALL Set_Scene( ts - DTS, ws, izen ); CALL Run_Forward( RTS_m, 'Ts-' )
      fdts = (RTS_p%Brightness_Temperature - RTS_m%Brightness_Temperature)/(2.0_fp*DTS)
      de   = (RTS_p%Surface_Emissivity     - RTS_m%Surface_Emissivity    )/(2.0_fp*DTS)
      CALL Set_Scene( ts, ws + DWS, izen ); CALL Run_Forward( RTS_p, 'Ws+' )
      CALL Set_Scene( ts, ws - DWS, izen ); CALL Run_Forward( RTS_m, 'Ws-' )
      fdws = (RTS_p%Brightness_Temperature - RTS_m%Brightness_Temperature)/(2.0_fp*DWS)

      ! K-matrix
      CALL Set_Scene( ts, ws, izen )
      CALL CRTM_Atmosphere_Zero( Atmosphere_K )
      CALL CRTM_Surface_Zero( Surface_K )
      RTSolution_K%Radiance = ZERO
      RTSolution_K%Brightness_Temperature = ONE
      stat = CRTM_K_Matrix( Atm, Sfc, RTSolution_K, Geometry, ChannelInfo, &
                            Atmosphere_K, Surface_K, RTSolution )
      IF ( stat /= SUCCESS ) THEN
        CALL Display_Message( PROGRAM_NAME, 'Error in CRTM K_Matrix', FAILURE ); STOP 1
      END IF

      ! Tangent-linear, unit Water_Temperature perturbation
      CALL CRTM_Atmosphere_Zero( Atm_TL )
      CALL CRTM_Surface_Zero( Sfc_TL )
      Sfc_TL%Water_Temperature = ONE
      stat = CRTM_Tangent_Linear( Atm, Sfc, Atm_TL, Sfc_TL, Geometry, ChannelInfo, &
                                  RTS_p, RTSolution_TL )
      IF ( stat /= SUCCESS ) THEN
        CALL Display_Message( PROGRAM_NAME, 'Error in CRTM Tangent_Linear', FAILURE ); STOP 1
      END IF

      c_ts = ZERO; c_term = ZERO; c_ws = ZERO; c_wsmag = ZERO; c_tl = ZERO
      DO m = 1, N_PROFILES
        DO l = 1, n_Channels
          k_ts  = Surface_K(l,m)%Water_Temperature
          k_ws  = Surface_K(l,m)%Wind_Speed
          fd_ts = fdts(l,m)
          fd_ws = fdws(l,m)
          dedt  = de(l,m)
          term  = RTSolution_K(l,m)%Surface_Emissivity * dedt   ! emissivity scale: dTb/de * de/dTs
          tl_ts = RTSolution_TL(l,m)%Brightness_Temperature
          c_ts    = MAX(c_ts,    ABS(k_ts - fd_ts))
          c_term  = MAX(c_term,  ABS(term))
          c_ws    = MAX(c_ws,    ABS(k_ws - fd_ws))
          c_wsmag = MAX(c_wsmag, ABS(fd_ws))
          c_tl    = MAX(c_tl,    ABS(tl_ts - k_ts))
          IF ( .NOT. enforce ) CYCLE
          IF ( ABS(term)  > TERM_ACTIVE ) n_term_active = n_term_active + 1
          IF ( ABS(fd_ws) > WIND_ACTIVE ) n_wind_active = n_wind_active + 1
          ! Water temperature: tolerance scaled by the emissivity scale
          tol = TOL_ABS + TOL_FRAC_TERM*ABS(term)
          IF ( ABS(k_ts - fd_ts) > worst_ts ) THEN
            worst_ts = ABS(k_ts - fd_ts)
            worst_ts_rel = ZERO
            IF ( ABS(term) > ZERO ) worst_ts_rel = worst_ts/ABS(term)
          END IF
          IF ( ABS(k_ts - fd_ts) > tol ) &
            CALL Report( 'dTb/dWater_Temperature', ts, ws, izen, m, l, k_ts, fd_ts, tol )
          ! Wind speed
          tol = TOL_ABS + TOL_FRAC_WIND*ABS(fd_ws)
          worst_ws = MAX(worst_ws, ABS(k_ws - fd_ws))
          IF ( ABS(k_ws - fd_ws) > tol ) &
            CALL Report( 'dTb/dWind_Speed', ts, ws, izen, m, l, k_ws, fd_ws, tol )
          ! Tangent-linear against K-matrix
          tol = TOL_TL*MAX(ONE, ABS(k_ts))
          worst_tl = MAX(worst_tl, ABS(tl_ts - k_ts))
          IF ( ABS(tl_ts - k_ts) > tol ) &
            CALL Report( 'TL vs K dTb/dWater_Temperature', ts, ws, izen, m, l, tl_ts, k_ts, tol )
        END DO
      END DO
      WRITE(*,'(5x,f7.2,f7.2,f6.1,5(2x,es12.4))') ts, ws, ZEN(izen), c_ts, c_term, c_ws, c_wsmag, c_tl
      DEALLOCATE( fdts, fdws, de )
  END SUBROUTINE Case_Jacobians

  SUBROUTINE Report( name, ts, ws, izen, m, l, a, b, tol )
    CHARACTER(*), INTENT(IN) :: name
    REAL(fp),     INTENT(IN) :: ts, ws, a, b, tol
    INTEGER,      INTENT(IN) :: izen, m, l
    WRITE(Message,'(a," mismatch: SST=",f7.2," wind=",f6.2," zen=",f5.1," profile ",i0," channel ",i0,&
          &": ",es13.5," vs ",es13.5," |diff|=",es10.3," tol=",es10.3)') &
          TRIM(name), ts, ws, ZEN(izen), m, RTSolution(l,m)%Sensor_Channel, a, b, ABS(a-b), tol
    CALL Display_Message( PROGRAM_NAME, TRIM(Message), FAILURE )
    failed = .TRUE.
  END SUBROUTINE Report

  ! Outside the 270 to 306 K table range the emissivity equals the edge value.
  SUBROUTINE Clamp_Check()
    REAL(fp), PARAMETER :: T_LO = 270.0_fp, T_HI = 306.0_fp
    REAL(fp) :: d_lo, d_hi
    CALL Set_Scene( T_LO,          WIND(2), 2 ); CALL Run_Forward( RTS_p, 'edge lo' )
    CALL Set_Scene( T_LO - 3.0_fp, WIND(2), 2 ); CALL Run_Forward( RTS_m, 'below' )
    d_lo = MAXVAL(ABS(RTS_p%Surface_Emissivity - RTS_m%Surface_Emissivity))
    CALL Set_Scene( T_HI,          WIND(2), 2 ); CALL Run_Forward( RTS_p, 'edge hi' )
    CALL Set_Scene( T_HI + 4.0_fp, WIND(2), 2 ); CALL Run_Forward( RTS_m, 'above' )
    d_hi = MAXVAL(ABS(RTS_p%Surface_Emissivity - RTS_m%Surface_Emissivity))
    WRITE(*,'(/5x,"clamp: max emissivity difference from the table edge, below 270 K ",es10.3,&
          &", above 306 K ",es10.3)') d_lo, d_hi
    IF ( d_lo > DEDT_ZERO .OR. d_hi > DEDT_ZERO ) THEN
      CALL Display_Message( PROGRAM_NAME, 'Emissivity outside the table range differs from the edge value', FAILURE )
      failed = .TRUE.
    END IF
  END SUBROUTINE Clamp_Check

  INCLUDE 'Load_Atm_Data.inc'

END PROGRAM test_Nalli2_IRwater_Jacobian
