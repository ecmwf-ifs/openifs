! (C) Copyright 1989- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction
! 
! (C) Copyright 1989- Meteo-France.
! 

SUBROUTINE COMPUTE_ASTRONOMY(YDMODEL, KSTEP, PTSTEP)

!========================================================================================
! Astronomical computations (used for solar eclipses).
! 
! Method:
!   Sun's position is calculated using VSOP87D solutions of Bretagnon & Francou (1988).
!   Moon's position is computed using ELP-MPP02 solutions of Chapront & Francou (2003).
!   Ancillary astronomical quantities are based on Jean Meeus 1998 (Astronomical 
!   Algorithms).
!   These include corrections for: 
!      - nutation and aberration,
!      - the difference between Dynamical Time and Universal Time,
!      - Earth's flattening (in SOLAR_ECLIPSE routine).
!
! Accuracy:
!   Angular accuracy for the relative positions of the Moon and Sun is better than
!   one arc-second and a few seconds for times (w.r.t. NASA's full ephemeris). 
!   For eclipses, this translates into an error in umbra's location that is below
!   a few kilometres (based on a comparison against NASA's predictions for all 
!   total eclipses of the period 1900-2100). For sun elevations < 10 degrees (i.e., 
!   when the umbra is very elongated), location error can increase to a few tens of 
!   kilometres (however, the meteorological impact of the eclipse is expected to be 
!   very small in such conditions).
!
! Author:  
!   Philippe Lopez, ECMWF, May 2024.
!
!========================================================================================

USE PARKIND1,   ONLY : JPIM, JPRB, JPRD
USE YOMHOOK,    ONLY : LHOOK, DR_HOOK, JPHOOK
USE TYPE_MODEL, ONLY : MODEL
USE YOMCST,     ONLY : YDCST=>YRCST
USE YOMRIP0,    ONLY : NINDAT, NSSSSS
USE YOMLUN,     ONLY : NULOUT
USE YOMASTRO,   ONLY : NVSOP87_PARAM
   
IMPLICIT NONE

TYPE(MODEL),        INTENT(INOUT) :: YDMODEL
INTEGER(KIND=JPIM), INTENT(IN)    :: KSTEP
REAL(KIND=JPRB),    INTENT(IN)    :: PTSTEP

!-------------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: I, J, IK, IZT, ITIME, IYEAR

REAL(KIND=JPRD) :: ZPI180, Z180PI, Z2PI, ZREARTH_KM, ZASTRO_UNIT
REAL(KIND=JPRD) :: ZJULD_REF, ZJULD_NOW
REAL(KIND=JPRD) :: ZT, ZT2, ZT3, ZT4, ZTAU, ZDT_UT2TD, ZT_UT
REAL(KIND=JPRD) :: ZSUM_J, ZSUM_ALL
REAL(KIND=JPRD) :: ZWS, ZMS, ZLS, ZOBLEC, ZD_ES
REAL(KIND=JPRD) :: ZLONS, ZLATS, ZGMST, ZGAST
REAL(KIND=JPRD) :: ZRA_S, ZDECL_S, ZLAT_SE, ZLON_SE
REAL(KIND=JPRD) :: ZCORR_LON_NUTATION, ZCORR_OBLEC_NUTATION
REAL(KIND=JPRD) :: ZWM, ZMM, ZLM
REAL(KIND=JPRD) :: ZLONM, ZLATM, ZD_EM
REAL(KIND=JPRD) :: ZRA_M, ZDECL_M
REAL(KIND=JPRD) :: ZLAT_ME, ZLON_ME

LOGICAL :: LLPRINT, LLINIT

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

! ==================================================================================
! Date functions (copied from the IFS; including Julian day computation).
! -----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: NDD, NMM, NCCAA, NZZAA, NZZMM
INTEGER(KIND=JPIM) :: KGRDAT, KAAAA, KMM, KDD
REAL(KIND=JPRD) :: RJUDAT

NDD  (KGRDAT) = MOD(KGRDAT,100)
NMM  (KGRDAT) = MOD((KGRDAT - NDD(KGRDAT))/100,100)
NCCAA(KGRDAT) = KGRDAT/10000

NZZAA(KAAAA,KMM) = KAAAA - ( (1-SIGN(1,KMM-3))/2 )
NZZMM(KMM) = KMM + 6 * (1 - SIGN(1, KMM - 3))
RJUDAT(KAAAA,KMM,KDD) = 1720994.5_JPRD + REAL(2 &
  & - NZZAA(KAAAA,KMM)/100 + (NZZAA(KAAAA,KMM)/100)/4 &
  & + INT(365.25 * REAL(NZZAA(KAAAA,KMM), KIND=JPRD)) &
  & + INT(30.601 * REAL(NZZMM(KMM) + 1, KIND=JPRD)) + KDD, KIND=JPRD)

! ==================================================================================
! Functions for angles.

REAL(KIND=JPRD) :: X, BANG, BANG2

! Define function which ensures input angle [deg] lies in [0,360[ interval.
BANG(X) = X - FLOOR(X / 360._JPRD) * 360._JPRD

! Define function which ensures input angle [deg] lies in [-180,180[ interval.
BANG2(X) = X - FLOOR((X + 180._JPRD) / 360._JPRD) * 360._JPRD

!####################################################################################

IF (LHOOK) CALL DR_HOOK('COMPUTE_ASTRONOMY',0,ZHOOK_HANDLE)
ASSOCIATE(RPI=>YDCST%RPI, RDAY=>YDCST%RDAY, RA=>YDCST%RA, &
        & YDASTRO=>YDMODEL%YRML_PHY_RAD%YRASTRO, YDDYNA=>YDMODEL%YRML_DYN%YRDYNA)

ASSOCIATE(RA_VSOP87=>YDASTRO%RA_VSOP87, RB_VSOP87=>YDASTRO%RB_VSOP87, &
        & RC_VSOP87=>YDASTRO%RC_VSOP87, NVALS_VSOP87=>YDASTRO%NVALS_VSOP87, &
        & LVSOP87_PARAM=>YDASTRO%LVSOP87_PARAM, SCALING_VSOP87=>YDASTRO%SCALING_VSOP87)
  
LLPRINT = (KSTEP == 0)
LLINIT = (KSTEP == 0)

! Constants.
ZPI180 = RPI / 180._JPRD
Z180PI = 1.0_JPRD / ZPI180
Z2PI = 2.0_JPRD * RPI
ZREARTH_KM = RA * 0.001_JPRD
ZASTRO_UNIT = 149597870.7_JPRD

IF (LLINIT) THEN
  ! The following only needs to be done at the first time step of the forecast.
  ! Read VSOP87D coefficients from file.
  CALL YDASTRO%READ_VSOP87('D')
  ! Initialize ELP-MPP02 constants.
  CALL YDASTRO%INIT_ELPMPP02()
  ! Read ELP-MPP02 coefficients from files.
  CALL YDASTRO%READ_ELPMPP02(30)
ENDIF

! Time-step length (seconds).
ITIME = NINT(PTSTEP)

IF (YDDYNA%LTWOTL) THEN
  ! In the two-level timestepping scheme, astronomical quantities
  ! should be computed at a time half-way between the current and
  ! future timestep, hence the 0.5 here.  IZT is the number of seconds
  ! since the start of the forecast.
  IZT = NINT(PTSTEP * (REAL(KSTEP,JPRD) + 0.5_JPRD))
ELSE
  IZT = ITIME * KSTEP
ENDIF

IYEAR = NCCAA(NINDAT)

! Number of days from reference date 1 Jan 2000 at 12:00 UTC (Julian day = 2451545.0).
ZJULD_REF = RJUDAT(2000, 1, 1) + 43200._JPRD / RDAY
ZJULD_NOW = RJUDAT(IYEAR, NMM(NINDAT), NDD(NINDAT)) + REAL(IZT + NSSSSS, JPRD) / RDAY

! Compute correction from Universal Time (UT) to Dynamical Time (TD) [seconds].
CALL CALC_UT2DT(IYEAR, ZJULD_NOW, ZDT_UT2TD)

! Universal Time difference from reference date [centuries].
ZT_UT = (ZJULD_NOW - ZJULD_REF) / 36525._JPRD

! Dynamical Time difference from reference date [centuries].
! This is the crucial term used in the computations of all orbital parameters.
! Note: The UT to TD correction (converted to days) is included.
ZT = (ZJULD_NOW + ZDT_UT2TD / 86400._JPRD - ZJULD_REF) / 36525._JPRD

ZT2 = ZT * ZT
ZT3 = ZT * ZT2
ZT4 = ZT2 * ZT2

! Sun-related computations.
! -------------------------
! Sun's orbital parameters.
! Note: Because Earth is used as a reference here, 180 degrees have been added to the 
!       usual longitude of the perihelion given in the literature.
! Longitude of perihelion [deg].
ZWS = 282.937348_JPRD + 1.7195366_JPRD * ZT + 4.5688E-4_JPRD * ZT2 - 1.8E-8_JPRD  * ZT3
! Sun's mean anomaly [deg].
ZMS = 357.5291092_JPRD + 35999.0502909_JPRD * ZT - 1.536E-4_JPRD * ZT2 + ZT3 / 24490000._JPRD
! Obliquity of the ecliptic [deg].
ZOBLEC = 23.43929111_JPRD - 0.013004166_JPRD * ZT - 1.63889E-7_JPRD * ZT2 + 5.036111E-7_JPRD * ZT3
! Sun's mean longitude [deg].
ZLS = ZWS + ZMS

! Calculate Sun's ecliptic longitude [deg] and distance to Earth (using the subset of 
! VSOP87 A,B,C coefficients listed in Annex III of Meeus 1998).
! Convert time difference to reference from centuries to millenia.
ZTAU = ZT * 0.1_JPRD
! Sum up all VSOP87 contributions for the selected variables.
DO IK = 1, NVSOP87_PARAM   ! Loop over variables (L, B or R).
  IF (LVSOP87_PARAM(IK)) THEN
    ZSUM_ALL = 0.0_JPRD
    DO J = 1, 6
      ZSUM_J = 0.0_JPRD
      DO I = 1, NVALS_VSOP87(J,IK)
        ZSUM_J = ZSUM_J + RA_VSOP87(I,J,IK) * COS(RB_VSOP87(I,J,IK) + RC_VSOP87(I,J,IK) * ZTAU)
      ENDDO
      ZSUM_ALL = ZSUM_ALL + ZSUM_J * ZTAU**(J-1)
    ENDDO
    ! Scale to units of degrees or kilometres.
    ZSUM_ALL = ZSUM_ALL * SCALING_VSOP87(IK)
    IF (IK == 1) THEN
      ! Sun's ecliptic longitude [deg].
      ZLONS = ZSUM_ALL + 180._JPRD
    ELSEIF (IK == 2) THEN
      ! Sun's ecliptic latitude [deg].
      ZLATS = -ZSUM_ALL
    ELSEIF (IK == 3) THEN
      ! Earth-Sun distance [km].
      ZD_ES = ZSUM_ALL
    ENDIF
  ENDIF
ENDDO

! Make sure all angles are in the suitable range and convert them into radians.
ZWS    = BANG(ZWS)    * ZPI180
ZMS    = BANG(ZMS)    * ZPI180
ZLS    = BANG(ZLS)    * ZPI180
ZLONS  = BANG(ZLONS)  * ZPI180
ZLATS  = BANG2(ZLATS) * ZPI180
ZOBLEC = BANG(ZOBLEC) * ZPI180

IF (LLPRINT) THEN
  WRITE(NULOUT,*) ''
  WRITE(NULOUT,*) 'Julian day on 1 Jan 2000 at 12:00 UTC =', ZJULD_REF
  WRITE(NULOUT,*) 'Julian day on ', NINDAT, ' at ', NSSSSS, ' =', ZJULD_NOW
  WRITE(NULOUT,*) 'Time difference from 1 Jan 2000 at 12:00 UTC [centuries] =', ZT
  WRITE(NULOUT,*) 'Universal Time to Dynamical Time correction [s] =', ZDT_UT2TD
  WRITE(NULOUT,*) ''
  WRITE(NULOUT,*) 'Sun longitude of perihelion [deg] =', ZWS * Z180PI
  WRITE(NULOUT,*) 'Sun mean anomaly [deg] =', ZMS * Z180PI
  WRITE(NULOUT,*) 'Sun mean longitude [deg] =', ZLS * Z180PI
  WRITE(NULOUT,*) 'Sun ecliptic longitude [deg] =', ZLONS * Z180PI
  WRITE(NULOUT,*) 'Sun ecliptic latitude  [deg] =', ZLATS * Z180PI
  WRITE(NULOUT,*) 'Sun-Earth distance [km] =', ZD_ES
  WRITE(NULOUT,*) ''
ENDIF

! Moon-related computations (from Jean Meeus 1991).
! -------------------------------------------------
! Moon's orbital parameters.
! Longitude of ascending node [deg].
ZWM = 125.04452_JPRD - 1934.136261_JPRD * ZT + 2.0708e-3_JPRD * ZT2 + ZT3 / 450000._JPRD
! Mean anomaly [deg].
ZMM = 134.9633964_JPRD + 477198.8675055_JPRD * ZT + 8.7414e-3_JPRD * ZT2 + ZT3 / 69699._JPRD - ZT4 / 14712000._JPRD
! Mean longitude [deg].
ZLM = 218.3164477_JPRD + 481267.88123421_JPRD * ZT - 1.5786e-3_JPRD * ZT2 + ZT3 / 538841._JPRD - ZT4 / 65194000._JPRD

! Make sure all angles are between 0 and 360 degrees and convert them into radians.
ZWM = BANG(ZWM) * ZPI180
ZMM = BANG(ZMM) * ZPI180
ZLM = BANG(ZLM) * ZPI180

! Calculate corrections for nutation.
! In longitude [rad].
ZCORR_LON_NUTATION = (-17.20_JPRD * SIN(ZWM) - 1.32_JPRD * SIN(2.0_JPRD * ZLS) &
                 & -  0.23_JPRD * SIN(2.0_JPRD * ZLM) + 0.21_JPRD * SIN(2.0_JPRD * ZWM)) / 3600._JPRD * ZPI180
! In obliquity [rad].
ZCORR_OBLEC_NUTATION = (9.20_JPRD * COS(ZWM) + 0.57_JPRD * COS(2.0_JPRD * ZLS) &
                   & +  0.10_JPRD * COS(2.0_JPRD * ZLM) - 0.09_JPRD * COS(2.0_JPRD * ZWM)) / 3600._JPRD * ZPI180
! Apply correction to obliquity.
ZOBLEC = ZOBLEC + ZCORR_OBLEC_NUTATION

! Compute Sun's apparent ecliptic longitude by correcting for nutation and aberration [rad].
ZLONS = ZLONS + ZCORR_LON_NUTATION - 20.4898_JPRD / 3600._JPRD * ZPI180 * ZASTRO_UNIT / ZD_ES

! Greenwich Mean Sidereal Time [rad].
ZGMST = 280.46061837_JPRD + 360.98564736629_JPRD * (ZJULD_NOW - ZJULD_REF) &
    & + 3.87933e-4_JPRD * ZT_UT**2 - ZT_UT**3 / 38710000._JPRD
ZGMST = ZGMST * ZPI180
! Add correction for nutation to get Greenwich Apparent Sidereal Time [rad].
ZGAST = ZGMST + ZCORR_LON_NUTATION * COS(ZCORR_OBLEC_NUTATION)

! Sun's right ascension and declination [rad].
ZRA_S   = ATAN2(SIN(ZLONS) * COS(ZOBLEC) - TAN(ZLATS) * SIN(ZOBLEC), COS(ZLONS))
ZDECL_S = ASIN(SIN(ZLATS) * COS(ZOBLEC) + COS(ZLATS) * SIN(ZOBLEC) * SIN(ZLONS))

! Longitude and latitude of sub-solar point on Earth [rad].
ZLAT_SE = ZDECL_S
ZLON_SE = ZRA_S - ZGAST

! Moon's ecliptic geocentric longitude and latitude [rad] and distance to Earth [km]
! using ELP-MPP02 solutions (from Chapront and Francou 2003).
CALL YDASTRO%EVAL_ELPMPP02(ZT)

ZLONM = YDASTRO%LBR(1)
ZLATM = YDASTRO%LBR(2)
ZD_EM = YDASTRO%LBR(3)

! Correct Moon's longitude for nutation [rad].
ZLONM = ZLONM + ZCORR_LON_NUTATION

! Moon's right ascension and declination [rad].
ZRA_M   = ATAN2(SIN(ZLONM) * COS(ZOBLEC) - TAN(ZLATM) * SIN(ZOBLEC), COS(ZLONM))
ZDECL_M = ASIN(SIN(ZLATM) * COS(ZOBLEC) + COS(ZLATM) * SIN(ZOBLEC) * SIN(ZLONM))

! Longitude and latitude of sub-lunar point on Earth [rad].
ZLAT_ME = ZDECL_M
ZLON_ME = ZRA_M - ZGAST

IF (LLPRINT) THEN
  WRITE(NULOUT,*) 'Longitude correction due to nutation [deg] =', BANG2(ZCORR_LON_NUTATION * Z180PI)
  WRITE(NULOUT,*) 'Obliquity correction due to nutation [deg] =', BANG2(ZCORR_OBLEC_NUTATION * Z180PI)
  WRITE(NULOUT,*) 'Moon longitude of ascending node [deg] =', BANG(ZWM * Z180PI)
  WRITE(NULOUT,*) 'Moon mean anomaly [deg] =', ZMM * Z180PI
  WRITE(NULOUT,*) 'Moon mean longitude [deg] =', BANG(ZLM* Z180PI)
  WRITE(NULOUT,*) 'Moon geocentric ecliptic longitude [deg] =', BANG(ZLONM * Z180PI)
  WRITE(NULOUT,*) 'Moon geocentric ecliptic latitude  [deg] =', ZLATM * Z180PI
  WRITE(NULOUT,*) 'Moon-Earth distance [km] =', ZD_EM
  WRITE(NULOUT,*) 'Sub-solar point geographic longitude [deg] =', BANG2(ZLON_SE * Z180PI)
  WRITE(NULOUT,*) 'Sub-solar point geographic latitude  [deg] =', BANG2(ZLAT_SE * Z180PI)
  WRITE(NULOUT,*) 'Sub-lunar point geographic longitude [deg] =', BANG2(ZLON_ME * Z180PI)
  WRITE(NULOUT,*) 'Sub-lunar point geographic latitude  [deg] =', BANG2(ZLAT_ME * Z180PI)
  WRITE(NULOUT,*) ''
ENDIF

! Store relevant astronomical parameters for external computations.
! Note: All angles are in radians and distances in km.
YDASTRO%LON_ME  = ZLON_ME
YDASTRO%LAT_ME  = ZLAT_ME
YDASTRO%LON_SE  = ZLON_SE
YDASTRO%LAT_SE  = ZLAT_SE
YDASTRO%DIST_EM = ZD_EM
YDASTRO%DIST_ES = ZD_ES
YDASTRO%RSUN_MEAN  = 695700._JPRD ! Sun's mean radius  [km].
YDASTRO%RMOON_MEAN = 1737.4_JPRD  ! Moon's mean radius [km].

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('COMPUTE_ASTRONOMY',1,ZHOOK_HANDLE)

!=======
CONTAINS
!=======

!=============================================================

SUBROUTINE CALC_UT2DT(KYEAR, PJULDAY, PDT_UT2TD)

!================================================================================
! Compute the difference between Dynamical Time (TD) and Universal Time (UT) 
! for the input date.
!
! Method:
!   Formulas follow:
!      - Meeus 1998 (pp. 77-88) for years before 1985;
!      - Morrison and Stephenson 2004 for years after 1986
!        (see NASA website https://eclipse.gsfc.nasa.gov/SEcat5/deltatpoly.html).
!
! Warning: Time corrections before 1900 or after 3000 are not considered here.
!
! Input: 
!   KYEAR : Year.
!   PJULD : Julian date [days].
!
! Output:
!   PDT_UT2TD : Difference Delta_T between TD and UT [s] (TD = UT + Delta_T).
!
! Author: Philippe Lopez, ECMWF, June 2024.
!
!=================================================================================

USE YOMHOOK, ONLY : LHOOK, DR_HOOK, JPHOOK

INTEGER(KIND=JPIM), INTENT(IN)  :: KYEAR
REAL(KIND=JPRD),    INTENT(IN)  :: PJULDAY
REAL(KIND=JPRD),    INTENT(OUT) :: PDT_UT2TD

REAL(KIND=JPRD) :: ZYEAR, ZJULD_REF_1900, ZTHETA, ZT

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('COMPUTE_ASTRONOMY:CALC_UT2DT',0,ZHOOK_HANDLE)

ZYEAR = REAL(KYEAR, JPRD)

IF (KYEAR >= 1900 .AND. KYEAR <= 1985) THEN
  ZJULD_REF_1900 = RJUDAT(1900, 1, 1)
  ZTHETA = (PJULDAY - ZJULD_REF_1900) / 36525._JPRD
  PDT_UT2TD = -2.44_JPRD + 87.24_JPRD * ZTHETA + 815.20_JPRD * ZTHETA**2 - 2637.80_JPRD * ZTHETA**3 &
          & -  18756.33_JPRD * ZTHETA**4 + 124906.15_JPRD * ZTHETA**5 - 303191.19_JPRD * ZTHETA**6 &
          & + 372919.88_JPRD * ZTHETA**7 - 232424.66_JPRD * ZTHETA**8 + 58353.42_JPRD * ZTHETA**9
ELSEIF (KYEAR >= 1986 .AND. KYEAR <= 2004) THEN
  ZT = ZYEAR - 2000._JPRD
  PDT_UT2TD = 63.86_JPRD + 0.3345_JPRD * ZT - 0.060374_JPRD * ZT**2 + 0.0017275_JPRD * ZT**3 &
          & + 0.000651814_JPRD * ZT**4 + 0.00002373599_JPRD * ZT**5
ELSEIF (KYEAR >= 2005 .AND. KYEAR <= 2049) THEN
  ZT = ZYEAR - 2000._JPRD
  PDT_UT2TD = 62.92_JPRD + 0.32217_JPRD * ZT + 0.005589_JPRD * ZT**2
ELSEIF (KYEAR >= 2050 .AND. KYEAR <= 3000) THEN
  PDT_UT2TD = -20._JPRD + 32._JPRD * ((ZYEAR - 1820._JPRD) / 100._JPRD)**2 &
          & - MAX(0.5628_JPRD * (2150._JPRD - ZYEAR), 0.0_JPRD)
ENDIF

IF (LHOOK) CALL DR_HOOK('COMPUTE_ASTRONOMY:CALC_UT2DT',1,ZHOOK_HANDLE)

END SUBROUTINE CALC_UT2DT

!================================================================================

END SUBROUTINE COMPUTE_ASTRONOMY
