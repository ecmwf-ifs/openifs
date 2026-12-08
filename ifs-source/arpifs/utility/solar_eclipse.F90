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

SUBROUTINE SOLAR_ECLIPSE(YDASTRO, KIDIA, KFDIA, KLON, PLON, PLAT, PECLIPSE_FRAC)

!=============================================================================================
! Calculate occurrence of solar eclipse at input locations on Earth.
!
! Inputs:
!    YDASTRO : Structure containing some astronomical information. 
!    KIDIA   : Index of first grid point. 
!    KFDIA   : Index of last grid point. 
!    KLON    : Number of grid points. 
!    PLON    : Longitudes on Earth [rad]. 
!    PLAT    : Latitudes on Earth  [rad]. 
! 
! Output:
!    PECLIPSE_FRAC : Fraction of Sun eclipsed by Moon (between 0 and 1).
!
! Author: Philippe Lopez, April 2024 (Adapted from my simulator of solar eclipses on the Moon).
!
! Modifications:
!   Ph. Lopez, Jul 2024: Added eclipse fraction calculations for annular eclipses.
!
!================================================================================================

USE PARKIND1,   ONLY : JPIM, JPRB, JPRD
USE YOMHOOK,    ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMASTRO,   ONLY : TASTRO
USE YOMCST,     ONLY : RPI
USE YOMLUN,     ONLY : NULOUT
USE FUNC_ASTRO, ONLY : LONLAT_TO_XYZ

IMPLICIT NONE

!--------------------------------------------------------------------------------
! Input and output arguments.

TYPE(TASTRO),       INTENT(IN)  :: YDASTRO
INTEGER(KIND=JPIM), INTENT(IN)  :: KIDIA
INTEGER(KIND=JPIM), INTENT(IN)  :: KFDIA
INTEGER(KIND=JPIM), INTENT(IN)  :: KLON
REAL(KIND=JPRB),    INTENT(IN)  :: PLON(KLON)
REAL(KIND=JPRB),    INTENT(IN)  :: PLAT(KLON)
REAL(KIND=JPRB),    INTENT(OUT) :: PECLIPSE_FRAC(KLON)

!--------------------------------------------------------------------------------
! Local variables.

INTEGER(KIND=JPIM) :: JL

REAL(KIND=JPRD) :: ZPI180, Z180PI, ZPI2, ZREARTH_POL, ZFLAT_GRS80, ZECC_GRS80
REAL(KIND=JPRD) :: ZLON_ME, ZLAT_ME, ZLON_SE, ZLAT_SE, ZDIST_EM, ZDIST_ES
REAL(KIND=JPRD) :: ZX_EM, ZY_EM, ZZ_EM, ZX_ES, ZY_ES, ZZ_ES
REAL(KIND=JPRD) :: ZX_PM, ZY_PM, ZZ_PM, ZX_PS, ZY_PS, ZZ_PS
REAL(KIND=JPRD) :: ZDOT_PROD, ZDIST_PS, ZDIST_PM
REAL(KIND=JPRD) :: ZTAU2, ZEPSILON_S2, ZEPSILON_M2
REAL(KIND=JPRD) :: ZSCAL_PROD

REAL(KIND=JPRD), DIMENSION(KLON) :: ZLAT_GEOC, ZLOND, ZR_GEOC, ZX_EP, ZY_EP, ZZ_EP
REAL(KIND=JPRD), DIMENSION(KLON) :: ZTAU, ZEPSILON_S, ZEPSILON_M

LOGICAL :: LLMOON_VISIBLE, LLPRINT

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!====================================================================================
! Functions for angles.

REAL(KIND=JPRD) :: X, BANG, BANG2

! Define function which ensures input angle [deg] lies in [0,360[ interval.
BANG(X) = X - FLOOR(X / 360._JPRD) * 360._JPRD

! Define function which ensures input angle [deg] lies in [-180,180[ interval.
BANG2(X) = X - FLOOR((X + 180._JPRD) / 360._JPRD) * 360._JPRD

!=====================================================================================

IF (LHOOK) CALL DR_HOOK('SOLAR_ECLIPSE',0,ZHOOK_HANDLE)

LLPRINT = .FALSE.

! Constants.
ZPI180 = RPI / 180._JPRD
Z180PI = 1.0_JPRD / ZPI180
ZPI2 = 0.5_JPRD * RPI

! Description of assumed Earth's ellipsoid (GRS80).
ZREARTH_POL = 6356.75231414_JPRD   ! Polar radius [km].
ZFLAT_GRS80 = 0.0033528107_JPRD    ! Flattening factor.
ZECC_GRS80 = 0.0818191910435_JPRD  ! Eccentricity.

! Initialization of solar eclipse fractions.
PECLIPSE_FRAC(KIDIA:KFDIA) = 0.0_JPRD

! Geographic coordinates of sub-lunar and sub-solar points [rad].
ZLON_ME  = YDASTRO%LON_ME
ZLAT_ME  = YDASTRO%LAT_ME
ZLON_SE  = YDASTRO%LON_SE
ZLAT_SE  = YDASTRO%LAT_SE
ZDIST_EM = YDASTRO%DIST_EM   ! Earth-Moon distance [km].
ZDIST_ES = YDASTRO%DIST_ES   ! Earth-Sun  distance [km].

! Geocentric cartesian coordinates of Earth-Moon vector [km].
CALL LONLAT_TO_XYZ(ZDIST_EM, ZLON_ME, ZLAT_ME, ZX_EM, ZY_EM, ZZ_EM)

! Geocentric cartesian coordinates of Earth-Sun vector [km].
CALL LONLAT_TO_XYZ(ZDIST_ES, ZLON_SE, ZLAT_SE, ZX_ES, ZY_ES, ZZ_ES)

! Geocentric cartesian coordinates of each location [km].
! First, correct latitude and radial distance for Earth's flattening, assuming GRS80 ellipsoid.
ZLOND(1:KLON) = 0.0_JPRD
DO JL = KIDIA, KFDIA
  ZLAT_GEOC(JL) = ATAN((1.0_JPRD - ZFLAT_GRS80)**2 * TAN(REAL(PLAT(JL),JPRD)))
  ! Avoid singularity at poles.
  IF (ABS(ZLAT_GEOC(JL)) < ZPI2) THEN
    ZR_GEOC(JL) = ZREARTH_POL / SQRT(1.0_JPRD - (ZECC_GRS80 * COS(ZLAT_GEOC(JL)))**2)
  ELSE
    ZR_GEOC(JL) = ZREARTH_POL
  ENDIF
  ZLOND(JL) = REAL(PLON(JL),JPRD)
ENDDO
CALL LONLAT_TO_XYZ(KIDIA, KFDIA, KLON, ZR_GEOC, ZLOND, ZLAT_GEOC, ZX_EP, ZY_EP, ZZ_EP)

IF (LLPRINT) THEN
  WRITE(NULOUT,'(A,2(1X,F9.4))')  "Sub-lunar point longitude & latitude [deg] = ", BANG2(ZLON_ME * Z180PI), BANG2(ZLAT_ME * Z180PI)
  WRITE(NULOUT,'(A,2(1X,F9.4))')  "Sub-solar point longitude & latitude [deg] = ", BANG2(ZLON_SE * Z180PI), BANG2(ZLAT_SE * Z180PI)
  WRITE(NULOUT,'(A,2(1X,F12.3))') "Moon's and Sun's mean radius [km]          = ", YDASTRO%RMOON_MEAN, YDASTRO%RSUN_MEAN
  WRITE(NULOUT,'(A,2(1X,F15.4))') "Earth-Moon & Earth-Sun distances [km]      = ", ZDIST_EM, ZDIST_ES
  WRITE(NULOUT,'(A,6(1X,F9.4))') "Min/Max grid-point longitude and latitude (on sphere & on ellipsoid) [deg] =", &
                                & MINVAL(PLON(KIDIA:KFDIA)) * Z180PI, MAXVAL(PLON(KIDIA:KFDIA)) * Z180PI, &
                                & MINVAL(PLAT(KIDIA:KFDIA)) * Z180PI, MAXVAL(PLAT(KIDIA:KFDIA)) * Z180PI, & 
                                & MINVAL(ZLAT_GEOC(KIDIA:KFDIA)) * Z180PI, MAXVAL(ZLAT_GEOC(KIDIA:KFDIA)) * Z180PI
ENDIF

DO JL = KIDIA, KFDIA

  ! Geocentric cartesian coordinates of target-location-to-Moon vector [km].
  ZX_PM = ZX_EM - ZX_EP(JL)
  ZY_PM = ZY_EM - ZY_EP(JL)
  ZZ_PM = ZZ_EM - ZZ_EP(JL)

  ! Geocentric cartesian coordinates of target-location-to-Sun vector [km].
  ZX_PS = ZX_ES - ZX_EP(JL)
  ZY_PS = ZY_ES - ZY_EP(JL)
  ZZ_PS = ZZ_ES - ZZ_EP(JL)

  ZDOT_PROD = ZX_PS * ZX_PM + ZY_PS * ZY_PM + ZZ_PS * ZZ_PM

  ! Distance to Sun from current location [km].
  ZDIST_PS = SQRT(ZX_PS * ZX_PS + ZY_PS * ZY_PS + ZZ_PS * ZZ_PS)

  ! Distance to Moon from current location [km].
  ZDIST_PM = SQRT(ZX_PM * ZX_PM + ZY_PM * ZY_PM + ZZ_PM * ZZ_PM)

  ! Angle between Sun and Moon directions as seen from current location [rad].
  ZTAU(JL) = ACOS(ZDOT_PROD / (ZDIST_PS * ZDIST_PM))

  ! Angular radius of Sun's disc as seen from current location [rad].
  ZEPSILON_S(JL) = ATAN(YDASTRO%RSUN_MEAN / ZDIST_PS)

  ! Angular radius of Moon's disc as seen from current location [rad].
  ZEPSILON_M(JL) = ATAN(YDASTRO%RMOON_MEAN / ZDIST_PM)

  ! Determine Moon's visibility at current location.
  ! ------------------------------------------------
  ! Cartesian coordinates of lunar sub-point on Earth [km].
  ZSCAL_PROD = ZX_EP(JL) * (ZX_EM - ZX_EP(JL)) + ZY_EP(JL) * (ZY_EM - ZY_EP(JL)) + ZZ_EP(JL) * (ZZ_EM - ZZ_EP(JL))
  ! Determine whether Moon is visible from the current location.
  LLMOON_VISIBLE = (ZSCAL_PROD > 0.0_JPRD)
          
  IF (LLMOON_VISIBLE) THEN
    ! Calculate eclipse fraction (0 = No eclipse; 1 = Total eclipse; Partial eclipse otherwise)
    ! at each grid point.

    IF (ZTAU(JL) <= (ZEPSILON_M(JL) - ZEPSILON_S(JL))) THEN  
      ! Grid point experiences a total solar eclipse (i.e., inside umbral cone).
      PECLIPSE_FRAC(JL) = 1.0_JPRD

    ELSEIF (ZTAU(JL) > ABS(ZEPSILON_M(JL) - ZEPSILON_S(JL)) .AND. ZTAU(JL) < (ZEPSILON_M(JL) + ZEPSILON_S(JL))) THEN 
      ! Grid point experiences a partial solar eclipse (i.e., inside penumbral region).
      ! Note: The special case of annularity will be treated below.
      ZEPSILON_S2 = ZEPSILON_S(JL)**2
      ZEPSILON_M2 = ZEPSILON_M(JL)**2
      ZTAU2 = ZTAU(JL)**2 
      PECLIPSE_FRAC(JL) = (ZEPSILON_S2 * ACOS((ZTAU2 + ZEPSILON_S2 - ZEPSILON_M2) &
                      & / (2.0_JPRD * ZTAU(JL) * ZEPSILON_S(JL))) &
                      & +  ZEPSILON_M2 * ACOS((ZTAU2 + ZEPSILON_M2 - ZEPSILON_S2) &
                      & / (2.0_JPRD * ZTAU(JL) * ZEPSILON_M(JL))) &
                      & -  0.5_JPRD * SQRT((ZEPSILON_S(JL) + ZEPSILON_M(JL) - ZTAU(JL)) &
                      & * (ZTAU(JL) + ZEPSILON_S(JL) - ZEPSILON_M(JL)) &
                      & * (ZTAU(JL) - ZEPSILON_S(JL) + ZEPSILON_M(JL)) &
                      & * (ZTAU(JL) + ZEPSILON_S(JL) + ZEPSILON_M(JL)))) / (RPI * ZEPSILON_S2)
      PECLIPSE_FRAC(JL) = MIN(MAX(REAL(PECLIPSE_FRAC(JL), JPRB), 0.0_JPRB), 1.0_JPRB)

    ELSEIF (ZTAU(JL) <= (ZEPSILON_S(JL) - ZEPSILON_M(JL))) THEN
      ! Special case of annular eclipses.
      PECLIPSE_FRAC(JL) = (ZEPSILON_M(JL) / ZEPSILON_S(JL))**2
    ENDIF
  ENDIF

ENDDO  ! Main loop over grid points.

IF (LLPRINT) THEN
  WRITE(NULOUT,'(A,2(1X,F21.10))') "Min/Max Sun's angular radius  [deg] =", &
      & MINVAL(ZEPSILON_S(KIDIA:KFDIA)) * Z180PI, MAXVAL(ZEPSILON_S(KIDIA:KFDIA)) * Z180PI
  WRITE(NULOUT,'(A,2(1X,F21.10))') "Min/Max Moon's angular radius [deg] =", &
      & MINVAL(ZEPSILON_M(KIDIA:KFDIA)) * Z180PI, MAXVAL(ZEPSILON_M(KIDIA:KFDIA)) * Z180PI
  WRITE(NULOUT,'(A,2(1X,F21.10))') "Min/Max Sun-Moon angular distance [deg] =", &
      & MINVAL(ZTAU(KIDIA:KFDIA)) * Z180PI, MAXVAL(ZTAU(KIDIA:KFDIA)) * Z180PI
  WRITE(NULOUT,'(A,2(1X,F21.10))') "Min/Max fraction of Sun eclipsed by Moon =", &
      & MINVAL(PECLIPSE_FRAC(KIDIA:KFDIA)), MAXVAL(PECLIPSE_FRAC(KIDIA:KFDIA))
ENDIF

IF (LHOOK) CALL DR_HOOK('SOLAR_ECLIPSE',1,ZHOOK_HANDLE)

END SUBROUTINE SOLAR_ECLIPSE
