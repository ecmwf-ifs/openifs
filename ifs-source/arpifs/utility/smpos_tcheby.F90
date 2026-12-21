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

SUBROUTINE SMPOS_TCHEBY(YDMODEL,PDATJ,KASTRE,PASCENSION_DROITE,PDECLINAISON,PDISTANCE)

!**** *SMPOS_TCHEBY*  - Sun and Moon POSitions - read Tchebychev polynomials.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SMPOS_TCHEBY(...)

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        2022-04-13 J.M. Piriou.

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE PARKIND1           , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK, JPHOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL

REAL(KIND=JPRD)   , INTENT(IN)    :: PDATJ
INTEGER(KIND=JPIM), INTENT(IN)    :: KASTRE

REAL(KIND=JPRB)   , INTENT(OUT)   :: PASCENSION_DROITE
REAL(KIND=JPRB)   , INTENT(OUT)   :: PDECLINAISON
REAL(KIND=JPRB)   , INTENT(OUT)   :: PDISTANCE

!     ------------------------------------------------------------------
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM), PARAMETER :: JPORDT=11 ! Tchebychev polynomial order.
REAL(KIND=JPRD) :: ZPOL(0:JPORDT) ! actual value of Tchebychev polynomial of order jordt.

! Double precision mandatory.
REAL(KIND=JPRD) :: ZFRAC,ZX
REAL(KIND=JPRD) :: ZTU
REAL(KIND=JPRD) :: Z2PI
REAL(KIND=JPRD) :: ZERA
REAL(KIND=JPRD) :: ZASCD
REAL(KIND=JPRD) :: ZINDEF

! Simple precision enough for deg > radians conversion.
REAL(KIND=JPRB) :: ZCONDR

INTEGER(KIND=JPIM) :: JINTT,JORDT,IINTT

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('SMPOS_TCHEBY',0,ZHOOK_HANDLE)

ASSOCIATE(YDRIP=>YDMODEL%YRML_GCONF%YRRIP)
ASSOCIATE(GCOEFS_ASCENSION_DROITE=>YDRIP%GCOEFS_ASCENSION_DROITE &
  &, GCOEFS_DECLINAISON=>YDRIP%GCOEFS_DECLINAISON &
  &, GCOEFS_DISTANCE=>YDRIP%GCOEFS_DISTANCE &
  &, GTDEBUT=>YDRIP%GTDEBUT &
  &, GTFIN=>YDRIP%GTFIN, NINTT_MOON=>YDRIP%NINTT_MOON, NINTT_SUN=>YDRIP%NINTT_SUN)

Z2PI=8._JPRD*ATAN(1._JPRD)

IF(KASTRE == 1) THEN
  IINTT=NINTT_SUN
ELSE
  IINTT=NINTT_MOON
ENDIF

ZINDEF=2.325E18_JPRD
ZASCD=ZINDEF ! ZASCD: right ascension.
DO JINTT=1,IINTT
  IF(PDATJ >= GTDEBUT(JINTT,KASTRE) .AND. PDATJ < GTFIN(JINTT,KASTRE)) THEN
    ZFRAC=(PDATJ-GTDEBUT(JINTT,KASTRE))/(GTFIN(JINTT,KASTRE)-GTDEBUT(JINTT,KASTRE))
    ZX=-1._JPRD+2._JPRD*ZFRAC
    ZASCD=0._JPRD
    PDECLINAISON=0._JPRD
    PDISTANCE=0._JPRD

    ! -------------------------------------------------
    ! Tchebychev polynomial : order 0.
    ! -------------------------------------------------
    ZPOL(0)=1._JPRD ! (T0=1.)
    ZASCD=ZASCD+GCOEFS_ASCENSION_DROITE(JINTT,0,KASTRE)*ZPOL(0)
    PDECLINAISON=PDECLINAISON+GCOEFS_DECLINAISON(JINTT,0,KASTRE)*ZPOL(0)
    PDISTANCE=PDISTANCE+GCOEFS_DISTANCE(JINTT,0,KASTRE)*ZPOL(0)

    ! -------------------------------------------------
    ! Tchebychev polynomial : order 1.
    ! -------------------------------------------------
    ZPOL(1)=ZX ! (T1=X)
    ZASCD=ZASCD+GCOEFS_ASCENSION_DROITE(JINTT,1,KASTRE)*ZPOL(1)
    PDECLINAISON=PDECLINAISON+GCOEFS_DECLINAISON(JINTT,1,KASTRE)*ZPOL(1)
    PDISTANCE=PDISTANCE+GCOEFS_DISTANCE(JINTT,1,KASTRE)*ZPOL(1)
    DO JORDT=2,JPORDT-1

      ! -------------------------------------------------
      ! Tchebychev polynomial : order jordt.
      ! -------------------------------------------------
      ZPOL(JORDT)=2._JPRB*ZX*ZPOL(JORDT-1)-ZPOL(JORDT-2)
      ZASCD=ZASCD+GCOEFS_ASCENSION_DROITE(JINTT,JORDT,KASTRE)*ZPOL(JORDT)
      PDECLINAISON=PDECLINAISON+GCOEFS_DECLINAISON(JINTT,JORDT,KASTRE)*ZPOL(JORDT)
      PDISTANCE=PDISTANCE+GCOEFS_DISTANCE(JINTT,JORDT,KASTRE)*ZPOL(JORDT)
    ENDDO
  ENDIF
ENDDO ! jintt
IF(ZASCD == ZINDEF) CALL ABOR1('SMPOS_TCHEBY: julian date out of Tchebychev polynomials time range !...')

!-------------------------------------------------
! Go from geocentric celestial coordinates to geocentric terrestrial
! coordinates: rotation around pole axis.
!-------------------------------------------------
ZTU=PDATJ-2451545.0_JPRD ! time in days since 2000-01-01 12 UTC.

! Earth rotation versus celestial coordinates.
ZERA=Z2PI*(0.7790572732640_JPRD + 1.00273781191135448_JPRD*ZTU)

! Right ascension in radians.
ZASCD=ZASCD*Z2PI/24._JPRD-ZERA
ZASCD=MODULO(ZASCD,Z2PI)
PASCENSION_DROITE=ZASCD

! Declination in radians.
ZCONDR=Z2PI/360._JPRD
PDECLINAISON=ZCONDR*PDECLINAISON

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SMPOS_TCHEBY',1,ZHOOK_HANDLE)
END SUBROUTINE SMPOS_TCHEBY
