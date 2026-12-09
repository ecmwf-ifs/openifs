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

SUBROUTINE SUTCHEBY_POLYNOMIALS(YDRIP,KULOUT)

!**** *SUTCHEBY_POLYNOMIALS*  - Sun and Moon POSitions - read Tchebychev polynomials.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUTCHEBY_POLYNOMIALS(...)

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
!        2022-07-08 J.M. Piriou.

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMLUN             , ONLY : NULERR, RESERVE_LUN, FREE_LUN
USE YOMRIP   , ONLY : TRIP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TRIP) , INTENT(INOUT), TARGET :: YDRIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT

!     ------------------------------------------------------------------
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZSTEP
INTEGER(KIND=JPIM) :: IULE,IORDT,JINTT,JORDT,IINTT,IASTRE
LOGICAL :: LLEXIST

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('SUTCHEBY_POLYNOMIALS',0,ZHOOK_HANDLE)

ASSOCIATE(GCOEFS_ASCENSION_DROITE=>YDRIP%GCOEFS_ASCENSION_DROITE &
  &, GCOEFS_DECLINAISON=>YDRIP%GCOEFS_DECLINAISON &
  &, GCOEFS_DISTANCE=>YDRIP%GCOEFS_DISTANCE &
  &, GTDEBUT=>YDRIP%GTDEBUT &
  &, GTFIN=>YDRIP%GTFIN, NINTT_MOON=>YDRIP%NINTT_MOON, NINTT_SUN=>YDRIP%NINTT_SUN &
  &, JPORDT=>YDRIP%JPORDT, CGSOLEC_SUN=>YDRIP%CGSOLEC_SUN, CGSOLEC_MOON=>YDRIP%CGSOLEC_MOON)

!-------------------------------------------------
! Reserve a free logical unit.
!-------------------------------------------------
IULE = RESERVE_LUN()

!-------------------------------------------------
! Read Tchebychev polynomials coefficients for Moon.
!-------------------------------------------------
IASTRE=2
INQUIRE(FILE=CGSOLEC_MOON,EXIST=LLEXIST)
IF(.NOT. LLEXIST) CALL ABOR1('SUTCHEBY_POLYNOMIALS: NSOLE <> 0 requires a file for Moon coefficients !...')
OPEN(IULE,FILE=CGSOLEC_MOON,FORM='formatted')
READ(IULE,FMT=*) IINTT

DO JINTT=1,IINTT
  READ(IULE,FMT=*) GTDEBUT(JINTT,IASTRE),GTFIN(JINTT,IASTRE),ZSTEP,IORDT
  IF(IORDT /= JPORDT) THEN
    WRITE(NULERR,FMT=*) IORDT, JPORDT
    CALL ABOR1('SUTCHEBY_POLYNOMIALS: IORDT <> JPORDT !...')
  ENDIF
  READ(IULE,FMT=*) (GCOEFS_ASCENSION_DROITE(JINTT,JORDT,IASTRE),JORDT=0,JPORDT-1)
  READ(IULE,FMT=*) (GCOEFS_DECLINAISON(JINTT,JORDT,IASTRE),JORDT=0,JPORDT-1)
  READ(IULE,FMT=*) (GCOEFS_DISTANCE(JINTT,JORDT,IASTRE),JORDT=0,JPORDT-1)
ENDDO
CLOSE(IULE)
NINTT_MOON=IINTT

!-------------------------------------------------
! Read Tchebychev polynomials coefficients for Sun.
!-------------------------------------------------
IASTRE=1
INQUIRE(FILE=CGSOLEC_SUN,EXIST=LLEXIST)
IF(.NOT. LLEXIST) CALL ABOR1('SUTCHEBY_POLYNOMIALS: NSOLE <> 0 requires a file for Sun coefficients !...')
OPEN(IULE,FILE=CGSOLEC_SUN,FORM='formatted')
READ(IULE,FMT=*) IINTT

DO JINTT=1,IINTT
  READ(IULE,FMT=*) GTDEBUT(JINTT,IASTRE),GTFIN(JINTT,IASTRE),ZSTEP,IORDT
  IF(IORDT /= JPORDT) THEN
    WRITE(NULERR,FMT=*) IORDT, JPORDT
    CALL ABOR1('SUTCHEBY_POLYNOMIALS: IORDT <> JPORDT !...')
  ENDIF
  READ(IULE,FMT=*) (GCOEFS_ASCENSION_DROITE(JINTT,JORDT,IASTRE),JORDT=0,JPORDT-1)
  READ(IULE,FMT=*) (GCOEFS_DECLINAISON(JINTT,JORDT,IASTRE),JORDT=0,JPORDT-1)
  READ(IULE,FMT=*) (GCOEFS_DISTANCE(JINTT,JORDT,IASTRE),JORDT=0,JPORDT-1)
ENDDO
CLOSE(IULE)
NINTT_SUN=IINTT

!-------------------------------------------------
! Free this logical unit.
!-------------------------------------------------
CALL FREE_LUN(IULE)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUTCHEBY_POLYNOMIALS',1,ZHOOK_HANDLE)
END SUBROUTINE SUTCHEBY_POLYNOMIALS
