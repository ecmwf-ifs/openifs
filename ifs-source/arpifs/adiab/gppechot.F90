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

SUBROUTINE GPPECHOT(KPROMA,KSTART,KPROF,KFLEV,YDNAMFPSCI,PPRESF,PSIMRFCDB,PQCLC,PQCLR,&
 & PQCLI,PQCLS,PQCLG,PGEO,PVV, PECHOT, PTOP, PBASE)

USE PARKIND1,ONLY : JPIM,  JPRB
USE YOMHOOK ,ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCST  ,ONLY : RG   
USE YOMFPC  ,ONLY : TNAMFPSCI


!**** *GPPRECHOT*  - Compute Simulated Echo Top , base and top-

!     PURPOSE.
!     --------
!        Compute summit in (hPa) of reflectivities superior to RECHOT 
!        and base and top cloud of convection based on reflectivities

!**   INTERFACE.
!     ----------
!       *CALL* *GPPECHOT*

!        EXPLICIT ARGUMENTS
!        --------------------
!            INPUT :
!        KPROMA    : Horizontal dimension
!        KSTART    : start of work
!        KPROF     : depth of work
!        KFLEV     : number of vertical levels
!        PPRESF    : pressure (KRPOMA,KFLEV)
!        PSIMRFCDB : simulated reflectivies in dBZ (KRPOMA,KFLEV)
!        PQCLC     : cloud water (KPROMA,KFLEV)
!        PQCLR     : cloud rain (KPROMA,KFLEV)
!        PQCLI     : cloud ice (KPROMA,KFLEV)
!        PQCLS     : cloud snow (KPROMA,KFLEV)
!        PQCLG     : cloud graupel (KPROMA,KFLEV)
!        PGEO      : geopential
!        PVV       : vertical velocity
!            OUTPUT:
!        PECHOT    : pressure of echotop (KRPOMA)
!        PTOP      : pressure of top of convection (KRPOMA)
!        PBASE     : pressure of base of convection (KRPOMA)

!        IMPLICIT ARGUMENTS
!        --------------------
!           NONE

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
   
!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        Olivier Jaron - Nicolas Merlet *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 18-12-06
!        - O.Jaron - sept 22 - Add top and base of convection parameter
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)  :: KPROMA,KSTART,KPROF,KFLEV
TYPE (TNAMFPSCI)  ,INTENT(IN)  :: YDNAMFPSCI
REAL(KIND=JPRB)   ,INTENT(IN)  :: PPRESF(KPROMA,KFLEV),PSIMRFCDB(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PQCLC(KPROMA,KFLEV),PQCLR(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PQCLI(KPROMA,KFLEV),PQCLS(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PQCLG(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PGEO(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PVV(KPROMA,KFLEV)

REAL(KIND=JPRB),INTENT(OUT)    :: PECHOT(KPROMA)
REAL(KIND=JPRB),INTENT(OUT)    :: PTOP(KPROMA)
REAL(KIND=JPRB),INTENT(OUT)    :: PBASE(KPROMA)

!     ------------------------------------------------------------------

REAL(KIND=JPHOOK)    :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: JROF,JLEV
INTEGER(KIND=JPIM) :: IECHOTOP(KPROMA), ICLDTOP(KPROMA), ITOPFND(KPROMA)
INTEGER(KIND=JPIM) :: IBASEFND(KPROMA), ICLDBASE(KPROMA)

REAL(KIND=JPRB)    :: ZALPHA,ZBETA,ZMISSVAL, ZQTOT(KPROMA,KFLEV)
REAL(KIND=JPRB)    :: RECHOT, RQTOT
LOGICAL::LCONV(KPROMA)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPPECHOT',0,ZHOOK_HANDLE)

ASSOCIATE(RCONVMINH=>YDNAMFPSCI%RCONVMINH,RSIMRTBC=>YDNAMFPSCI%RSIMRTBC, &
 & RSIMECHOT=>YDNAMFPSCI%RSIMECHOT)
!     ------------------------------------------------------------------

!* 1. Initialization  

ZMISSVAL= 0._JPRB    ! Miss value (pressure) when no sim. refl. is found
RECHOT  = RSIMECHOT   ! Value of Sim. Reflect. to comptute ECHOTOP and second 
! criteria for top of convection
RQTOT   = 1.E-6_JPRB ! Threshlod for hydrometeors for base and top

! Total of hydrometeors
DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    !ZQTOT(JROF,JLEV)=PQCLC(JROF,JLEV)+PQCLR(JROF,JLEV)+PQCLI(JROF,JLEV)+PQCLS(JROF,JLEV)+PQCLG(JROF,JLEV)
    ZQTOT(JROF,JLEV)=PQCLC(JROF,JLEV)+PQCLI(JROF,JLEV)
  ENDDO
ENDDO

!*2   Search upwards the last (ie the uppest) level where PSIMRFCDB > RECHOT
!     and the base/top of cloud linked to strong reflectivities

IECHOTOP(KSTART:KPROF) = KFLEV  ! level of reflectivities summit
LCONV(KSTART:KPROF)    = .FALSE.
ICLDTOP(KSTART:KPROF)  = KFLEV  ! Level of convective cloud summit
ITOPFND(KSTART:KPROF)  = 0_JPIM ! Indicate if a first conv cloud summit has been found 
DO JLEV=KFLEV,1,-1              ! From bottom to top
  DO JROF=KSTART,KPROF
    IECHOTOP(JROF) = KFLEV-MAX((KFLEV-JLEV) &
      & * INT(SIGN(1._JPRB,PSIMRFCDB(JROF,JLEV)-RECHOT)),KFLEV-IECHOTOP(JROF))
    IF (PSIMRFCDB(JROF,JLEV)>RSIMRTBC) LCONV(JROF)=.TRUE.
    IF (PSIMRFCDB(JROF,JLEV)>RECHOT.AND.ICLDTOP(JROF)<KFLEV) ICLDTOP(JROF)=KFLEV
    IF (LCONV(JROF)) THEN 
      IF(((ZQTOT(JROF,JLEV)<=RQTOT.OR.PVV(JROF,JLEV)<0._JPRB).AND.ICLDTOP(JROF)==KFLEV)&
         & .OR.PSIMRFCDB(JROF,JLEV)>RSIMRTBC) THEN
         ICLDTOP(JROF)  = JLEV
      ENDIF
    ENDIF
  ENDDO
ENDDO

!3* Search for convective cloud base

ICLDBASE(KSTART:KPROF)  = 1_JPIM ! Level of convective cloud base
IBASEFND(KSTART:KPROF)  = 0
LCONV(KSTART:KPROF)  = .FALSE.

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    IF (PSIMRFCDB(JROF,JLEV)>RSIMRTBC) LCONV(JROF)=.TRUE.
    IF (LCONV(JROF)) THEN 
      IF((ZQTOT(JROF,JLEV)<=RQTOT.AND.ICLDBASE(JROF)==1).OR.PSIMRFCDB(JROF,JLEV)>RSIMRTBC) THEN
         ICLDBASE(JROF)  = JLEV
      ENDIF
    ENDIF
    IF (LCONV(JROF).AND.JLEV==KFLEV.AND.ICLDBASE(JROF)==1) ICLDBASE(JROF)  = JLEV
  ENDDO
ENDDO

! 3* Min deepth of convective clouds

DO JROF=KSTART,KPROF
  IF (PGEO(JROF, ICLDTOP(JROF))-PGEO(JROF, ICLDBASE(JROF)) < RCONVMINH * RG) THEN
     ICLDBASE(JROF)=1_JPIM
     ICLDTOP(JROF)=KFLEV
  ENDIF
ENDDO

!* 3. Interpolation and set to miss val if no convection found 

DO JROF=KSTART,KPROF
   ! Interpolation along log(Pressure) 
   ZALPHA = ABS(PSIMRFCDB(JROF,IECHOTOP(JROF))-RECHOT)
   ZBETA  = ABS(RECHOT-PSIMRFCDB(JROF,IECHOTOP(JROF)-1_JPIM))
   PECHOT(JROF)=EXP((ZBETA*LOG(PPRESF(JROF,IECHOTOP(JROF))) &
   & + ZALPHA*LOG(PPRESF(JROF,IECHOTOP(JROF)-1_JPIM))) &
   & / MAX(ZALPHA+ZBETA,1.E-08_JPRB)) 
   ! Reset to zero where there is no PSIMRFCDB > RECHOT
   PECHOT(JROF)=PECHOT(JROF) * FLOAT(MAX(SIGN(1_JPIM,KFLEV-IECHOTOP(JROF)-1_JPIM),0_JPIM)) &
   & + ZMISSVAL      * FLOAT(MAX(SIGN(1_JPIM,IECHOTOP(JROF)-KFLEV),0_JPIM))
   PTOP(JROF)=PPRESF(JROF,ICLDTOP(JROF)) * &
   & FLOAT(MAX(SIGN(1_JPIM,KFLEV-ICLDTOP(JROF)-1_JPIM),0_JPIM)) &
   & + ZMISSVAL      * FLOAT(MAX(SIGN(1_JPIM,ICLDTOP(JROF)-KFLEV),0_JPIM))
   PBASE(JROF)=PPRESF(JROF,ICLDBASE(JROF)) * FLOAT(MAX(SIGN(1_JPIM,ICLDBASE(JROF)-2_JPIM),0_JPIM)) &
   & + ZMISSVAL      * FLOAT(MAX(SIGN(1_JPIM,ICLDBASE(JROF)-1_JPIM),0_JPIM))
ENDDO

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPPECHOT',1,ZHOOK_HANDLE)
END SUBROUTINE  GPPECHOT
