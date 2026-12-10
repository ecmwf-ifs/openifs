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

SUBROUTINE GPRH(YDCST,YDTHF,LDECMWF,LDWMORH,KPROMA,KSTART,KPROF,KFLEV,&
 & PRHMAX,PRHMIN,PQ,PT,PRESF,PES,PRH,&  
 ! --- OPTIONAL INPUT --------------------------------------------------------
 & LDSONNTAG)

!**** *GPRH* - COMPUTES ES AND RH FROM T AND Q

!     PURPOSE.  COMPUTES SATURATION VAPOUR PRESSURE AND RELATIVE
!     --------  HUMIDITY FROM TEMPERATURE AND SPECIFIC HUMIDITY.

!**   INTERFACE.
!     ----------
!        *CALL* *GPRH(..)*

!        EXPLICIT ARGUMENTS
!        --------------------

!        LDWMORH              - WMO CONSIDER WATER PHASE ONLY          (INPUT)
!        KPROMA               - HORIZONTAL DIMENSIONS.                 (INPUT)
!        KSTART               - START OF WORK                          (INPUT)
!        KPROF                - DEPTH OF WORK                          (INPUT)
!        KFLEV                - NUMBER OF MODEL LEVELS                 (INPUT)
!        PRHMAX               - MAXIMUM RELATIVE HUMIDITY              (INPUT)
!        PRHMIN               - MINIMUM RELATIVE HUMIDITY              (INPUT)
!        PQ(KPROMA,KFLEV)     - SPECIFIC HUMIDITY ON FULL MODEL LEVELS (INPUT)
!        PT(KPROMA,KFLEV)     - TEMPERATURE ON FULL MODEL LEVELS       (INPUT)
!        PRESF(KPROMA,KFLEV)  - MODEL FULL LEVEL PRESSURES             (INPUT)

!        PES(KPROMA,KFLEV)    - SATURATION PRESSURE                    (OUTPUT)
!        PRH(KPROMA,KFLEV)    - RELATIVE HUMIDITY                      (OUTPUT)

!   * OPTIONAL INPUT:
!        LDSONNTAG - Use Sonntag(1994) equation (for comparison with sondes)

!        IMPLICIT ARGUMENTS :   PHYSICAL CONSTANTS FROM COMMONS YOMCST
!        --------------------   AND YOMPHY, FUNCTIONS FROM FCTTRM.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.     NONE.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*
!      ORIGINAL : 88-02-04

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 08-Jul-2022 Contribution to the encapsulation of YOMCST and YOETHF
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK, JPHOOK
USE YOMCST   , ONLY : TCST
USE YOMPHY   , ONLY : YRPHY
USE YOETHF   , ONLY : TTHF

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TCST)         ,INTENT(IN)               :: YDCST
TYPE(TTHF)         ,INTENT(IN)               :: YDTHF
LOGICAL            ,INTENT(IN)               :: LDECMWF
LOGICAL            ,INTENT(IN)               :: LDWMORH 
INTEGER(KIND=JPIM) ,INTENT(IN)               :: KPROMA 
INTEGER(KIND=JPIM) ,INTENT(IN)               :: KSTART 
INTEGER(KIND=JPIM) ,INTENT(IN)               :: KPROF 
INTEGER(KIND=JPIM) ,INTENT(IN)               :: KFLEV 
REAL(KIND=JPRB)    ,INTENT(IN)               :: PRHMAX 
REAL(KIND=JPRB)    ,INTENT(IN)               :: PRHMIN 
REAL(KIND=JPRB)    ,INTENT(IN)               :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)    ,INTENT(IN)               :: PT(KPROMA,KFLEV) 
REAL(KIND=JPRB)    ,INTENT(IN)               :: PRESF(KPROMA,KFLEV) 
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PES(KPROMA,KFLEV) 
REAL(KIND=JPRB)    ,INTENT(OUT)              :: PRH(KPROMA,KFLEV) 
LOGICAL            ,INTENT(IN)    ,OPTIONAL  :: LDSONNTAG

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JL, JLEV
LOGICAL :: LLSONNTAG

REAL(KIND=JPRB) :: ZDELTA, ZRH
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fcttre.func.h"
#include "fcttrm.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GPRH',0,ZHOOK_HANDLE)
ASSOCIATE(LNEIGE=>YRPHY%LNEIGE, &
 & RCPV=>YDCST%RCPV, RETV=>YDCST%RETV, RCW=>YDCST%RCW, RCS=>YDCST%RCS, RLVTT=>YDCST%RLVTT, &
 & RLSTT=>YDCST%RLSTT, RTT=>YDCST%RTT, RALPW=>YDCST%RALPW, RBETW=>YDCST%RBETW, &
 & RGAMW=>YDCST%RGAMW, RALPS=>YDCST%RALPS, RBETS=>YDCST%RBETS, RGAMS=>YDCST%RGAMS, &
 & RALPD=>YDCST%RALPD, RBETD=>YDCST%RBETD, RGAMD=>YDCST%RGAMD, RV=>YDCST%RV, &
 & R2ES=>YDTHF%R2ES, R3LES=>YDTHF%R3LES, R3IES=>YDTHF%R3IES, R4LES=>YDTHF%R4LES, &
 & R4IES=>YDTHF%R4IES, R5LES=>YDTHF%R5LES, R5IES=>YDTHF%R5IES, R5ALVCP=>YDTHF%R5ALVCP, &
 & R5ALSCP=>YDTHF%R5ALSCP, RALVDCP=>YDTHF%RALVDCP, RALSDCP=>YDTHF%RALSDCP, &
 & RTWAT=>YDTHF%RTWAT, RTICE=>YDTHF%RTICE, RTICECU=>YDTHF%RTICECU, RTWAT_RTICE_R=>YDTHF%RTWAT_RTICE_R, &
 & RTWAT_RTICECU_R=>YDTHF%RTWAT_RTICECU_R)

IF (PRESENT(LDSONNTAG)) THEN
  LLSONNTAG=LDSONNTAG
ELSE
  LLSONNTAG=.FALSE.
ENDIF
!     ------------------------------------------------------------------

!*       1.    COMPUTES ES AND RH.
!              -------------------

DO JLEV=1,KFLEV
  IF(LDECMWF) THEN
    IF(LLSONNTAG) THEN
      DO JL=KSTART,KPROF
        PES(JL,JLEV)=FOELSON(PT(JL,JLEV))
      ENDDO
    ELSEIF(LDWMORH) THEN
      DO JL=KSTART,KPROF
        PES(JL,JLEV)=(RETV+1.0_JPRB)*FOEEWMO(PT(JL,JLEV))
      ENDDO
    ELSE
      DO JL=KSTART,KPROF
        PES(JL,JLEV)=(RETV+1.0_JPRB)*FOEEWM(PT(JL,JLEV))
      ENDDO
    ENDIF
  ELSE
    IF(LNEIGE) THEN
      DO JL=KSTART,KPROF
        ZDELTA=MAX(0.0_JPRB,SIGN(1.0_JPRB,RTT-PT(JL,JLEV)))
        PES(JL,JLEV)=FOEW(PT(JL,JLEV),ZDELTA)
      ENDDO
    ELSE
      DO JL=KSTART,KPROF
        ZDELTA=0.0_JPRB
        PES(JL,JLEV)=FOEW(PT(JL,JLEV),ZDELTA)
      ENDDO
    ENDIF
  ENDIF

  DO JL=KSTART,KPROF
    ZRH=(PRESF(JL,JLEV)*PQ(JL,JLEV)*(RETV+1.0_JPRB))&
     & /((1.0_JPRB+RETV*PQ(JL,JLEV))*PES(JL,JLEV))  
    PRH(JL,JLEV)=MAX(PRHMIN,MIN(ZRH,PRHMAX))
  ENDDO
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPRH',1,ZHOOK_HANDLE)
END SUBROUTINE GPRH

