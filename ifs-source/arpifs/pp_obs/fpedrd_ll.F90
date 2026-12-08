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

SUBROUTINE FPEDRD_LL(YDFPEDRD,YDML_GCONF,CDCONF,&
           & KPROMA,KST,KND,KFLEVG,PXLEV,&
           & PTKE, PWND, PEDR, &
!---------- outputs
           & PEDRDC)

!**** *FPEDRD_LL* - EDR Diagnostic for low levels (combination of wind speed, TKE
!                and EDR), only for height level.

!     PURPOSE. 
!     -------
!           Compute an EDR diagnostic of CAT (EDRDC) in low lovels
!           from the combinaison of TKE, EDR and wind speed
!           * Step 1 * does some controls, initialise keys to compute individual diags and/or
!           convert them in edr units. Pointers are set.
!           * Step 2 * compute individual indexes 
!           * Step 3 * Compute weigths for combination of indexes for each class of altitude
!           * Step 4 * Combine indexes to build EDRDC (and convert them in EDR units before)
!           * Step 5 * If individual indexes are post-processed, convert them in EDR units if LCONVEDR=.T

!**   INTERFACE.
!     ---------
!        *CALL* *FPEDRD_LL(...)

!        EXPLICIT ARGUMENTS :
!        ------------------
!        * INPUT:
!        YDFPEDRD
!        YDML_GCONF
!        KPROMA    : Lenght of points 
!        KST       : first point  
!        KND       : last point  
!        KFLEVG    : number of model vertical levels (NFLEVG)
!        PTKE      : TKE
!        PWND      : wind
!        PEDR      : EDR

!        * OUTPUT
!        PEDRDC

! Author
! ------
!   ORIGINAL :   O.Jaron
!------------------------------------------------------------------------------

! HISTORY

! Novemeber 22 *  O.Jaron
! - Creation from FPEDRD, adapted for low levels only in height pp. levels

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
USE PARKIND1     , ONLY : JPIM, JPRB
USE TYPES_FPCAT  , ONLY : ALL_FPCAT_TYPES, TYPE_FPCAT
!USE YOMLUN, ONLY:NULOUT ! TEST

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(ALL_FPCAT_TYPES)   ,INTENT(IN) :: YDFPEDRD
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(IN) :: YDML_GCONF
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA
INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KND
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEVG
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXLEV(KFLEVG)           ! pp levels
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTKE(KPROMA,KFLEVG)     ! TKE
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWND(KPROMA,KFLEVG)     ! wind
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEDR(KPROMA,KFLEVG)     ! EDR from physic

! Outputs
REAL(KIND=JPRB)  , INTENT(OUT) :: PEDRDC(KPROMA, KFLEVG)


REAL(KIND=JPRB) :: ZNIDX(KPROMA,KFLEVG)    ! Number of diagnostics combined
! Keys for 3D  fields to be computed

! Keys for work arrays

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: JROF,JLEV, IINIT, IPTR, JVAR
REAL(KIND=JPRB) :: ZINIT

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('FPEDRD_LL',0,ZHOOK_HANDLE)

ASSOCIATE(YGFL=>YDML_GCONF%YGFL)

! ----------------------------------------------------------------------------
! STEP 1 - Initialisation 
! ----------------------------------------------------------------------------

!-- Controls
IF ((ANY(YDFPEDRD%TKE%LCOMB)).AND.(.NOT.(YGFL%YTKE%LACTIVE))) THEN 
  CALL ABOR1('FPEDRD_LL : TKE not activated to compute TKER or combine TKE')
ENDIF  

! ----------------------------------------------------------------------------
! STEP 2 - Compute individual indices 
! ----------------------------------------------------------------------------

! ----------------------------------------------------------------------------
! STEP 3 - Compute weigths for each class of altitude (HIGH/MEDIUM/LOW)
! ----------------------------------------------------------------------------

! ----------------------------------------------------------------------------
! STEP 4 - Combine indexes to build EDRDC by combination of indices of CAT
! ----------------------------------------------------------------------------

! -- Compute EDRDC diagnostic for CAT
!WRITE(NULOUT,*) 'MAX TKE=', MAXVAL(PTKE(KSt:KND, 1:KFLEVG)), ' EDR=',&
!    &MAXVAL(PEDR(KSt:KND, 1:KFLEVG)),' WND=', MAXVAL(PWND(KSt:KND, 1:KFLEVG))
ZNIDX(KST:KND,1:KFLEVG)=0._JPRB 
PEDRDC(KST:KND,1:KFLEVG)=0._JPRB
! Combine indices to final diagnostic
IF (ANY(YDFPEDRD%WND%LCOMB))    CALL CATCOMBIN_LL(PXLEV,PEDRDC,YDFPEDRD%WND,PWND,ZNIDX)
IF (ANY(YDFPEDRD%EDR%LCOMB))    CALL CATCOMBIN_LL(PXLEV,PEDRDC,YDFPEDRD%EDR,PEDR,ZNIDX)
IF (ANY(YDFPEDRD%TKE%LCOMB))    CALL CATCOMBIN_LL(PXLEV,PEDRDC,YDFPEDRD%TKE,PTKE,ZNIDX)

! DIVISER
DO JLEV=1,KFLEVG
  DO JROF=KST,KND
    PEDRDC(JROF,JLEV)=PEDRDC(JROF,JLEV)/MAX(ZNIDX(JROF,JLEV),1._JPRB)
  ENDDO
ENDDO 

! ----------------------------------------------------------------------------
! STEP 5 - If individual indices are post-processed, convert them into EDR unit if LCONVEDR=.T.
! ----------------------------------------------------------------------------
IF (YDFPEDRD%LCONVEDRALL) THEN
  IF (YDFPEDRD%EDRDC%LCONVEDR)   CALL CONVERTEDR_LL(PEDRDC,YDFPEDRD%EDRDC)
ENDIF
! ----------------------------------------------------------------------------
! STEP 6 - Maximum of EDRDC CAT and Ellrod 1 over LOW/MEDIUM/HIGH levels

END ASSOCIATE 

IF (LHOOK) CALL DR_HOOK('FPEDRD_LL',1,ZHOOK_HANDLE)

!-----------------------------------------------------------------------------
CONTAINS

SUBROUTINE CATCOMBIN_LL(PXLEV,PCOMB,YDCAT,PF,PNIDX)

!     PURPOSE.
!     -------
! Convert and combine CAT indices to final EDR diag. for only low levels (<=3000m.)
!**   INTERFACE.
!     ---------
!        *CALL* *CATCOMBIN_LL(...)
!
!        EXPLICIT ARGUMENTS :
!        ------------------
!   PXLEV     : values of pp. levels
!   PF        : individual CAT indice to be  combined
!   PERDRD    : EDR diagnostic, the combinaison of indices
!   PNIDX     : current number of indices into the combinaison

USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK
USE PARKIND1 , ONLY : JPIM, JPRB

IMPLICIT NONE

TYPE(TYPE_FPCAT), INTENT(IN)    :: YDCAT
REAL(KIND=JPRB)   ,INTENT(IN)   :: PXLEV(KFLEVG)
REAL(KIND=JPRB) , INTENT(INOUT) :: PCOMB(KPROMA,KFLEVG)
REAL(KIND=JPRB) , INTENT(IN)    :: PF(KPROMA,KFLEVG)
REAL(KIND=JPRB) , INTENT(INOUT) :: PNIDX(KPROMA,KFLEVG)

INTEGER(KIND=JPIM) :: JLEV, JROF
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('FPEDRD_LL:CATCOMBIN_LL',0,ZHOOK_HANDLE)
DO JLEV=1,KFLEVG
  IF (CDCONF=='H') THEN
    IF (PXLEV(JLEV) < YDFPEDRD%PHLLX) THEN
      DO JROF=KST,KND
        PCOMB(JROF,JLEV)=PCOMB(JROF,JLEV)+(EXP(YDCAT%ZDEL(3))*MAX(PF(JROF,JLEV),0._JPRB)**YDCAT%ZRAT(3))
        PNIDX(JROF, JLEV)=PNIDX(JROF, JLEV)+1._JPRB
      ENDDO
    ENDIF
  ENDIF  
ENDDO

IF (LHOOK) CALL DR_HOOK('FPEDRD_LL:CATCOMBIN_LL',1,ZHOOK_HANDLE)

END SUBROUTINE CATCOMBIN_LL

SUBROUTINE CONVERTEDR_LL(PF,YDCAT)

!     PURPOSE.
!     -------
! Convert individual indice into EDR following log-normal law from climatology

!**   INTERFACE.
!     ---------
!        *CALL* *CONVERTEDR_LL(...)

!        EXPLICIT ARGUMENTS :

!   PF        : CAT index to covert
!   YDCAT     : CAT Type of index to convert

USE  YOMHOOK   , ONLY : LHOOK, DR_HOOK, JPHOOK
USE  PARKIND1  , ONLY : JPIM, JPRB

IMPLICIT NONE
REAL(KIND=JPRB) , INTENT(INOUT) :: PF(KPROMA,KFLEVG)
TYPE(TYPE_FPCAT), INTENT(IN)    :: YDCAT

INTEGER(KIND=JPIM)              :: JLEV, JROF
REAL(KIND=JPHOOK)                 :: ZHOOK_HANDLE
!------------------------------------------
IF (LHOOK) CALL DR_HOOK('FPEDRD_LL:CONVERTEDR_LL',0,ZHOOK_HANDLE)
DO JLEV=1,KFLEVG
  DO JROF=KST,KND
    PF(JROF,JLEV)= EXP(YDCAT%ZDEL(3))*MAX(PF(JROF,JLEV),0._JPRB)**YDCAT%ZRAT(3)
  ENDDO
ENDDO
IF (LHOOK) CALL DR_HOOK('FPEDRD_LL:CONVERTEDR_LL',1,ZHOOK_HANDLE)
END SUBROUTINE CONVERTEDR_LL

END SUBROUTINE FPEDRD_LL
