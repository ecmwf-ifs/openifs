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

SUBROUTINE GPSKAPI(YDGEOMETRY, KFLEV, KPROMA, KST, KEND, &
 & PDELP, PLNPR, PALPH, PRDELP, PKAP, PIN, POUT, LDNHEE)

!**** *GPSKAPI* - Computes product  [[S_kap]^-1]*Z in grid-point space.

!     Purpose.
!     --------
!     Computes product S_kap_inv*Z in grid-point space.
!     in agreement with Sstar_kap_inv*Z (done in routine SISKAPI).

!**   Interface.
!     ----------
!        *CALL* *GPSKAPI(...)

!        Explicit arguments :
!        --------------------

!         INPUT:
!          * YDGEOMETRY      : structure containing geometry
!          * LDCOMPUTE_SKAP  : T: compute S_kap*Z; F: compute S*Z
!          * KPROMA          : horizontal dimension
!          * KST             : start of work
!          * KEND            : end of work
!          * PXYB            : contains pressure depth, "delta", "alpha"
!          * PIN             : input data

!         OUTPUT:
!          * POUT            : [Inv_Skap]*PIN

!        Implicit arguments :  
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Fabrice VOITUS
!      Original : July 2020

!     Modifications.
!     --------------

!     ------------------------------------------------------------------

USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
USE GEOMETRY_MOD , ONLY : GEOMETRY

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),      INTENT(IN)             :: YDGEOMETRY
INTEGER(KIND=JPIM),  INTENT(IN)             :: KPROMA
INTEGER(KIND=JPIM),  INTENT(IN)             :: KFLEV
INTEGER(KIND=JPIM),  INTENT(IN)             :: KST
INTEGER(KIND=JPIM),  INTENT(IN)             :: KEND
REAL(KIND=JPRB),     INTENT(IN)             :: PDELP(KPROMA,KFLEV)
REAL(KIND=JPRB),     INTENT(IN)             :: PLNPR(KPROMA,KFLEV)
REAL(KIND=JPRB),     INTENT(IN)             :: PALPH(KPROMA,KFLEV)
REAL(KIND=JPRB),     INTENT(IN)             :: PRDELP(KPROMA,KFLEV)
REAL(KIND=JPRB),     INTENT(IN)             :: PKAP(KPROMA,KFLEV)
REAL(KIND=JPRB),     INTENT(IN)             :: PIN(KPROMA,KFLEV)
REAL(KIND=JPRB),     INTENT(OUT)            :: POUT(KPROMA,KFLEV)
LOGICAL,             INTENT(IN),  OPTIONAL  :: LDNHEE

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF, JLEV
LOGICAL :: LLNHEE

REAL(KIND=JPRB) :: ZCOEF(KPROMA,KFLEV,2)
REAL(KIND=JPRB) :: ZSUM(KPROMA,KFLEV)

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GPSKAPI',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF (PRESENT(LDNHEE)) THEN
  LLNHEE = LDNHEE
ELSE
  LLNHEE = .FALSE.
ENDIF

IF (LLNHEE) THEN
  !... for safety in case of LNHEE True 
  POUT(KST:KEND,1:KFLEV)=PIN(KST:KEND,1:KFLEV)
ELSE

  DO JLEV=1,KFLEV
    DO JROF=KST,KEND
      ZCOEF(JROF,JLEV,1)=1.0_JPRB/(1.0_JPRB+(PKAP(JROF,JLEV)-1.0_JPRB)*PALPH(JROF,JLEV))
      ZCOEF(JROF,JLEV,2)=(PKAP(JROF,JLEV)-1.0_JPRB)*PLNPR(JROF,JLEV)*PRDELP(JROF,JLEV)
    ENDDO
  ENDDO

  DO JROF=KST,KEND
    POUT(JROF,1)=ZCOEF(JROF,1,1)*PIN(JROF,1)
    ZSUM(JROF,1)=PDELP(JROF,1)*POUT(JROF,1)
  ENDDO

  DO JLEV=2,KFLEV
    DO JROF=KST,KEND
      POUT(JROF,JLEV)=ZCOEF(JROF,JLEV,1)*(PIN(JROF,JLEV)-ZCOEF(JROF,JLEV,2)*ZSUM(JROF,JLEV-1))
      ZSUM(JROF,JLEV)=ZSUM(JROF,JLEV-1)+PDELP(JROF,JLEV)*POUT(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPSKAPI',1,ZHOOK_HANDLE)
END SUBROUTINE GPSKAPI
