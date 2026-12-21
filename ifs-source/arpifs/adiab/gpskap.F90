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

SUBROUTINE GPSKAP( YDGEOMETRY, KFLEV, KPROMA, KST, KEND, &
 & PDELP, PLNPR, PALPH, PRDELP, PKAP, PIN, POUT, LDNHEE)

!**** *GPSKAP* - Computes product S_kap*Z in grid-point space.

!     Purpose.
!     --------
!     Computes product S_kap*Z in grid-point space.
!     This is the non-linear counterpart of Sstar*Z=(Cpd/(Rd Tstar))*Tau*Z (using SITNU)
!     or Sstar_kap*Z (done in routine SISKAP).
!     It involves the calculation of a vertical integral belonging to the following family:
!      (1/Pi) int_(eta'=0 to eta'=eta) (dPi/deta') Z deta'

!**   Interface.
!     ----------
!        *CALL* *GPSKAP(...)

!        Explicit arguments :
!        --------------------

!         INPUT:
!          * YDGEOMETRY      : structure containing geometry
!          * KPROMA          : horizontal dimension
!          * KST             : start of work
!          * KEND            : end of work
!          * PXYB            : contains pressure depth, "delta", "alpha"
!          * PKAP            : input kappa
!          * PIN             : input data

!         OUTPUT:
!          * POU             : S_kap*PIN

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
!      Karim YESSAD and Fabrice VOITUS
!      Original : July 2017

!     Modifications.
!     --------------

!     ------------------------------------------------------------------

USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
USE GEOMETRY_MOD , ONLY : GEOMETRY


!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),     INTENT(IN)             :: YDGEOMETRY
INTEGER(KIND=JPIM), INTENT(IN)             :: KPROMA
INTEGER(KIND=JPIM), INTENT(IN)             :: KFLEV
INTEGER(KIND=JPIM), INTENT(IN)             :: KST
INTEGER(KIND=JPIM), INTENT(IN)             :: KEND
REAL(KIND=JPRB),    INTENT(IN)             :: PDELP(KPROMA,KFLEV)
REAL(KIND=JPRB),    INTENT(IN)             :: PLNPR(KPROMA,KFLEV)
REAL(KIND=JPRB),    INTENT(IN)             :: PALPH(KPROMA,KFLEV)
REAL(KIND=JPRB),    INTENT(IN)             :: PRDELP(KPROMA,KFLEV)
REAL(KIND=JPRB),    INTENT(IN)             :: PKAP(KPROMA,KFLEV)
REAL(KIND=JPRB),    INTENT(IN)             :: PIN(KPROMA,KFLEV)
REAL(KIND=JPRB),    INTENT(OUT)            :: POUT(KPROMA,KFLEV)
LOGICAL,            INTENT(IN),  OPTIONAL  :: LDNHEE

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF, JLEV
LOGICAL  :: LLNHEE
REAL(KIND=JPRB) :: ZOUT(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZIN(KPROMA,0:KFLEV+1)
REAL(KIND=JPHOOK)  :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GPSKAP',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF (PRESENT(LDNHEE)) THEN
  LLNHEE = LDNHEE
ELSE
  LLNHEE = .FALSE.
ENDIF

IF (LLNHEE) THEN
  !* for safety when LNHEE=.T. 
  POUT(KST:KEND,1:KFLEV)=PIN(KST:KEND,1:KFLEV)
ELSE
  ! * Compute (S*PIN) by a vertical integral.
  ZOUT(KST:KEND,0)=0.0_JPRB
  DO JLEV=1,KFLEV
    DO JROF=KST,KEND
      ZOUT(JROF,JLEV)=ZOUT(JROF,JLEV-1)+PDELP(JROF,JLEV)*PIN(JROF,JLEV)
    ENDDO
  ENDDO
  DO JLEV=1,KFLEV
    DO JROF=KST,KEND
      POUT(JROF,JLEV)=PALPH(JROF,JLEV)*PIN(JROF,JLEV) &
       & + (PLNPR(JROF,JLEV)*PRDELP(JROF,JLEV))*ZOUT(JROF,JLEV-1)
    ENDDO
  ENDDO
  ! * Compute (S_kap*PIN) = PIN + (Rd/Cpd-1) * (S*PIN).
  DO JLEV=1,KFLEV
    DO JROF=KST,KEND
      POUT(JROF,JLEV)=PIN(JROF,JLEV)+(PKAP(JROF,JLEV)-1.0_JPRB)*POUT(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPSKAP',1,ZHOOK_HANDLE)
END SUBROUTINE GPSKAP
