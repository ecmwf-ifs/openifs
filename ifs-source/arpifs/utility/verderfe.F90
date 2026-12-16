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

SUBROUTINE VERDERFE(KPROMA,KSTART,KPROF,KFLEV,PDETA_RATIO,PDELPH,PRDELPF,PIN,POUT,PCORR)

!**** *VERDERFE*   VERtical DIScretization -
!                 INTerface for finite element type vertical operations:
!                 derivative based on compatible approach  


!     Purpose.
!     --------
!        * compute vertical derivative from compatible finite-element 
!          method using linear/constant piecewise basis-functions

!**   Interface.
!     ----------
!        *CALL* *VERDERFE(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA        - horizontal dimension.
!          KSTART        - first element of work.
!          KPROF         - depth of work.
!          KFLEV         - vertical dimension number of levels
!          PDETA_RATIO   - "delta_eta_d/delta_eta_i" at full levels
!          PDELPH        - "delta_prehyd" at full levels.
!          PRDELPF       - "1/delta_prehyd" at half levels.
      
!          PIN           - input field

!        OUTPUT:

!          POUT    - output: result 

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           TRIDIA

!     Author.
!     -------
!        F. Voitus : 25-May-2022

!     Modifications.
!     --------------
!     
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK
USE OML_MOD  , ONLY : OML_IN_PARALLEL

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA  
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDETA_RATIO(KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELPH(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELPF(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIN(KPROMA,KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(IN) :: PCORR(KPROMA)


!     ------------------------------------------------------------------

LOGICAL :: LL_PAR

INTEGER(KIND=JPIM) :: JLEV, JROF, IDIM, ILEV

REAL(KIND=JPRB) :: ZCOR(KPROMA)
REAL(KIND=JPRB) :: ZSOL(KPROMA,KFLEV+1)
REAL(KIND=JPRB) :: ZRHS(KPROMA,KFLEV+1)
REAL(KIND=JPRB) :: ZM(KPROMA,KFLEV+1,-1:1)
REAL(KIND=JPRB) :: ZDENO


REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!#include "abor1.intfb.h"
#include "tridia.h"

!IF (KSTART > KPROF) RETURN

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VERDERFE',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------


LL_PAR = OML_IN_PARALLEL()

ILEV=KFLEV+1
IDIM=KPROF-KSTART+1

IF (LL_PAR) THEN
  
  ZCOR(KSTART:KPROF)=1.0_JPRB
  IF (PRESENT(PCORR)) ZCOR(KSTART:KPROF)=PCORR(KSTART:KPROF)

  !* memory transfert (can be avoided, but later!:) 
  DO JLEV=1,KFLEV+1
    ZRHS(KSTART:KPROF,JLEV)=PIN(KSTART:KPROF,JLEV-1)
  ENDDO

  ! upper off-diagonal
  DO JLEV=2,KFLEV
    !* upper off-diagonal
    ZM(KSTART:KPROF,JLEV,1)=PRDELPF(KSTART:KPROF,JLEV-1)*(&
     & (PDELPH(KSTART:KPROF,JLEV)/PDETA_RATIO(JLEV))/6.0_JPRB)
    !* diagonal
    ZM(KSTART:KPROF,JLEV,0)=PRDELPF(KSTART:KPROF,JLEV-1)*(&
     & ((PDELPH(KSTART:KPROF,JLEV-1)/PDETA_RATIO(JLEV-1))&
     & +(PDELPH(KSTART:KPROF,JLEV)/PDETA_RATIO(JLEV)))/3.0_JPRB)
    !* lower off-diagonal
    ZM(KSTART:KPROF,JLEV,-1)=PRDELPF(KSTART:KPROF,JLEV-1)*(&
     & (PDELPH(KSTART:KPROF,JLEV-1)/PDETA_RATIO(JLEV-1))/6.0_JPRB)
  ENDDO
  !* special boundary treatment 
  ZM(KSTART:KPROF,1,1)=PRDELPF(KSTART:KPROF,0)*(&
   & (PDELPH(KSTART:KPROF,1)/PDETA_RATIO(1))/6.0_JPRB)        
  ZM(KSTART:KPROF,1,0)=PRDELPF(KSTART:KPROF,0)*(&
   & (PDELPH(KSTART:KPROF,1)/PDETA_RATIO(1))/3.0_JPRB)        
  ZM(KSTART:KPROF,KFLEV+1,0)=PRDELPF(KSTART:KPROF,KFLEV)*(& 
   & (PDELPH(KSTART:KPROF,KFLEV)/PDETA_RATIO(KFLEV))/3.0_JPRB) 
  ZM(KSTART:KPROF,KFLEV+1,-1)=PRDELPF(KSTART:KPROF,KFLEV)*(&
   & ZCOR(KSTART:KPROF)*(PDELPH(KSTART:KPROF,KFLEV)&
   & /PDETA_RATIO(KFLEV))/6.0_JPRB)                        

  ! * maybe not be the best algorithm to invert a tridiagonal 
  ! * matrix, when single precision calculation is activated
  ! * BLAS tridiag inversion routines DGTSV (double prec) or 
  ! * SGTSV (simple prec.) should be used instead 
  CALL TRIDIA(ILEV,IDIM,KSTART,KPROF,2,ZM,ZRHS,ZSOL)

  DO JLEV=0,KFLEV
    POUT(KSTART:KPROF,JLEV)=ZSOL(KSTART:KPROF,JLEV+1)
  ENDDO

ELSE ! Not in Parallel Region
  
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JROF)
  DO JLEV=2,KFLEV
    DO JROF=KSTART,KPROF
      ! upper off-diagonal
      ZM(JROF,JLEV,1)=PRDELPF(JROF,JLEV-1)*(&
       & (PDELPH(JROF,JLEV)/PDETA_RATIO(JLEV))/6.0_JPRB)
      !* diagonal
      ZM(JROF,JLEV,0)=PRDELPF(JROF,JLEV-1)*(&
       & ((PDELPH(JROF,JLEV-1)/PDETA_RATIO(JLEV-1))&
       & +(PDELPH(JROF,JLEV)/PDETA_RATIO(JLEV)))/3.0_JPRB)
      !* lower off-diagonal
      ZM(JROF,JLEV,-1)=PRDELPF(JROF,JLEV-1)*(&
       & (PDELPH(JROF,JLEV-1)/PDETA_RATIO(JLEV-1))/6.0_JPRB)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO  
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JROF)  
  DO JROF=KSTART,KPROF
    ZM(JROF,1,1)=PRDELPF(JROF,0)*(&
     & (PDELPH(JROF,1)/PDETA_RATIO(1))/6.0_JPRB)         
    ZM(JROF,1,0)=PRDELPF(JROF,0)*(&
     & (PDELPH(JROF,1)/PDETA_RATIO(1))/3.0_JPRB)
    ZM(JROF,1,-1)=0.0_JPRB
    ZM(JROF,KFLEV+1,1)=0.0_JPRB         
    ZM(JROF,KFLEV+1,0)=PRDELPF(JROF,KFLEV)*(& 
     & (PDELPH(JROF,KFLEV)/PDETA_RATIO(KFLEV))/3.0_JPRB) 
    ZM(JROF,KFLEV+1,-1)=PRDELPF(JROF,KFLEV)*(&
     & (PDELPH(JROF,KFLEV)/PDETA_RATIO(KFLEV))/6.0_JPRB) 
  ENDDO
!$OMP END PARALLEL DO
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JROF)  
  DO JLEV=1,KFLEV+1
    DO JROF=KSTART,KPROF
      ZRHS(JROF,JLEV)=PIN(JROF,JLEV-1)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JROF)
  DO JROF = KSTART,KPROF
    ZSOL(JROF,1) = -ZM(JROF,1,1)/ZM(JROF,1,0)
    ZRHS(JROF,1) =  ZRHS(JROF,1)/ZM(JROF,1,0)
  ENDDO
!$OMP END PARALLEL DO
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JROF,ZDENO)
  DO JLEV = 2,KFLEV+1
    DO JROF = KSTART,KPROF
      ZDENO = 1.0_JPRB/(ZM(JROF,JLEV,-1)*ZSOL(JROF,JLEV-1) + ZM(JROF,JLEV,0))
      ZSOL(JROF,JLEV) = -ZM(JROF,JLEV,1)*ZDENO
      ZRHS(JROF,JLEV) = (ZRHS(JROF,JLEV) - ZRHS(JROF,JLEV-1)*ZM(JROF,JLEV,-1))*ZDENO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JROF)
  DO JROF = KSTART,KPROF
    ZSOL(JROF,KFLEV+1) = ZRHS(JROF,KFLEV+1)
  ENDDO
!$OMP END PARALLEL DO
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JROF)  
  DO JLEV=KFLEV,1,-1
    DO JROF=KSTART,KPROF
      ZSOL(JROF,JLEV)=ZRHS(JROF,JLEV)+ZSOL(JROF,JLEV)*ZSOL(JROF,JLEV+1)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JROF)
  DO JLEV=0,KFLEV
    DO JROF=KSTART,KPROF
      POUT(JROF,JLEV)=ZSOL(JROF,JLEV+1)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VERDERFE',1,ZHOOK_HANDLE)
END SUBROUTINE VERDERFE
