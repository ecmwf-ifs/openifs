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

SUBROUTINE MXTURHDMULTNEW(KLX,KLXS,KVX,KVXS,KIX,KSTA,KT1,KT2,&
   & PA,PB,PC,PY,PBUFF,PM1,PM2)

!**** *MXTURHD*   - Resolution of a set of triangular bidiagonal systems.

!     Purpose.    Resolution of a set of triangular bidiagonal systems.
!     --------

!    Example, for KLX=4:

!    PY is known, PX is unknown. We want to find PX, solution of the
!     following system, for l=1 to KVX.

!    * KT = -2:

!    I PA(l,1)    0       0       0    I   I PX(l,1) I   I PY(l,1) I
!    I PB(l,1) PA(l,2)    0       0    I   I PX(l,2) I   I PY(l,2) I
!    I    0    PB(l,2) PA(l,3)    0    I * I PX(l,3) I = I PY(l,3) I
!    I    0       0    PB(l,3) PA(l,4) I   I PX(l,4) I   I PY(l,4) I

!    * KT = -3:

!    I    1       0       0       0    I   I PX(l,1) I   I PY(l,1) I
!    I PB(l,1)    1       0       0    I   I PX(l,2) I   I PY(l,2) I
!    I    0    PB(l,2)    1       0    I * I PX(l,3) I = I PY(l,3) I
!    I    0       0    PB(l,3)    1    I   I PX(l,4) I   I PY(l,4) I

!    Dummy array PA is not used in this case.

!    * KT = 1:

!    I    1    ZB(l,1)    0       0    I   I PX(l,1) I   I PY(l,1) I
!    I    0       1    ZB(l,2)    0    I   I PX(l,2) I   I PY(l,2) I
!    I    0       0       1    ZB(l,3) I * I PX(l,3) I = I PY(l,3) I
!    I    0       0       0       1    I   I PX(l,4) I   I PY(l,4) I

!    where ZB(l,j)=PB(l,j)/PA(l,j)

!    * KT = 2:

!    I PA(l,1) PB(l,1)    0       0    I   I PX(l,1) I   I PY(l,1) I
!    I    0    PA(l,2) PB(l,2)    0    I   I PX(l,2) I   I PY(l,2) I
!    I    0       0    PA(l,3) PB(l,3) I * I PX(l,3) I = I PY(l,3) I
!    I    0       0       0    PA(l,4) I   I PX(l,4) I   I PY(l,4) I

!    * KT = 3:

!    I    1    PB(l,1)    0       0    I   I PX(l,1) I   I PY(l,1) I
!    I    0       1    PB(l,2)    0    I   I PX(l,2) I   I PY(l,2) I
!    I    0       0       1    PB(l,3) I * I PX(l,3) I = I PY(l,3) I
!    I    0       0       0       1    I   I PX(l,4) I   I PY(l,4) I

!    Dummy array PA is not used in this case.

!**   Interface.
!     ----------
!        *CALL* *MXTURHD(KLX,KVX,KVXS,KT,LDMT,PA,PB,PY,PX)

!        Explicit arguments :
!        --------------------
!         KLX:        - Dimension of the system.                    (input)
!         KVX:        - Number of variables (based on  NFLEVL )     (input)
!         KVXS:       - Surdimension based on NFLEVG for PA,PB      (input)
!         KT:         - Type of matrix (see figures above).         (input)
!                       Only values -2 , 1 and 3 are considered
!         LDMT:       - .T.: copy of PX on PY at the end of subr.   (input)
!                       .F.: no copy.
!         PA,PB:      - non-zero diagonals of the triangular        (input)
!                       matrixes (see figures above).
!                       Caution! All PA coefficients must be non 0.
!                       Initialisation in SUHDU (based on NFLEVG)
!         PY:         - known vector.                               (input/output)
!                       If LDMT=.F. PY is an input array only,
!                       otherwise it is updated at the end.
!         PX:         - unknown vector.                             (output)

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        (MXTURE) K. YESSAD: OCTOBER 1993.
!        MXTURHD : Jean Latour (CRI) September 1996

!     Modifications.
!     --------------
!     L.Isaksen 96-12-12 : More MXTURE options added, cleaned
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     K.Yessad  03-12-02 : Bidiagonal matrices instead of tridiagonal ones.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK, JPHOOK

!      ----------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLXS
INTEGER(KIND=JPIM),INTENT(IN)    :: KVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVXS
INTEGER(KIND=JPIM),INTENT(IN)    :: KIX
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA
INTEGER(KIND=JPIM),INTENT(IN)    :: KT1
INTEGER(KIND=JPIM),INTENT(IN)    :: KT2
REAL(KIND=JPRB)   ,INTENT(IN)    :: PA(KVX,KLXS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB(KVX,KLXS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC(KVX,KLXS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PY(KVXS,2,KLXS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PBUFF(KVXS,2,KLX)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PM1(2,KLXS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PM2(2,KLXS)

!      ----------------------------------------------------------------

INTEGER(KIND=JPIM) :: JL, JV, JI, IIX, IIXL 

REAL(KIND=JPRB) :: ZBB
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

#include "abor1.intfb.h"

IIXL=MAX(2,KIX)
IIX=KIX-MOD(KIX,2)

!      ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MXTURHDMULTNEW',0,ZHOOK_HANDLE)
!      ----------------------------------------------------------------

!*       1.    COMPUTATION OF PX.
!              ------------------

! solves the linear system L.PBUFF=PYin

IF (KT1 == -3) THEN

  DO JI=1,IIX,2
    PBUFF(:,1,1)=PY(:,1,1+KSTA)*PM1(1,1+KSTA)
    PBUFF(:,2,1)=PY(:,2,1+KSTA)*PM1(2,1+KSTA)
  ENDDO
  DO JI=IIX+1,KIX
    PBUFF(:,1,1)=PY(:,1,1+KSTA)*PM1(1,1+KSTA)
  ENDDO

  IF (KLX >= 2) THEN
    DO JI=1,IIX,2
      DO JL=2,KLX
        DO JV=1,KVX
          ZBB=PB(JV,KSTA+JL-1)
          PBUFF(JV,1,JL)=PY(JV,1,JL+KSTA)*PM1(1,JL+KSTA)&
           &-ZBB*PBUFF(JV,1,JL-1)
          PBUFF(JV,2,JL)=PY(JV,2,JL+KSTA)*PM1(2,JL+KSTA)&
           &-ZBB*PBUFF(JV,2,JL-1)
        ENDDO
      ENDDO
    ENDDO
    DO JI=IIX+1,KIX
      DO JL=2,KLX
        DO JV=1,KVX
          ZBB=PB(JV,KSTA+JL-1)
          PBUFF(JV,1,JL)=PY(JV,1,JL+KSTA)*PM1(1,JL+KSTA)&
           &-ZBB*PBUFF(JV,1,JL-1)
        ENDDO
      ENDDO
    ENDDO
  ENDIF

ELSEIF (KT1 == -2) THEN

  DO JI=1,IIX,2
    DO JV=1,KVX
      PBUFF(JV,1,1)=PY(JV,1,1+KSTA)*PM1(1,1+KSTA)/PA(JV,1+KSTA)
      PBUFF(JV,2,1)=PY(JV,2,1+KSTA)*PM1(2,1+KSTA)/PA(JV,1+KSTA)
    ENDDO
  ENDDO
  DO JI=IIX+1,KIX
    DO JV=1,KVX
      PBUFF(JV,1,1)=PY(JV,1,1+KSTA)*PM1(1,1+KSTA)/PA(JV,1+KSTA)
    ENDDO
  ENDDO

  IF (KLX >= 2) THEN
    DO JI=1,IIX,2
      DO JL=2,KLX
        DO JV=1,KVX
          PBUFF(JV,1,JL)=(PY(JV,1,JL+KSTA)*PM1(1,JL+KSTA)&
           &-PB(JV,KSTA+JL-1)*PBUFF(JV,1,JL-1))/PA(JV,KSTA+JL)  
          PBUFF(JV,2,JL)=(PY(JV,2,JL+KSTA)*PM1(2,JL+KSTA)&
           &-PB(JV,KSTA+JL-1)*PBUFF(JV,2,JL-1))/PA(JV,KSTA+JL)
        ENDDO
      ENDDO
    ENDDO
    DO JI=IIX+1,KIX
      DO JL=2,KLX
        DO JV=1,KVX
          PBUFF(JV,1,JL)=(PY(JV,1,JL+KSTA)*PM1(1,JL+KSTA)&
           &-PB(JV,KSTA+JL-1)*PBUFF(JV,1,JL-1))/PA(JV,KSTA+JL)
        ENDDO
      ENDDO
    ENDDO
  ENDIF

ENDIF

! solves the linear system U.PYout=(Linv).PYin with Linv.PYin in PBUFF

IF (KT2 == 1) THEN

  DO JI=1,IIX,2
    PY(:,1,KLX+KSTA)=PBUFF(:,1,KLX)
    PY(:,2,KLX+KSTA)=PBUFF(:,2,KLX)
  ENDDO
  DO JI=IIX+1,KIX
    PY(:,1,KLX+KSTA)=PBUFF(:,1,KLX)
  ENDDO

  IF (KLX >= 2) THEN
    DO JI=1,IIX,2
      DO JL=KLX-1,1,-1
        DO JV=1,KVX
          ZBB=PC(JV,KSTA+JL)/PA(JV,KSTA+JL)
          PY(JV,1,JL+KSTA)=PBUFF(JV,1,JL)-ZBB*PY(JV,1,JL+1+KSTA)
          PY(JV,2,JL+KSTA)=PBUFF(JV,2,JL)-ZBB*PY(JV,2,JL+1+KSTA)
        ENDDO
      ENDDO
    ENDDO
    DO JI=IIX+1,KIX
      DO JL=KLX-1,1,-1
        DO JV=1,KVX
          ZBB=PC(JV,KSTA+JL)/PA(JV,KSTA+JL)
          PY(JV,1,JL+KSTA)=PBUFF(JV,1,JL)-ZBB*PY(JV,1,JL+1+KSTA)
        ENDDO
      ENDDO
    ENDDO

  ENDIF

ELSEIF (KT2 == 2) THEN

  DO JI=1,IIX,2
    DO JV=1,KVX
      PY(JV,1,KLX+KSTA)=PBUFF(JV,1,KLX)/PA(JV,KLX+KSTA)
      PY(JV,2,KLX+KSTA)=PBUFF(JV,2,KLX)/PA(JV,KLX+KSTA)
    ENDDO
  ENDDO
  DO JI=IIX+1,KIX
    DO JV=1,KVX
      PY(JV,1,KLX+KSTA)=PBUFF(JV,1,KLX)/PA(JV,KLX+KSTA)
    ENDDO
  ENDDO


  IF (KLX >= 2) THEN
    DO JI=1,IIX,2
      DO JL=KLX-1,1,-1
        DO JV=1,KVX
          PY(JV,1,JL+KSTA)=(PBUFF(JV,1,JL)&
           &-PC(JV,KSTA+JL)*PY(JV,1,JL+1+KSTA))/PA(JV,KSTA+JL)  
          PY(JV,2,JL+KSTA)=(PBUFF(JV,2,JL)&
           &-PC(JV,KSTA+JL)*PY(JV,2,JL+1+KSTA))/PA(JV,KSTA+JL)
        ENDDO
      ENDDO
    ENDDO
    DO JI=IIX+1,KIX
      DO JL=KLX-1,1,-1
        DO JV=1,KVX
           PY(JV,1,JL+KSTA)=(PBUFF(JV,1,JL)&
           &-PC(JV,KSTA+JL)*PY(JV,1,JL+1+KSTA))/PA(JV,KSTA+JL) 
        ENDDO
      ENDDO
    ENDDO
  ENDIF

ELSEIF (KT2 == 3) THEN

  DO JI=1,IIX,2
    PY(:,1,KLX+KSTA)=PBUFF(:,1,KLX)
    PY(:,2,KLX+KSTA)=PBUFF(:,2,KLX)
  ENDDO
  DO JI=IIX+1,KIX
    PY(:,1,KLX+KSTA)=PBUFF(:,1,KLX)
  ENDDO

  IF (KLX >= 2) THEN
    DO JI=1,IIX,2
      DO JL=KLX-1,1,-1
        DO JV=1,KVX
          ZBB=PC(JV,JL+KSTA)
          PY(JV,1,JL+KSTA)=PBUFF(JV,1,JL)-ZBB*PY(JV,1,JL+1+KSTA)
          PY(JV,2,JL+KSTA)=PBUFF(JV,2,JL)-ZBB*PY(JV,2,JL+1+KSTA)
        ENDDO
      ENDDO
    ENDDO
    DO JI=IIX+1,KIX
      DO JL=KLX-1,1,-1
        DO JV=1,KVX
          ZBB=PC(JV,JL+KSTA)
          PY(JV,1,JL+KSTA)=PBUFF(JV,1,JL)-ZBB*PY(JV,1,JL+1+KSTA)
        ENDDO
      ENDDO
    ENDDO
  ENDIF

ELSE
  CALL ABOR1('KT value in MXTURHDMULTNEW NOT IMPLEMENTED')
ENDIF
!      ----------------------------------------------------------------

!*       2.    FINAL MEMORY TRANSFER.
!              ----------------------

  DO JI=1,IIX,2
    DO JL=1,KLX
      DO JV=1,KVX
        PY(JV,1,JL+KSTA)=PY(JV,1,JL+KSTA)*PM2(1,JL+KSTA)
        PY(JV,2,JL+KSTA)=PY(JV,2,JL+KSTA)*PM2(2,JL+KSTA)
      ENDDO
    ENDDO
  ENDDO
  DO JI=IIX+1,KIX
    DO JL=1,KLX
      DO JV=1,KVX
        PY(JV,1,JL+KSTA)=PY(JV,1,JL+KSTA)*PM2(1,JL+KSTA)
      ENDDO
    ENDDO
  ENDDO
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MXTURHDMULTNEW',1,ZHOOK_HANDLE)
END SUBROUTINE MXTURHDMULTNEW

