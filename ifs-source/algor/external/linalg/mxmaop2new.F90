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

SUBROUTINE MXMAOP2NEW(PA1,KA,KAD,PB1,KB,KBD,PC1,KC,KCA,KAR,KAC,KBC)

!**** *MXMAOP - Optimize call to SGEMMX

!     Purpose.
!     --------
!        Make sure SGEMMX is called in a way to insure maximum optimization.
!        Does matrix product PC=PA*PB

!**   Interface.
!     ----------
!        CALL MXMAOP(PA,KA,KAD,PB,KB,KBD,PC,KC,KCA,KAR,KAC,KBC)

!        Explicit arguments : See SGEMMX documentaion.
!        --------------------
!         PA     - input matrix PA                                     (in)
!         KA     - memory jump between two lines in PA (generally 1)   (in)
!         KAD    - memory jump between two columns in PA               (in)
!         PB     - input matrix PB                                     (in)
!         KB     - memory jump between two lines in PB (generally 1)   (in)
!         KBD    - memory jump between two columns in PB               (in)
!         PC     - output matrix PC                                    (out)
!         KC     - memory jump between two lines in PC (generally 1)   (in)
!         KCA    - memory jump between two columns in PC               (in)
!         KAR    - number of useful lines of PA                        (in)
!         KAC    - number of useful columns of PA (and lines of PB)    (in)
!         KBC    - number of useful columns of PB                      (in)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.   SGEMMX in Cray library.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-01-28
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K. Yessad (Apr 2009): add comments.
!        J. Hague  (Oct 2012): Parallelise call to SGEMMX
!        R. El Khatib 03-Aug-2023 Workaround for bitwise reproducibility in single precision on NEC
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB, JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK, JPHOOK
USE OML_MOD   ,ONLY : OML_MAX_THREADS, OML_IN_PARALLEL

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(IN)    :: PA1(KAR,KAC) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KAD 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB1(KAC,KBC) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBD 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PC1(KAR,KBC) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KAR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KAC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBC

 CHARACTER         :: CLENV
real(kind=JPRB) :: PA(KAR*KAC)
real(kind=JPRB) :: PB(KAC*KBC)
real(kind=JPRB) :: PC(KAR*KBC)
integer(kind=JPIM):: jsp,jlev
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JJJ,JLEN,JT,JCHUNK

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MXMAOP2NEW',0,ZHOOK_HANDLE)

CALL GET_ENVIRONMENT_VARIABLE("matricealamain",CLENV)
!     ------------------------------------------------------------------

!*       1.       PERFORM LEGENDRE TRANFORM.
!                 --------------------------

do jsp=1,KAR
  do jlev=1,KAC
    PA(1+jsp-1+kar*(jlev-1))=PA1(jsp,jlev)
  enddo
enddo
do jsp=1,KAC
  do jlev=1,KBC
    PB(1+jsp-1+kac*(jlev-1))=PB1(jsp,jlev)
  enddo
enddo

IF (CLENV=='t') THEN
  CALL SIMPLE_DGEMM2NEW(PC,PA,KAR,KAC,&
    &PB,KAC,KBC)
ELSE
#ifdef __NEC__
! workaround for bitwise reproducibility : sequential call in single precision
IF(OML_IN_PARALLEL() .OR. .NOT.(JPRB==JPRD)) THEN
#else
IF(OML_IN_PARALLEL()) THEN 
#endif

  IF (KAR >= KBC) THEN
    CALL SGEMMX(KAR,KBC,KAC,1.0_JPRB,PA,KA,KAD,PB,KB,KBD,0.0_JPRB,PC,KC,KCA)
  ELSE
    CALL SGEMMX(KBC,KAR,KAC,1.0_JPRB,PB,KBD,KB,PA,KAD,KA,0.0_JPRB,PC,KCA,KC)
  ENDIF

ELSE

  JT=OML_MAX_THREADS()

  IF (KAR >= KBC) THEN
    JCHUNK=(KAR-1)/JT+1
!$OMP PARALLEL DO PRIVATE(JJJ,JLEN)
    DO JJJ=1,KAR,JCHUNK
      JLEN=MIN(JCHUNK,KAR-JJJ+1)
       IF(JLEN>0)  CALL SGEMMX(JLEN,KBC,KAC,1.0_JPRB,PA((JJJ-1)*KA+1),KA,KAD,PB,KB,KBD,0.0_JPRB,PC((JJJ-1)*KC+1),KC,KCA)
    ENDDO
!$OMP END PARALLEL DO 

  ELSE

    JCHUNK=(KBC-1)/JT+1
!$OMP PARALLEL DO PRIVATE(JJJ,JLEN)
    DO JJJ=1,KBC,JCHUNK
      JLEN=MIN(JCHUNK,KBC-JJJ+1)
      IF(JLEN>0) CALL SGEMMX(JLEN,KAR,KAC,1.0_JPRB,PB((JJJ-1)*KBD+1),KBD,KB,PA,KAD,KA,0.0_JPRB,PC((JJJ-1)*KCA+1),KCA,KC)
    ENDDO
!$OMP END PARALLEL DO 
  ENDIF
ENDIF
ENDIF
do jsp=1,KAR
  do jlev=1,KBC
    PC1(jsp,jlev)=PC(1+jsp-1+kar*(jlev-1))
  enddo
enddo

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MXMAOP2NEW',1,ZHOOK_HANDLE)

CONTAINS 

SUBROUTINE SIMPLE_DGEMM2NEW(PAB,PA,ligneA,colA,PB,ligneB,colB)

integer(kind=jpim)  :: ligneA,colA,ligneB,colB

REAL(KIND=JPRB)     :: PAB(ligneA,colB)
REAL(KIND=JPRB)     :: PA(ligneA,colA)
REAL(KIND=JPRB)     :: PB(ligneB,colB)

INTEGER(KIND=JPIM)  :: II, IJ, IK
INTEGER(KIND=JPIM)  :: NI, NJ, NK

NI = SIZE(PA, 1)
NJ = SIZE(PA, 2)
NK = SIZE(PB, 1)

PAB(:,:) = 0._JPRB

DO IK = 1, ligneA
  DO IJ = 1, colA
    DO II = 1, colB
      PAB(IK, II) = PAB(IK, II) + PA(IK, IJ)*PB(IJ, II)
    ENDDO
  ENDDO
ENDDO

END SUBROUTINE SIMPLE_DGEMM2NEW

END SUBROUTINE MXMAOP2NEW

