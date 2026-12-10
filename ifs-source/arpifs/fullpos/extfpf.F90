! (C) Copyright 1989- Meteo-France.

SUBROUTINE EXTFPF(KNFG,KNFD,KFLDOFF,KBFA,KFPROMA,KFIELDS,KBLOCKS,KLAST,KGPG,KGPD,KGPIND,PGP,PREALG, &
 & LDUNDEF,PMASK,PUNDEF)

!**** *EXTFPF* - extracts gridpoint fields in the framework of Fullpos

!     Purpose.
!     --------
!       To transpose a gridpoint sliced and distributed set of fields to a 
!       field-distributed set of global gridpoint fields.

!**   Interface.
!     ----------
!        *CALL* *EXTFPF*

!        Explicit arguments :
!        --------------------

!        KNFG   : Total number of fields in the current chunk
!        KNFD   : number of fields in the current chunk for each MPI task (in output arrays)
!        KFLDOFF: offset to the first local field for each MPI task
!        KBFA   : Absolute first field to be extracted
!        KFPROMA: size of cache blocks (in input array)
!        KFIELDS: Total number of fields (in input array)
!        KBLOCKS: Number of cache blocks (in input array)
!        KLAST  : last rank of each block (in input array)
!        KGPG   : global number of gridpoints (in output array)
!        KGPD   : number of gridpoints for each MPI task (in input arrays)
!        KGPIND : global address of each local gridpoint for each task
!        PGP    : sliced and gridpoint-distributed fields (input)
!        PREALG : field-distributed gridpoints (output)
!        LDUNDEF: potentially undefined data in field, depending on the content of the PMASK argument 
!                 => pad missing data in output array with PUNDEF (optional)
!        PMASK  : binary mask for padding
!        PUNDEF : undefined value for padding for each field

!        Implicit arguments :
!        --------------------
!           See modules above.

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
!      01-Dec-2015 R. El Khatib *METEO-FRANCE* merge and optimization of the former extfpf + diwrgrfp

!     Modifications.
!     --------------
!      R. El Khatib 12-Aug-2016 waitany
!      R. El Khatib 06-Oct-2020 NFP_SYNC_LEVEL
!      R. El Khatib 26-Aug-2022 Memory saving (by the mean of a 1-D array KGPIND)
!      R. El Khatib 14-Jan-2020 Include padding option
!     -------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMMP0   , ONLY : MYPROC, NPRCIDS, NPROC
USE YOMFPC   , ONLY : NFP_SYNC_LEVEL
USE MPL_MODULE, ONLY : MPL_SEND, MPL_RECV, MPL_WAIT, JP_NON_BLOCKING_STANDARD, MPL_WAITANY, JP_BLOCKING_STANDARD

!     -------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)  :: KNFG 
INTEGER(KIND=JPIM), INTENT(IN)  :: KNFD(NPROC) 
INTEGER(KIND=JPIM), INTENT(IN)  :: KFLDOFF(NPROC) 
INTEGER(KIND=JPIM), INTENT(IN)  :: KBFA
INTEGER(KIND=JPIM), INTENT(IN)  :: KFPROMA
INTEGER(KIND=JPIM), INTENT(IN)  :: KFIELDS
INTEGER(KIND=JPIM), INTENT(IN)  :: KBLOCKS
INTEGER(KIND=JPIM), INTENT(IN)  :: KLAST(KBLOCKS)
INTEGER(KIND=JPIM), INTENT(IN)  :: KGPG 
INTEGER(KIND=JPIM), INTENT(IN)  :: KGPD(NPROC) 
INTEGER(KIND=JPIM), INTENT(IN)  :: KGPIND(KGPG) 
REAL(KIND=JPRB),    INTENT(IN)  :: PGP(KFPROMA,KFIELDS,KBLOCKS) 
REAL(KIND=JPRB),    INTENT(OUT) :: PREALG(KGPG,KNFD(MYPROC))
LOGICAL,            INTENT(IN),   OPTIONAL  :: LDUNDEF(KFIELDS)
REAL(KIND=JPRB),    INTENT(IN),   OPTIONAL  :: PMASK(KFPROMA,KBLOCKS) 
REAL(KIND=JPRB),    INTENT(IN),   OPTIONAL  :: PUNDEF(KFIELDS) 

!     -------------------------------------------------------------------------

LOGICAL :: LLPAD(KFIELDS)

INTEGER(KIND=JPIM) :: JROC, IRSND, IOFFPROC(NPROC), JI, JFLD, JFP, JBL
INTEGER(KIND=JPIM) :: ISIZERCV(NPROC) ! Size of received messages from each task
INTEGER(KIND=JPIM) :: IREQRCV(NPROC), IREQSND(NPROC) ! maximum possible number of recv/send requests
INTEGER(KIND=JPIM) :: IREQINDX(NPROC), JNR, INR, IRRCV, IOFF(NPROC)

INTEGER(KIND=JPIM) :: ISYNC_LEVEL ! 1 if non-blocking recv ; 0 if blocking recv

REAL(KIND=JPRB) :: ZSENDBUF(KGPD(MYPROC),KNFG) ! Send buffer
REAL(KIND=JPRB) :: ZRECVBUF(KGPG*KNFD(MYPROC)) ! Recv buffer

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     -------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EXTFPF',0,ZHOOK_HANDLE)

IF (NFP_SYNC_LEVEL == 1) THEN
  ISYNC_LEVEL=1
ELSEIF (NFP_SYNC_LEVEL == 0) THEN
  IF (KNFG > NPROC) THEN
    ISYNC_LEVEL=1 ! well-balanced distribution => non-blocking recv is safe
  ELSE
    ISYNC_LEVEL=0 ! poorly-balanced distribution => use blocking recv to avoid a data flood
  ENDIF
ELSE
  ISYNC_LEVEL=0
ENDIF

IF (KGPG < SUM(KGPD(:))) THEN
  CALL ABOR1('EXTFPF : KGPG < SUM(KGPD(:)')
ENDIF
!     -------------------------------------------------------------------------

!*     0. CHECK FOR PADDING
!         -----------------

LLPAD(:)=.FALSE.
IF (PRESENT(LDUNDEF)) THEN
  LLPAD(:)=LDUNDEF(:)
  IF (ANY(LLPAD(:))) THEN
    IF (.NOT.(PRESENT(PMASK).AND.PRESENT(PUNDEF))) THEN
      CALL ABOR1('EXTFPF : BOTH PMASK AND PUNDEF MUST BE PRESENT IF PADDING IS ACTIVE')
    ENDIF
  ENDIF
ENDIF


!*     1. NON-BLOCKING PEER-TO-PEER COMMUNICATIONS
!         ----------------------------------------

!      1.1 Post recv first

IOFFPROC(1)=0
ISIZERCV(1)=KGPD(1)*KNFD(MYPROC)
DO JROC = 2, NPROC
  ISIZERCV(JROC)=KGPD(JROC)*KNFD(MYPROC)
  IOFFPROC(JROC)=IOFFPROC(JROC-1)+ISIZERCV(JROC-1)
ENDDO
IRRCV=0
DO JROC = 1, NPROC
  IF (ISIZERCV(JROC) > 0 .AND. JROC /= MYPROC) THEN
    IRRCV=IRRCV+1
    IREQINDX(IRRCV)=JROC
    IF (ISYNC_LEVEL >= 1) THEN
      CALL MPL_RECV(ZRECVBUF(IOFFPROC(JROC)+1:IOFFPROC(JROC)+ISIZERCV(JROC)), &
       & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQRCV(IRRCV), &
       & KOUNT=ISIZERCV(JROC),KSOURCE=NPRCIDS(JROC),KTAG=JROC,CDSTRING='EXTFPF:')  
    ENDIF
  ENDIF
ENDDO

!      1.2 pack and send chunks of fields

IRSND=0
DO JROC = 1, NPROC
  IF (KGPD(MYPROC)*KNFD(JROC) > 0 .AND. JROC /= MYPROC) THEN
    IRSND=IRSND+1
    IF (ALL(LLPAD(KFLDOFF(JROC)+1:KFLDOFF(JROC)+KNFD(JROC)))) THEN
!$OMP PARALLEL DO PRIVATE(JFLD,JBL,JFP) COLLAPSE(2)
      DO JFLD=KFLDOFF(JROC)+1,KFLDOFF(JROC)+KNFD(JROC)
        DO JBL=1,KBLOCKS
          DO JFP=1,KLAST(JBL)
            ZSENDBUF(JFP+KFPROMA*(JBL-1),JFLD)= &
             & PUNDEF(KBFA-1+JFLD)*(1._JPRB-PMASK(JFP,JBL)) + PGP(JFP,KBFA-1+JFLD,JBL)*PMASK (JFP,JBL)
          ENDDO
        ENDDO
      ENDDO
!$OMP END PARALLEL DO
    ELSEIF (ANY(LLPAD(KFLDOFF(JROC)+1:KFLDOFF(JROC)+KNFD(JROC)))) THEN
!$OMP PARALLEL DO PRIVATE(JFLD,JBL,JFP)
      DO JFLD=KFLDOFF(JROC)+1,KFLDOFF(JROC)+KNFD(JROC)
        IF (LLPAD(JFLD)) THEN
          DO JBL=1,KBLOCKS
            DO JFP=1,KLAST(JBL)
              ZSENDBUF(JFP+KFPROMA*(JBL-1),JFLD)= &
               & PUNDEF(KBFA-1+JFLD)*(1._JPRB-PMASK(JFP,JBL)) + PGP(JFP,KBFA-1+JFLD,JBL)*PMASK (JFP,JBL)
            ENDDO
          ENDDO
        ELSE
          DO JBL=1,KBLOCKS
            DO JFP=1,KLAST(JBL)
              ZSENDBUF(JFP+KFPROMA*(JBL-1),JFLD)=PGP(JFP,KBFA-1+JFLD,JBL)
            ENDDO
          ENDDO
        ENDIF
      ENDDO
!$OMP END PARALLEL DO
    ELSE
!$OMP PARALLEL DO PRIVATE(JFLD,JBL,JFP)
      DO JFLD=KFLDOFF(JROC)+1,KFLDOFF(JROC)+KNFD(JROC)
        DO JBL=1,KBLOCKS
          DO JFP=1,KLAST(JBL)
            ZSENDBUF(JFP+KFPROMA*(JBL-1),JFLD)=PGP(JFP,KBFA-1+JFLD,JBL)
          ENDDO
        ENDDO
      ENDDO
!$OMP END PARALLEL DO
    ENDIF
    CALL MPL_SEND(ZSENDBUF(:,KFLDOFF(JROC)+1:KFLDOFF(JROC)+KNFD(JROC)), &
     & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQSND(IRSND), &
     & KTAG=MYPROC,KDEST=NPRCIDS(JROC),CDSTRING='EXTFPF:')  
  ENDIF
ENDDO

!      1.3 Local contribution

IOFF(1)=0
DO JROC=2,NPROC
  IOFF(JROC)=IOFF(JROC-1)+KGPD(JROC-1)
ENDDO

IF (ALL(LLPAD(KFLDOFF(MYPROC)+1:KFLDOFF(MYPROC)+KNFD(MYPROC)))) THEN
!$OMP PARALLEL DO PRIVATE(JFLD,JBL,JFP) COLLAPSE(2)
  DO JFLD=1,KNFD(MYPROC)
    DO JBL=1,KBLOCKS
      DO JFP=1,KLAST(JBL)
        PREALG(KGPIND(JFP+KFPROMA*(JBL-1)+IOFF(MYPROC)),JFLD)= &
         & PUNDEF(KBFA-1+KFLDOFF(MYPROC)+JFLD)*(1._JPRB-PMASK(JFP,JBL)) + PGP(JFP,KBFA-1+KFLDOFF(MYPROC)+JFLD,JBL)*PMASK (JFP,JBL)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ELSEIF (ANY(LLPAD(KFLDOFF(MYPROC)+1:KFLDOFF(MYPROC)+KNFD(MYPROC)))) THEN
!$OMP PARALLEL DO PRIVATE(JFLD,JBL,JFP)
  DO JFLD=1,KNFD(MYPROC)
    IF (LLPAD(KFLDOFF(MYPROC)+JFLD)) THEN
      DO JBL=1,KBLOCKS
        DO JFP=1,KLAST(JBL)
          PREALG(KGPIND(JFP+KFPROMA*(JBL-1)+IOFF(MYPROC)),JFLD)= &
           & PUNDEF(KBFA-1+KFLDOFF(MYPROC)+JFLD)*(1._JPRB-PMASK(JFP,JBL)) + PGP(JFP,KBFA-1+KFLDOFF(MYPROC)+JFLD,JBL)*PMASK (JFP,JBL)
        ENDDO
      ENDDO
    ELSE
      DO JBL=1,KBLOCKS
        DO JFP=1,KLAST(JBL)
          PREALG(KGPIND(JFP+KFPROMA*(JBL-1)+IOFF(MYPROC)),JFLD)=PGP(JFP,KBFA-1+KFLDOFF(MYPROC)+JFLD,JBL)
        ENDDO
      ENDDO
    ENDIF
  ENDDO
!$OMP END PARALLEL DO
ELSE
!$OMP PARALLEL DO PRIVATE(JFLD,JBL,JFP) COLLAPSE(2)
  DO JFLD=1,KNFD(MYPROC)
    DO JBL=1,KBLOCKS
      DO JFP=1,KLAST(JBL)
        PREALG(KGPIND(JFP+KFPROMA*(JBL-1)+IOFF(MYPROC)),JFLD)=PGP(JFP,KBFA-1+KFLDOFF(MYPROC)+JFLD,JBL)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!      1.4 Wait for receive and unpack

DO JNR=1,IRRCV
  IF (ISYNC_LEVEL >= 1) THEN
    CALL MPL_WAITANY(KREQUEST=IREQRCV(1:IRRCV),KINDEX=INR,CDSTRING='EXTFPF: WAIT FOR ANY RECVS')
    JROC=IREQINDX(INR)
  ELSE
    JROC=IREQINDX(JNR)
    CALL MPL_RECV(ZRECVBUF(IOFFPROC(JROC)+1:IOFFPROC(JROC)+ISIZERCV(JROC)), &
     & KMP_TYPE=JP_BLOCKING_STANDARD,KREQUEST=IREQRCV(JNR), &
     & KOUNT=ISIZERCV(JROC),KSOURCE=NPRCIDS(JROC),KTAG=JROC,CDSTRING='EXTFPF:')  
  ENDIF
!$OMP PARALLEL DO PRIVATE(JFLD,JI)
  DO JFLD=1,KNFD(MYPROC)
    DO JI=1,KGPD(JROC)
      PREALG(KGPIND(JI+IOFF(JROC)),JFLD)=ZRECVBUF(JI+(JFLD-1)*KGPD(JROC)+IOFFPROC(JROC))
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDDO

!      1.5 Wait completion of sends

IF (IRSND > 0) THEN
  CALL MPL_WAIT(KREQUEST=IREQSND(1:IRSND),CDSTRING='EXTFPF: WAIT FOR SENDS')
ENDIF

!     -------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EXTFPF',1,ZHOOK_HANDLE)
END SUBROUTINE EXTFPF
