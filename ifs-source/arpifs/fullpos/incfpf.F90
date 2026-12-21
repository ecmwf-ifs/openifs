! (C) Copyright 1989- Meteo-France.

SUBROUTINE INCFPF(KNFG,KNFD,KFLDOFF,KBFA,KFPROMA,KFIELDS,KBLOCKS,KLAST,KGPG,KGPD,KGPIND,PREALG,PGP)

!**** *INCFPF* - includes gridpoint fields in the framework of Fullpos

!     Purpose.
!     --------
!       To transpose a field-distributed set of global gridpoint fields to a
!       gridpoint sliced and distributed set of fields

!**   Interface.
!     ----------
!        *CALL* *INCFPF*

!        Explicit arguments :
!        --------------------

!        KNFG   : Total number of fields in the current chunk
!        KNFD   : number of fields in the current chunk for each MPI task (in output arrays)
!        KFLDOFF: offset to the first local field for each MPI task
!        KBFA   : Absolute first field to be extracted
!        KFPROMA: size of cache blocks (in output array)
!        KFIELDS: Total number of fields (in output array)
!        KBLOCKS: Number of cache blocks (in output array)
!        KLAST  : last rank of each block (in output array)
!        KGPG   : global number of gridpoints (in output array)
!        KGPD   : number of gridpoints for each MPI task (in output arrays)
!        KGPIND : global address of each local gridpoint for each task
!        PREALG : field-distributed gridpoints (input)
!        PGP    : sliced and gridpoint-distributed fields (output)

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
!      03-Aug-2016 R. El Khatib *METEO-FRANCE* from extfpf

!     Modifications.
!     --------------
!      R. El Khatib 26-Aug-2022 Memory saving
!     -------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMMP0   , ONLY : MYPROC, NPRCIDS, NPROC
USE MPL_MODULE, ONLY : MPL_SEND, MPL_RECV, MPL_WAIT, JP_NON_BLOCKING_STANDARD, MPL_WAITANY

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
REAL(KIND=JPRB),    INTENT(IN)  :: PREALG(KGPG,KNFD(MYPROC))
REAL(KIND=JPRB),    INTENT(INOUT) :: PGP(KFPROMA,KFIELDS,KBLOCKS) 

!     -------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROC, IRSND, IOFFPROC, JI, JFLD, JFP, JBL
INTEGER(KIND=JPIM) :: IREQRCV(NPROC), IREQSND(NPROC) ! maximum possible number of recv/send requests
INTEGER(KIND=JPIM) :: IREQINDX(NPROC), JNR, INR, IRRCV, IOFF(NPROC)

REAL(KIND=JPRB) :: ZSENDBUF(KGPG*KNFD(MYPROC)) ! Send buffer
REAL(KIND=JPRB) :: ZRECVBUF(KGPD(MYPROC),KNFG) ! Recv buffer

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     -------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('INCFPF',0,ZHOOK_HANDLE)

!     -------------------------------------------------------------------------

!*     1. NON-BLOCKING PEER-TO-PEER COMMUNICATIONS
!         ----------------------------------------

!      1.1 Post recv first

IRRCV=0
DO JROC = 1, NPROC
  IF (KGPD(MYPROC)*KNFD(JROC) > 0 .AND. JROC /= MYPROC) THEN
    IRRCV=IRRCV+1
    IREQINDX(IRRCV)=JROC
    CALL MPL_RECV(ZRECVBUF(:,KFLDOFF(JROC)+1:KFLDOFF(JROC)+KNFD(JROC)), &
     & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQRCV(IRRCV), &
     & KSOURCE=NPRCIDS(JROC),KTAG=JROC,CDSTRING='INCFPF:')  
  ENDIF
ENDDO

!      1.2 pack and send chunks of fields

IOFF(1)=0
DO JROC=2,NPROC
  IOFF(JROC)=IOFF(JROC-1)+KGPD(JROC-1)
ENDDO

IRSND=0
IOFFPROC=0
DO JROC = 1, NPROC
  IF (KGPD(JROC)*KNFD(MYPROC) > 0 .AND. JROC /= MYPROC) THEN
    IRSND=IRSND+1
!$OMP PARALLEL DO PRIVATE(JFLD,JI)
    DO JFLD=1,KNFD(MYPROC)
      DO JI=1,KGPD(JROC)
        ZSENDBUF(JI+(JFLD-1)*KGPD(JROC)+IOFFPROC)=PREALG(KGPIND(JI+IOFF(JROC)),JFLD)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
    CALL MPL_SEND(ZSENDBUF(IOFFPROC+1:IOFFPROC+KGPD(JROC)*KNFD(MYPROC)), &
     & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=IREQSND(IRSND), &
     & KTAG=MYPROC,KDEST=NPRCIDS(JROC),CDSTRING='INCFPF:')  
    IOFFPROC=IOFFPROC+KGPD(JROC)*KNFD(MYPROC)
  ENDIF
ENDDO

!      1.3 Local contribution

!$OMP PARALLEL DO PRIVATE(JFLD,JBL,JFP) COLLAPSE(2)
DO JFLD=1,KNFD(MYPROC)
  DO JBL=1,KBLOCKS
    DO JFP=1,KLAST(JBL)
      PGP(JFP,KBFA-1+KFLDOFF(MYPROC)+JFLD,JBL)=PREALG(KGPIND(JFP+KFPROMA*(JBL-1)+IOFF(MYPROC)),JFLD)
    ENDDO
  ENDDO
ENDDO
!$OMP END PARALLEL DO

!      1.4 Wait for receive and unpack

DO JNR=1,IRRCV
  CALL MPL_WAITANY(KREQUEST=IREQRCV(1:IRRCV),KINDEX=INR,CDSTRING='INCFPF: WAIT FOR ANY RECVS')
  JROC=IREQINDX(INR)
!$OMP PARALLEL DO PRIVATE(JFLD,JBL,JFP) COLLAPSE(2)
  DO JFLD=KFLDOFF(JROC)+1,KFLDOFF(JROC)+KNFD(JROC)
    DO JBL=1,KBLOCKS
      DO JFP=1,KLAST(JBL)
        PGP(JFP,KBFA-1+JFLD,JBL)=ZRECVBUF(JFP+KFPROMA*(JBL-1),JFLD)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDDO

!      1.5 Wait completion of sends

IF (IRSND > 0) THEN
  CALL MPL_WAIT(KREQUEST=IREQSND(1:IRSND),CDSTRING='INCFPF: WAIT FOR SENDS')
ENDIF

!     -------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('INCFPF',1,ZHOOK_HANDLE)
END SUBROUTINE INCFPF
