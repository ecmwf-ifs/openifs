! (C) Copyright 1989- Meteo-France.

SUBROUTINE IOSERV_WRHFP(YDFPGEO,KFPDOM,KNFG,CDCONF,YDFLDSC,PFPBUF,YDFACTX,PTSTEP)

!**** *IOSERV_WRHFP*  - OFFLOADING OF FULLPOS GRIDPOINT IOs TO THE IO SERVER

!     PURPOSE.
!     --------
!        Invoke IO server with fullpos structures

!**   INTERFACE.
!     ----------
!       *CALL* *IOSERV_WRHFP(...)*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KFPDOM : number of subdomains
!        KNFG   : total number of fields
!        CDCONF : configuration of work

!        IMPLICIT ARGUMENTS
!        --------------------
!         See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION
!     Core data is extracted from all processors 
!              and distributed to NSTROUT processors 
!     (Core data + Extension zone) is packed by NSTROUT processors
!     (Core data + Extension zone) is written out to file by 1 processor

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 98-07-07

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-03-16 IDATEF(10)=time of previous event; N3DINI for tests
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      R. El Khatib : 05-02-22 Change interface to SUPPDATE
!      R. El Khatib : 05-03-03 Prints out limited with epsilon(1.)
!      R. El Khatib : 12-Jan-2009 Bugfix on top of the prints above
!      G. Kerdraon: 10-09-02 IDTIME: read date from model if L_READ_MODEL_DATE=.TRUE.
!      P. Marguinaud: 27-May-2010 One output file per NSTROUT proc (NDISTIO==1)
!      P. Marguinaud: 27-May-2010 One output file per NSTROUT proc (NDISTIO(1)==1)
!      D. Degrauwe (Feb 2012) : Boyd periodization
!      P. Marguinaud: 26-Apr-2012 Call IO server
!      P. Marguinaud: 06-Jun-2012 Set date in FA units used for compression
!      P. Marguinaud: 11-Sep-2012 Refactor using IOFLDDESC_MOD, WRGP2FAFP
!      R. El Khatib 20-Aug-2012 GAUXBUF removed and replaced by HFPBUF
!      R. El Khatib 31-Aug-2012 new E-zone management
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      P. Marguinaud: 08-Feb-2013 Add LDCLOSE argument
!      R. El Khatib 10-Jul-2013 case N3DINI > 1
!      P. Marguinaud: 10-Oct-2013 Use FACTX
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      R. El Khatib 20-Nov-2015 move out computation of norms unless use of IO-server
!      R. El Khatib 10-Dec-2015 KDATEF, CDFPFN
!      R. El Khatib 12-Aug-2016 cleaning
!      R. El Khatib 21-Nov-2022 use implicit padding option
!     ------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK, JPHOOK

USE YOMFPGEO, ONLY : TFPGEO
USE YOMIO_SERV, ONLY : IO_SERV_C001
USE IOFLDDESC_MOD, ONLY : IOFLDDESC
USE YOMTAG, ONLY : MTAG_MFIO_WRHFP

USE EXTFPSELECT_MOD, ONLY : EXTFPSELECT
USE YOMIO_SERV_HDR,      ONLY : NIO_SERV_HDR_IDOM_FPA
USE YOMIO_SERV_MAP_PLAN, ONLY : IO_SERV_SEND_PLAN
USE FACTX_MOD, ONLY : FACTX

IMPLICIT NONE

TYPE (TFPGEO),      INTENT(IN) :: YDFPGEO
INTEGER(KIND=JPIM), INTENT(IN) :: KFPDOM
INTEGER(KIND=JPIM), INTENT(IN) :: KNFG
CHARACTER (LEN=1),  INTENT(IN) :: CDCONF 
TYPE (IOFLDDESC),   INTENT(IN) :: YDFLDSC(KNFG)
REAL(KIND=JPRB),    INTENT(IN) :: PFPBUF(YDFPGEO%NFPROMA,KNFG,YDFPGEO%NFPBLOCS)
TYPE (FACTX),       INTENT(IN) :: YDFACTX(KFPDOM)
REAL (KIND=JPRB),   INTENT(IN), OPTIONAL :: PTSTEP

#include "io_serv_log.intfb.h"
#include "io_serv_map_send_part1.intfb.h"
#include "io_serv_map_send_part2.intfb.h"

TYPE (IO_SERV_SEND_PLAN)         :: YLIOSMPP
REAL(KIND=JPRB) :: ZTSTEP

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

! PREPARE FOR EXTRACTING DATA AND WRITING OUT TO FILE

IF (LHOOK) CALL DR_HOOK('IOSERV_WRHFP',0,ZHOOK_HANDLE)

ASSOCIATE(NFPRGPL=>YDFPGEO%NFPRGPL, NFPRGPG=>YDFPGEO%NFPRGPG)

IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrhfp', 1_JPIM) 

IO_SERV_C001%IDATEF = YDFACTX (1)%IDATEF
ZTSTEP=0._JPRB
IF (PRESENT (PTSTEP)) THEN
  ZTSTEP = PTSTEP
ENDIF
CALL IO_SERV_MAP_SEND_PART1(IO_SERV_C001, NFPRGPL, NFPRGPG, YDFLDSC, MTAG_MFIO_WRHFP+ICHAR(CDCONF), YLIOSMPP, & 
 & KDOM_TYPE=NIO_SERV_HDR_IDOM_FPA,PIOPROC1=IO_SERV_C001%PIOPROC1_FLP,PIOPROC2=IO_SERV_C001%PIOPROC2_FLP,PTSTEP=ZTSTEP)
CALL EXTFPSELECT (YDFPGEO,YDFLDSC,YLIOSMPP%YLBUFD, PFPBUF)
CALL IO_SERV_MAP_SEND_PART2 (IO_SERV_C001, YLIOSMPP)

IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrhfp', 2_JPIM)

END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('IOSERV_WRHFP',1,ZHOOK_HANDLE)

END SUBROUTINE IOSERV_WRHFP
