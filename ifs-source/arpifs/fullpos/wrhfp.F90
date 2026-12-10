! (C) Copyright 1989- Meteo-France.

SUBROUTINE WRHFP(KFPXFLD,YDFPGEO,KFPDOM,YDFPOPH,YDVAB,YDFPUSERGEO,KNFG,CDFPFN,&
 & YDFLDSC,YDFACTX,PFPBUF,PFPBUF_ALT,LDNORM,LDWRITE,CDCONF)

!**** *WRHFP*  - WRITE OUT THE HORIZONTALLY POST-PROCESSED FIELDS TO
!                ARPEGE/ALADIN FILES

!     PURPOSE.
!     --------
!        Extract the post-processed fields, sort out the output points for
!        each domain, then write records on files.

!**   INTERFACE.
!     ----------
!       *CALL* *WRHFP(...)*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KFPXFLD : maximum number of fields to extract at a time
!        KFPDOM : number of subdomains
!        KNFG   : total number of fields
!        PFPBUF : NFPROMA-blocked input data array
!        PFPBUF_ALT : non-blocked input data array (specifically for Surfex input)
!        either PFPBUF or PFPBUF_ALT should be present, exclusively
!        LDNORM : output norms
!        LDWRITE : output files
!        CDCONF : configuration of I/Os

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
!      R. El Khatib 14-Nov-2022 merge wrgp2fafp into wrhfp
!     ------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK, JPHOOK

USE YOMMP0        ,ONLY : MYPROC, NSTROUT, NPROC
USE TYPE_FAOPH,    ONLY : TFAOPH
USE TYPE_FPUSERGEO,ONLY : TFPUSERGEO
USE YOMFPGEO,      ONLY : TFPGEO
USE YOMVERT,       ONLY : TVAB
USE IOFLDDESC_MOD, ONLY : IOFLDDESC
USE IOCPTDESC_MOD, ONLY : IOCPTDESC, NNAMELEN
USE YOMTAG        ,ONLY : MTAG_MFIO_WRHFP
USE FACTX_MOD     ,ONLY : FACTX
USE FPGPNORM_MOD  ,ONLY : FPGPNORMX
USE MPL_MODULE    ,ONLY : MPL_BARRIER

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KFPXFLD
TYPE (TFPGEO),      INTENT(IN), TARGET :: YDFPGEO
INTEGER(KIND=JPIM), INTENT(IN) :: KFPDOM
TYPE (TFAOPH),      INTENT(IN) :: YDFPOPH(KFPDOM)
TYPE(TVAB),         INTENT(IN) :: YDVAB
TYPE (TFPUSERGEO),  INTENT(IN) :: YDFPUSERGEO(KFPDOM)
INTEGER(KIND=JPIM), INTENT(IN) :: KNFG
CHARACTER (LEN=*),  INTENT(IN) :: CDFPFN(KFPDOM)
TYPE (IOFLDDESC),   INTENT(IN) :: YDFLDSC(KNFG)
TYPE (FACTX),       INTENT(INOUT) :: YDFACTX(KFPDOM)
REAL(KIND=JPRB),    INTENT(IN), OPTIONAL :: PFPBUF(YDFPGEO%NFPROMA,KNFG,YDFPGEO%NFPBLOCS)
REAL(KIND=JPRB),    INTENT(IN), TARGET, OPTIONAL :: PFPBUF_ALT(YDFPGEO%NFPRGPL,KNFG)
LOGICAL,            INTENT(IN), OPTIONAL :: LDNORM
LOGICAL,            INTENT(IN), OPTIONAL :: LDWRITE
CHARACTER(LEN=*),   INTENT(IN), OPTIONAL :: CDCONF

#include "sumpioh.intfb.h"
#include "extfpf.intfb.h"
#include "prepacka.intfb.h"
#include "wrgathflnm.intfb.h"

#include "abor1.intfb.h"

! IPROMA   : chunk size
! INFG   : global number of fields in the current chunk
! INFD   : local number of fields in chunk for each task
! INFL   : local number of fields in chunk for the current task
! IFLDOFF: fields offset after distribution among NSTROUT tasks.
! IZVAL  : number of points in the global output array to be written out on file(s), 
!          overdimensionned by 2 for safety with packing (not-packed fields are bigger by 2 points in FA !)

INTEGER(KIND=JPIM) :: IPROMA, JFGLO, INFL, INFG, INFD (NPROC), IFLDOFF (NPROC), JDOM, IZVAL, ISTFLD, IENDFLD, JFLDL, IOFF
INTEGER(KIND=JPIM) :: IPTR(KFPDOM)
INTEGER (KIND=JPIM) :: ILAST(1), IFIELDINDEX(KNFG), IOFFD(NPROC)
INTEGER(KIND=JPIM), ALLOCATABLE :: IMASKG(:,:)
TYPE (IOCPTDESC), ALLOCATABLE :: YLCPDSCG(:,:)
REAL (KIND=JPRB), POINTER :: ZGPBUF(:,:,:), ZGPMASK(:,:)
REAL (KIND=JPRB), ALLOCATABLE :: ZFPG (:,:)
REAL (KIND=JPRB), ALLOCATABLE :: ZDATA(:,:)
TYPE (IOCPTDESC), ALLOCATABLE :: YLCPDSC(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IMASK(:,:)
LOGICAL :: LLNORM, LLWRITE
INTEGER(KIND=JPIM) :: INFDG(NPROC), IFLDOFFG(NPROC), JROC
TYPE (FACTX) :: YLFACTX(KFPDOM)
CHARACTER (LEN=NNAMELEN) :: CLNOMA(KNFG)
INTEGER (KIND=JPIM)      :: ILNOMA(KNFG), ILPRFU, ILSUFU, INCHIF
CHARACTER(LEN=8) :: CLEVEL

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

! PREPARE FOR EXTRACTING DATA AND WRITING OUT TO FILE

IF (LHOOK) CALL DR_HOOK('WRHFP',0,ZHOOK_HANDLE)
ASSOCIATE(NFPRGPLX=>YDFPGEO%NFPRGPLX, NFPRGPL=>YDFPGEO%NFPRGPL, NFPRGPNUM=>YDFPGEO%NFPRGPNUM, NFPEND=>YDFPGEO%NFPEND,&
 & NFPRGPIND=>YDFPGEO%NFPRGPIND,NFPRGPG=>YDFPGEO%NFPRGPG,NFPROMA=>YDFPGEO%NFPROMA,NFPBLOCS=>YDFPGEO%NFPBLOCS, &
 & RFPMASK=>YDFPGEO%RFPMASK,NFPSIZEG=>YDFPUSERGEO%NFPSIZEG)

LLNORM=.TRUE.
IF (PRESENT(LDNORM)) THEN
  LLNORM=LDNORM
ENDIF

LLWRITE=.TRUE.
IF (PRESENT(LDWRITE)) THEN
  LLWRITE=LDWRITE
ENDIF

! Maximum size of fields chunks 
IF (KFPXFLD <= 0) THEN
  IPROMA = KNFG
ELSE
  IPROMA = KFPXFLD
ENDIF

IF (LLWRITE) THEN
  IZVAL=MAXVAL(YDFLDSC(:)%NSIZPK)
ELSE
  IZVAL=1 ! 0 could be even better ... but I am scared of going into trouble ;-) REK.
ENDIF

IPTR(1)=1
DO JDOM = 2, KFPDOM
  IPTR(JDOM)=IPTR(JDOM-1)+NFPSIZEG(JDOM-1)
ENDDO

IF (LLNORM) THEN
  ! Global norms management : gather information over all chunks in order to print out norms in a reproducible order :
  ! Number of fields on each task over all chunks :
  INFDG(:)=0
  DO JFGLO = 1, KNFG, IPROMA
    INFG=MIN(IPROMA,KNFG-JFGLO+1)
    CALL SUMPIOH (NPROC,NSTROUT,INFG,INFD,IFLDOFF)
    DO JROC=1,NPROC
      INFDG(JROC)=INFDG(JROC)+INFD(JROC)
    ENDDO
  ENDDO
  ! Offset of fields for each task after all chunks are concatenated :
  IFLDOFFG(1)=0
  DO JROC=2,NPROC
    IFLDOFFG(JROC)=IFLDOFFG(JROC-1)+INFDG(JROC-1)
  ENDDO
  ! Global field index :
  IOFFD(:)=0
  DO JFGLO = 1, KNFG, IPROMA
    INFG=MIN(IPROMA,KNFG-JFGLO+1)
    CALL SUMPIOH (NPROC,NSTROUT,INFG,INFD,IFLDOFF)
    DO JROC=1,NPROC
      DO JFLDL= 1,INFD(JROC)
        IFIELDINDEX(IFLDOFF(JROC)+(JFGLO-1)+JFLDL)=IFLDOFFG(JROC)+IOFFD(JROC)+JFLDL
      ENDDO
      IOFFD(JROC)=IOFFD(JROC)+INFD(JROC)
    ENDDO
  ENDDO
  ! descriptors for the current task, where chunks are concatenated
  ALLOCATE(YLCPDSCG(INFDG(MYPROC),KFPDOM))
  ALLOCATE(IMASKG(INFDG(MYPROC),KFPDOM))
  ! needs to compute the name of fields (computed while pre-packing) for the norms in a strict manner, 
  ! whether pre-packing occurs or not :
  DO JFGLO=1,KNFG
    ILPRFU=LEN_TRIM(YDFLDSC(JFGLO)%CPREF)
    IF (YDFLDSC(JFGLO)%ILEVG <= 0) THEN
      INCHIF=0
    ELSE
      SELECT CASE (CDCONF)
        CASE ('P')
          INCHIF=5
          IF (YDFLDSC(JFGLO)%ILEVG > 100000) THEN
            ! Avoid confusion at very high altitude. REK
            INCHIF=0
          ENDIF
        CASE ('H')
          INCHIF=5
        CASE ('F')
          INCHIF=4
        CASE DEFAULT
          INCHIF=3
      END SELECT
    ENDIF
    IF (INCHIF /= 0) THEN
      WRITE (UNIT=CLEVEL,FMT='(I8.8)') YDFLDSC(JFGLO)%ILEVG
      ILSUFU=MIN(NNAMELEN-ILPRFU-INCHIF,LEN_TRIM(YDFLDSC(JFGLO)%CSUFF))
      CLNOMA(JFGLO)=YDFLDSC(JFGLO)%CPREF(1:ILPRFU)//CLEVEL(9-INCHIF:8)//YDFLDSC(JFGLO)%CSUFF(1:ILSUFU)
      ILNOMA(JFGLO)=LEN_TRIM(CLNOMA(JFGLO))
    ELSE
      ILSUFU=MIN(NNAMELEN-ILPRFU-INCHIF,LEN_TRIM(YDFLDSC(JFGLO)%CSUFF))
      CLNOMA(JFGLO)=YDFLDSC(JFGLO)%CPREF(1:ILPRFU)//YDFLDSC(JFGLO)%CSUFF(1:ILSUFU)
      ILNOMA(JFGLO)=LEN_TRIM(CLNOMA(JFGLO))
    ENDIF
  ENDDO
  IOFF=0
ENDIF

CALL MPL_BARRIER (CDSTRING='WRHFP:')

DO JFGLO = 1, KNFG, IPROMA

  INFG=MIN(IPROMA,KNFG-JFGLO+1)
  CALL SUMPIOH (NPROC,NSTROUT,INFG,INFD,IFLDOFF)
  INFL = INFD(MYPROC)
  ISTFLD=JFGLO+IFLDOFF(MYPROC)
  IENDFLD=JFGLO+IFLDOFF(MYPROC)+INFL-1

  IF (.NOT.ALLOCATED(ZFPG)) THEN
    ALLOCATE(ZFPG(NFPRGPG,INFL))
    ALLOCATE(ZDATA(IZVAL,INFL))
    ALLOCATE(YLCPDSC(INFL,KFPDOM))
    ALLOCATE(IMASK(INFL,KFPDOM))
  ELSEIF(ALLOCATED(ZFPG) .AND. INFL /= SIZE(ZFPG,DIM=2)) THEN
    DEALLOCATE(ZFPG)
    DEALLOCATE(ZDATA)
    DEALLOCATE(YLCPDSC)
    DEALLOCATE(IMASK)
    ALLOCATE(ZFPG (NFPRGPG,INFL))
    ALLOCATE(ZDATA(IZVAL,INFL))
    ALLOCATE(YLCPDSC(INFL,KFPDOM))
    ALLOCATE(IMASK(INFL,KFPDOM))
  ENDIF
  
  ! NB : RFPMASK is the geographical mask, while IMASK is the output fields/domains selector.

  IF (PRESENT(PFPBUF).AND..NOT.PRESENT(PFPBUF_ALT)) THEN
    CALL EXTFPF(INFG,INFD,IFLDOFF,JFGLO,NFPROMA,KNFG,NFPBLOCS,NFPEND,NFPRGPG,NFPRGPNUM,NFPRGPIND,PFPBUF, &
     & ZFPG,LDUNDEF=YDFLDSC(:)%LUNDF,PMASK=RFPMASK,PUNDEF=YDFLDSC(:)%XUNDF)
    ! & ZFPG)
    ! Norms computation, old style :
    ! Extract the whole fields, where the masked points have been computed as if they were
    ! on the border of the domain. So that they will have physical values and the extraction of 
    ! only "defined" values below in fpgpnormx will have no impact (undefined value = huge) :
    ! Since the purpose of this modification is to use a common call to extfpf for the output files
    ! and the norms, its not possible to keep that old norms computation style.
    ! The impact should be limited to the case lwiderdom=.true., anyway. REK 
  ELSEIF (PRESENT(PFPBUF_ALT).AND..NOT.PRESENT(PFPBUF)) THEN
    ZGPBUF(1:NFPRGPL,1:KNFG,1:1) => PFPBUF_ALT
    !Nvidia's compiler NVHPC 23.11 is not able to compile this statement when
    !using the associate, so don't use until the compiler is fixed
    !ZGPMASK(1:NFPRGPL,1:1) => RFPMASK
    ZGPMASK(1:NFPRGPL,1:1) => YDFPGEO%RFPMASK
    ILAST(1)=NFPRGPL
    CALL EXTFPF(INFG,INFD,IFLDOFF,JFGLO,NFPRGPL,KNFG,1,ILAST,NFPRGPG,NFPRGPNUM,NFPRGPIND,ZGPBUF,ZFPG, &
     & LDUNDEF=YDFLDSC(:)%LUNDF,PMASK=ZGPMASK,PUNDEF=YDFLDSC(:)%XUNDF)
  ELSE
    CALL ABOR1('WRHFP : EITHER PFPBUF OR PFPBUF_ALT SHOULD BE PRESENT, AND EXCLUSIVELY.')
  ENDIF

  DO JDOM=1,KFPDOM
    DO JFLDL= 1,INFL
      IMASK(JFLDL,JDOM)=IBITS(YDFLDSC(JFLDL+ISTFLD-1)%IFPMASK,JDOM-1,1)
    ENDDO
  ENDDO

  IF (LLNORM) THEN
    DO JDOM = 1, KFPDOM
      CALL FPGPNORMX (ZFPG(IPTR(JDOM):IPTR(JDOM)+NFPSIZEG(JDOM)-1,:),&
       & YLCPDSC(:,JDOM)%ZAVE,YLCPDSC(:,JDOM)%ZMIN,YLCPDSC(:,JDOM)%ZMAX,&
       & LDUNDF=YDFLDSC(ISTFLD:IENDFLD)%LUNDF,PUNDEF=YDFLDSC(ISTFLD:IENDFLD)%XUNDF,&
       & KMASK=IMASK(:,JDOM),PEPSILON=EPSILON(1._JPRB))
    ENDDO
  ENDIF

  IF (LLWRITE .AND. INFL > 0) THEN
    ! Pack data prior to I/Os :
    CALL PREPACKA (YDFACTX(:),KFPDOM,YDFLDSC(ISTFLD:IENDFLD),INFL,YLCPDSC,IPTR(:), &
     & NFPSIZEG(:),YDFPOPH(:),ZFPG,ZDATA,KMASK=IMASK)
  ENDIF

  IF (LLNORM) THEN
    ! Gather local descriptors & norms :
    DO JDOM = 1, KFPDOM
      YLCPDSCG(IOFF+1:IOFF+INFL,JDOM)=YLCPDSC(1:INFL,JDOM)
      IMASKG  (IOFF+1:IOFF+INFL,JDOM)=IMASK(1:INFL,JDOM)
      YLCPDSCG(IOFF+1:IOFF+INFL,JDOM)%CNOMA=CLNOMA(ISTFLD:IENDFLD)
      YLCPDSCG(IOFF+1:IOFF+INFL,JDOM)%ILNOMA=ILNOMA(ISTFLD:IENDFLD)
    ENDDO
    IOFF=IOFF+INFL
  ENDIF

  IF (LLWRITE) THEN
    ! Write out output files without norms :
    CALL WRGATHFLNM(YDVAB,KFPDOM,INFL,IZVAL,INFD,IFLDOFF,ZDATA,YLCPDSC, &
     & YDFPOPH,CDFPFN,KPTR=IPTR,KMASK=IMASK,YDFACTXS=YDFACTX, &
     & LDNORM=.FALSE., &
     & KTAG=MTAG_MFIO_WRHFP,CDDOMNAMES=YDFPUSERGEO%CFPDOM,YDFPUSERGEO=YDFPUSERGEO)
  ENDIF

  IF (((JFGLO+IPROMA) < KNFG) .AND. (NPROC > 1)) CALL MPL_BARRIER (CDSTRING='WRHFP:')

ENDDO

! Write out gathered norms over all chunks :
IF (LLNORM) THEN
  ! Use a local copy of this structure in order to overwrite the IO options
  ! so that norms only are considered, and not the fields data.
  YLFACTX=YDFACTX
  YLFACTX%YIOOPTS%LDOW1=.FALSE.
  CALL WRGATHFLNM(YDVAB,KFPDOM,INFDG(MYPROC),IZVAL,INFDG,IFLDOFFG,ZDATA,YLCPDSCG, &
   & YDFPOPH,CDFPFN,KPTR=IPTR,KMASK=IMASKG,YDFACTXS=YLFACTX, &
   & LDNORM=.TRUE.,CDNORMTITLE='FULL-POS GPNORMS', &
   & CDDOMNAMES=YDFPUSERGEO%CFPDOM,YDFPUSERGEO=YDFPUSERGEO,KFIELDINDEX=IFIELDINDEX)
ENDIF

DEALLOCATE(ZFPG)
DEALLOCATE(ZDATA)
DEALLOCATE(YLCPDSC)
DEALLOCATE(IMASK)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRHFP',1,ZHOOK_HANDLE)

END SUBROUTINE WRHFP
