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

SUBROUTINE GPNORM_GFL(YDGEOMETRY,YDGFL,LDPRINT_TL,LT1,LTRAJ)

!**** *GPNORM_GFL*  - ROUTINE FOR CALCULATING GRID POINT NORM OF
!                     GFL VARIABLES
!
!     PURPOSE.
!     --------
!
!**   INTERFACE.
!     ----------
!
!        *CALL* *GPNORM_GFL*
!
!     METHOD.
!     -------
!
!     EXTERNALS.
!     ----------
!
!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!
!     AUTHOR.
!     -------
!       G. Mozdzynski *ECMWF*  (based on gpnorm3 + gpnorm1)
!       Original : 02 Oct 2008
!
!     MODIFICATIONS.
!     --------------
!     A.Bogatchev: 12 Jun 2009 , call to egpnorm_trans
!     T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     R. El Khatib 01-Jun-2022 Reinstate omp parallelization
!     H Petithomme march 2023: add capability of norms for GFLt1/t5, "HUMI.SPECIFI" and
!       delegate computations to module gpnorm
!     -----------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL     , ONLY : TGFL
USE PARKIND1    , ONLY : JPIM, JPRB
USE YOMHOOK    , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCT0     , ONLY : NSPPR
USE YOMLUN     , ONLY : NULOUT,NULERR
USE GPNORM,ONLY: GPNORMS3D
USE CODETOOLS,ONLY: SETDEFAULTL

IMPLICIT NONE

TYPE(GEOMETRY)  , INTENT(IN)   :: YDGEOMETRY
TYPE(TGFL),TARGET,INTENT(IN)   :: YDGFL
LOGICAL,OPTIONAL, INTENT(IN)   :: LDPRINT_TL,LT1,LTRAJ

INTEGER(KIND=JPIM) :: JF,NF,INDF(YDGFL%YGFL%NUMFLDS)
LOGICAL        :: LTLAD,LLT1,LLTRAJ
CHARACTER(LEN=16) :: CLNAME(YDGFL%YGFL%NUMFLDS)
REAL(KIND=JPRB),POINTER,CONTIGUOUS :: ZGFL(:,:,:,:)
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GPNORM_GFL',0,ZHOOK_HANDLE)

ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDGEM=>YDGEOMETRY%YRGEM,YGFL=>YDGFL%YGFL)
ASSOCIATE(YCOMP=>YGFL%YCOMP)

LTLAD = PRESENT(LDPRINT_TL)
LLT1 = SETDEFAULTL(.FALSE.,LT1)
LLTRAJ = SETDEFAULTL(.FALSE.,LTRAJ)

! GFL reminder:
! - GFL fields at t0 count numflds fields, including ders and SP/GP fields
! -- positions for GP GFL are %mp, plus 2*nders indices %mpm and %mpl
! -- dimension of GP array YRGFL%GFL (GP GFL t0) is ndim, with ndim=ndim0 (mp+mpm+mpl)
! - t1 and t5 are subsets of t0 group
! -- positions for GFL t1 are %mp1, t1 doesn't have any ders
! -- dimension of GP array YRGFL%GFLT1 (GP GFL t1) is ndim1 (=numflds1)
! - t5 may have ders: numflds5 <= ndim5
! -- positions for GFL t5 are %mp5, plus indices %mp5m and %mp5l
! -- dimension of GP array YRGFL5%GFL5 (GP GFL t5) is ndim5 (>= numflds5)

NF = 0
DO JF=1,YGFL%NUMFLDS
  IF (.NOT.(YCOMP(JF)%LGP.OR.YCOMP(JF)%LTHERMACT)) CYCLE
  IF (LLT1.AND..NOT.YCOMP(JF)%LT1) CYCLE
  IF (LLTRAJ.AND..NOT.YCOMP(JF)%LT5) CYCLE

  IF (.NOT.LTLAD.OR.YCOMP(JF)%CNAME==' LIQUID WATER'.OR.&
   & YCOMP(JF)%CNAME==' ICE WATER'.OR.YCOMP(JF)%CNAME==' CLOUD FRACTION'.OR.&
   & YCOMP(JF)%CNAME==' HUMIDITY'.OR.YCOMP(JF)%CNAME=="HUMI.SPECIFI") THEN
    NF=NF+1
    IF (LLT1) THEN
      INDF(NF) = YCOMP(JF)%MP1
    ELSE IF (LLTRAJ) THEN
      INDF(NF) = YCOMP(JF)%MP5
    ELSE
      INDF(NF) = YCOMP(JF)%MP
    endif

    CLNAME(NF) = YCOMP(JF)%CNAME
  ENDIF
ENDDO

IF (NF == 0) THEN
  IF (LHOOK) CALL DR_HOOK('GPNORM_GFL',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IF (ANY(INDF(1:NF) < 1)) CALL ABOR1("ERROR: INDF < 1")

IF (LLT1) THEN
  IF (ANY(INDF(1:NF) > YGFL%NDIM1)) CALL ABOR1("ERROR: INDF > NDIM1")

  CALL GPNORMS3D(YDDIM,YDGEM,NF,INDF,CLNAME,YDGFL%GFLT1,NSPPR > 0)
ELSE IF (LLTRAJ) THEN
  IF (ANY(INDF(1:NF) > YGFL%NDIM5)) CALL ABOR1("ERROR: INDF > NDIM5")

  ! THIS YDGFL MUST BE YRMTRAJ%YRGFL5, NOT YRFIELDS%YDGFL
  CALL GPNORMS3D(YDDIM,YDGEM,NF,INDF,CLNAME,YDGFL%GFL5,NSPPR > 0)
ELSE
  IF (ANY(INDF(1:NF) > YGFL%NDIM0)) CALL ABOR1("ERROR: INDF > NDIM0")

  CALL GPNORMS3D(YDDIM,YDGEM,NF,INDF,CLNAME,YDGFL%GFL,NSPPR > 0)
ENDIF
END ASSOCIATE
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('GPNORM_GFL',1,ZHOOK_HANDLE)
END SUBROUTINE GPNORM_GFL
