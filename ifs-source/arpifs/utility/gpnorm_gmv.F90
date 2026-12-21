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

SUBROUTINE GPNORM_GMV(YDGEOMETRY,YDGMV,LT1,LTRAJ)

!**** *GPNORM_GMV*  - ROUTINE FOR CALCULATING GRID POINT NORM OF
!                     GMV VARIABLES

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------

!        *CALL* *GPNORM_GMV*

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!       T. Wilhelmsson *ECMWF*  (based on gpnorm_gfl)
!       Original : 11 May 2011

!     MODIFICATIONS.
!     --------------
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      H Petithomme march 2023: add capability of norms for GMVt1/t5,
!        add fields (NH, ders) and delegate computations to module gpnorm
!     -----------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV       , ONLY : TGMV
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK,JPHOOK
USE YOMCT0       , ONLY : NSPPR
USE YOMLUN       , ONLY : NULOUT,NULERR
USE TYPE_GMVS    , ONLY : TYPE_T0
USE GPNORM       , ONLY : GPNORM2D,GPNORMS3D,PRINTGPNORM
USE CODETOOLS    , ONLY : SETDEFAULTL

IMPLICIT NONE

TYPE(GEOMETRY),INTENT(IN)           :: YDGEOMETRY
TYPE(TGMV),    INTENT(IN), TARGET   :: YDGMV
LOGICAL,       INTENT(IN), OPTIONAL :: LT1,LTRAJ

TYPE(TYPE_T0),POINTER :: YT0
INTEGER(KIND=JPIM) :: IMPT(10),IMSP(3),N2D,N3D,JF
CHARACTER(LEN=16)  :: CLNAME(10)
LOGICAL            :: LLT1,LLTRAJ
REAL(KIND=JPRB), ALLOCATABLE  :: ZAVE(:),ZMAX(:),ZMIN(:)
REAL(KIND=JPRB),CONTIGUOUS,POINTER :: ZGMV(:,:,:,:),ZGMVS(:,:,:)
REAL(KIND=JPRB)    :: ZM(1),ZN(1),ZX(1)
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GPNORM_GMV',0,ZHOOK_HANDLE)

ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDGEM=>YDGEOMETRY%YRGEM,YT1=>YDGMV%YT1)

LLT1 = SETDEFAULTL(.FALSE.,LT1)
LLTRAJ = SETDEFAULTL(.FALSE.,LTRAJ)

IF (LLT1) THEN
  N2D = 1
  IMSP(1) = YT1%MSP

  N3D = 3
  IMPT(1:3) = (/YT1%MU,YT1%MV,YT1%MT/)
  IF (YDGEOMETRY%YRVERT_GEOM%LNONHYD_GEOM) THEN
    N3D = 5
    IMPT(4) = YT1%MSPD
    IMPT(5) = YT1%MSVD
    IF (YDGEOMETRY%LNHX_GEOM) THEN
      N3D = 6
      IMPT(6) = YT1%MNHX
    ENDIF
  ENDIF

  ZGMVS => YDGMV%GMVT1S
  ZGMV => YDGMV%GMVT1

  IF (ANY(IMSP(1:N2D) < 1.OR.IMSP(1:N2D) > YT1%NDIMS))&
    CALL ABOR1("Error: imsp(:) out of [1,n2d]")

  IF (ANY(IMPT(1:N3D) < 1.OR.IMPT(1:N3D) > YT1%NDIM)) THEN
    WRITE(NULERR,*) "N3D:",N3D,"IMPT:",IMPT(:)
    CALL ABOR1("Error: impt(:) out of [1,n3d]")
  ENDIF
ELSE
  IF (LLTRAJ) THEN
    YT0 => YDGMV%YT5
    ZGMVS => YDGMV%GMV5S
    ZGMV => YDGMV%GMV5
    N2D = MIN(1,SIZE(ZGMVS,2))
    N3D = MIN(3,SIZE(ZGMV,3))
  ELSE
    YT0 => YDGMV%YT0
    ZGMVS => YDGMV%GMVS
    ZGMV => YDGMV%GMV
    N2D = 3
    N3D = MIN(YT0%NDIM,5)
  ENDIF

  IMSP(1:3) = (/YT0%MSP,YT0%MSPL,YT0%MSPM/)

  IMPT(1:5) = (/YT0%MU,YT0%MV,YT0%MT,YT0%MTL,YT0%MTM/)
  IF (.NOT.LLTRAJ.AND.YDGEOMETRY%YRVERT_GEOM%LNONHYD_GEOM) THEN
    N3D = MIN(YT0%NDIM,7)
    IMPT(6) = YT0%MSPD
    IMPT(7) = YT0%MSVD
    IF (YDGEOMETRY%LNHX_GEOM) THEN
      N3D = MIN(YT0%NDIM,8)
      IMPT(8) = YT0%MNHX
    ENDIF
  ENDIF

  IF (ANY(IMSP(1:N2D) < 1.OR.IMSP(1:N2D) > YT0%NDIMS))&
    CALL ABOR1("Error: imsp(:) out of [1,n2d]")

  IF (ANY(IMPT(1:N3D) < 1.OR.IMPT(1:N3D) > YT0%NDIM)) THEN
    WRITE(NULERR,*) "N3D:",N3D,"IMPT:",IMPT(:)
    CALL ABOR1("Error: impt(:) out of [1,n3d]")
  ENDIF
ENDIF

! norms of 2D fields
CLNAME(1) = "SURFACE PRESSURE"
CLNAME(2) = "GRADL_SP"
CLNAME(3) = "GRADM_SP"

CALL GSTATS(1240,0)

DO JF=1,N2D
  CALL GPNORM2D(YDDIM,YDGEM,ZGMVS,IMSP(JF),ZM,ZN,ZX)
  CALL PRINTGPNORM(NULOUT,1,ZM,ZN,ZX,.FALSE.,CLNAME(JF))
ENDDO

CALL GSTATS(1240,1)

! norms of 3D fields
CLNAME(1) = "U VELOCITY"
CLNAME(2) = "V VELOCITY"
CLNAME(3) = "TEMPERATURE"
CLNAME(4) = "GRADL_TEMP"
CLNAME(5) = "GRADM_TEMP"

IF (YDGEOMETRY%YRVERT_GEOM%LNONHYD_GEOM) THEN
  ! let overwrite 4 and 5 if llt1
  IF (LLT1) THEN
    CLNAME(4) = "PRESS. DEPARTURE"
    CLNAME(5) = "VERT. DIVERGENCE"
    IF (YDGEOMETRY%LNHX_GEOM) CLNAME(6) = "TERM X"
  ELSE
    CLNAME(6) = "PRESS. DEPARTURE"
    CLNAME(7) = "VERT. DIVERGENCE"
    IF (YDGEOMETRY%LNHX_GEOM) CLNAME(8) = "TERM X"
  ENDIF
ENDIF

CALL GPNORMS3D(YDDIM,YDGEM,N3D,IMPT,CLNAME,ZGMV,NSPPR > 0)
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('GPNORM_GMV',1,ZHOOK_HANDLE)
END SUBROUTINE GPNORM_GMV
