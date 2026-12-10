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

MODULE YOMJBSFCECV

!**** *YOMJBSFCECV*

!     Purpose.
!     --------

!        Module associated with the extended control varaible (XCV) for surface
!        variables (soil/skin temperature, SSH, SIC, ...).

!     Author.
!     -------
!        Sebastien Massart

!     Modifications.
!     --------------
!        S. Massart   Mar-2024 Remove OPENMP loops and pointers in NPROMA routines
!        P. Laloyaux  Mar-2024 Adding weak-contrain for soil temperature
!    -------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB

IMPLICIT NONE

SAVE


TYPE SKTECV_CONFIG
  !   ------------------------------------------------------------------
  !   JP_NSKTECV_MAX
  !   CP_KNOWN
  !   ------------------------------------------------------------------
  !
  INTEGER(KIND=JPIM)            :: JP_NSKTECV_MAX = 3
  CHARACTER(LEN=2),DIMENSION(3) :: CP_KNOWN = (/'ir', 'mw', 'hi'/)
END TYPE SKTECV_CONFIG

TYPE SKTECV_DATA
  !   ------------------------------------------------------------------
  !   CSENSOR
  !   Z_ECV_DSKT_IR
  !   ------------------------------------------------------------------
  !
  CHARACTER(LEN=2)  , ALLOCATABLE :: CSENSOR(:)
  LOGICAL           , ALLOCATABLE :: LINMODEL(:)
  LOGICAL                         :: LTSMWAS_ECV
  REAL(KIND=JPRB)   , ALLOCATABLE :: Z_ECV_DSKT_IR(:,:)
END TYPE SKTECV_DATA

TYPE SSHECV_CONFIG
  !   ------------------------------------------------------------------
  !   ------------------------------------------------------------------
  !
END TYPE SSHECV_CONFIG


TYPE SSHECV_DATA
  !   ------------------------------------------------------------------
  !   LFIXEDZTD     True if zero TL/AD for ZTD
  !   LFIXEDSSH     True if zero TL/AD for SSH
  !   LTESTSSH      True for testing when the ocean is not coupled
  !   PSQRTMTCOR    Time correlation matrix
  !   ------------------------------------------------------------------
  !
  LOGICAL                      :: LFIXEDZTD
  LOGICAL                      :: LFIXEDSSH
  LOGICAL                      :: LTESTSSH
END TYPE SSHECV_DATA

TYPE TSLECV_CONFIG
  !   ------------------------------------------------------------------
  !   JP_NSKTECV_MAX
  !   CP_KNOWN
  !   PLSLIM            Limit of land-sea mask from which each temperature is used
  !   PCILIM            Limit of sea-ice concentration from which sea-ice temperature is used
  !   PSDLIM            Limit of snow cover from which snow temperature is used
  !   ------------------------------------------------------------------
  !
  INTEGER(KIND=JPIM)            :: JP_NTSLECV_MAX = 4
  CHARACTER(LEN=4),DIMENSION(4) :: CP_KNOWN = (/'skin',     'snow',    'soil',    'ice '/)
  REAL(KIND=JPRB),DIMENSION(4)  :: PLSLIM   = (/ 0.50_JPRB, 0.50_JPRB, 0.50_JPRB, 0.01_JPRB/)
  REAL(KIND=JPRB)               :: PCILIM = 0.01_JPRB
  REAL(KIND=JPRB)               :: PSDLIM = 0.01_JPRB
END TYPE TSLECV_CONFIG

TYPE TSLECV_DATA
  !   ------------------------------------------------------------------
  !   CTSLNAME      Array with the name of the temperature to analyse
  !   ------------------------------------------------------------------
  !
  CHARACTER(LEN=4)  , ALLOCATABLE :: CTSLNAME(:)
  CHARACTER(LEN=4)                :: CMWLAYER
  LOGICAL           , ALLOCATABLE :: LLTSLMASK(:,:,:)
  LOGICAL                         :: LMWSTL1
  LOGICAL                         :: LIRSTL1
END TYPE TSLECV_DATA

TYPE SICECV_CONFIG
  !   ------------------------------------------------------------------
  INTEGER(KIND=JPIM)            :: JP_NSICECV_MAX = 4
  !   ------------------------------------------------------------------
  !
END TYPE SICECV_CONFIG

TYPE SICECV_DATA
  !   ------------------------------------------------------------------
  !   LCHVARSIC     True if Sigmoid change of variable
  !   LUPDMODSIC    True to update the model SIC with the ECV one
  !   LEMPIRVAR     True to add empirical variable to XCV
  !   LEMPIRCOR     True to have SIC correction based on empirical variable
  !   LEMPIRBAL     True to have the balance operator for empirical variables
  !   NSICBGTAP     Method for tappering towards background
  !                 (0: of under RSICBGTHR, 1: linear towards first guet)
  !   RSICBGTHR     Threshold for tappering
  !   RSICBGSPG     Sponge for tappering (for NSICBGTAP=1)
  !
  !   ------------------------------------------------------------------
  !
  LOGICAL                      :: LCHVARSIC
  LOGICAL                      :: LUPDMODSIC
  LOGICAL                      :: LSHARE
  LOGICAL                      :: LEMPIRVAR
  LOGICAL                      :: LEMPIRCOR
  LOGICAL                      :: LEMPIRBAL
  INTEGER(KIND=JPIM)           :: NSICBGTAP
  REAL(KIND=JPRB)              :: RSICBGTHR
  REAL(KIND=JPRB)              :: RSICBGSPG
  REAL(KIND=JPRB), ALLOCATABLE :: RKBAL(:,:)
END TYPE SICECV_DATA

TYPE SFCECVBAL
  !   ------------------------------------------------------------------
  !   CNAME         Name of the blance type
  !   CFILE         Name of the file with the stored matrix
  !   LHASBAL       True is balance active
  !   PSQRTMTCOR    Correlation matrix
  !   ------------------------------------------------------------------
  !
  CHARACTER(LEN=20)            :: CNAME
  CHARACTER(LEN=20)            :: CFILE
  LOGICAL                      :: LHASBAL
  REAL(KIND=JPRB), ALLOCATABLE :: PSQRTM(:,:,:)
END TYPE SFCECVBAL

TYPE TJBSFCECV
  !   ------------------------------------------------------------------
  !   NSFCECV       Number of field
  !   NDIM2_SFCECV  Size of the second dimension
  !   LSFCRESCALE   True to rescale std using info from wavelet file
  !   PSSFCSTEP     Time step between fields
  !   LBALTIME      True to have time correlation
  !   LBALTEMP      True to have T balance (SKT only)
  !
  !   ------------------------------------------------------------------
  !
  INTEGER(KIND=JPIM)            :: NSFCECV
  INTEGER(KIND=JPIM)            :: NDIM2_SFCECV = 0
  INTEGER(KIND=JPIM)            :: NSFCBAL
  LOGICAL                       :: LSFCRESCALE
  REAL(KIND=JPRB)               :: PSSFCSTEP
  TYPE(SFCECVBAL), ALLOCATABLE  :: YRBAL(:)
END TYPE TJBSFCECV

TYPE(TJBSFCECV), TARGET         :: YRSKTECV
TYPE(TJBSFCECV), TARGET         :: YRSSHECV
TYPE(TJBSFCECV), TARGET         :: YRTSLECV
TYPE(TJBSFCECV), TARGET         :: YRSICECV
!
TYPE(SKTECV_CONFIG)             :: YRSKTECVCFG
TYPE(SSHECV_CONFIG)             :: YRSSHECVCFG
TYPE(TSLECV_CONFIG)             :: YRTSLECVCFG
TYPE(SICECV_CONFIG)             :: YRSICECVCFG
!
TYPE(SKTECV_DATA)               :: YRSKTECVDATA
TYPE(SSHECV_DATA)               :: YRSSHECVDATA
TYPE(TSLECV_DATA)               :: YRTSLECVDATA
TYPE(SICECV_DATA)               :: YRSICECVDATA

#include "abor1.intfb.h"
!-----------------------------------------------------------------------
CONTAINS
!-----------------------------------------------------------------------

SUBROUTINE SET_SKT_ECV_INC(YDGEOMETRY,YDSURF,YDFIELD_ECV,KMODSEC)

USE GEOMETRY_MOD          , ONLY : GEOMETRY
USE YOMHOOK               , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMJBECV              , ONLY : LSKTECV
USE YOMVAR                , ONLY : LECV
USE YOMLUN                , ONLY : NULOUT
USE FIELD_CONTAINER_GP_MOD, ONLY : FIELD_CONTAINER_GP
USE SURFACE_FIELDS_MIX    , ONLY : TSURF
USE ECV_DEFINITIONS       , ONLY : VID

IMPLICIT NONE

TYPE(GEOMETRY)          ,INTENT(IN)    :: YDGEOMETRY
TYPE(TSURF)             ,INTENT(IN)    :: YDSURF
TYPE(FIELD_CONTAINER_GP),INTENT(INOUT) :: YDFIELD_ECV
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KMODSEC
  call abor1("oifs/fc-only - SET_SKT_ECV_INC should never be called")


END SUBROUTINE SET_SKT_ECV_INC

!-----------------------------------------------------------------------

SUBROUTINE ZERO_SFC_ECV(YDGEOMETRY,YDSURF,KSTART,KPROF,PRR_T,PRR_TSOIL,PSIC,PSSH)

USE PARKIND1           , ONLY : JPIM, JPRB
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMJBECV           , ONLY : LSKTECV, LTSLECV, LSICECV, LSSHECV
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK, JPHOOK

IMPLICIT NONE

TYPE(GEOMETRY)    , INTENT(IN) :: YDGEOMETRY
TYPE(TSURF)       , INTENT(IN) :: YDSURF
INTEGER(KIND=JPIM), INTENT(IN) :: KSTART
INTEGER(KIND=JPIM), INTENT(IN) :: KPROF
REAL(KIND=JPRB)   , INTENT(INOUT), ALLOCATABLE :: PRR_T(:,:)
REAL(KIND=JPRB)   , INTENT(INOUT), ALLOCATABLE :: PRR_TSOIL(:,:)
REAL(KIND=JPRB)   , INTENT(INOUT), ALLOCATABLE :: PSIC(:,:)
REAL(KIND=JPRB)   , INTENT(INOUT), ALLOCATABLE :: PSSH(:,:)

INTEGER(KIND=JPIM) :: JROF,  JSFC
REAL(KIND=JPHOOK)  :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('YOMJBSFCECV:ZERO_SFC_ECV',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YDGEOMETRY%YRDIM%NPROMA,YSP_SBD=>YDSURF%YSP_SBD)

IF (ALLOCATED(PRR_T)) THEN
  DO JROF=KSTART,KPROF
    DO JSFC=1, YRSKTECV%NSFCECV
      PRR_T(JROF,JSFC) = 0.0_JPRB
    ENDDO
  ENDDO
ENDIF

IF (ALLOCATED(PRR_TSOIL)) THEN
  DO JROF=KSTART,KPROF
    DO JSFC=1, YRTSLECV%NSFCECV
      PRR_TSOIL(JROF,JSFC) = 0.0_JPRB
    ENDDO
  ENDDO
ENDIF

IF (ALLOCATED(PSIC)) THEN
  DO JROF=KSTART,KPROF
    DO JSFC=1, YRSICECV%NSFCECV
      PSIC(JROF,JSFC) = 0.0_JPRB
    ENDDO
  ENDDO
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('YOMJBSFCECV:ZERO_SFC_ECV',1,ZHOOK_HANDLE)
END SUBROUTINE ZERO_SFC_ECV

!-----------------------------------------------------------------------

SUBROUTINE ALLOCATE_SFC_ECV(YDGEOMETRY,YDSURF,PRR_T,PRR_TSOIL,PSIC,PSSH)

USE PARKIND1           , ONLY : JPIM, JPRB
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMJBECV           , ONLY : LSKTECV, LTSLECV, LSICECV, LSSHECV
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK, JPHOOK

IMPLICIT NONE

TYPE(GEOMETRY)    , INTENT(IN) :: YDGEOMETRY
TYPE(TSURF)       , INTENT(IN) :: YDSURF
REAL(KIND=JPRB)   , INTENT(INOUT), ALLOCATABLE :: PRR_T(:,:)
REAL(KIND=JPRB)   , INTENT(INOUT), ALLOCATABLE :: PRR_TSOIL(:,:)
REAL(KIND=JPRB)   , INTENT(INOUT), ALLOCATABLE :: PSIC(:,:)
REAL(KIND=JPRB)   , INTENT(INOUT), ALLOCATABLE :: PSSH(:,:)

REAL(KIND=JPHOOK)           :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('YOMJBSFCECV:ALLOCATE_SFC_ECV',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YDGEOMETRY%YRDIM%NPROMA,YSP_SBD=>YDSURF%YSP_SBD)

IF (LSKTECV) ALLOCATE(PRR_T(NPROMA,YRSKTECV%NSFCECV))
IF (LTSLECV) ALLOCATE(PRR_TSOIL(NPROMA,YRTSLECV%NSFCECV))
IF (LSICECV) ALLOCATE(PSIC(NPROMA,YRSICECV%NSFCECV))
IF (LSSHECV) ALLOCATE(PSSH(NPROMA,1))

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('YOMJBSFCECV:ALLOCATE_SFC_ECV',1,ZHOOK_HANDLE)
END SUBROUTINE ALLOCATE_SFC_ECV

!-----------------------------------------------------------------------

SUBROUTINE DEALLOCATE_SFC_ECV(YDGEOMETRY,YDSURF,PRR_T,PRR_TSOIL,PSIC,PSSH)

USE PARKIND1           , ONLY : JPIM, JPRB
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMJBECV           , ONLY : LSKTECV, LTSLECV, LSICECV, LSSHECV
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK, JPHOOK

IMPLICIT NONE

TYPE(GEOMETRY)    , INTENT(IN) :: YDGEOMETRY
TYPE(TSURF)       , INTENT(IN) :: YDSURF
REAL(KIND=JPRB)   , INTENT(INOUT), ALLOCATABLE :: PRR_T(:,:)
REAL(KIND=JPRB)   , INTENT(INOUT), ALLOCATABLE :: PRR_TSOIL(:,:)
REAL(KIND=JPRB)   , INTENT(INOUT), ALLOCATABLE :: PSIC(:,:)
REAL(KIND=JPRB)   , INTENT(INOUT), ALLOCATABLE :: PSSH(:,:)

REAL(KIND=JPHOOK)           :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('YOMJBSFCECV:DEALLOCATE_SFC_ECV',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YDGEOMETRY%YRDIM%NPROMA,YSP_SBD=>YDSURF%YSP_SBD)

IF (LSKTECV) DEALLOCATE(PRR_T)
IF (LTSLECV) DEALLOCATE(PRR_TSOIL)
IF (LSICECV) DEALLOCATE(PSIC)
IF (LSSHECV) DEALLOCATE(PSSH)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('YOMJBSFCECV:DEALLOCATE_SFC_ECV',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLOCATE_SFC_ECV

!-----------------------------------------------------------------------

SUBROUTINE SET_SFC_ECV(YDFIELD_ECV,KID,KFIELDS,KBLOCK,KNUMB,KMODSEC,PSFC_ECV,LDFOUND)

USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMJBECV     , ONLY : YRECVDATA, NDIAECV
USE YOMVAR       , ONLY : LECV
USE YOMLUN       , ONLY : NULOUT
USE ECV_DEFINITIONS       , ONLY : ECVFIELD_ACCESS,VID
USE FIELD_CONTAINER_GP_MOD, ONLY : FIELD_CONTAINER_GP

IMPLICIT NONE

TYPE(FIELD_CONTAINER_GP)  ,INTENT(INOUT) :: YDFIELD_ECV
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KID
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KFIELDS
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KBLOCK
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KNUMB
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KMODSEC
REAL(KIND=JPRB)           ,INTENT(IN)    :: PSFC_ECV(KNUMB,KFIELDS)
LOGICAL                   ,INTENT(OUT)   :: LDFOUND
  call abor1("oifs/fc-only -  SET_SFC_ECV should never be called")


END SUBROUTINE SET_SFC_ECV

!-----------------------------------------------------------------------

SUBROUTINE GET_SFC_ECV(YDFIELD_ECV,KID,KFIELDS,KBLOCK,KNUMB,KMODSEC,PSFC_ECV,LDFOUND)

USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMJBECV     , ONLY : YRECVDATA, NDIAECV
USE YOMVAR       , ONLY : LECV
USE YOMLUN       , ONLY : NULOUT
USE ECV_DEFINITIONS       , ONLY : ECVFIELD_ACCESS,VID
USE FIELD_CONTAINER_GP_MOD, ONLY : FIELD_CONTAINER_GP

IMPLICIT NONE

TYPE(FIELD_CONTAINER_GP)  ,INTENT(INOUT) :: YDFIELD_ECV
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KID
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KFIELDS
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KBLOCK
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KNUMB
INTEGER(KIND=JPIM)        ,INTENT(IN)    :: KMODSEC
REAL(KIND=JPRB)           ,INTENT(INOUT) :: PSFC_ECV(KNUMB,KFIELDS)
LOGICAL                   ,INTENT(OUT)   :: LDFOUND
  call abor1("oifs/fc-only -  GET_SFC_ECV should never be called")


END SUBROUTINE GET_SFC_ECV

!-----------------------------------------------------------------------
END MODULE YOMJBSFCECV
