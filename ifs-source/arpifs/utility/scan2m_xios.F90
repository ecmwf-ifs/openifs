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

#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE SCAN2M_XIOS(YDGEOMETRY,YDFIELDS,YDMODEL)

!****-------------------------------------------------------------------
!**** *SCAN2M_XIOS* - I/O processing form SCAN2M
!****-------------------------------------------------------------------
!     Purpose.   Process outputs using the XIOS server
!     --------   

USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE FIELDS_MOD         , ONLY : FIELDS
USE TYPE_MODEL         , ONLY : MODEL
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMLUN             , ONLY : NULOUT, NULERR 

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)       ,INTENT(IN)            :: YDGEOMETRY
TYPE(FIELDS)         ,INTENT(IN)            :: YDFIELDS
TYPE(MODEL)          ,INTENT(IN)            :: YDMODEL
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IST, JKGLO, IEND, IBL, JL, JGFL, ITRC 

REAL(KIND=JPRB), ALLOCATABLE :: ZPRE0(:, :)
REAL(KIND=JPRB), ALLOCATABLE :: ZPRE0F(:, :)

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "gphpre.intfb.h"
#include "xsend.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SCAN2M_XIOS',0,ZHOOK_HANDLE)
ASSOCIATE(YGFL=>YDMODEL%YRML_GCONF%YGFL,YDGMV=>YDFIELDS%YRGMV,YDGFL=>YDFIELDS%YRGFL)

ASSOCIATE(NPROMA=>YDGEOMETRY%YRDIM%NPROMA,NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG,   &
 & NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT,GMVS=>YDFIELDS%YRGMV%GMVS, &
 & YDVAB=>YDGEOMETRY%YRVERT_GEOM%YRVAB,YDCVER=>YDGEOMETRY%YRVERT_GEOM%YRCVER,YT0=>YDFIELDS%YRGMV%YT0, &
 & YCHEM=>YGFL%YCHEM,GMV=>YDGMV%GMV,GFL=>YDGFL%GFL,NCHEM=>YDMODEL%YRML_GCONF%YGFL%NCHEM, &
 & LCHEM_LIGHT=>YDMODEL%YRML_CHEM%YRCHEM%LCHEM_LIGHT,NGFL_EXT=>YGFL%NGFL_EXT, &
 & YQ=>YGFL%YQ)

  ALLOCATE(ZPRE0(NPROMA,0:NFLEVG))
  ALLOCATE(ZPRE0F(NPROMA,NFLEVG))

  IST = 1
  DO JKGLO=1,NGPTOT,NPROMA
    IEND = MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL = (JKGLO-1)/NPROMA+1

    DO JL = IST, IEND
      ZPRE0(JL,NFLEVG) = EXP(GMVS(JL,YT0%MSP,IBL))
    ENDDO

    CALL GPHPRE(NPROMA, NFLEVG, IST, IEND, YDVAB, YDCVER, ZPRE0, PRESF=ZPRE0F)
      
    CALL XSEND('ua', PFIELD2=GMV(IST:IEND,:,YT0%MU,IBL))
    CALL XSEND('va', PFIELD2=GMV(IST:IEND,:,YT0%MV,IBL))
    CALL XSEND('ta', PFIELD2=GMV(IST:IEND,:,YT0%MT,IBL))
    CALL XSEND('hus', PFIELD2=GFL(IST:IEND,:,YQ%MP,IBL))
    CALL XSEND('pa', PFIELD2=ZPRE0F(IST:IEND,:))

    DO JGFL=1,NCHEM
       CALL XSEND(TRIM(YCHEM(JGFL)%CNAME),PFIELD2=GFL(IST:IEND,:,YCHEM(JGFL)%MP,IBL))
    ENDDO

    IF (LCHEM_LIGHT) THEN
      ITRC=1_JPIM
      DO JGFL=1,NGFL_EXT
        IF ( TRIM(YGFL%YEXT(JGFL)%CNAME) == 'EMILI')    ITRC   = JGFL
      ENDDO
      CALL XSEND('EMILI',PFIELD2=GFL(IST:IEND,:,YGFL%YEXT(ITRC)%MP,IBL))
    ENDIF

  ENDDO

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SCAN2M_XIOS',1,ZHOOK_HANDLE)

END SUBROUTINE SCAN2M_XIOS

