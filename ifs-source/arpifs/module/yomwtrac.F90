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

MODULE YOMWTRAC
!
!**** *YOMWTRAC*  Wind tracing module

!     Purpose.
!     -------
!        Allocate wind tracing fields.

!     Interface.
!     ---------

!        Explicit arguments
!        ------------------

!        Implicit arguments
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Author.
!     ------
!        Sebastien Massart  * ECMWF *
!        Original  : Jan-2023

!     Modifications.
!     -------------
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMGFL,   ONLY : TGFL

IMPLICIT NONE

SAVE

REAL(KIND=JPRB), ALLOCATABLE :: YRWADVTRAC  (:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: YRWADVTRACAD  (:,:,:,:)

CONTAINS

SUBROUTINE SETWTRAC(YDGEOMETRY,YDML_GCONF,YDML_DYN)
!
! Purpose.
! -------
!   Allocate wind tracing fields.
!

USE GEOMETRY_MOD          , ONLY : GEOMETRY
USE MODEL_GENERAL_CONF_MOD, ONLY : MODEL_GENERAL_CONF_TYPE
USE MODEL_DYNAMICS_MOD    , ONLY : MODEL_DYNAMICS_TYPE
USE PARKIND1              , ONLY : JPIM, JPRB
USE YOMVAR                , ONLY : LSLADREP
USE YOMLUN                , ONLY : NULOUT, NULERR
USE YOMHOOK               , ONLY : LHOOK, DR_HOOK, JPHOOK
USE EINT_MOD              , ONLY : SL_STRUCT
USE IOSTREAM_MIX          , ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST, IO_GET, CLOSE_IOSTREAM, &
                                &  TYPE_IOSTREAM, TYPE_IOREQUEST, CLOSE_IOREQUEST

IMPLICIT NONE

TYPE(GEOMETRY)                , INTENT(IN) :: YDGEOMETRY
TYPE(MODEL_GENERAL_CONF_TYPE) , INTENT(IN) :: YDML_GCONF
TYPE(MODEL_DYNAMICS_TYPE),TARGET, INTENT(IN) :: YDML_DYN

TYPE(SL_STRUCT), POINTER     :: YLSL
TYPE(TYPE_IOSTREAM)          :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST)         :: YL_IOREQUEST
LOGICAL                      :: LL_FILE_EXISTS
CHARACTER(LEN=20)            :: CLABEL
CHARACTER(LEN=20)            :: CLFNAME
INTEGER(KIND=JPIM)           :: JGFL, IGFLWADVTRAC, IGRIB(1), IGPTOTAD, IGPBLKSAD
INTEGER(KIND=JPIM)           :: JKGLO,ISTC,IENDC,IBL,JK,JLEV
REAL(KIND=JPRB)              :: ZEPS
REAL(KIND=JPRB), ALLOCATABLE :: ZSLBUFTEMP(:,:,:)
REAL(KIND=JPHOOK)            :: ZHOOK_HANDLE

#include "gpnorm1.intfb.h"
#include "abor1.intfb.h"
#include "slcomm.intfb.h"
#include "slcomm2.intfb.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SETWTRAC',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
        & YDDIMV=>YDGEOMETRY%YRDIMV, &
        & YDGEM=>YDGEOMETRY%YRGEM, &
        & YDSLREP=>YDML_DYN%YRSLREP, &
        & YDAD=>YDML_DYN%YRAD, &
        & YDSL=>YDML_DYN%YRSL, &
        & YGFL=>YDML_GCONF%YGFL)
ASSOCIATE(NGPBLKS=>YDDIM%NGPBLKS, &
        & NPROMA=>YDDIM%NPROMA, &
        & NRESOL=>YDDIM%NRESOL, &
        & NFLEVG=>YDDIMV%NFLEVG,&
        & NGPTOT=>YDGEM%NGPTOT, &
        & NGPTOTAD=>YDSLREP%NGPTOTAD, &
        & NADCORE=>YDSLREP%NADCORE, &
        & NSLCORE=>YDAD%NSLCORE, &
        & NWADVTRAC=>YGFL%NWADVTRAC,&
        & NUMFLDS=>YGFL%NUMFLDS,&
        & YCOMP=>YGFL%YCOMP)

!    -------------------------------------------------------------------
!*       1.    INITIALISATION
!    -------------------------------------------------------------------

IF( LSLADREP )THEN
  IGPTOTAD=NGPTOTAD
  YLSL => YDAD
ELSE
  IGPTOTAD=NGPTOT
  YLSL => YDSL
ENDIF
IGPBLKSAD=(IGPTOTAD-1)/NPROMA+1

ZEPS=EPSILON(1._JPRB)*10000._JPRB

IF (ALLOCATED(YRWADVTRAC)) DEALLOCATE(YRWADVTRAC)
ALLOCATE(YRWADVTRAC(NPROMA,NFLEVG,YGFL%NWADVTRAC,NGPBLKS))
WRITE(NULOUT,*) 'ARRAY YRWADVTRAC',SHAPE(YRWADVTRAC)

IF (ALLOCATED(YRWADVTRACAD)) DEALLOCATE(YRWADVTRACAD)
ALLOCATE(YRWADVTRACAD(NPROMA,NFLEVG,YGFL%NWADVTRAC,IGPBLKSAD))
WRITE(NULOUT,*) 'ARRAY YRWADVTRACAD',SHAPE(YRWADVTRACAD)

!    -------------------------------------------------------------------
!*       2.    SET WEIGHTS (TL)
!    -------------------------------------------------------------------

IGFLWADVTRAC=0_JPIM
DO JGFL=1,NUMFLDS
  IF (YCOMP(JGFL)%LWADVTRAC) THEN
    IGFLWADVTRAC=IGFLWADVTRAC+1
    CLFNAME = "weight_adv." // TRIM(ADJUSTL(YCOMP(JGFL)%CNAME))
    INQUIRE(FILE=TRIM(CLFNAME),EXIST=LL_FILE_EXISTS)
    IF (LL_FILE_EXISTS) THEN
      WRITE(NULOUT,*)'Reading wind tracing coefficient in ', CLFNAME
      IGRIB(1)=YCOMP(JGFL)%IGRBCODE
      !
      CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CLFNAME),CDMODE='r',KIOMASTER=1)
      CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,&
       & KGRIB3D=IGRIB(1:1),CDLEVTYPE='ML',&
       & KRESOL=NRESOL,KPROMA=NPROMA,KGPTOTG=NGPTOT,&
       & LDINTERP=.TRUE.,KTYPE_INTERP=1)
      CALL IO_GET(YL_IOSTREAM,YL_IOREQUEST,PR4=YRWADVTRAC(:,:,IGFLWADVTRAC:IGFLWADVTRAC,:))
      CALL CLOSE_IOREQUEST(YL_IOREQUEST)
      CALL CLOSE_IOSTREAM(YL_IOSTREAM)
      !
      ! Force values close to 0/1 to 0/1 for bit identical results
      !
      !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ISTC,IENDC,IBL,JK,JLEV)
      DO JKGLO=1,NGPTOT,NPROMA
        ISTC=1
        IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        DO JLEV=1,NFLEVG
          DO JK=ISTC,IENDC
            IF (ABS(YRWADVTRAC(JK,JLEV,IGFLWADVTRAC,IBL))<ZEPS) &
              & YRWADVTRAC(JK,JLEV,IGFLWADVTRAC,IBL) = 0._JPRB
            IF (ABS(YRWADVTRAC(JK,JLEV,IGFLWADVTRAC,IBL)-1._JPRB)<ZEPS) &
              & YRWADVTRAC(JK,JLEV,IGFLWADVTRAC,IBL) = 1._JPRB
          ENDDO
        ENDDO
      ENDDO
      !$OMP END PARALLEL DO
    ELSE
     WRITE(NULOUT,*)'File not found ', CLFNAME
     WRITE(NULOUT,*)'Wind tracing coefficient set to 1. '
      !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ISTC,IENDC,IBL,JK,JLEV)
      DO JKGLO=1,NGPTOT,NPROMA
        ISTC=1
        IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
        IBL=(JKGLO-1)/NPROMA+1
        DO JLEV=1,NFLEVG
          DO JK=ISTC,IENDC
            YRWADVTRAC(JK,JLEV,IGFLWADVTRAC,IBL) = 1._JPRB
          ENDDO
        ENDDO
      ENDDO
      !$OMP END PARALLEL DO
    ENDIF
    !
    ! Print Norm
    !
    CLABEL='WIND_TRAC_'//TRIM(YCOMP(JGFL)%CNAME)
    CALL GPNORM1(YDGEOMETRY,YRWADVTRAC(:,:,IGFLWADVTRAC,:),NFLEVG,.TRUE.,CLABEL)
  ENDIF
ENDDO

IF (IGFLWADVTRAC /= YGFL%NWADVTRAC) CALL ABOR1("SETWTRAC: IGFLWADVTRAC /= YGFL%NWADVTRAC")

!    -------------------------------------------------------------------
!*       3.    SET WEIGHTS (AD)
!    -------------------------------------------------------------------
 
IF (YGFL%NWADVTRAC > 0_JPIM) THEN
  IF( LSLADREP )THEN
    CALL ABOR1('SETWTRAC: LSLADREP NOT YET IMPLEMENTED')
  ELSE
    !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ISTC,IENDC,IBL,JGFL,JLEV,JK)
    DO JKGLO=1,NGPTOT,NPROMA
      ISTC=1
      IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      DO JGFL=1,YGFL%NWADVTRAC
        DO JLEV=1,NFLEVG
          DO JK=ISTC,IENDC
            YRWADVTRACAD(JK,JLEV,JGFL,IBL) = YRWADVTRAC(JK,JLEV,JGFL,IBL)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    !$OMP END PARALLEL DO
  ENDIF
ENDIF


END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SETWTRAC',1,ZHOOK_HANDLE)
END SUBROUTINE SETWTRAC


END MODULE YOMWTRAC
