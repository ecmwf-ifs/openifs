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

SUBROUTINE PFIXER(YDGEOMETRY,YDGMV,YGFL,YDML_DYN,KGPTOT,KGPBLKS,PSURF0,PSURF1,PGMVT1S,LDAD,PNORMS5)
!
!     Purpose.   Correct pressure field to satisfy global conservation. Scheme based
!                on McGregor's algorithm applied to C-CAM climate model or simple 
!                proportional. Current use intended mainly for runs with CO2, CH4 species.
!                

!     --------   
!
!*   Interface.
!     ----------
!
!        *CALL* *PFIXER(PGMVS,PSURF0,PSURF1,PGMVT1S)
!
!
!!     INPUT:
!     ----------
!        PGMVS       : surface fields at t and t-dt.
!        PSURF0     : surface pressure at time t
!
!     INPUT/OUTPUT:
!     -------------
!        PSURF1     : surface pressure at current time (t+dt)
!                     This array is local to the fixer (other parts of
!                     the model do not see it).
!        PGMVT1S    : ln(PSURF1). May or may not be altered by
!                     the fixer depending on flag LGPMASCOR. This array
!                     is passed to other parts of dynamics/physics.

!        Implicit arguments :  None.
!        --------------------
!
!     Method.
!     -------
!     - McGregor's mass fixer algorithm applied to pressure field
!
!     Externals.   See includes below.
!     ----------

!     Reference.
!     ----------
!       ECMWF Tech Memo 713
!       Diamantakis, J. Flemming : Global mass fixer algorithms for 
!                                  conservative tracer transport in the
!                                  ECMWF model

!     Author.
!     -------
!     Michail Diamantakis   *ECMWF*

!     Modifications:
!     --------------
!     F. Vana   14-Nov-2024 : Functionality to be used in bit-reproducible adjoint

! End Modifications
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV       , ONLY : TGMV
USE PARKIND1     , ONLY : JPIM , JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMLUN       , ONLY : NULOUT
USE YOM_YGFL     , ONLY : TYPE_GFLD
USE YOMMP0       , ONLY : NPROC
USE MPL_MODULE   , ONLY : MPL_ALLREDUCE
USE YOMVAR       , ONLY : LSLADREP
USE MODEL_DYNAMICS_MOD , ONLY : MODEL_DYNAMICS_TYPE

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)        ,INTENT(INOUT) :: YDGMV
TYPE(MODEL_DYNAMICS_TYPE),INTENT(IN):: YDML_DYN
TYPE(TYPE_GFLD)   ,INTENT(INOUT) :: YGFL
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPTOT
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPBLKS
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSURF0(YDGEOMETRY%YRDIM%NPROMA,KGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSURF1(YDGEOMETRY%YRDIM%NPROMA,KGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(YDGEOMETRY%YRDIM%NPROMA,YDGMV%YT1%NDIMS,KGPBLKS) 
LOGICAL,OPTIONAL  ,INTENT(IN)    :: LDAD
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT) :: PNORMS5(2)
!------------------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IST, IEND, IBL, JKGLO, JROF, JFLD

LOGICAL :: LLMGFIX,LLAD

REAL(KIND=JPRB) :: ZPRE1DT(YDGEOMETRY%YRDIM%NPROMA,2,KGPBLKS),&
 &  ZDIFPOSNEG(YDGEOMETRY%YRDIM%NPROMA,2,KGPBLKS)
REAL(KIND=JPRB) :: ZDM, ZMAXD, ZRMSDIF, ZRMSFLD, ZDIFF, ZDMRATIO, ZMAXDIF
REAL(KIND=JPRB) :: ZSUMPOSNEG(3,2), ZPRENORMS(3,2), ZALPHA, ZINVAL
REAL(KIND=JPRB), ALLOCATABLE :: ZFIELD(:,:,:),ZSLBUFTEMP(:)
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#include "dist_grid.h"
#include "gath_grid.h"
#include "gpnorm1.intfb.h"

!------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PFIXER',0,ZHOOK_HANDLE)
!------------------------------------------------------------------------------

! Initializations
LLMGFIX=YGFL%LTRCMFMG.OR.(YDML_DYN%YRDYN%NGPMASCOR>0)
IST=1

!  Detect when this code is being called from adjoint
LLAD=.false.
IF(PRESENT(LDAD)) LLAD=LDAD

!----------------------------------------------------------------------------
! Proportional mass fixer
!----------------------------------------------------------------------------

IF (.NOT.LLMGFIX.OR.YGFL%NMFDIAGLEV>1) THEN
! Compute total mass before and after advection
!$OMP PARALLEL DO SCHEDULE(STATIC) &
!$OMP& PRIVATE(JKGLO,IEND,IBL,JROF)
  DO JKGLO=1,KGPTOT,YDGEOMETRY%YRDIM%NPROMA
    IEND=MIN(YDGEOMETRY%YRDIM%NPROMA,KGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA+1
    DO JROF=IST,IEND
      ZPRE1DT(JROF,1,IBL)=PSURF0(JROF,IBL)
      ZPRE1DT(JROF,2,IBL)=PSURF1(JROF,IBL)  
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

  IF (LSLADREP.AND.LLAD) THEN
    ! Remap from X to GP space
    ALLOCATE(ZFIELD(YDGEOMETRY%YRDIM%NPROMA,2,YDGEOMETRY%YRDIM%NGPBLKS))
!$OMP PARALLEL PRIVATE(JFLD,JKGLO,IBL,JROF,ZSLBUFTEMP)
    ALLOCATE (ZSLBUFTEMP(YDML_DYN%YRAD%NASLB1))
!$OMP DO SCHEDULE(STATIC)
    DO JFLD=1,2
      DO JKGLO=1,KGPTOT,YDGEOMETRY%YRDIM%NPROMA
        IBL=(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA+1
        DO JROF=JKGLO,MIN(JKGLO-1+YDGEOMETRY%YRDIM%NPROMA,KGPTOT)
          ZSLBUFTEMP(YDML_DYN%YRSLREP%NADCORE(JROF))=ZPRE1DT(JROF-JKGLO+1,JFLD,IBL)
        ENDDO
      ENDDO
      DO JKGLO=1,YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIM%NPROMA
        IBL=(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA+1
        DO JROF=JKGLO,MIN(JKGLO-1+YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRGEM%NGPTOT)
          ZFIELD(JROF-JKGLO+1,JFLD,IBL)=ZSLBUFTEMP(YDML_DYN%YRAD%NSLCORE(JROF))
        ENDDO
      ENDDO
    ENDDO
!$OMP END DO
    DEALLOCATE(ZSLBUFTEMP)
!$OMP END PARALLEL
    CALL GPNORM1(YDGEOMETRY,ZFIELD,2,.FALSE.,PNORMS=ZPRENORMS)
    DEALLOCATE(ZFIELD)
  ELSE
    CALL GPNORM1(YDGEOMETRY,ZPRE1DT,2,.FALSE.,PNORMS=ZPRENORMS)
  ENDIF
  IF (PRESENT(PNORMS5)) PNORMS5(1:2)=ZPRENORMS(1,1:2)

  IF (.NOT.LLMGFIX) THEN
    ZALPHA=ZPRENORMS(1,1)/ZPRENORMS(1,2)
!$OMP PARALLEL DO SCHEDULE(STATIC) &
!$OMP& PRIVATE(JKGLO,IEND,IBL,JROF)
    DO JKGLO=1,KGPTOT,YDGEOMETRY%YRDIM%NPROMA
      IEND=MIN(YDGEOMETRY%YRDIM%NPROMA,KGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA+1
      DO JROF=IST,IEND
        PSURF1(JROF,IBL)=ZALPHA*PSURF1(JROF,IBL)
        PGMVT1S(JROF,YDGMV%YT1%MSP,IBL)=LOG(PSURF1(JROF,IBL))
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
ENDIF

!----------------------------------------------------------------------------
! Mc Gregor's mass fixer
!----------------------------------------------------------------------------

IF (LLMGFIX) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) &
!$OMP& PRIVATE(JKGLO,IEND,IBL,JROF)
  DO JKGLO=1,KGPTOT,YDGEOMETRY%YRDIM%NPROMA
    IEND=MIN(YDGEOMETRY%YRDIM%NPROMA,KGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA+1
    DO JROF=IST,IEND
      ZDIFPOSNEG(JROF,1,IBL)=MAX(0.0_JPRB,PSURF1(JROF,IBL)-PSURF0(JROF,IBL))
      ZDIFPOSNEG(JROF,2,IBL)=MIN(0.0_JPRB,PSURF1(JROF,IBL)-PSURF0(JROF,IBL))
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
 
  IF (LSLADREP.AND.LLAD) THEN
    ! Remap from X to GP space
    ALLOCATE(ZFIELD(YDGEOMETRY%YRDIM%NPROMA,2,YDGEOMETRY%YRDIM%NGPBLKS))
!$OMP PARALLEL PRIVATE(JFLD,JKGLO,IBL,JROF,ZSLBUFTEMP)
    ALLOCATE (ZSLBUFTEMP(YDML_DYN%YRAD%NASLB1))
!$OMP DO SCHEDULE(STATIC)
    DO JFLD=1,2
      DO JKGLO=1,KGPTOT,YDGEOMETRY%YRDIM%NPROMA
        IBL=(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA+1
        DO JROF=JKGLO,MIN(JKGLO-1+YDGEOMETRY%YRDIM%NPROMA,KGPTOT)
          ZSLBUFTEMP(YDML_DYN%YRSLREP%NADCORE(JROF))=ZDIFPOSNEG(JROF-JKGLO+1,JFLD,IBL)
        ENDDO
      ENDDO
      DO JKGLO=1,YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIM%NPROMA
        IBL=(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA+1
        DO JROF=JKGLO,MIN(JKGLO-1+YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRGEM%NGPTOT)
          ZFIELD(JROF-JKGLO+1,JFLD,IBL)=ZSLBUFTEMP(YDML_DYN%YRAD%NSLCORE(JROF))
        ENDDO
      ENDDO
    ENDDO
!$OMP END DO
    DEALLOCATE(ZSLBUFTEMP)
!$OMP END PARALLEL
    CALL GPNORM1(YDGEOMETRY,ZFIELD,2,.FALSE.,PNORMS=ZSUMPOSNEG)
    DEALLOCATE(ZFIELD)
  ELSE
    CALL GPNORM1(YDGEOMETRY,ZDIFPOSNEG,2,.FALSE.,PNORMS=ZSUMPOSNEG)
  ENDIF
  IF (PRESENT(PNORMS5)) PNORMS5(1:2)=ZSUMPOSNEG(1,1:2)

  ZALPHA=SQRT(-ZSUMPOSNEG(1,2)/ZSUMPOSNEG(1,1))
  ZINVAL=1.0_JPRB/ZALPHA
!$OMP PARALLEL DO SCHEDULE(STATIC) &
!$OMP& PRIVATE(JKGLO,IEND,IBL,JROF)
  DO JKGLO=1,KGPTOT,YDGEOMETRY%YRDIM%NPROMA
    IEND=MIN(YDGEOMETRY%YRDIM%NPROMA,KGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA+1
    DO JROF=IST,IEND
      PSURF1(JROF,IBL)=PSURF0(JROF,IBL)+ZALPHA*ZDIFPOSNEG(JROF,1,IBL)+&
        &                                   ZINVAL*ZDIFPOSNEG(JROF,2,IBL)
      PGMVT1S(JROF,YDGMV%YT1%MSP,IBL)=LOG(PSURF1(JROF,IBL))
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!----------------------------------------------------------------------------
! Compute mass fixer diagnostics
!----------------------------------------------------------------------------
IF (YGFL%NMFDIAGLEV>1) THEN
  ZMAXD=0.0_JPRB
  ZRMSDIF=0.0_JPRB
  ZRMSFLD=0.0_JPRB
  DO JKGLO=1,KGPTOT,YDGEOMETRY%YRDIM%NPROMA
    IEND=MIN(YDGEOMETRY%YRDIM%NPROMA,KGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA+1
  ! calculation of surface pressures  
    DO JROF=IST,IEND
      ZDIFF=ZPRE1DT(JROF,2,IBL)-PSURF1(JROF,IBL)
      ZRMSDIF=ZRMSDIF+ZDIFF*ZDIFF
      ZRMSFLD=ZRMSFLD+ZPRE1DT(JROF,2,IBL)*ZPRE1DT(JROF,2,IBL)
      ZMAXD=MAX(ABS(ZDIFF),ZMAXD)
    ENDDO
  ENDDO
  IF (NPROC>1) THEN
    CALL MPL_ALLREDUCE(ZRMSDIF,'SUM',LDREPROD=.FALSE.,CDSTRING='PFIXER:')
    CALL MPL_ALLREDUCE(ZRMSFLD,'SUM',LDREPROD=.FALSE.,CDSTRING='PFIXER:')
    CALL MPL_ALLREDUCE(ZMAXD,'MAX',LDREPROD=.FALSE.,CDSTRING='PFIXER:')
  ENDIF
  ZRMSDIF=SQRT(ZRMSDIF/YDGEOMETRY%YRGEM%NGPTOTG)
  ZRMSFLD=SQRT(ZRMSFLD/YDGEOMETRY%YRGEM%NGPTOTG)
! write header for fixer output: mass imbalance, imbalance ratio to total mass x 100, max fixer correction
! over RMS norm of corrected field x 100, ratio of rms norm of correction field to norm of field x 100
  WRITE(NULOUT,*) '----------------------------------------------------------------------------'
  WRITE(NULOUT,*) '            ADVECTION PRESSURE MASS FIXER GLOBAL DIAGNOSTICS             '
  WRITE(NULOUT,*) '    FIELD         DM       DM/Mtot %    max(dij)/|field| %   |dij|/|field| %'
  WRITE(NULOUT,*) '----------------------------------------------------------------------------'

  ZDM=ZPRENORMS(1,2)-ZPRENORMS(1,1)
  ZDMRATIO=100.0_JPRB*ZDM/ZPRENORMS(1,1)
  ZMAXDIF=100.0_JPRB*ZMAXD/ZRMSFLD
  ZRMSDIF=100.0_JPRB*ZRMSDIF/ZRMSFLD
  WRITE(NULOUT,'(A13,2X,E10.4,1X,E9.2,6X,E10.2,11X,E9.2)') 'SURF PRESS',&
        &           ZDM,ZDMRATIO,ZMAXDIF,ZRMSDIF

ENDIF

!------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PFIXER',1,ZHOOK_HANDLE)
END SUBROUTINE PFIXER
