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

SUBROUTINE POSTPHY_GLOB(YDGEOMETRY,YDSURF,YDMODEL,KFIELD,PDIAG_VEC,PSD_VD)


!**** *POSTPHY_GLOB - Post physics global computations

!     Purpose.
!     --------
!           Performs physics diagnostics computation requiring global 
!       communication such as 2D quantities divergence. 

!**   Interface.
!     ----------
!        *CALL* *POSTPHY_GLOB*

!        Explicit arguments : see in EC_PHYS_DRV
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        IFS scientific documentation

!     Author.
!     -------
!      Filip VANA  *ECMWF*
!      Original : 17-Oct-2022

!     Modifications.
!     --------------

!     -------------------------------------------------------------------------

USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE TYPE_MODEL         , ONLY : MODEL
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCT3             , ONLY : NSTEP
USE YOMPPC             , ONLY : LRSACC
USE YOMDYNA_STATIC     , ONLY : LGRADGP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TSURF)       ,INTENT(IN)    :: YDSURF
TYPE(MODEL)       ,INTENT(IN)    :: YDMODEL
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELD
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIAG_VEC (YDGEOMETRY%YRGEM%NGPTOT,KFIELD,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VD(YDGEOMETRY%YRDIM%NPROMA, &
  &      YDSURF%YSD_VDD%NDIM,YDGEOMETRY%YRDIM%NGPBLKS)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: NSPECFIELD ! closest odd value of KFIELD
INTEGER(KIND=JPIM) :: IBL,ICEND,JKGLO,IOFF

! Grid-point global (2D) array with divergence
REAL(KIND=JPRB), ALLOCATABLE  :: ZDIAGDIV(:,:)
! Spectral arrays 
REAL(KIND=JPRB), ALLOCATABLE  :: ZSPEC(:,:), ZSPEC0(:,:)

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "speree.intfb.h"
#include "uvspe.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('POSTPHY_GLOB',0,ZHOOK_HANDLE)

ASSOCIATE(YDRIP=>YDMODEL%YRML_GCONF%YRRIP, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY,YSD_VD=>YDSURF%YSD_VD,&
 & YDGEM=>YDGEOMETRY%YRGEM)
ASSOCIATE(TSTEP=>YDRIP%TSTEP,NSPEC2=>YDDIM%NSPEC2, &
 & LFPOS_EC_PHYS=>YDEPHY%LFPOS_EC_PHYS, NGPTOT=>YDGEM%NGPTOT, &
 & LFPOS_ACC_RESET=>YDEPHY%LFPOS_ACC_RESET, NPROMA=>YDDIM%NPROMA)

!     ------------------------------------------------------------------

!*       0.    ALLOCATE THE WORK ARRAYS
!              ------------------------

NSPECFIELD=2*(KFIELD/2)+1 !Make sure it is odd

ALLOCATE(ZSPEC (NSPECFIELD,NSPEC2)) 
ALLOCATE(ZSPEC0(NSPECFIELD,NSPEC2))
ALLOCATE(ZDIAGDIV(NGPTOT,KFIELD))

!     ------------------------------------------------------------------

!*       1.    SPECTRAL SPACE COMPUTATION
!              --------------------------

! Computes divergence
IF (.NOT.LGRADGP) THEN

  ! Computation involving spectral space
  ZSPEC0(:,:)=0._JPRB
  CALL UVSPE(YDGEOMETRY,ZSPEC0,ZSPEC,PDIAG_VEC(:,:,1),PDIAG_VEC(:,:,2), &
    &        NSPECFIELD,KFIELD,1)
  CALL SPEREE(YDGEOMETRY,NSPECFIELD,KFIELD,ZSPEC,ZDIAGDIV)

ELSE

  ! Grid point space derivatives
  !CALL GP_DERIVATIVES(YDGEOMETRY,....
  CALL ABOR1(" POSTPHY_GLOB: Gridpoint divergence of physics fluxes is not coded.")

ENDIF

!     ------------------------------------------------------------------

!*       2.    STORE THE RESULTS IN SURF STRUCTURE
!              -----------------------------------

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ICEND,IBL,IOFF)
DO JKGLO=1,NGPTOT,NPROMA

  IBL=(JKGLO-1)/NPROMA+1
  IOFF=JKGLO
  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)

  ! Considering the following identities
  ! LDRSACC =LRSACC
  ! LDFSTEP =(NSTEP > 0)
  ! LDMLPP  = LFPOS_EC_PHYS
  ! LDACCRS = LFPOS_ACC_RESET
  ! the triggering condition 
  !IF ((LDRSACC.AND.(LDFSTEP.OR.LDMLPP)).OR.LDACCRS) THEN
  ! can be rewritten to: (Just make sure it stays consistent with CPEDIA)
  IF ((LRSACC.AND.((NSTEP==0).OR.LFPOS_EC_PHYS)).OR.LFPOS_ACC_RESET) THEN

    ! reset accumulated fluxes
    PSD_VD(1:ICEND,YSD_VD%YTIDVIM%MP,IBL)  =ZDIAGDIV(IOFF:IOFF+ICEND-1,1)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIWV%MP,IBL) =ZDIAGDIV(IOFF:IOFF+ICEND-1,2)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVILW%MP,IBL) =ZDIAGDIV(IOFF:IOFF+ICEND-1,3)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIIW%MP,IBL) =ZDIAGDIV(IOFF:IOFF+ICEND-1,4)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIR%MP,IBL)  =ZDIAGDIV(IOFF:IOFF+ICEND-1,5)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIS%MP,IBL)  =ZDIAGDIV(IOFF:IOFF+ICEND-1,6)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIOZ%MP,IBL) =ZDIAGDIV(IOFF:IOFF+ICEND-1,7)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIEN%MP,IBL) =ZDIAGDIV(IOFF:IOFF+ICEND-1,8)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIG%MP,IBL)  =ZDIAGDIV(IOFF:IOFF+ICEND-1,9)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIKE%MP,IBL) =ZDIAGDIV(IOFF:IOFF+ICEND-1,10)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVITE%MP,IBL) =ZDIAGDIV(IOFF:IOFF+ICEND-1,11)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIWEN%MP,IBL)=ZDIAGDIV(IOFF:IOFF+ICEND-1,12)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIWG%MP,IBL) =ZDIAGDIV(IOFF:IOFF+ICEND-1,13)*TSTEP

  ELSE

    ! accumalate fluxes
    PSD_VD(1:ICEND,YSD_VD%YTIDVIM%MP,IBL)  = PSD_VD(1:ICEND,YSD_VD%YTIDVIM%MP,IBL) &
     &  +ZDIAGDIV(IOFF:IOFF+ICEND-1,1)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIWV%MP,IBL) = PSD_VD(1:ICEND,YSD_VD%YTIDVIWV%MP,IBL) &
     &  +ZDIAGDIV(IOFF:IOFF+ICEND-1,2)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVILW%MP,IBL) = PSD_VD(1:ICEND,YSD_VD%YTIDVILW%MP,IBL) &
     &  +ZDIAGDIV(IOFF:IOFF+ICEND-1,3)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIIW%MP,IBL) = PSD_VD(1:ICEND,YSD_VD%YTIDVIIW%MP,IBL) &
     &  +ZDIAGDIV(IOFF:IOFF+ICEND-1,4)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIR%MP,IBL)  = PSD_VD(1:ICEND,YSD_VD%YTIDVIR%MP,IBL) &
     &  +ZDIAGDIV(IOFF:IOFF+ICEND-1,5)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIS%MP,IBL)  = PSD_VD(1:ICEND,YSD_VD%YTIDVIS%MP,IBL) &
     &  +ZDIAGDIV(IOFF:IOFF+ICEND-1,6)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIOZ%MP,IBL) = PSD_VD(1:ICEND,YSD_VD%YTIDVIOZ%MP,IBL) &
     &  +ZDIAGDIV(IOFF:IOFF+ICEND-1,7)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIEN%MP,IBL) = PSD_VD(1:ICEND,YSD_VD%YTIDVIEN%MP,IBL) &
     &  +ZDIAGDIV(IOFF:IOFF+ICEND-1,8)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIG%MP,IBL)  = PSD_VD(1:ICEND,YSD_VD%YTIDVIG%MP,IBL) &
     &  +ZDIAGDIV(IOFF:IOFF+ICEND-1,9)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIKE%MP,IBL) = PSD_VD(1:ICEND,YSD_VD%YTIDVIKE%MP,IBL) &
     &  +ZDIAGDIV(IOFF:IOFF+ICEND-1,10)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVITE%MP,IBL) = PSD_VD(1:ICEND,YSD_VD%YTIDVITE%MP,IBL) &
     &  +ZDIAGDIV(IOFF:IOFF+ICEND-1,11)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIWEN%MP,IBL)= PSD_VD(1:ICEND,YSD_VD%YTIDVIWEN%MP,IBL) &
     &  +ZDIAGDIV(IOFF:IOFF+ICEND-1,12)*TSTEP
    PSD_VD(1:ICEND,YSD_VD%YTIDVIWG%MP,IBL) = PSD_VD(1:ICEND,YSD_VD%YTIDVIWG%MP,IBL) &
     &  +ZDIAGDIV(IOFF:IOFF+ICEND-1,13)*TSTEP
  ENDIF
ENDDO
!$OMP END PARALLEL DO

!     ------------------------------------------------------------------

!*       3.    CLEANING
!              --------

DEALLOCATE(ZDIAGDIV,ZSPEC,ZSPEC0)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('POSTPHY_GLOB',1,ZHOOK_HANDLE)
END SUBROUTINE POSTPHY_GLOB
