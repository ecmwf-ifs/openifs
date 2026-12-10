! (C) Copyright 1989- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE SUSDP_DERIV    (YDSURF, KIDIA, KFDIA, PSLT, PSSDP2, PSSDP3, KLEVS3D)

!     ------------------------------------------------------------------
!**   *SUSDP_DERIV* - COMPUTES DERIVED VALUES FOR THE CALIBRATED SURFACE SPATIALLY DISTRIBUTES PARAMETERS

!     PURPOSE
!     -------
!     COMPUTES DERIVED VALUES FOR CALIBRATED SPATIALLY DISTRIBUTED FIELDS

!     INTERFACE
!     ---------
!     *SUSDP_DERIV* IS CALLED BY *SUGRIDG* AND *SUINIF1S*

!     INPUT PARAMETERS:
!     *KIDIA*        START POINT
!     *KFDIA*        END POINT   
!     *PSLT*         SOIL TYPE (REAL)                               (1-7)
!     *KLEVS3D*      SOIL LEVELS (INTEGER)
!     
!     OUTPUT PARAMETERS:
!     *PSSDP2*      OBJECT WITH SPATIALLY DISTRIB. FIELDS 2D     
!     *PSSDP3*      OBJECT WITH SPATIALLY DISTRIB. FIELDS 3D     

!     METHOD
!     ------
!     IT IS NOT ROCKET SCIENCE, BUT CHECK DOCUMENTATION

!     Original  I. Ayan-Miguez September 2023
!     ------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB, JPRD
USE, INTRINSIC :: ISO_C_BINDING

!ifndef INTERFACE

USE YOMHOOK,  ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOS_SURF, ONLY : TSURF, GET_SURF

USE ABORT_SURF_MOD
USE SUSDP_DERIV_CTL_MOD
!endif INTERFACE

IMPLICIT NONE

! Declaration of arguments

TYPE(C_PTR)       ,INTENT(IN)    :: YDSURF
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLT(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSSDP2(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSSDP3(:,:,:) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVS3D

!ifndef INTERFACE

TYPE(TSURF), POINTER :: YSURF
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUSDP_DERIV',0,ZHOOK_HANDLE)

YSURF => GET_SURF(YDSURF)

CALL SUSDP_DERIV_CTL   (KIDIA, KFDIA, PSLT, KLEVS3D, PSSDP2, PSSDP3, YSURF%YVEG, YSURF%YSOIL, YSURF%YAGS, YSURF%YCST)  

IF (LHOOK) CALL DR_HOOK('SUSDP_DERIV',1,ZHOOK_HANDLE)

!endif INTERFACE

!     ------------------------------------------------------------------

END SUBROUTINE SUSDP_DERIV
