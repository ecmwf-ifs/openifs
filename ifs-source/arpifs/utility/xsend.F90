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

SUBROUTINE XSEND(CDTAG,PFIELD,PFIELD2,PFIELD3,PFULL,PFULL2,PSCALAR)
!!
!!
!!     PURPOSE 
!!     --------
!!
!!     Front-end to xias_send_block for Arpege 
!!     See that function for doc, if comments on args, below, are not enough.
!!
!!     The only added value is 
!!        - to test if Xios is active in Arpege
!!        - to allow for sending a field (PFULL, PFULL2)  which is not cut in 
!!          blocks , or a scalar (PSCALAR)
!!
!!     AUTHOR
!!     ------
!!
!!     S.Sénési, CNRM
!!
!!     MODIFICATION
!!     --------------
!!
!!     Original    04/2016  - Was named mse/externams/mse_xios_send
!!
!!     01/2018 D. St-Martin : no xios_send_field at timestep<=0
!!     04/2019 S. Sénési    : simplify a lot (no more auto-delaration of fields)
!!                            and adapt to separation of Arpege and Surfex re. Xios
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE YOMHOOK, ONLY : LHOOK, DR_HOOK, JPHOOK
USE PARKIND1, ONLY : JPRB

#ifdef WXIOS
USE YOMXIOS, ONLY : LXIOS
USE MODD_XIAS, ONLY : NTIMESTEP
USE XIOS, ONLY : XIOS_SEND_FIELD
#endif

IMPLICIT NONE

!
!   Arguments
!
CHARACTER(LEN=*), INTENT(IN)               :: CDTAG   ! Field name
REAL(KIND=JPRB) , INTENT(IN), OPTIONAL, DIMENSION(:)    :: PFIELD  ! Field data block
REAL(KIND=JPRB) , INTENT(IN), OPTIONAL, DIMENSION(:,:)  :: PFIELD2 ! (or) 2d field data block
REAL(KIND=JPRB) , INTENT(IN), OPTIONAL, DIMENSION(:,:,:):: PFIELD3 ! (or) 3d field data block
REAL(KIND=JPRB) , INTENT(IN), OPTIONAL, DIMENSION(:)    :: PFULL   ! Full data field (not a block)
REAL(KIND=JPRB) , INTENT(IN), OPTIONAL, DIMENSION(:,:)  :: PFULL2  ! Full data field (not a block)
REAL(KIND=JPRB) , INTENT(IN), OPTIONAL                  :: PSCALAR ! A scalar data 

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

#ifdef WXIOS
#include "xias_send_block.intfb.h"
#endif

IF (LHOOK) CALL DR_HOOK('XSEND',0,ZHOOK_HANDLE)

#ifdef WXIOS
!$OMP SINGLE
IF (LXIOS) THEN
  !  NO XIOS_SEND_FIELD AT NTIMESTEP={-1} => SEND NOT TAKEN INTO ACCOUNT BY XIOS
  IF ( NTIMESTEP > 0 ) THEN
    IF (PRESENT(PFIELD)) THEN 
      CALL XIAS_SEND_BLOCK(CDTAG,PFIELD=PFIELD)
    ELSEIF (PRESENT(PFIELD2)) THEN 
      CALL XIAS_SEND_BLOCK(CDTAG,PFIELD2=PFIELD2)
    ELSEIF (PRESENT(PFIELD3)) THEN 
      CALL XIAS_SEND_BLOCK(CDTAG,PFIELD3=PFIELD3)
    ELSEIF (PRESENT(PFULL)) THEN
      CALL XIOS_SEND_FIELD(CDTAG,PFULL)
    ELSEIF (PRESENT(PFULL2)) THEN 
      CALL XIOS_SEND_FIELD(CDTAG,PFULL2)
    ELSEIF (PRESENT(PSCALAR)) THEN 
      CALL XIOS_SEND_FIELD(CDTAG,PSCALAR)
    ELSE
     CALL ABOR1('XSEND : MUST PROVIDE A PFIELDx FOR '//CDTAG)
    ENDIF
  ENDIF
ENDIF
!$OMP END SINGLE
#endif

IF (LHOOK) CALL DR_HOOK('XSEND',1,ZHOOK_HANDLE)
END SUBROUTINE XSEND 
