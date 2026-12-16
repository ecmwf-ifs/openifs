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

INTERFACE
SUBROUTINE ESPCPLNEW(KDLON,KDGLG,KFLEVL,KSTA,KEND,KLEVOFF,&
 & KNVALUE,KMVALUE,KMPSP_Q,KNEK0,KNEK1,KNEN1,KNEN2,LDSPNUSPDL,LDSPQ, &
 & PSPNUDVOR,PSPNUDDIV,PSPNUDT,PSPNUDQ,PSPNUDSP, &
 & PSPVOR3,PSPDIV3,PSPT3,PSPGFL3,PSPSP3, &
 & PSPVOR,PSPDIV,PSPT,PSPGFL,PSPSP)
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGLG
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEVL
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVOFF
INTEGER(KIND=JPIM),INTENT(IN)    :: KNVALUE(:)
INTEGER(KIND=JPIM),INTENT(IN)    :: KMVALUE(:)
INTEGER(KIND=JPIM),INTENT(IN)    :: KMPSP_Q
INTEGER(KIND=JPIM),INTENT(IN)    :: KNEK0
INTEGER(KIND=JPIM),INTENT(IN)    :: KNEK1
INTEGER(KIND=JPIM),INTENT(IN)    :: KNEN1
INTEGER(KIND=JPIM),INTENT(IN)    :: KNEN2
LOGICAL           ,INTENT(IN)    :: LDSPNUSPDL
LOGICAL           ,INTENT(IN)    :: LDSPQ
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPNUDVOR
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPNUDDIV
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPNUDT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPNUDQ
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPNUDSP
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPVOR3(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDIV3(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT3(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPGFL3(:,:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPSP3(:)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVOR(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIV(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPGFL(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSP(:) 

!     ------------------------------------------------------------------
END SUBROUTINE ESPCPLNEW
END INTERFACE
