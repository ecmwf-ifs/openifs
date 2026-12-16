! (C) Copyright 1989- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE AER_THOMAS &
 !---input
 & ( KLEV, PA, PB, PC, PCENIN, &
 &   PCENOUT )  

!**** *AER_THOMAS* -  ROUTINE FOR SOLVING THOMAS ALGORITHM FOR TRIDIAGONAL MATRIXES
!                     THE THOMAS ALGORITHM TRANSFORMS THE TRIDIAGONAL MATRIX INTO AN UPPER TRIANGULAR ONE
!                     WHICH IS SOLVED BY BACK SUBSTITUTION

!      SAMUEL REMY

!**   INTERFACE.
!     ----------
!          *AER_THOMAS* IS CALLED FROM *AER_SEDIMNT*

! INPUTS:
! -------

! OUTPUTS:
! --------
! PAERO (KLON,KLEV)   : CONCENTRATION                  (kg kg-1)

!     EXTERNALS.
!     ----------
!          NONE

!     MODIFICATIONS.
!     -------------

!     SWITCHES.
!     --------

!     MODEL PARAMETERS
!     ----------------

!-----------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK, JPHOOK

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1  ARGUMENTS
!             ---------

!---input fields
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PA(KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB(2:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC(1:KLEV-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCENIN(1:KLEV)

!---output fields
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCENOUT(KLEV) 

!---local fields

INTEGER(KIND=JPIM) :: JK
REAL(KIND=JPRB)    :: ZALPHA(KLEV),ZBETA(2:KLEV),ZG(KLEV)

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_THOMAS',0,ZHOOK_HANDLE)

ZALPHA(1)=PA(1)
DO JK=2, KLEV
  ZBETA(JK)=PB(JK)/ZALPHA(JK-1)
  ZALPHA(JK)=PA(JK)-ZBETA(JK)*PC(JK-1)
ENDDO
ZG(1)=PCENIN(1)
DO JK=2, KLEV
  ZG(JK)=PCENIN(JK) - ZBETA(JK)*ZG(JK-1)
ENDDO

PCENOUT(KLEV)=ZG(KLEV)/ZALPHA(KLEV)
DO JK=KLEV-1,1,-1
  PCENOUT(JK)=(ZG(JK)-PC(JK)*PCENOUT(JK+1))/ZALPHA(JK)
ENDDO

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_THOMAS',1,ZHOOK_HANDLE)
END SUBROUTINE AER_THOMAS

