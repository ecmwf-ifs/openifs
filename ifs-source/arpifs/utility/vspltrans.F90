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

SUBROUTINE VSPLTRANS(YDVSPLIP,KPROMA,KST,KEND,KFLEV,KFLSA,KFLEN,PX)

!**** *VSPLTRANS* Transforms a field to B-spline space in the vertical

!     Purpose.
!     --------
!        * Transforms a field to B-spline space in the vertical for
!          easy vertical interpolation with cubic splines

!**   Interface.
!     ----------
!        *CALL* *VSPLTRANS(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KST     - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.

!        INPUT/OUTPUT:

!          PX      - on input: field to be transformed
!                    on output: result of transform

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           TRIDIA

!           Called by LATTEX.

!     Author.
!     -------
!        A. UNTCH 

!     Modifications.
!     --------------
!        Original : AUGUST 2001.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K.Yessad (Nov 2008): replace TRIDIAVSPL by TRIDIA + cleanings
!     ------------------------------------------------------------------

USE YOMVSPLIP , ONLY : TVSPLIP
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TVSPLIP)     ,INTENT(IN)    :: YDVSPLIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PX(KPROMA,KFLSA:KFLEN) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSOL(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZRHS(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZDERI_T(KPROMA)
REAL(KIND=JPRB) :: ZDERI_B(KPROMA)

INTEGER(KIND=JPIM) :: JROF, JLEV, IDIM
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "tridia.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VSPLTRANS',0,ZHOOK_HANDLE)
ASSOCIATE(RVSPTRI=>YDVSPLIP%RVSPTRI, RVSPC=>YDVSPLIP%RVSPC)
!     ------------------------------------------------------------------

IDIM=KEND-KST+1

! estimate first derivatives of PX at top and bottom
!!ZDERI_T(KST:KEND)=(PX(KST:KEND,2)-PX(KST:KEND,1))*RVSPC(9)
ZDERI_T(KST:KEND)=0.0_JPRB
!!ZDERI_B(KST:KEND)=(PX(KST:KEND,KFLEV)-PX(KST:KEND,KFLEV-1))*RVSPC(10)
ZDERI_B(KST:KEND)=0.0_JPRB

DO JROF = KST, KEND
  ZRHS(JROF,1)=PX(JROF,1)+RVSPC(4)*ZDERI_T(JROF)
ENDDO

DO JLEV=2,KFLEV-1
  ZRHS(KST:KEND,JLEV)=PX(KST:KEND,JLEV)
ENDDO

DO JROF = KST, KEND
  ZRHS(JROF,KFLEV)=PX(JROF,KFLEV)+RVSPC(8)*ZDERI_B(JROF)
ENDDO

CALL TRIDIA(KFLEV,IDIM,KST,KEND,1,RVSPTRI,ZRHS,ZSOL)

DO JLEV=1,KFLEV
  PX(KST:KEND,JLEV)=ZSOL(KST:KEND,JLEV)
ENDDO

DO JROF = KST, KEND
  PX(JROF,      0)=RVSPC(1)*ZDERI_T(JROF)&
   & +RVSPC(2)*PX(JROF,1)+RVSPC(3)*PX(JROF,2)  
ENDDO

DO JROF = KST, KEND
  PX(JROF,KFLEV+1)=RVSPC(5)*ZDERI_B(JROF)&
   & +RVSPC(6)*PX(JROF,KFLEV-1)+RVSPC(7)*PX(JROF,KFLEV)  
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('VSPLTRANS',1,ZHOOK_HANDLE)
END SUBROUTINE VSPLTRANS
