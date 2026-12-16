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

SUBROUTINE GPINO3CH(YDOZO,YDDPHY,YDEPHY,KSTART,KPROF,KPROMA,KLEV,KGPLAT,PGELAT,PKOZO)

!**** *GPINO3CH* - Ozone chemistry.
 
!     Purpose.  
!     --------
!      Memory transfer: fills PKOZO with the content of buffer TOZ2DG.

!**   Interface.
!     ----------
!        *CALL* *GPINO3CH(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!         KSTART       : start of work
!         KPROF        : depth of work
!         KPROMA       : horizontal dimension
!         KGPLAT       : DM-global number of the latitude of point jrof=KSTART

!        OUTPUT:
!         PKOZO        : fields for photochemistery of ozone

!        Implicit arguments :
!        --------------------
  
!     Method.
!     -------
!        See documentation

!     Externals.  None. 
!     ----------
!      Called by EC_PHYS.
    
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        ????

! Modifications.
! --------------
!   Original : ????
!   K. Yessad (Sep 2008): add missing comments, cleanings.
!   F. Vana : Cleaner 2D->3D array conversion.
!   T. Stockdale (Jul 2024): Interpolate from new resolution-independent ozone structure
! End Modifications
!------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK, JPHOOK

USE YOMOZO   , ONLY : TOZO
USE YOMDPHY  , ONLY : TDPHY
USE YOEPHY   , ONLY : TEPHY

! -------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TOZO)        ,INTENT(IN)    :: YDOZO
TYPE(TDPHY)       ,INTENT(IN)    :: YDDPHY
TYPE(TEPHY)       ,INTENT(IN)    :: YDEPHY
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPLAT(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAT(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PKOZO(KPROMA,KLEV,YDDPHY%NVCLIS) 

! -------------------------------------------------------------------------

INTEGER(KIND=JPIM) ::  IGL, JJ, JVAR, J1, J2, JK
REAL(KIND=JPRB  ) :: ZWEIGHT

INTEGER(KIND=JPIM) :: KLAT1(KPROMA), KLAT2(KPROMA)
REAL(KIND=JPRB) :: ZW1(KPROMA), ZW2(KPROMA)
CHARACTER(LEN=120)  :: CLERROR

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

! -------------------------------------------------------------------------

#include "abor1.intfb.h"

! -------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPINO3CH',0,ZHOOK_HANDLE)
ASSOCIATE(NTOZ2D=>YDDPHY%NTOZ2D, NTOZ3D=>YDDPHY%NTOZ3D, NVCLIS=>YDDPHY%NVCLIS, &
 & TOZ2DG=>YDOZO%TOZ2DG, NLEV=>YDOZO%NLEV, NOZOFORMAT=>YDEPHY%NOZOFORMAT)
! -------------------------------------------------------------------------

IF(NTOZ3D > 0) THEN
  CALL ABOR1('GPINIO3CH : NTOZ3D > 0 BROKEN WITH MESSAGE PASSING')
ENDIF

IF(NOZOFORMAT==0) THEN
  DO JVAR=1,NTOZ2D*NVCLIS*KLEV
    J1=MOD(JVAR-1,KLEV) +1
    J2=   (JVAR-1)/KLEV +1
    DO JJ=KSTART,KPROF
      IGL=KGPLAT(JJ)
      PKOZO(JJ,J1,J2)=TOZ2DG(JVAR,IGL)
    ENDDO
  ENDDO
ELSEIF(NOZOFORMAT==1) THEN

! Vertical interpolation requires the optional PRESSURE variable to be present
! Scientifically, it allows more accurate values over zonally-varying orography in
! the UTLS region where the vertical coordinate is partially terrain following.
! Since this is expected to be of only small and very local benefit, but would invove
! non-negligible additional computation cost, it has not yet implemented here.
  IF(KLEV/=NLEV) THEN
    WRITE(CLERROR,'(I0,''  '',I0)') KLEV,NLEV
    CALL ABOR1('GPINIO3CH : OZONE NLEV != KLEV, vertical interpolation not yet supported '//TRIM(CLERROR))
  ENDIF

! Interpolation in latitude from input grid to model grid
! Algorithm requires input grid to be regularly spaced in latitude
! Calculate weights first to avoid repeat on innermost loop, using automatic arrays
  DO JJ=KSTART,KPROF
    ZWEIGHT=1.0_JPRB+(PGELAT(JJ)-YDOZO%LAT1)/YDOZO%DLAT
    KLAT1(JJ)=MAX(1, MIN(INT(ZWEIGHT), YDOZO%NLAT-1))  ! Must be in range 1 to NLAT-1
    KLAT2(JJ)=KLAT1(JJ)+1
    ZW2(JJ)=ZWEIGHT-KLAT1(JJ)
    ZW1(JJ)=1.0_JPRB-ZW2(JJ)
  ENDDO

  DO JVAR=1,NVCLIS
    DO JK=1,KLEV
      DO JJ=KSTART,KPROF
        PKOZO(JJ,JK,JVAR)=ZW1(JJ)*YDOZO%TOZC(KLAT1(JJ),JK,JVAR)+ &
  &                       ZW2(JJ)*YDOZO%TOZC(KLAT2(JJ),JK,JVAR)
      ENDDO
    ENDDO
  ENDDO
ELSE
  CALL ABOR1('GPINIO3CH : Unrecognized NOZOFORMAT')
ENDIF

! -------------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPINO3CH',1,ZHOOK_HANDLE)
END SUBROUTINE GPINO3CH
