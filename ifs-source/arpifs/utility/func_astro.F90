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

MODULE FUNC_ASTRO

IMPLICIT NONE

PRIVATE

PUBLIC LONLAT_TO_XYZ

INTERFACE LONLAT_TO_XYZ    ! Define generic functions.
  MODULE PROCEDURE LONLAT_TO_XYZ_1, LONLAT_TO_XYZ_2, LONLAT_TO_XYZ_3
END INTERFACE LONLAT_TO_XYZ

CONTAINS

!====================================================================================== 
! Compute the cartesian coordinates of the input point(s) given their distance (PDIST) 
! to the origin point and their longitudes and latitudes (PLON, PLAT). 
!
! Inputs:
!    PDIST : Distance  [km].
!    PLON  : Longitude [rad].
!    PLAT  : Latitude  [rad].
!
! Outputs:
!    PX, PY, PZ : Cartesian coordinates of the input point(s).
!
! Author: Philippe Lopez, September 2023.
!
!====================================================================================== 

! Function with double-precision array inputs/outputs.
SUBROUTINE LONLAT_TO_XYZ_1(KIDIA, KFDIA, KLON, PDIST, PLON, PLAT, PX, PY, PZ)

USE YOMHOOK, ONLY : LHOOK, DR_HOOK, JPHOOK
USE PARKIND1, ONLY : JPIM, JPRD

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM), INTENT(IN)  :: KIDIA
INTEGER(KIND=JPIM), INTENT(IN)  :: KFDIA
INTEGER(KIND=JPIM), INTENT(IN)  :: KLON
REAL(KIND=JPRD),    INTENT(IN)  :: PDIST
REAL(KIND=JPRD),    INTENT(IN)  :: PLON(KLON)
REAL(KIND=JPRD),    INTENT(IN)  :: PLAT(KLON)
REAL(KIND=JPRD),    INTENT(OUT) :: PX(KLON)
REAL(KIND=JPRD),    INTENT(OUT) :: PY(KLON)
REAL(KIND=JPRD),    INTENT(OUT) :: PZ(KLON)

INTEGER(KIND=JPIM) :: JL

IF (LHOOK) CALL DR_HOOK('FUNC_ASTRO:LONLAT_TO_XYZ_1',0,ZHOOK_HANDLE)

DO JL = KIDIA, KFDIA
  PX(JL) = PDIST * COS(PLAT(JL)) * COS(PLON(JL))
  PY(JL) = PDIST * COS(PLAT(JL)) * SIN(PLON(JL))
  PZ(JL) = PDIST * SIN(PLAT(JL))
ENDDO

IF (LHOOK) CALL DR_HOOK('FUNC_ASTRO:LONLAT_TO_XYZ_1',1,ZHOOK_HANDLE)
END SUBROUTINE LONLAT_TO_XYZ_1

!--------------------------------------------------------------

! Function with double-precision scalar inputs/outputs.
SUBROUTINE LONLAT_TO_XYZ_2(PDIST, PLON, PLAT, PX, PY, PZ)

USE YOMHOOK, ONLY : LHOOK, DR_HOOK, JPHOOK
USE PARKIND1, ONLY : JPRD

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

REAL(KIND=JPRD),    INTENT(IN)  :: PDIST
REAL(KIND=JPRD),    INTENT(IN)  :: PLON
REAL(KIND=JPRD),    INTENT(IN)  :: PLAT
REAL(KIND=JPRD),    INTENT(OUT) :: PX
REAL(KIND=JPRD),    INTENT(OUT) :: PY
REAL(KIND=JPRD),    INTENT(OUT) :: PZ

IF (LHOOK) CALL DR_HOOK('FUNC_ASTRO:LONLAT_TO_XYZ_2',0,ZHOOK_HANDLE)

PX = PDIST * COS(PLAT) * COS(PLON)
PY = PDIST * COS(PLAT) * SIN(PLON)
PZ = PDIST * SIN(PLAT)

IF (LHOOK) CALL DR_HOOK('FUNC_ASTRO:LONLAT_TO_XYZ_2',1,ZHOOK_HANDLE)
END SUBROUTINE LONLAT_TO_XYZ_2

!--------------------------------------------------------------
  
! Function with double-precision array inputs/outputs.
SUBROUTINE LONLAT_TO_XYZ_3(KIDIA, KFDIA, KLON, PDIST, PLON, PLAT, PX, PY, PZ)

USE YOMHOOK, ONLY : LHOOK, DR_HOOK, JPHOOK
USE PARKIND1, ONLY : JPIM, JPRD

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
  
INTEGER(KIND=JPIM), INTENT(IN)  :: KIDIA
INTEGER(KIND=JPIM), INTENT(IN)  :: KFDIA
INTEGER(KIND=JPIM), INTENT(IN)  :: KLON
REAL(KIND=JPRD),    INTENT(IN)  :: PDIST(KLON)
REAL(KIND=JPRD),    INTENT(IN)  :: PLON(KLON)
REAL(KIND=JPRD),    INTENT(IN)  :: PLAT(KLON)
REAL(KIND=JPRD),    INTENT(OUT) :: PX(KLON)
REAL(KIND=JPRD),    INTENT(OUT) :: PY(KLON)
REAL(KIND=JPRD),    INTENT(OUT) :: PZ(KLON)

INTEGER(KIND=JPIM) :: JL

IF (LHOOK) CALL DR_HOOK('FUNC_ASTRO:LONLAT_TO_XYZ_3',0,ZHOOK_HANDLE)

DO JL = KIDIA, KFDIA
  PX(JL) = PDIST(JL) * COS(PLAT(JL)) * COS(PLON(JL))
  PY(JL) = PDIST(JL) * COS(PLAT(JL)) * SIN(PLON(JL))
  PZ(JL) = PDIST(JL) * SIN(PLAT(JL))
ENDDO

IF (LHOOK) CALL DR_HOOK('FUNC_ASTRO:LONLAT_TO_XYZ_3',1,ZHOOK_HANDLE)
END SUBROUTINE LONLAT_TO_XYZ_3
  
END MODULE FUNC_ASTRO
