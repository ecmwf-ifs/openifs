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

SUBROUTINE TRGPLAT(YDGEOMETRY,KSETA, KSETB,PBUFFAUX,PBUFF)

!**** *TRGPLAT*  - Transposition of GridPoints reordered by latitudes

!     Purpose.
!     --------
!     Transpose data arrays from the the Grid Point space to data reordered 
!     by latitudes

!**   Interface.
!     ----------
!        *CALL* *TRGPLAT*

!        Explicit arguments :
!        --------------------
!         KSETA       - input integer A set number in grid point space
!         KSETB       - input integer B set number in grid point space
!         PBUFFAUX    - input 2D array with grid point data (Field, Data)      
!         PBUFF       - output 2D array with data reordered by latitudes (Field, Data)


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by CMFCOUPLE

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Iria Ayan-Miguez
!      Original : May-2022

! Modifications
! -------------

! End Modifications
!      ----------------------------------------------------------------

USE GEOMETRY_MOD  , ONLY : GEOMETRY
USE PARKIND1      , ONLY : JPRD, JPIM, JPRB
USE YOMHOOK       , ONLY : LHOOK, DR_HOOK, JPHOOK

!      ----------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)                   ,INTENT(IN)  :: YDGEOMETRY
INTEGER(KIND=JPIM)               ,INTENT(IN)  :: KSETA
INTEGER(KIND=JPIM)               ,INTENT(IN)  :: KSETB
REAL(KIND=JPRB)                  ,INTENT(IN)  :: PBUFFAUX(:,:)
REAL(KIND=JPRB)                  ,INTENT(OUT) :: PBUFF(:,:)


INTEGER(KIND=JPIM) :: IOFFSET, IOFFSETAUX, JLAT, NUMP

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

!      ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRGPLAT',0,ZHOOK_HANDLE)

ASSOCIATE( YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE( NONL=>YDMP%NONL, NPTRFRSTLAT=>YDMP%NPTRFRSTLAT, NPTRLSTLAT=>YDMP%NPTRLSTLAT )
!      ----------------------------------------------------------------

IOFFSET = 1
IOFFSETAUX=1
   
DO JLAT=1, NPTRFRSTLAT(KSETA)-1
   IOFFSET = IOFFSET+SUM(NONL(JLAT,:))
ENDDO

DO JLAT=NPTRFRSTLAT(KSETA), NPTRLSTLAT(KSETA)
   IOFFSET = IOFFSET+SUM(NONL(JLAT,:KSETB-1))
   NUMP=NONL(JLAT,KSETB)

   IF (NUMP > 0) THEN
     PBUFF(:,IOFFSET:IOFFSET+NUMP-1)=PBUFFAUX(:,IOFFSETAUX:IOFFSETAUX+NUMP-1)
     IOFFSETAUX = IOFFSETAUX+NUMP
   ENDIF
   IOFFSET= IOFFSET+SUM(NONL(JLAT,KSETB:))           
ENDDO

!      ----------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TRGPLAT',1,ZHOOK_HANDLE)
END SUBROUTINE TRGPLAT
