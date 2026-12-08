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

SUBROUTINE SUSLPOROG(YDGEOMETRY,PZOROGMAX,PSLOPEMAX)

!**** *SUSLPOROG*  - COMPUTE MAXIMUM VALUES IN HEIGHT AND SLOPE OROGRAPHY FIELD

!     PURPOSE.
!     --------
!        COMPUTE MAXIMUM VALUE.

!**   INTERFACE.
!     ----------
!       *CALL* *SUSLPOROG*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         YDGEOMETRY 

!        OUTPUT:
!         PZOROGMAX    : maximum orography height
!         PSLOPEMAX    : maximum orography slope

!        IMPLICIT ARGUMENTS
!        --------------------
!        See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!     F. VOITUS (Feb 2020)

!     MODIFICATIONS.
!     --------------
!
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMMP0       , ONLY : NPROC, MYPROC
USE YOMCST       , ONLY : RG
USE MPL_MODULE   , ONLY : MPL_BROADCAST
!USE YOMLUN       , ONLY : NULOUT


IMPLICIT NONE


TYPE(GEOMETRY)   ,INTENT(IN)     :: YDGEOMETRY
REAL(KIND=JPRB)  ,INTENT(OUT)    :: PZOROGMAX
REAL(KIND=JPRB)  ,INTENT(OUT)    :: PSLOPEMAX 

!     ------------------------------------------------------------------

REAL(KIND=JPRB)    :: ZMAXZ_B(YDGEOMETRY%YRDIM%NGPBLKS), ZMAXZ(NPROC)
REAL(KIND=JPRB)    :: ZMAXS_B(YDGEOMETRY%YRDIM%NGPBLKS), ZMAXS(NPROC)
REAL(KIND=JPRB)    :: ZSLOPOROG2(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB)    :: Z1SRG
INTEGER(KIND=JPIM) :: IST, IEND, IBLK, JROC, JKGLO, JROF
REAL(KIND=JPHOOK)  :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSLPOROG',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YDGEOMETRY%YRDIM%NPROMA, NGPBLKS=>YDGEOMETRY%YRDIM%NGPBLKS,&
& NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, YDGSGEOM=>YDGEOMETRY%YRGSGEOM, YDOROG=>YDGEOMETRY%YROROG)
!     ------------------------------------------------------------------

IST=1
Z1SRG = 1.0_JPRB/RG

  ! Compute local max value
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(IEND,IBLK)
DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBLK=(JKGLO-1)/NPROMA+1
  ZMAXZ_B(IBLK)=MAXVAL(YDOROG(IBLK)%OROG(IST:IEND))
  ZSLOPOROG2(IST:IEND)=((YDGSGEOM(IBLK)%GM(IST:IEND)*YDOROG(IBLK)%OROGM(IST:IEND))**2) &
                   & +((YDGSGEOM(IBLK)%GM(IST:IEND)*YDOROG(IBLK)%OROGL(IST:IEND))**2)
  ZMAXS_B(IBLK)=MAXVAL(ZSLOPOROG2(IST:IEND))
ENDDO
!$OMP END PARALLEL DO

ZMAXZ(MYPROC)=MAXVAL(ZMAXZ_B(:))
ZMAXS(MYPROC)=MAXVAL(ZMAXS_B(:))


 ! Broadcast max values on each task
DO JROC=1,NPROC
  CALL MPL_BROADCAST(ZMAXZ(JROC),KTAG=JROC,KROOT=JROC,CDSTRING='SUSLPOROG:ZOROG_MAX')
  CALL MPL_BROADCAST(ZMAXS(JROC),KTAG=JROC,KROOT=JROC,CDSTRING='SUSLPOROG:SLOPE_MAX')
ENDDO

PZOROGMAX=Z1SRG*MAXVAL(ZMAXZ(:))
PSLOPEMAX=Z1SRG*SQRT(MAXVAL(ZMAXS(:)))

!WRITE (NULOUT,*) ' SUSLPOROG : MAX. OROGRAPHY HEIGTH = ', PZOROGMAX
!WRITE (NULOUT,*) ' SUSLPOROG : MAX. OROGRAPHY SLOPE  = ', PSLOPEMAX

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSLPOROG',1,ZHOOK_HANDLE)

END SUBROUTINE SUSLPOROG
