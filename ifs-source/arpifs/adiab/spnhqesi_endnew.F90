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

SUBROUTINE SPNHQESI_ENDNEW(&
 ! --- INPUT -----------------------------------------------------------------
 & YDCST,YDGEOMETRY,YDRIP,YDDYN,YDDYNA,KM,KMLOC,KSTA,KEND,&
 & LESIDG,PLAPDI,PLAPIN,KSZNISNAX,NISNAX,&
 ! --- INOUT -----------------------------------------------------------------
 & PSPDIVG,PSPSPDG,PSPSVDG)

!**** *SPNHQESI* - SPECTRAL SPACE COMPUTATIONS FOR GLOBAL MODEL
!                  SEMI-IMPLICIT SCHEME (NHQE MODEL)

!     Purpose.
!     --------
!       Semi-implicit scheme (inversion of linear system) in the NHQE model.
!       Calculation of a diagnostic value of Qcha.
!       Algorithm requires several iterations.

!**   Interface.
!     ----------
!        *CALL* *SPNHQESI_END(...)

!        Explicit arguments :
!        --------------------
!         INPUT:
!          YDGEOMETRY      : Structure containing geometry
!          YDLDDH          : Structure containing DDH logical variables
!          YDRIP           : Structure containing timestep
!          YDDYN           : Structure containing dynamics
!          KM              : Zonal wavenumber "m"
!          KMLOC           : Zonal wavenumber "m" (DM-local numbering)
!          KSTA            : First column processed
!          KEND            : Last column processed

!         INOUT:
!          PSPDIVG         : Divergence columns
!          PSPSPDG         : Pressure departure variable (Qcha) columns
!          PSPSVDG         : Vertical divergence variable (d4) columns


!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation (IDSI)

!     Author.
!     -------
!        Fabrice VOITUS (METEO-FRANCE/CNRM/GMAP)
!        Date: September 2023

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM     ,JPRB
USE YOMHOOK      , ONLY : LHOOK,   DR_HOOK, JPHOOK
USE YOMCST       , ONLY : TCST
USE YOMMP0       , ONLY : MYSETV
USE YOMDYN       , ONLY : TDYN
USE YOMDYNA      , ONLY : TDYNA
USE YOMLDDH      , ONLY : TLDDH
USE YOMRIP       , ONLY : TRIP
USE SISKAP_MOD   , ONLY : SISKAP_GP_OPENMP 

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TCST)         ,INTENT(IN)               :: YDCST
TYPE(GEOMETRY)     ,INTENT(IN)               :: YDGEOMETRY
TYPE(TRIP)         ,INTENT(IN)               :: YDRIP
TYPE(TDYN)         ,INTENT(IN)               :: YDDYN
TYPE(TDYNA)        ,INTENT(IN)               :: YDDYNA
INTEGER(KIND=JPIM) ,INTENT(IN)               :: KM
INTEGER(KIND=JPIM) ,INTENT(IN)               :: KMLOC
INTEGER(KIND=JPIM) ,INTENT(IN)               :: KSTA
INTEGER(KIND=JPIM) ,INTENT(IN)               :: KEND
LOGICAL            ,INTENT(IN)               :: LESIDG
REAL(KIND=JPRB)    ,INTENT(IN)               :: PLAPDI(:) 
REAL(KIND=JPRB)    ,INTENT(IN)               :: PLAPIN(:)
INTEGER(KIND=JPIM) ,INTENT(IN)               :: KSZNISNAX
INTEGER(KIND=JPIM) ,INTENT(IN)               :: NISNAX(0:KSZNISNAX)
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPDIVG(:,:)
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPSPDG(:,:)
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPSVDG(:,:)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZZSPDIVG(KSTA:KEND,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZZSPSPDG(KSTA:KEND,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZZSPSVDG(KSTA:KEND,YDGEOMETRY%YRDIMV%NFLEVG)

!temporary workaround to ensure bit reproductibility!
REAL(KIND=JPRB) :: ZZBUFFIN(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZBUFFOUT(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
INTEGER(KIND=JPIM):: JSP1,JLEV1

REAL(KIND=JPRB) :: ZSKDIV(KSTA:KEND,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZLKDIV(KSTA:KEND,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZM2SPDIVG(KSTA:KEND,YDGEOMETRY%YRDIMV%NFLEVG)

INTEGER(KIND=JPIM) :: ISPCOL, JLEV, JN, JSP
INTEGER(KIND=JPIM) :: IS0, IS02, II, ISE

REAL(KIND=JPRB) :: ZBDT, ZMBABAR
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop2.h"
#include "spcsidg_part2new.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPNHQESI_ENDNEW',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & RSTRET=>YDGEOMETRY%YRGEM%RSTRET, &
 & NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & NSMAX=>YDGEOMETRY%YRDIM%NSMAX, &
 & SCGMAP=>YDGEOMETRY%YSPGEOM%SCGMAP, &
 & SITR=>YDDYN%SITR, SIFACI=>YDDYN%SIFACI, &
 & RBTS2=>YDDYN%RBTS2,LSIDG=>YDDYN%LSIDG, &
 & TDT=>YDRIP%TDT)
 
!     ------------------------------------------------------------------

!*       0.    PRELIMINARY CALCULATIONS.
!              -------------------------
IF (LESIDG)  CALL ABOR1(' SPNHQESI: LESIDG=T not available ')

IF (LSIDG) THEN
  IS0=YDGEOMETRY%YRLAP%NSE0L(KMLOC)
  IS02=0
  II=MIN(KM,1)+1
ELSE
  ! not used
  IS0=-9999
  IS02=-9999
  II=-9999
ENDIF

ISPCOL=KEND-KSTA+1

ZBDT=RBTS2*TDT
ZMBABAR=RSTRET*RSTRET

!     ------------------------------------------------------------------

!*       1.    MEMORY TRANSFER.
!              ----------------

ZZSPDIVG(KSTA:KEND,1:NFLEVG)=PSPDIVG(KSTA:KEND,1:NFLEVG)
ZZSPSVDG(KSTA:KEND,1:NFLEVG)=PSPSVDG(KSTA:KEND,1:NFLEVG)
ZZSPSPDG(KSTA:KEND,1:NFLEVG)=PSPSPDG(KSTA:KEND,1:NFLEVG)

!     ------------------------------------------------------------------

!*       2.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS.
!              ------------------------------------

! * Provides M²*DIV(t+dt) 

IF (LSIDG) THEN

  CALL SPCSIDG_PART2NEW(YDGEOMETRY,KSTA,KEND,ZZSPDIVG,ZM2SPDIVG,&
    &KM,KMLOC,LSIDG,KSZNISNAX,NISNAX,SCGMAP(:,1),SCGMAP(:,2),SCGMAP(:,3))

ELSE
!$OMP PARALLEL DO PRIVATE(JSP,JLEV)
  DO JLEV=1,NFLEVG
    DO JSP=KSTA,KEND
      ZM2SPDIVG(JSP,JLEV)=ZMBABAR*ZZSPDIVG(JSP,JLEV)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF

! * Provides final value of Qcha:

! * ZSKDIV = [Id -(Cpd/C**2)tau_nh][M**2 Div(t+dt)]
CALL SISKAP_GP_OPENMP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,ISPCOL,NFLEVG,1,ISPCOL,ZM2SPDIVG,ZSKDIV)
! * ZLKDIV = SIFACI * ZSKDIV 

!temporary workaround for bit reproducibility
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP1,JLEV1)
DO JSP1=KSTA,KEND
  DO JLEV1=1,NFLEVG
    ZZBUFFIN(JLEV1,JSP1)=ZSKDIV(JSP1,JLEV1)
  ENDDO
ENDDO

CALL MXMAOP2(SIFACI,1,NFLEVG,ZZBUFFIN,1,NFLEVG,ZZBUFFOUT,1,NFLEVG,NFLEVG,NFLEVG,ISPCOL)

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP1,JLEV1)
DO JSP1=KSTA,KEND
  DO JLEV1=1,NFLEVG
    ZLKDIV(JSP1,JLEV1)=ZZBUFFOUT(JLEV1,JSP1)
  ENDDO
ENDDO

!roundup difference! CALL MXMAOP2(ZSKDIV,1,ISPCOL,SIFACITRA,1,NFLEVG,ZLKDIV,1,ISPCOL,ISPCOL,NFLEVG,NFLEVG)

! * Qcha(t+dt) = Qcha_provisional - ZBDT*(Cpd/Cvd)*ZLKDIV 
!$OMP PARALLEL DO PRIVATE(JSP,JLEV)
DO JLEV=1,NFLEVG
  DO JSP=KSTA,KEND
    ZZSPSPDG(JSP,JLEV)=ZZSPSPDG(JSP,JLEV)-ZBDT*(YDCST%RCPD/YDCST%RCVD)*ZLKDIV(JSP,JLEV)
  ENDDO
ENDDO
!$OMP END PARALLEL DO
  
! * provides final value of dcha(t+dt)=-M^2 Div(t+dt): 

!$OMP PARALLEL DO PRIVATE(JSP,JLEV)
DO JLEV=1,NFLEVG
  DO JSP=KSTA,KEND
    ZZSPSVDG(JSP,JLEV)=-ZM2SPDIVG(JSP,JLEV)
  ENDDO
ENDDO
!$OMP END PARALLEL DO

!     ------------------------------------------------------------------

! * memory transfert
PSPDIVG(KSTA:KEND,1:NFLEVG)=ZZSPDIVG(KSTA:KEND,1:NFLEVG)
PSPSPDG(KSTA:KEND,1:NFLEVG)=ZZSPSPDG(KSTA:KEND,1:NFLEVG)
PSPSVDG(KSTA:KEND,1:NFLEVG)=ZZSPSVDG(KSTA:KEND,1:NFLEVG)

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPNHQESI_ENDNEW',1,ZHOOK_HANDLE)
END SUBROUTINE SPNHQESI_ENDNEW

