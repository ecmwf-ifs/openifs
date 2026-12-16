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

SUBROUTINE SPNHQESI_END(&
 ! --- INPUT -----------------------------------------------------------------
 & YDCST,YDGEOMETRY,YDRIP,YDDYN,YDDYNA,KM,KMLOC,KSTA,KEND,&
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
USE SISKAP_MOD   , ONLY : SISKAP_SP_OPENMP 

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
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPDIVG(:,:)
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPSPDG(:,:)
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPSVDG(:,:)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZZSPDIVG(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPSPDG(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZSPSVDG(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)

REAL(KIND=JPRB) :: ZSKDIV(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZLKDIV(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZM2SPDIVG(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)

! ZSDIVPL and ZSPDIVPL used if LSIDG=T only.
REAL(KIND=JPRB) :: ZSDIVPL(YDGEOMETRY%YRDIMV%NFLEVG,KM:YDGEOMETRY%YRDIM%NSMAX,2)
REAL(KIND=JPRB) :: ZSPDIVPL(YDGEOMETRY%YRDIMV%NFLEVG,KM:YDGEOMETRY%YRDIM%NSMAX,2)

INTEGER(KIND=JPIM) :: ISPCOL, JLEV, JN, JSP
INTEGER(KIND=JPIM) :: IS0, IS02, II, ISE

REAL(KIND=JPRB) :: ZBDT, ZMBABAR
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.h"
#include "mxptma.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPNHQESI_END',0,ZHOOK_HANDLE)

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

ZZSPDIVG(1:NFLEVG,KSTA:KEND)=PSPDIVG(1:NFLEVG,KSTA:KEND)
ZZSPSVDG(1:NFLEVG,KSTA:KEND)=PSPSVDG(1:NFLEVG,KSTA:KEND)
ZZSPSPDG(1:NFLEVG,KSTA:KEND)=PSPSPDG(1:NFLEVG,KSTA:KEND)

!     ------------------------------------------------------------------

!*       2.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS.
!              ------------------------------------

! * Provides M²*DIV(t+dt) 

IF (LSIDG) THEN
  ! * ZM2SPDIVG = M**2 * ZZSPDIVG
  ZSDIVPL(:,:,:)=0.0_JPRB
  ZSPDIVPL(:,:,:)=0.0_JPRB
  DO JN=KM,NSMAX
    ISE=KSTA+2*(JN-KM)
    ZSDIVPL(:,JN,1:2)=ZZSPDIVG(:,ISE:ISE+1)
  ENDDO
  CALL MXPTMA(NSMAX+1-KM,NFLEVG,NFLEVG,II,SCGMAP(IS0+1,1),&
   & SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),SCGMAP(IS0+1,2),SCGMAP(IS0+1,3),&
   & ZSDIVPL,ZSPDIVPL)
  DO JN=KM,NSMAX
    ISE=KSTA+2*(JN-KM)
    ZM2SPDIVG(:,ISE:ISE+1)=ZSPDIVPL(:,JN,1:2)
  ENDDO
ELSE
!$OMP PARALLEL DO PRIVATE(JSP,JLEV)
  DO JSP=KSTA,KEND
    DO JLEV=1,NFLEVG
      ZM2SPDIVG(JLEV,JSP)=ZMBABAR*ZZSPDIVG(JLEV,JSP)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF

! * Provides final value of Qcha:

! * ZSKDIV = [Id -(Cpd/C**2)tau_nh][M**2 Div(t+dt)]
CALL SISKAP_SP_OPENMP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,NFLEVG,ISPCOL,ZM2SPDIVG,ZSKDIV)
! * ZLKDIV = SIFACI * ZSKDIV 
CALL MXMAOP(SIFACI,1,NFLEVG,ZSKDIV,1,NFLEVG,ZLKDIV,1,NFLEVG,NFLEVG,NFLEVG,ISPCOL)
! * Qcha(t+dt) = Qcha_provisional - ZBDT*(Cpd/Cvd)*ZLKDIV 
!$OMP PARALLEL DO PRIVATE(JSP,JLEV)
DO JSP=KSTA,KEND
  DO JLEV=1,NFLEVG
    ZZSPSPDG(JLEV,JSP)=ZZSPSPDG(JLEV,JSP)-ZBDT*(YDCST%RCPD/YDCST%RCVD)*ZLKDIV(JLEV,JSP)
  ENDDO
ENDDO
!$OMP END PARALLEL DO
  
! * provides final value of dcha(t+dt)=-M^2 Div(t+dt): 

!$OMP PARALLEL DO PRIVATE(JSP,JLEV)
DO JSP=KSTA,KEND
  DO JLEV=1,NFLEVG
    ZZSPSVDG(JLEV,JSP)=-ZM2SPDIVG(JLEV,JSP)
  ENDDO
ENDDO
!$OMP END PARALLEL DO


!     ------------------------------------------------------------------

! * memory transfert
PSPDIVG(1:NFLEVG,KSTA:KEND)=ZZSPDIVG(1:NFLEVG,KSTA:KEND)
PSPSPDG(1:NFLEVG,KSTA:KEND)=ZZSPSPDG(1:NFLEVG,KSTA:KEND)
PSPSVDG(1:NFLEVG,KSTA:KEND)=ZZSPSVDG(1:NFLEVG,KSTA:KEND)

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPNHQESI_END',1,ZHOOK_HANDLE)
END SUBROUTINE SPNHQESI_END

