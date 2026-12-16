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

#ifdef RS6K
@PROCESS NOCHECK
#endif
!option! -O nomove
SUBROUTINE LARMES_XYZ(YDGEOMETRY, YDGEOMVARS, YDCST, YDRIP, YDML_DYN, YDCPG_OPTS, YDCPG_BNDS, YDSL, &
& YDCPG_SL1, YDCPG_SL2, PWRL9, YDMASK_SL2, YDA_KVSEPC, YDA_KVSEPL, PSAVEDP, PLEV, &
& PCCO, PUF, PVF, PWF, KL0, KLH0, KLEV)  

!----compiled for Cray with -hcontiguous----

!**** *LARMES_XYZ - semi-LAgrangian scheme:
!       calculates DP in Cartesian co-ordinate system XYZ

!     Purpose.
!     --------

!     The computation of the location of the interpolation point of
!     the lagrangian trajectory is performed by SETTLS iterative
!     scheme expressed in a Cartesian/eta co-ordinate system (X,Y,Z,eta)
!     where X,Y,Z are coordinates of points on the surface of the sphere while
!     eta is the vertical coordinate. It computes lat/lon without need to call
!     LARCHE
!     

!**   Interface.
!     ----------
!        *CALL* *LARMES_XYZ(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST      - first element of arrays where computations are performed.
!          KEND    - depth of work.
!          YDSL     - SL_STRUCT definition
!          KSTABUF  - for a latitude IGL, KSTABUF(IGL) is the
!                     address of the element corresponding to
!                     (ILON=1,IGL) in the NPROMA arrays.
!          PWRL9    - Etadot vertical velocity at t-dt
!          PLSDEPI  - (Number of points by latitude) / (2 * PI) .
!          KIBL     - index into YRCSGEOM/YRGSGEOM instances in YDGEOMETRY

!        INPUT/OUTPUT:
!          KVSEPC   - vertical separation (used in S/L adjoint, cubic interp.)
!          KVSEPL   - vertical separation (used in S/L adjoint, linear interp.)
!          PSAVEDP  - departure point coordinates (lon,lat,eta) from previous timestep
!
!          PLEV     - vertical coordinate of the interpolation point.
!          PCCO     - information about comput. space position of interpol. point.
!          PUF      - U-comp of wind necessary to
!                     find the position of the origin point,
!                     in a local repere linked to computational sphere.
!          PVF      - V-comp of wind necessary to
!                     find the position of the origin point,
!                     in a local repere linked to computational sphere.
!          PWF      - interpolated etadot used to find the vertical displacement.
!          KL0      - index of the four western points
!                     of the 16 points interpolation grid.
!          KLH0     - second value of index of the four western points
!                     of the 16 points interpolation grid if needed.
!          KLEV     - lower level of the vertical interpolation
!                     grid needed for vertical interpolations.
!     Externals.
!     ----------
!        Calls  LARCINA.
!        Is called by LAPINEA (3D model)

!     Reference.
!     ----------
!     M. Diamantakis, F. Vana: A fast converging and concise algorithm for computing the departure points 
!     in semi-Lagrangian weather and climate models
!     QJRMS  https://doi.org/10.1002/qj.4224

!     Author.
!     -------
!     M. Diamantakis

!     Modifications.
!     --------------
!   F. Vana 11-Jan-2023: Use pointer function SC2PRG

! End Modifications
!     ------------------------------------------------------------------

USE MODEL_DYNAMICS_MOD     , ONLY : MODEL_DYNAMICS_TYPE
USE GEOMETRY_MOD           , ONLY : GEOMETRY
USE PARKIND1               , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK                , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCST                 , ONLY : TCST
USE YOMRIP                 , ONLY : TRIP
USE EINT_MOD               , ONLY : SL_STRUCT
USE FIELD_VARIABLES_MOD    , ONLY : GEOMETRY_VARIABLES
USE CPG_SL1_TYPE_MOD       , ONLY : CPG_SL1F_TYPE
USE CPG_SL2_TYPE_MOD       , ONLY : CPG_SL2_TYPE
USE CPG_SL_MASK_TYPE_MOD   , ONLY : CPG_SL_MASK_TYPE
USE FIELD_ARRAY_MODULE     , ONLY : FIELD_2IM_ARRAY
USE CPG_OPTS_TYPE_MOD      , ONLY : CPG_OPTS_TYPE, CPG_BNDS_TYPE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)            ,INTENT(IN)     :: YDGEOMETRY
TYPE(GEOMETRY_VARIABLES)  ,INTENT(IN)     :: YDGEOMVARS
TYPE(TCST)                ,INTENT(IN)     :: YDCST
TYPE(MODEL_DYNAMICS_TYPE) ,INTENT(IN)     :: YDML_DYN
TYPE(TRIP)                ,INTENT(IN)     :: YDRIP
TYPE(CPG_OPTS_TYPE)       ,INTENT(IN)     :: YDCPG_OPTS
TYPE(CPG_BNDS_TYPE)       ,INTENT(IN)     :: YDCPG_BNDS
TYPE(SL_STRUCT)           ,INTENT(IN)     :: YDSL
TYPE(CPG_SL1F_TYPE)       ,INTENT(IN)     :: YDCPG_SL1
TYPE(CPG_SL2_TYPE)        ,INTENT(IN)     :: YDCPG_SL2
REAL(KIND=JPRB)           ,INTENT(IN)     :: PWRL9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
TYPE(CPG_SL_MASK_TYPE)    ,INTENT(INOUT)  :: YDMASK_SL2
TYPE(FIELD_2IM_ARRAY)     ,INTENT(INOUT)  :: YDA_KVSEPC
TYPE(FIELD_2IM_ARRAY)     ,INTENT(INOUT)  :: YDA_KVSEPL
REAL(KIND=JPRB)           ,INTENT(INOUT)  :: PSAVEDP(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,3)
REAL(KIND=JPRB)           ,INTENT(INOUT)  :: PLEV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)           ,INTENT(INOUT)  :: PCCO(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTCCO%NDIM)
REAL(KIND=JPRB)           ,INTENT(INOUT)  :: PUF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)           ,INTENT(INOUT)  :: PVF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)           ,INTENT(INOUT)  :: PWF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
INTEGER(KIND=JPIM)        ,INTENT(INOUT)  :: KL0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,0:3)
INTEGER(KIND=JPIM)        ,INTENT(INOUT)  :: KLH0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,0:3)
INTEGER(KIND=JPIM)        ,INTENT(INOUT)  :: KLEV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IHVI, IROT, ITIP
INTEGER(KIND=JPIM) :: JLEV, JROF, JITER
INTEGER(KIND=JPIM) :: ISTEPSAVE
INTEGER(KIND=JPIM) :: ISTESB(YDGEOMETRY%YRDIM%NPROMA)
INTEGER(KIND=JPIM) :: ISTEST(YDGEOMETRY%YRDIM%NPROMA)
INTEGER(KIND=JPIM) :: IDEP (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: INOWENO(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

LOGICAL :: LLINTV, LLSLHD, LLSLHDQUAD
LOGICAL :: LL_SLDPSAVE_ACTIVE, LL_PCDP3

REAL(KIND=JPRB) :: ZDT2
REAL(KIND=JPRB) :: ZVETAON, ZVETAOX, ZLEVB, ZLEVO, ZLEVT
REAL(KIND=JPRD) :: ZRDP, ZXDP, ZYDP, ZZDP
REAL(KIND=JPRB) :: ZLON2, ZPI2
REAL(KIND=JPRB) :: ZSINLAT0, ZCOSLAT0, ZSINDLON, ZCOSDLON
REAL(KIND=JPRB) :: ZQ11, ZQ12, ZQ21, ZQ22, ZQ33
REAL(KIND=JPRB) :: ZUN_KAPPA(1),ZUN_KAPPAT(1),ZUN_KAPPAM(1),ZUN_KAPPAH(1),ZWFSM(1),ZUN_PSCO(1)

REAL(KIND=JPRB) :: ZWF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZZF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZLSCAW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTLSCAW%NDIM)
REAL(KIND=JPRB) :: ZRSCAW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTRSCAW%NDIM)

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcina.intfb.h"
#include "lamaxwind.intfb.h"
#include "latrajout.intfb.h"

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARMES_XYZ',0,ZHOOK_HANDLE)

ASSOCIATE(YDDIMV=>YDGEOMETRY%YRDIMV, YDVETA=>YDGEOMETRY%YRVERT_GEOM%YRVETA, YDDYN=>YDML_DYN%YRDYN, YDDYNA=>YDML_DYN%YRDYNA,     &
&  YDTCCO=>YDML_DYN%YYTCCO)

ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, LFINDVSEP=>YDDYN%LFINDVSEP, NITMP=>YDDYN%NITMP, NPC_ITER=>YDDYN%NCURRENT_ITER,     &
& VETAON=>YDDYN%VETAON, VETAOX=>YDDYN%VETAOX, LRHS_CURV=>YDDYN%LRHS_CURV, NPROMA=>YDGEOMETRY%YRDIM%NPROMA, &
& LSLDP_SAVE=>YDDYN%LSLDP_SAVE, RTDT=>YDRIP%RTDT, KST=>YDCPG_BNDS%KIDIA, KEND=>YDCPG_BNDS%KFDIA)


!------------------------------------------------------------------
!             PRELIMINARY INITIALISATIONS AND TESTS.
!------------------------------------------------------------------
ZPI2=2.0_JPRB*YDCST%RPI
ZDT2=0.5_JPRB*RTDT
ZLEVT=YDVETA%VETAF(0)
ZLEVB=YDVETA%VETAF(NFLEVG+1)
ZVETAON=(1.0_JPRB-VETAON)*YDVETA%VETAH(0)+VETAON*YDVETA%VETAF(1)
ZVETAOX=(1.0_JPRB-VETAOX)*YDVETA%VETAH(NFLEVG)+VETAOX*YDVETA%VETAF(NFLEVG)
ISTEST(:)=0
ISTESB(:)=0
ISTEPSAVE=1
IF (LSLDP_SAVE .AND. YDCPG_OPTS%NSTEP<ISTEPSAVE) THEN
  LL_SLDPSAVE_ACTIVE=.FALSE.
ELSE
  LL_SLDPSAVE_ACTIVE=LSLDP_SAVE
ENDIF
! If full PC scheme is used always use saved DP for eta coordinate
LL_PCDP3=LL_SLDPSAVE_ACTIVE.AND.YDDYNA%LPC_FULL.AND.(.NOT.YDDYNA%LPC_CHEAP).AND.NPC_ITER>0
!*       Flags for LARCINA call
!
IHVI=0
IROT=0
ITIP=1
LLINTV=.TRUE.
LLSLHD=.FALSE.
LLSLHDQUAD=.FALSE.

!*       1.1   Test that wind is not too strong.

CALL LAMAXWIND (YDML_DYN, YDCST, NPROMA, NFLEVG, KST, KEND, YDCPG_SL2%URL, YDCPG_SL2%VRL, &
              & YDGEOMVARS%RCOLON%P, YDGEOMVARS%GEMU%P)

!------------------------------------------------------------------------------------
! Starting values for SETTLS iter in cartesian coordinates X,Y,Z
!------------------------------------------------------------------------------------
IF (LL_SLDPSAVE_ACTIVE) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PCCO(JROF,JLEV,YDTCCO%M_RLON)=PSAVEDP(JROF,JLEV,1)
      PCCO(JROF,JLEV,YDTCCO%M_RLAT)=PSAVEDP(JROF,JLEV,2)
      IF ( LL_PCDP3.OR.PWRL9(JROF,JLEV)*YDCPG_SL2%WRL(JROF,JLEV) > 0.0_JPRB ) THEN
        PLEV(JROF,JLEV)=PSAVEDP(JROF,JLEV,3)
      ELSE ! use 1st order Euler predictor if time oscilation detected
        ZLEVO=YDVETA%VETAF(JLEV)-RTDT*YDCPG_SL2%WRL(JROF,JLEV)
        PLEV(JROF,JLEV)=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO))
      ENDIF
    ENDDO
  ENDDO
ELSE ! 
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZXDP  = YDGEOMVARS%GEXCO%P(JROF) - RTDT*YDCPG_SL2%URL(JROF,JLEV)
      ZYDP  = YDGEOMVARS%GEYCO%P(JROF) - RTDT*YDCPG_SL2%VRL(JROF,JLEV)
      ZZDP  = YDGEOMVARS%GEZCO%P(JROF) - RTDT*YDCPG_SL2%ZRL(JROF,JLEV)
      ZRDP  = ZZDP/SQRT(ZXDP*ZXDP+ZYDP*ZYDP+ZZDP*ZZDP)
! Compute corresponding spherical coordinates of DP: lambda_d, theta_d
      ZLON2 = ATAN2(ZYDP,ZXDP)
      PCCO(JROF,JLEV,YDTCCO%M_RLON)=(0.5_JPRB-SIGN(0.5_JPRB,ZLON2))*ZPI2+ZLON2
      PCCO(JROF,JLEV,YDTCCO%M_RLAT)=ASIN(ZRDP)
      ZLEVO = YDVETA%VETAF(JLEV)   - RTDT*YDCPG_SL2%WRL(JROF,JLEV)
      PLEV(JROF,JLEV)=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO))
    ENDDO
  ENDDO
ENDIF

!------------------------------------------------------------------------------------
! Iterate to find the DP
!------------------------------------------------------------------------------------
DO JITER=2, NITMP
  CALL LARCINA(YDGEOMETRY,YDCST,YDML_DYN,KST,KEND,YDSL,IHVI,LFINDVSEP,LLSLHD,LLSLHDQUAD,LLINTV,&
    & ITIP,IROT,.FALSE.,&
    & ZUN_PSCO,PLEV,&
    & ZUN_KAPPA,ZUN_KAPPAT,ZUN_KAPPAM,ZUN_KAPPAH,&
    & YDCPG_SL2%STDDISU,YDCPG_SL2%STDDISV,YDCPG_SL2%STDDISW,&
    & YDCPG_SL1%UR0%P,YDCPG_SL1%VR0%P,YDCPG_SL1%ZR0%P,YDCPG_SL1%WR0%P,&
    & YDMASK_SL2%P,YDA_KVSEPC%P,YDA_KVSEPL%P,PCCO,&
    & PUF,PVF,ZZF,ZWF,ZWFSM,&
    & KL0,KLH0,KLEV,ZLSCAW,ZRSCAW,IDEP,INOWENO,&
    & YDGEOMVARS%RCOLON%P,YDGEOMVARS%RSILON%P,YDGEOMVARS%GECLO%P,YDGEOMVARS%GEMU%P,YDGEOMVARS%GESLO%P,YDGEOMVARS%GSQM2%P)  
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZXDP  = YDGEOMVARS%GEXCO%P(JROF) - ZDT2*(PUF(JROF,JLEV)+YDCPG_SL2%URL(JROF,JLEV))
      ZYDP  = YDGEOMVARS%GEYCO%P(JROF) - ZDT2*(PVF(JROF,JLEV)+YDCPG_SL2%VRL(JROF,JLEV))
      ZZDP  = YDGEOMVARS%GEZCO%P(JROF) - ZDT2*(ZZF(JROF,JLEV)+YDCPG_SL2%ZRL(JROF,JLEV))
      ZRDP  = ZZDP/SQRT(ZXDP*ZXDP+ZYDP*ZYDP+ZZDP*ZZDP)
! Compute corresponding latitude,longitude of the DP
      ZLON2 = ATAN2(ZYDP,ZXDP)
      PCCO(JROF,JLEV,YDTCCO%M_RLON)=(0.5_JPRB-SIGN(0.5_JPRB,ZLON2))*ZPI2+ZLON2
      PCCO(JROF,JLEV,YDTCCO%M_RLAT)=ASIN(ZRDP)
! Compute vertical coordinate of DP eta_d
      ZLEVO = YDVETA%VETAF(JLEV) - ZDT2*(ZWF(JROF,JLEV)+YDCPG_SL2%WRL(JROF,JLEV))
      PLEV(JROF,JLEV)=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO))
      IF (JITER==NITMP) THEN
        ISTEST(JROF)=ISTEST(JROF)-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5_JPRB)))
        ISTESB(JROF)=ISTESB(JROF)-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5_JPRB)))
      ENDIF
    ENDDO
  ENDDO
ENDDO

IF (YDDYNA%LSLDIA) PWF(KST:KEND,1:NFLEVG)=ZWF(KST:KEND,1:NFLEVG)

!----------------------------------------------------------------------------------
! Compute rotation matrix elements according to Staniforth et al, QJRMS 2010 
! equivalent to Temperton et al, QJRMS 2001
!----------------------------------------------------------------------------------
IF (.NOT.LRHS_CURV) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZSINLAT0=SIN(PCCO(JROF,JLEV,YDTCCO%M_RLAT))
      ZCOSLAT0=COS(PCCO(JROF,JLEV,YDTCCO%M_RLAT))
      ZSINDLON=SIN(YDGEOMVARS%GELAM%P(JROF)-PCCO(JROF,JLEV,YDTCCO%M_RLON))
      ZCOSDLON=COS(YDGEOMVARS%GELAM%P(JROF)-PCCO(JROF,JLEV,YDTCCO%M_RLON))
      ZQ11=ZCOSDLON
      ZQ12=ZSINLAT0*ZSINDLON
      ZQ21=-YDGEOMVARS%GEMU%P(JROF)*ZSINDLON
      ZQ22=YDGEOMVARS%GSQM2%P(JROF)*ZCOSLAT0+YDGEOMVARS%GEMU%P(JROF)*ZSINLAT0*ZCOSDLON
      ZQ33=YDGEOMVARS%GEMU%P(JROF)*ZSINLAT0+YDGEOMVARS%GSQM2%P(JROF)*ZCOSLAT0*ZCOSDLON
      PCCO(JROF,JLEV,YDTCCO%M_RQX)=(ZQ11+ZQ22)/(1.0_JPRB+ZQ33)
      PCCO(JROF,JLEV,YDTCCO%M_RQY)=(ZQ12-ZQ21)/(1.0_JPRB+ZQ33)
    ENDDO
  ENDDO
ENDIF

!----------------------------------------------------------------------------------
! Save DP at current timestep
!----------------------------------------------------------------------------------
IF (LSLDP_SAVE) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND  
      PSAVEDP(JROF,JLEV,1)=PCCO(JROF,JLEV,YDTCCO%M_RLON)
      PSAVEDP(JROF,JLEV,2)=PCCO(JROF,JLEV,YDTCCO%M_RLAT)
      PSAVEDP(JROF,JLEV,3)=PLEV(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!----------------------------------------------------------------------------------
! Report trajectories outside bounds
!----------------------------------------------------------------------------------

IF (JITER == NITMP) THEN
  CALL LATRAJOUT (YDCST, YDDYNA%LRPRSLTRJ, NPROMA, NFLEVG, KST, KEND, ISTEST, &
                & ISTESB, ZWF, YDGEOMVARS%RCOLON%P, YDGEOMVARS%GEMU%P)
ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LARMES_XYZ',1,ZHOOK_HANDLE)
END SUBROUTINE LARMES_XYZ

