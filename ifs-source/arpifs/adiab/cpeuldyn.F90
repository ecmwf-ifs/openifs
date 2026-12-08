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

SUBROUTINE CPEULDYN(YDCST, YDGEOMETRY, YDEPHY, YGFL, YDML_DYN, YDPHY, PTSOL, PQSOL, &
& PNHXT0, PKENE, YDCTY, PRES0, PRDELP, YDCPG_TND, PNHXT9, PGFLPC,  YDVARS, YDCPG_BNDS, YDCPG_OPTS, YDCPG_SL2)

!**** *CPEULDYN* - dynamic grid point calculations for Eulerian advection.

!     Purpose.
!     --------
!           Dynamic non-linear computations in grid-point space 
!           for Eulerian advection scheme, for both hydrostatic
!           and NH models.

!**   Interface.
!     ----------
!        *CALL* *CPEULDYN(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          YDCPG_BNDS%KIDIA         - first element of work.
!          YDCPG_BNDS%KFDIA         - depth of work.
!          PBETADT     - BETADT or 0 according to configuration.
!          PDT         - SL2TL or first timestep: timestep; otherwise 2*timestep.
!          YDCPG_BNDS%KBL        - index into YRCSGEOM/YRGSGEOM instances in YDGEOMETRY
!          PTSOL       - surface temperature.
!          PQSOL       - surface specific humidity.
!          PNHXT0      - term 'X' at time t freshly diagnosed.
!          PKENE       - kinetic energy.
!          YDCTY        - contains vertical velocities, vertical integral of divergence at t.
!          PRES0       - pressure at half levels at t.
!          PRDELP      - 1/(pressure depth of layers) at t.
!          YDCPG_TND   - adiabatic Lagrangian tendencies.
!          PNHXT9      - term 'X' at t-dt.                             

!        INPUT/OUTPUT:
!          PGFLPC      - storage array for GFL for LPC_FULL.

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*  (CPDYN)
!      Radmila Bubnova *GMAP/COMPAS - stage MRE*   (GNHDYN)
!      Original : 93-05-05

! Modifications
! -------------
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Sep 2008): LREGETA -> LREGETA+LVFE_REGETA.
!   K. Yessad (Dec 2008): remove dummy CDLOCK
!   K. Yessad (Nov 2009): cleanings, DT/Dt now pre-computed in CPG_GP.
!   K. Yessad (Nov 2009): prune lpc_old.
!   K. Yessad (Dec 2009): deep-layer NH dynamics for LGWADV=F.
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   K. Yessad (Nov 2011): various modifications.
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   K. Yessad (July 2014): Move some variables.
!   K. Yessad (Dec 2016): Prune obsolete options.
!   K. Yessad (Mar 2017): Vertical-dependent SITRA.
!   K. Yessad (June 2017): Introduce NHQE model.
!   K. Yessad (Feb 2018): remove deep-layer formulations.
!   F. Voitus (Sep-2023): Revision for NHQE blended model: LNHEE ---> LNHDYN
! End Modifications
!------------------------------------------------------------------

USE MODEL_DYNAMICS_MOD , ONLY : MODEL_DYNAMICS_TYPE
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE YOMGMV             , ONLY : TGMV
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCST             , ONLY : TCST
USE YOEPHY             , ONLY : TEPHY
USE YOMPHY             , ONLY : TPHY
USE FIELD_VARIABLES_MOD, ONLY : FIELD_VARIABLES
USE CPG_OPTS_TYPE_MOD  , ONLY : CPG_BNDS_TYPE, CPG_OPTS_TYPE
USE CPG_TYPE_MOD       , ONLY : CPG_CTY_TYPE,CPG_TND_TYPE
USE CPG_SL2_TYPE_MOD   , ONLY : CPG_SL2_TYPE
USE YOM_YGFL           , ONLY : TYPE_GFLD
USE YOMCT3             , ONLY : NSTEP
USE SIGAM_MOD          , ONLY : SIGAM_GP
USE SITNU_MOD          , ONLY : SITNU_GP
USE SIPTP_MOD          , ONLY : SIPTP_GP
USE SISEVE_MOD         , ONLY : SISEVE_GP
USE SIDH_MOD           , ONLY : SIDH_GP
USE SIDD_MOD           , ONLY : SIDD_GP
USE SINHQE_SEVE_MOD    , ONLY : SINHQE_SEVE_GP
USE SINHEE_SEVE_MOD    , ONLY : SINHEE_SEVE_GP
USE GPRCP_EXPL_MOD     , ONLY : GPRCP_EXPL

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TCST)                ,INTENT(IN)     :: YDCST
TYPE(GEOMETRY)            ,INTENT(IN)     :: YDGEOMETRY
TYPE(TEPHY)               ,INTENT(IN)     :: YDEPHY
TYPE(TYPE_GFLD)           ,INTENT(IN)     :: YGFL
TYPE(MODEL_DYNAMICS_TYPE) ,INTENT(IN)     :: YDML_DYN
TYPE(TPHY)                ,INTENT(IN)     :: YDPHY
REAL(KIND=JPRB)           ,INTENT(IN)     :: PTSOL(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB)           ,INTENT(IN)     :: PQSOL(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB)           ,INTENT(IN)     :: PNHXT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(IN)     :: PKENE(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
TYPE(CPG_CTY_TYPE)        ,INTENT(INOUT)  :: YDCTY
REAL(KIND=JPRB)           ,INTENT(IN)     :: PRES0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(IN)     :: PRDELP(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
TYPE(CPG_TND_TYPE)        ,INTENT(INOUT)  :: YDCPG_TND
REAL(KIND=JPRB)           ,INTENT(IN)     :: PNHXT9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)           ,INTENT(INOUT)  :: PGFLPC(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIMPC) 
TYPE(FIELD_VARIABLES)     ,INTENT(INOUT)  :: YDVARS
TYPE(CPG_BNDS_TYPE)       ,INTENT(IN)     :: YDCPG_BNDS
TYPE(CPG_OPTS_TYPE)       ,INTENT(IN)     :: YDCPG_OPTS
TYPE(CPG_SL2_TYPE)        ,INTENT(INOUT)  :: YDCPG_SL2
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZR0   (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSID  (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSIDL (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSIDM (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSIPR (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSIPR9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSIPRL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSIPRM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSISP (YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZSISPL(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZSISPM(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZSIT  (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSITL (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSITM (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSIVD (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZTT0L (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZTT0M (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSIT_H(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSISP_H(YDGEOMETRY%YRDIM%NPROMA)

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZUADV (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZVADV (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZTADV (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSPDADV (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSVDADV (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZUM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZVM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZTM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZSPDM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZSVDM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZSPM(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB) :: ZURES0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZVRES0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZTRES0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZSPDRES0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZSVDRES0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZSPRES0(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB) :: ZUSI0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZVSI0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZTSI0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZSPDSI0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZSVDSI0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB) :: ZSPSI0(YDGEOMETRY%YRDIM%NPROMA) 

REAL(KIND=JPRB) :: ZSVDT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 

REAL(KIND=JPRB) :: ZDUDE(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZDVDE(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZDTDE(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZDSPDDE(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZDSVDDE(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZDGFDE(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NUMFLDS)

REAL(KIND=JPRB) :: ZDTHADV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZT_EVEL(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 

REAL(KIND=JPRB) :: ZCOEJ
REAL(KIND=JPRB) :: ZFM, ZFTEND, ZUSA, ZEPS, ZEVEL, ZED

LOGICAL         :: LLDPSFI


!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gptf1pc.intfb.h"
#include "gptf2pc.intfb.h"
#include "verder.intfb.h"
#include "cpeuldyn_verder.intfb.h"
#include "cpeuldyn_hadv.intfb.h"
#include "cpeuldyn_nh.intfb.h"
#include "cpeuldyn_lnhee.intfb.h"
#include "cpeuldyn_hydro.intfb.h"
#include "cpeuldyn_lpcfull.intfb.h"
#include "cpeuldyn_vadv.intfb.h"
#include "cpeuldyn_novertfe.intfb.h"
#include "cpeuldyn_othergfl.intfb.h"

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPEULDYN',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDVAB=>YDGEOMETRY%YRVERT_GEOM%YRVAB,  &
&  YDVETA=>YDGEOMETRY%YRVERT_GEOM%YRVETA, YDVFE=>YDGEOMETRY%YRVERT_GEOM%YRVFE,  YDDYN=>YDML_DYN%YRDYN,  YDEDYN=>YDML_DYN%YREDYN,         &
& YDCVER=>YDGEOMETRY%YRVERT_GEOM%YRCVER, YDDYNA=>YDML_DYN%YRDYNA)

ASSOCIATE(YQ=>YGFL%YQ, NPROMA=>YDDIM%NPROMA, NFLEVG=>YDDIMV%NFLEVG, LIMPF=>YDDYN%LIMPF, LSIDG=>YDDYN%LSIDG, &
& NCURRENT_ITER=>YDDYN%NCURRENT_ITER, SITR=>YDDYN%SITR,   LESIDG=>YDEDYN%LESIDG, LAGPHY=>YDEPHY%LAGPHY,     &
& LEPHYS=>YDEPHY%LEPHYS, LMPHYS=>YDPHY%LMPHYS,   NDPSFI=>YDPHY%NDPSFI, RSTRET=>YDGEM%RSTRET,&
& KST=>YDCPG_BNDS%KIDIA , KEND=>YDCPG_BNDS%KFDIA , KPROMA=> YDCPG_OPTS%KLON)
!     ------------------------------------------------------------------

!*       1.    INITIALISATION OF AUX QUANTITIES
!              --------------------------------

! ZFM = factor to apply on quantities to have always in buffer dt*M resp. dt*L
!       independently of time step
! ZFTEND = factor to apply in order to get correct tendency for first time step
IF( NSTEP<= 0 )THEN
  ZFM = 1.0_JPRB
  ZFTEND = 0.5_JPRB
ELSE
  ZFM = 0.5_JPRB
  ZFTEND = 1.0_JPRB
ENDIF

! put advective buffers to 0
ZUADV = 0.0_JPRB
ZVADV = 0.0_JPRB
ZTADV = 0.0_JPRB
IF(YDDYNA%LNHDYN)THEN
  ZSPDADV = 0.0_JPRB
  ZSVDADV = 0.0_JPRB
ENDIF

ZUSA=1.0_JPRB/YDCST%RA

ZT_EVEL(KST:KEND,0:NFLEVG)=YDCTY%EVEL(KST:KEND,0:NFLEVG)

!     ------------------------------------------------------------------

!*       2.    VERTICAL ADVECTION.
!              -------------------
!     Due to stability reasons advection is evaluated 
!     at time t in predictor and corrector as well.
!     For advection we use notation A(t) in this routine.
!     A(t) is computed during predictor (SI step) and
!     than stored in GMV structure (PXRHS arrays in this routine)

IF( NCURRENT_ITER == 0 )THEN

  ! * GMV variables:

  IF(YDCVER%LVERTFE) THEN

    ! * In this case the vertical advection of a variable X is discretized
    !   as follows:
    !   [etadot (dX/d eta)]_l = [etadot (d prehyd/d eta)]_l
    !    * [Delta eta]_l * [1/[Delta prehyd]_l] * [dX/d eta]_l,
    !   where [dX/d eta]_l is computed on the full level number "l"
    !   from [X]_l by calling the routine VERDER.

    ! * remark KY: ZEPS can be replaced by a tunable variable in NAMDYN
    !   and YOMDYN or YOMCVER.
    ZEPS=0.25_JPRB

    ! * One first computes [dX/d eta]_l (in array ZD[X]DE):
    CALL VERDER(NPROMA,KST,KEND,NFLEVG,NFLEVG,YDVFE%RDERI,YDVARS%U%T0,ZDUDE)
    CALL VERDER(NPROMA,KST,KEND,NFLEVG,NFLEVG,YDVFE%RDERI,YDVARS%V%T0,ZDVDE)
    CALL VERDER(NPROMA,KST,KEND,NFLEVG,NFLEVG,YDVFE%RDERI,YDVARS%T%T0,ZDTDE)
    IF (YDDYNA%LNHDYN) THEN !!!! LNHEE -------------------------------------------
      CALL VERDER(NPROMA,KST,KEND,NFLEVG,NFLEVG,YDVFE%RDERI,YDVARS%SPD%T0,ZDSPDDE)
    ENDIF
    IF (YDDYNA%LNHDYN) THEN
      IF( YDDYNA%NVDVAR == 4 .OR. YDDYNA%NVDVAR == 5)THEN
        DO JLEV=1,NFLEVG
          DO JROF=KST,KEND
            ZSVDT0(JROF,JLEV)=YDVARS%SVD%T0(JROF,JLEV)-PNHXT0(JROF,JLEV)
          ENDDO
        ENDDO
        CALL VERDER(NPROMA,KST,KEND,NFLEVG,NFLEVG,YDVFE%RDERI,ZSVDT0,ZDSVDDE)
      ELSE
        CALL VERDER(NPROMA,KST,KEND,NFLEVG,NFLEVG,YDVFE%RDERI,YDVARS%SVD%T0,ZDSVDDE)
      ENDIF
    ENDIF

    ! * One computes then the vertical advection, with a vertical filter
    !   on [etadot (d prehyd/d eta)]_l in the high atmosphere.
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        IF(YDVAB%VBH(JLEV) < 1.E-5_JPRB .AND. JLEV > 1 .AND. JLEV < NFLEVG) THEN
          ZEVEL=(1._JPRB-2*ZEPS)*ZT_EVEL(JROF,JLEV)+ZEPS*(ZT_EVEL(JROF,JLEV-1)+&
          & ZT_EVEL(JROF,JLEV+1))
        ELSE
          ZEVEL=ZT_EVEL(JROF,JLEV)
        ENDIF
        ZED=YDCPG_OPTS%ZDT*ZEVEL*PRDELP(JROF,JLEV)/YDVETA%VFE_RDETAH(JLEV)
        ZUADV(JROF,JLEV)=ZUADV(JROF,JLEV)-ZED*ZDUDE(JROF,JLEV)
        ZVADV(JROF,JLEV)=ZVADV(JROF,JLEV)-ZED*ZDVDE(JROF,JLEV)
        ZTADV(JROF,JLEV)=ZTADV(JROF,JLEV)-ZED*ZDTDE(JROF,JLEV)
        IF(YDDYNA%LNHDYN) ZSVDADV(JROF,JLEV)=ZSVDADV(JROF,JLEV)-ZED*ZDSVDDE(JROF,JLEV)
        !!!! LNHEE ------------------------------------------- 
        IF(YDDYNA%LNHDYN) ZSPDADV(JROF,JLEV)=ZSPDADV(JROF,JLEV)-ZED*ZDSPDDE(JROF,JLEV)
        !-----------------------------------------------------
      ENDDO
    ENDDO

  ELSE

    ! * U,V,T:
    DO JLEV=1,NFLEVG-1
      DO JROF=KST,KEND
        ZED=YDCPG_OPTS%ZDT*0.5_JPRB*ZT_EVEL(JROF,JLEV)
        ZUADV(JROF,JLEV)=ZUADV(JROF,JLEV)+&
         & (YDVARS%U%T0(JROF,JLEV)-YDVARS%U%T0(JROF,JLEV+1))&
         & *ZED*PRDELP(JROF,JLEV)  
        ZUADV(JROF,JLEV+1)=ZUADV(JROF,JLEV+1)+&
         & (YDVARS%U%T0(JROF,JLEV)-YDVARS%U%T0(JROF,JLEV+1))&
         & *ZED*PRDELP(JROF,JLEV+1)  

        ZVADV(JROF,JLEV)=ZVADV(JROF,JLEV)+&
         & (YDVARS%V%T0(JROF,JLEV)-YDVARS%V%T0(JROF,JLEV+1))&
         & *ZED*PRDELP(JROF,JLEV)
        ZVADV(JROF,JLEV+1)=ZVADV(JROF,JLEV+1)+&
         & (YDVARS%V%T0(JROF,JLEV)-YDVARS%V%T0(JROF,JLEV+1))&
         & *ZED*PRDELP(JROF,JLEV+1)

        ZTADV(JROF,JLEV)=ZTADV(JROF,JLEV)+&
         & (YDVARS%T%T0(JROF,JLEV)-YDVARS%T%T0(JROF,JLEV+1))&
         & *ZED*PRDELP(JROF,JLEV)  
        ZTADV(JROF,JLEV+1)=ZTADV(JROF,JLEV+1)+&
         & (YDVARS%T%T0(JROF,JLEV)-YDVARS%T%T0(JROF,JLEV+1))&
         & *ZED*PRDELP(JROF,JLEV+1)  
      ENDDO
    ENDDO

    IF(YDDYNA%LNHDYN)THEN !!! LNHEE---------------------------
      ! * Pressure departure variable.
      DO JLEV=1,NFLEVG-1
        DO JROF=KST,KEND
          ZED=YDCPG_OPTS%ZDT*0.5_JPRB*ZT_EVEL(JROF,JLEV)
          ZSPDADV(JROF,JLEV)=ZSPDADV(JROF,JLEV)+&
           & (YDVARS%SPD%T0(JROF,JLEV)-YDVARS%SPD%T0(JROF,JLEV+1))&
           & *ZED*PRDELP(JROF,JLEV)  
          ZSPDADV(JROF,JLEV+1)=ZSPDADV(JROF,JLEV+1)+&
           & (YDVARS%SPD%T0(JROF,JLEV)-YDVARS%SPD%T0(JROF,JLEV+1))&
           & *ZED*PRDELP(JROF,JLEV+1)  
        ENDDO
      ENDDO
    ENDIF
    !---------------------------------------------------------

    IF(YDDYNA%LNHDYN)THEN
      ! * Vertical divergence variable.
      IF( YDDYNA%NVDVAR == 4 .OR. YDDYNA%NVDVAR == 5)THEN
        DO JLEV=1,NFLEVG-1
          DO JROF=KST,KEND
            ZED=YDCPG_OPTS%ZDT*0.5_JPRB*ZT_EVEL(JROF,JLEV)
            ZSVDADV(JROF,JLEV)=ZSVDADV(JROF,JLEV)+&
             & (YDVARS%SVD%T0(JROF,JLEV)-PNHXT0(JROF,JLEV)-&
             & YDVARS%SVD%T0(JROF,JLEV+1)+PNHXT0(JROF,JLEV+1))&
             & *ZED*PRDELP(JROF,JLEV)  
            ZSVDADV(JROF,JLEV+1)=ZSVDADV(JROF,JLEV+1)+&
             & (YDVARS%SVD%T0(JROF,JLEV)-PNHXT0(JROF,JLEV)-&
             & YDVARS%SVD%T0(JROF,JLEV+1)+PNHXT0(JROF,JLEV+1))&
             & *ZED*PRDELP(JROF,JLEV+1)  
          ENDDO
        ENDDO
      ELSE
        DO JLEV=1,NFLEVG-1
          DO JROF=KST,KEND
            ZED=YDCPG_OPTS%ZDT*0.5_JPRB*ZT_EVEL(JROF,JLEV)
            ZSVDADV(JROF,JLEV)=ZSVDADV(JROF,JLEV)+&
             & (YDVARS%SVD%T0(JROF,JLEV)-YDVARS%SVD%T0(JROF,JLEV+1))&
             & *ZED*PRDELP(JROF,JLEV)  
            ZSVDADV(JROF,JLEV+1)=ZSVDADV(JROF,JLEV+1)+&
             & (YDVARS%SVD%T0(JROF,JLEV)-YDVARS%SVD%T0(JROF,JLEV+1))&
             & *ZED*PRDELP(JROF,JLEV+1)  
          ENDDO
        ENDDO
      ENDIF
    ENDIF

  ENDIF

  ! * GFL variables:
  ! GFL quantities are scalars with no thermodynamics tendency terms
  ! Only dynamical process for them is advection (hor + ver). Advection 
  ! in 3TL ICI scheme is always evaluated at time instant t and therefore
  ! there is no need to iterate it here

  IF(YDCVER%LVERTFE) THEN

    ! * remark KY: ZEPS can be replaced by a tunable variable in NAMDYN
    !   and YOMDYN or YOMCVER.
    ZEPS=0.25_JPRB

    CALL CPEULDYN_VERDER (YDGEOMETRY, YGFL, KST, KEND, ZDGFDE, YDVARS)

    ! * One computes then the vertical advection, with a vertical filter
    !   on [etadot (d prehyd/d eta)]_l in the high atmosphere.
    CALL CPEULDYN_VADV (YDGEOMETRY, YGFL, KST, KEND, YDCPG_OPTS%ZDT, PRDELP, ZDGFDE, ZEPS, ZT_EVEL, YDVARS)

  ELSE
    CALL CPEULDYN_NOVERTFE (YDGEOMETRY, KST, KEND, YDCPG_OPTS%ZDT, PRDELP, ZT_EVEL, YDVARS)
  ENDIF

  ! * Additional advection term at the bottom for case "delta m=1":

  LLDPSFI=((NDPSFI == 1).AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY))

  IF (LLDPSFI.AND.YDCVER%LVERTFE) THEN
    ! * This case is not yet coded.
    !   The good way to code this option is probably to:
    !   - take properly account of the "delta m=1" correction in
    !     [etadot d prehyd/d eta] at full levels (must be done in
    !     routine CPMVVPS but currently not yet coded for LVERTFE).
    !   - take properly account of the surface value of X
    !     (additionally to the upper air full level values of X),
    !     when computing [dX/deta]_(l=nflevg) in routine VERDER.
    CALL ABOR1(' CPEULDYN: LVERTFE with NDPSFI=1 not yet coded')
  ENDIF

  IF (LLDPSFI.AND.(.NOT.YDCVER%LVERTFE)) THEN

    ! * GMV variables:
    DO JROF=KST,KEND
      ZED = YDCPG_OPTS%ZDT* PRDELP(JROF,NFLEVG)* ZT_EVEL(JROF,NFLEVG)
      ! * U_surf and V_surf are currently assumed to be zero here
      !   (not consistent with what is done in routine GPUVS)
      !   Must be changed in the future, using the output of routine GPUVS.
      ZUADV(JROF,NFLEVG) =ZUADV(JROF,NFLEVG) + ZED* YDVARS%U%T0(JROF,NFLEVG)
      ZVADV(JROF,NFLEVG) =ZVADV(JROF,NFLEVG) + ZED* YDVARS%V%T0(JROF,NFLEVG)
      ! * T_surf is contained in array PTSOL.
      ZTADV(JROF,NFLEVG) =ZTADV(JROF,NFLEVG) -&
       & ZED* (PTSOL(JROF) - YDVARS%T%T0(JROF,NFLEVG))  
    ENDDO

    ! * GMV NH variables: for the time being quantities are
    !   assumed to be constant under the full layer l=L,
    !   so there is no additional vertical advection term.
    !   For the pressure departure variable, this assumption
    !   is consistent with what is coded in routine GNHPREH,
    !   but for the vertical divergence variable, this assumption
    !   may create inconsistencies with the lower boundary condition
    !   (gw)_surf = V_surf * grad(Phi_surf).

    ! * Specific humidity:
    DO JROF=KST,KEND
      ZED = YDCPG_OPTS%ZDT* PRDELP(JROF,NFLEVG)* ZT_EVEL(JROF,NFLEVG)
      ! * Q_surf is contained in array PQSOL.
      YDVARS%Q%T1(JROF,NFLEVG) = YDVARS%Q%T1(JROF,NFLEVG) -&
       & ZED* (PQSOL(JROF) - YDVARS%Q%T0(JROF,NFLEVG))   
    ENDDO

    ! * Other GFL variables: quantity is assumed to be zero at the surface.
    CALL CPEULDYN_OTHERGFL (YDGEOMETRY, KST, KEND, YDCPG_OPTS%ZDT, PRDELP, ZT_EVEL, YDVARS)

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3.    CASE "LSPRT".
!              -------------

! * Convert gradients of 'TV' to gradients of T if necessary.
!   If no gradient of Q approximate (for EUL NMI)

! GFL here contains  
! quantities valid at time t    during predictor
! quantities valid at time t+dt during corrector

IF (YDDYNA%LSPRT) THEN
  CALL GPRCP_EXPL (YDCST, YDCPG_BNDS, YDCPG_OPTS, YDVARS=YDVARS, PR=ZR0)
  DO JLEV=1,NFLEVG
    IF(YQ%LCDERS) THEN
      DO JROF=KST,KEND
        ZTT0L(JROF,JLEV)=YDCST%RD*(YDVARS%T%DL(JROF,JLEV)&
         & -YDCST%RETV*YDVARS%T%T0(JROF,JLEV)*YDVARS%Q%DL(JROF,JLEV))/ZR0(JROF,JLEV)  
        ZTT0M(JROF,JLEV)=YDCST%RD*(YDVARS%T%DM(JROF,JLEV)&
         & -YDCST%RETV*YDVARS%T%T0(JROF,JLEV)*YDVARS%Q%DM(JROF,JLEV))/ZR0(JROF,JLEV)  
      ENDDO
    ELSE
      DO JROF=KST,KEND
        ZTT0L(JROF,JLEV)=YDCST%RD*YDVARS%T%DL(JROF,JLEV)/ZR0(JROF,JLEV)
        ZTT0M(JROF,JLEV)=YDCST%RD*YDVARS%T%DM(JROF,JLEV)/ZR0(JROF,JLEV)
      ENDDO
    ENDIF
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZTT0L(JROF,JLEV)=YDVARS%T%DL(JROF,JLEV)
      ZTT0M(JROF,JLEV)=YDVARS%T%DM(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------
!*       4.    HORIZONTAL ADVECTION.
!              ---------------------
!     Due to stability reasons advection is evaluated 
!     at time t in predictor and corrector as well.
!     For advection we use notation A(t) in this routine.
!     A(t) is computed during predictor (SI step) and
!     than stored in GMV structure (PXRHS arrays in this routine)

IF(NCURRENT_ITER==0)THEN 

  ZDTHADV(KST:KEND,1:NFLEVG)=YDCPG_OPTS%ZDT
  
  ! * GMV hydrostatic variables:
  CALL CPEULDYN_HYDRO (YDGEOMETRY, KST, KEND, ZDTHADV, ZTADV, ZTT0L, ZTT0M, ZUADV, ZVADV,YDVARS)

  ! * GMV non-hydrostatic variables:
  IF(YDDYNA%LNHDYN)THEN 
    !!! LNHEE ?????? F.Voitus ------------------------
    CALL CPEULDYN_LNHEE (YDGEOMETRY, KST, KEND, ZDTHADV, ZSPDADV, YDVARS)
    !-------------------------------------------------
    CALL CPEULDYN_NH (YDGEOMETRY, YDML_DYN, KST, KEND, ZDTHADV, ZSVDADV, YDVARS)
  ENDIF

  CALL CPEULDYN_HADV (YDGEOMETRY, KST, KEND, ZDTHADV, YDVARS)
ENDIF

!     ------------------------------------------------------------------

!*       5.      SEMI-IMPLICIT CORRECTION
!              -----------------------------

!    Predictor:
!       SI-correction = dt (  L(t-dt) - 2*L(t) )  
!    Corrector:
!       SI-correction = dt (  - L(t+dt) )

!    SI correction is stored in PXSI arrays.
!              -----------------------------

!        5.1     Prepare input arrays for SI calculations

! * GMV variables:

IF( NCURRENT_ITER == 0 )THEN

  DO JLEV=1,NFLEVG
    IF (LSIDG) THEN
      DO JROF=KST,KEND
        ZSID(JROF,JLEV)=YDVARS%DIV%T9(JROF,JLEV)-2.0_JPRB*&
         & YDVARS%DIV%T0(JROF,JLEV)
      ENDDO
    ELSEIF (LESIDG) THEN
      DO JROF=KST,KEND
        ZSID(JROF,JLEV)=(YDVARS%DIV%T9(JROF,JLEV)-2.0_JPRB*YDVARS%DIV%T0(JROF,JLEV))&
         & *YDVARS%GEOMETRY%GMAPPA%P(JROF)/(YDVARS%GEOMETRY%GM%P(JROF)*YDVARS%GEOMETRY%GM%P(JROF))
      ENDDO
    ELSE
      DO JROF=KST,KEND
        ZSID(JROF,JLEV)=(YDVARS%DIV%T9(JROF,JLEV)-2.0_JPRB*&
         & YDVARS%DIV%T0(JROF,JLEV))*RSTRET*RSTRET/(YDVARS%GEOMETRY%GM%P(JROF)*YDVARS%GEOMETRY%GM%P(JROF))  
      ENDDO
    ENDIF
    DO JROF=KST,KEND
      ZSITL(JROF,JLEV)=YDVARS%T%DL9(JROF,JLEV)-2.0_JPRB*YDVARS%T%DL(JROF,JLEV)
      ZSITM(JROF,JLEV)=YDVARS%T%DM9(JROF,JLEV)-2.0_JPRB*YDVARS%T%DM(JROF,JLEV)
    ENDDO
  ENDDO

  IF(YDDYNA%LNHDYN)THEN !!! LNHEE
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZSIPR9(JROF,JLEV)=YDVARS%SPD%T9(JROF,JLEV)-2.0_JPRB*YDVARS%SPD%T0(JROF,JLEV)
        ZSIVD(JROF,JLEV)=YDVARS%SVD%T9(JROF,JLEV)-2.0_JPRB*YDVARS%SVD%T0(JROF,JLEV)
        ZSIPRL(JROF,JLEV)=YDVARS%SPD%DL9(JROF,JLEV)-2.0_JPRB*YDVARS%SPD%DL(JROF,JLEV)
        ZSIPRM(JROF,JLEV)=YDVARS%SPD%DM9(JROF,JLEV)-2.0_JPRB*YDVARS%SPD%DM(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

ELSE

  DO JLEV=1,NFLEVG
    IF (LSIDG) THEN
      DO JROF=KST,KEND
        ZSID(JROF,JLEV)=-YDVARS%DIV%T0(JROF,JLEV)
      ENDDO
    ELSEIF (LESIDG) THEN
      DO JROF=KST,KEND
        ZSID(JROF,JLEV)=-YDVARS%DIV%T0(JROF,JLEV)&
         & *YDVARS%GEOMETRY%GMAPPA%P(JROF)/(YDVARS%GEOMETRY%GM%P(JROF)*YDVARS%GEOMETRY%GM%P(JROF))
      ENDDO
    ELSE
      DO JROF=KST,KEND
        ZSID(JROF,JLEV)=&
         & -YDVARS%DIV%T0(JROF,JLEV)*RSTRET*RSTRET/(YDVARS%GEOMETRY%GM%P(JROF)*YDVARS%GEOMETRY%GM%P(JROF))  
      ENDDO
    ENDIF
    DO JROF=KST,KEND
      ZSITL(JROF,JLEV)=-YDVARS%T%DL(JROF,JLEV)
      ZSITM(JROF,JLEV)=-YDVARS%T%DM(JROF,JLEV)
    ENDDO
  ENDDO

  IF(YDDYNA%LNHDYN)THEN !!! LNHEE
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZSIPR9(JROF,JLEV)=-YDVARS%SPD%T0(JROF,JLEV)
        ZSIVD(JROF,JLEV)=-YDVARS%SVD%T0(JROF,JLEV)
        ZSIPRL(JROF,JLEV)=-YDVARS%SPD%DL(JROF,JLEV)
        ZSIPRM(JROF,JLEV)=-YDVARS%SPD%DM(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

ENDIF

! * GMVS variables:
IF( NCURRENT_ITER == 0 )THEN
  DO JROF=KST,KEND
    ZSISPL(JROF)=YDVARS%SP%DL9(JROF)-2.0_JPRB*YDVARS%SP%DL(JROF)
    ZSISPM(JROF)=YDVARS%SP%DM9(JROF)-2.0_JPRB*YDVARS%SP%DM(JROF)
  ENDDO
ELSE
  DO JROF=KST,KEND
    ZSISPL(JROF)=-YDVARS%SP%DL(JROF)
    ZSISPM(JROF)=-YDVARS%SP%DM(JROF)
  ENDDO
ENDIF

!        5.2     Do SI calculations
!                This should match what is in LASSIE/LANHSI/LANHQESI

IF(YDDYNA%LNHEE .OR. (YDDYNA%LNHHY .AND. .NOT.YDDYNA%LNHHY_SOLVER_HY))THEN

  CALL SIPTP_GP(YDCST,YDGEOMETRY,YDDYN,KPROMA,NFLEVG,KST,KEND,ZSID,ZSIVD,ZSIPR,ZSIT,ZSISP)

  IF (YDDYNA%LSI_NHEE .AND. (.NOT.YDDYNA%LNHHY)) THEN
    CALL SIDH_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIDL,ZSIPRL,ZSITL,ZSISPL)
    CALL SIDH_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIDM,ZSIPRM,ZSITM,ZSISPM)
    CALL SINHEE_SEVE_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIPR9,ZSIVD)
  ELSE
    CALL SIDD_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIDL,ZSIVD,ZSIPRL,ZSITL,ZSISPL)
    CALL SIDD_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIDM,ZSIVD,ZSIPRM,ZSITM,ZSISPM)
    CALL SISEVE_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIPR9,ZSIVD)
  ENDIF

  ZCOEJ=YDCST%RG*YDCST%RG/(YDCST%RD*SITR)
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZSIVD(JROF,JLEV)=ZCOEJ*ZSIVD(JROF,JLEV)
    ENDDO
  ENDDO

  IF (YDDYNA%LNHHY) THEN
    CALL SITNU_GP(YDCST,YDGEOMETRY,YDDYN,KPROMA,NFLEVG,KST,KEND,ZSID,ZSIT_H,ZSISP_H)
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZSIT(JROF,JLEV) = YDDYN%RNHHY_ALPHA_LI(JLEV)*ZSIT(JROF,JLEV) &
         & + (1.0_JPRB - YDDYN%RNHHY_ALPHA_LI(JLEV))*ZSIT_H(JROF,JLEV)
        ZSIPR(JROF,JLEV) = YDDYN%RNHHY_DELTA_LI(JLEV)*ZSIPR(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

ELSEIF(YDDYNA%LNHQE)THEN

   IF (.NOT.YDDYNA%LNHQE_SOLVER_QE) THEN
    CALL SIPTP_GP(YDCST,YDGEOMETRY,YDDYN,KPROMA,NFLEVG,KST,KEND,ZSID,ZSIVD,ZSIPR,ZSIT,ZSISP)
  ELSE
    CALL SITNU_GP(YDCST,YDGEOMETRY,YDDYN,KPROMA,NFLEVG,KST,KEND,ZSID,ZSIT,ZSISP)
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZSIPR(JROF,JLEV)=0.0_JPRB
      ENDDO
    ENDDO
  ENDIF

  CALL SIDH_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIDL,ZSIPRL,ZSITL,ZSISPL)
  CALL SIDH_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIDM,ZSIPRM,ZSITM,ZSISPM)
  CALL SINHQE_SEVE_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIPR9,ZSIVD,&
  & LD_SKAPI=YDDYNA%LNHQE_SOLVER_QE)

  ZCOEJ=YDCST%RG*YDCST%RG/(YDCST%RD*SITR)
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZSIVD(JROF,JLEV)=ZCOEJ*ZSIVD(JROF,JLEV)
    ENDDO
  ENDDO

ELSE


  CALL SITNU_GP(YDCST,YDGEOMETRY,YDDYN,KPROMA,NFLEVG,KST,KEND,ZSID,ZSIT,ZSISP)
  CALL SIGAM_GP(YDCST,YDGEOMETRY,YDDYN,KPROMA,NFLEVG,KST,KEND,ZSIDL,ZSITL,ZSISPL)
  CALL SIGAM_GP(YDCST,YDGEOMETRY,YDDYN,KPROMA,NFLEVG,KST,KEND,ZSIDM,ZSITM,ZSISPM)

  IF (YDDYNA%LNHHY .AND. YDDYNA%LNHHY_SOLVER_HY) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZSIVD(JROF,JLEV)=0.0_JPRB
        ZSIPR(JROF,JLEV)=0.0_JPRB
      ENDDO
    ENDDO
  ENDIF

ENDIF

IF(LIMPF)THEN
  IF(NCURRENT_ITER==0)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZSIDL(JROF,JLEV)=ZSIDL(JROF,JLEV)-YDVARS%GEOMETRY%RCORI%P(JROF)*&
         & (YDVARS%V%T9(JROF,JLEV)-2.0_JPRB*YDVARS%V%T0(JROF,JLEV))  
        ZSIDM(JROF,JLEV)=ZSIDM(JROF,JLEV)+YDVARS%GEOMETRY%RCORI%P(JROF)*&
         & (YDVARS%U%T9(JROF,JLEV)-2.0_JPRB*YDVARS%U%T0(JROF,JLEV))  
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZSIDL(JROF,JLEV)=ZSIDL(JROF,JLEV)-YDVARS%GEOMETRY%RCORI%P(JROF)*(-YDVARS%V%T0(JROF,JLEV))
        ZSIDM(JROF,JLEV)=ZSIDM(JROF,JLEV)+YDVARS%GEOMETRY%RCORI%P(JROF)*(-YDVARS%U%T0(JROF,JLEV))
      ENDDO
    ENDDO
  ENDIF
ENDIF

! * For "spectral RT" option, adjust semi-implicit term in
!   T-equation to compensate for later multiplication by R/Rd

IF (YDDYNA%LSPRT) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZSIT(JROF,JLEV)=YDCST%RD*ZSIT(JROF,JLEV)/ZR0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!        5.3     Fill P[X]SIC arrays

DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    YDCPG_SL2%USI(JROF,JLEV)=-YDCPG_OPTS%ZBETADT*ZSIDL(JROF,JLEV)*YDCPG_OPTS%ZDT*ZFM
    YDCPG_SL2%VSI(JROF,JLEV)=-YDCPG_OPTS%ZBETADT*ZSIDM(JROF,JLEV)*YDCPG_OPTS%ZDT*ZFM
    YDCPG_SL2%TSI(JROF,JLEV)=-YDCPG_OPTS%ZBETADT*ZSIT(JROF,JLEV)*YDCPG_OPTS%ZDT*ZFM
  ENDDO
ENDDO
IF(YDDYNA%LNHDYN)THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      YDCPG_SL2%PDSI(JROF,JLEV)=-YDCPG_OPTS%ZBETADT*ZSIPR(JROF,JLEV)*YDCPG_OPTS%ZDT*ZFM
      YDCPG_SL2%VDSI(JROF,JLEV)=-YDCPG_OPTS%ZBETADT*ZSIVD(JROF,JLEV)*YDCPG_OPTS%ZDT*ZFM
    ENDDO
  ENDDO
ENDIF
DO JROF=KST,KEND
  YDCPG_SL2%SPSI(JROF)= -YDCPG_OPTS%ZBETADT*ZSISP(JROF)*YDCPG_OPTS%ZDT*ZFM
ENDDO

!     ------------------------------------------------------------------

!*       6.    SEMI-IMPLICIT FOR PC SCHEME ONLY
!              ---------------------------------

!    Predictor:
!       SI-PC-correction = dt  L(t)  
!    Corrector:
!       SI-PC-correction = dt  L(t+dt)

!    SI correction is stored in ZXSI0 array.
!    This quantity is computed to compute nonlinear residual
!    R(t) = dt ( M(t) - L(t) ) resp. R(t+dt) = dt ( M(t+dt) - L(t+dt) ).

!    During predictor R(t) is stored into GMV structure and it is used
!    then as R(t-dt) next time step. Asseline filter was applied 
!    to get correct value of R(t-dt).
!              ---------------------------------

IF( YDDYNA%LPC_FULL )THEN

  !      6.1     Prepare input arrays for SI calculations

  DO JLEV=1,NFLEVG
    IF (LSIDG) THEN
      DO JROF=KST,KEND
        ZSID(JROF,JLEV)=YDVARS%DIV%T0(JROF,JLEV)
      ENDDO
    ELSEIF (LESIDG) THEN
      DO JROF=KST,KEND
        ZSID(JROF,JLEV)=YDVARS%DIV%T0(JROF,JLEV)&
         & *YDVARS%GEOMETRY%GMAPPA%P(JROF)/(YDVARS%GEOMETRY%GM%P(JROF)*YDVARS%GEOMETRY%GM%P(JROF))
      ENDDO
    ELSE
      DO JROF=KST,KEND
        ZSID(JROF,JLEV)=&
         & YDVARS%DIV%T0(JROF,JLEV)*RSTRET*RSTRET/(YDVARS%GEOMETRY%GM%P(JROF)*YDVARS%GEOMETRY%GM%P(JROF))  
      ENDDO
    ENDIF
    DO JROF=KST,KEND
      ZSITL(JROF,JLEV)=YDVARS%T%DL(JROF,JLEV)
      ZSITM(JROF,JLEV)=YDVARS%T%DM(JROF,JLEV)
    ENDDO
  ENDDO

  DO JROF=KST,KEND
    ZSISPL(JROF)=YDVARS%SP%DL(JROF)
    ZSISPM(JROF)=YDVARS%SP%DM(JROF)
  ENDDO

  IF(YDDYNA%LNHDYN)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZSIPR9(JROF,JLEV)=YDVARS%SPD%T0(JROF,JLEV)
        ZSIVD(JROF,JLEV)=YDVARS%SVD%T0(JROF,JLEV)
        ZSIPRL(JROF,JLEV)=YDVARS%SPD%DL(JROF,JLEV)
        ZSIPRM(JROF,JLEV)=YDVARS%SPD%DM(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  !      6.2     Do SI calculations
  !              This should match what is in LASSIE/LANHSI/LANHQESI

  IF(YDDYNA%LNHEE .OR. (YDDYNA%LNHHY.AND.(.NOT.YDDYNA%LNHHY_SOLVER_HY)))THEN

    CALL SIPTP_GP(YDCST,YDGEOMETRY,YDDYN,KPROMA,NFLEVG,KST,KEND,ZSID,ZSIVD,ZSIPR,ZSIT,ZSISP)

    IF (YDDYNA%LSI_NHEE .AND. (.NOT.YDDYNA%LNHHY)) THEN
      CALL SIDH_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIDL,ZSIPRL,ZSITL,ZSISPL)
      CALL SIDH_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIDM,ZSIPRM,ZSITM,ZSISPM)
      CALL SINHEE_SEVE_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIPR9,ZSIVD)
    ELSE
      CALL SIDD_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIDL,ZSIVD,ZSIPRL,ZSITL,ZSISPL)
      CALL SIDD_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIDM,ZSIVD,ZSIPRM,ZSITM,ZSISPM)
      CALL SISEVE_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIPR9,ZSIVD)
    ENDIF

    ZCOEJ=YDCST%RG*YDCST%RG/(YDCST%RD*SITR)
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZSIVD(JROF,JLEV)=ZCOEJ*ZSIVD(JROF,JLEV)
      ENDDO
    ENDDO

    IF (YDDYNA%LNHHY) THEN
      CALL SITNU_GP(YDCST,YDGEOMETRY,YDDYN,KPROMA,NFLEVG,KST,KEND,ZSID,ZSIT_H,ZSISP_H)
      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          ZSIT(JROF,JLEV) = YDDYN%RNHHY_ALPHA_LI(JLEV)*ZSIT(JROF,JLEV) &
           & + (1.0_JPRB - YDDYN%RNHHY_ALPHA_LI(JLEV))*ZSIT_H(JROF,JLEV)
          ZSIPR(JROF,JLEV) = YDDYN%RNHHY_DELTA_LI(JLEV)*ZSIPR(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

  ELSEIF(YDDYNA%LNHQE)THEN

    IF (.NOT.YDDYNA%LNHQE_SOLVER_QE) THEN
      CALL SIPTP_GP(YDCST,YDGEOMETRY,YDDYN,KPROMA,NFLEVG,KST,KEND,ZSID,ZSIVD,ZSIPR,ZSIT,ZSISP)
    ELSE
      CALL SITNU_GP(YDCST,YDGEOMETRY,YDDYN,KPROMA,NFLEVG,KST,KEND,ZSID,ZSIT,ZSISP)
      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          ZSIPR(JROF,JLEV)=0.0_JPRB
        ENDDO
      ENDDO
    ENDIF

    CALL SIDH_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIDL,ZSIPRL,ZSITL,ZSISPL)
    CALL SIDH_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIDM,ZSIPRM,ZSITM,ZSISPM)
    CALL SINHQE_SEVE_GP(YDCST,YDGEOMETRY,YDDYN,YDDYNA,KPROMA,NFLEVG,KST,KEND,ZSIPR9,ZSIVD, &
     & LD_SKAPI=YDDYNA%LNHQE_SOLVER_QE)

    ZCOEJ=YDCST%RG*YDCST%RG/(YDCST%RD*SITR)
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZSIVD(JROF,JLEV)=ZCOEJ*ZSIVD(JROF,JLEV)
      ENDDO
    ENDDO

  ELSE

    CALL SITNU_GP(YDCST,YDGEOMETRY,YDDYN,KPROMA,NFLEVG,KST,KEND,ZSID,ZSIT,ZSISP)
    CALL SIGAM_GP(YDCST,YDGEOMETRY,YDDYN,KPROMA,NFLEVG,KST,KEND,ZSIDL,ZSITL,ZSISPL)
    CALL SIGAM_GP(YDCST,YDGEOMETRY,YDDYN,KPROMA,NFLEVG,KST,KEND,ZSIDM,ZSITM,ZSISPM)
    
    IF (YDDYNA%LNHHY .AND. YDDYNA%LNHHY_SOLVER_HY) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          ZSIVD(JROF,JLEV)=0.0_JPRB
          ZSIPR(JROF,JLEV)=0.0_JPRB
        ENDDO
      ENDDO
    ENDIF

  ENDIF

  IF (LIMPF) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZSIDL(JROF,JLEV)=ZSIDL(JROF,JLEV)-YDVARS%GEOMETRY%RCORI%P(JROF)*YDVARS%V%T0(JROF,JLEV)  
        ZSIDM(JROF,JLEV)=ZSIDM(JROF,JLEV)+YDVARS%GEOMETRY%RCORI%P(JROF)*YDVARS%U%T0(JROF,JLEV)  
      ENDDO
    ENDDO
  ENDIF   

  ! * For "spectral RT" option, adjust semi-implicit term in
  !   T-equation to compensate for later multiplication by R/Rd

  IF (YDDYNA%LSPRT) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZSIT(JROF,JLEV)=YDCST%RD*ZSIT(JROF,JLEV)/ZR0(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  !      6.3     Fill Z[X]SI0 arrays

  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZUSI0(JROF,JLEV)=-YDCPG_OPTS%ZBETADT*ZSIDL(JROF,JLEV)*YDCPG_OPTS%ZDT*ZFM
      ZVSI0(JROF,JLEV)=-YDCPG_OPTS%ZBETADT*ZSIDM(JROF,JLEV)*YDCPG_OPTS%ZDT*ZFM
      ZTSI0(JROF,JLEV)=-YDCPG_OPTS%ZBETADT*ZSIT(JROF,JLEV)*YDCPG_OPTS%ZDT*ZFM
    ENDDO
  ENDDO
  IF(YDDYNA%LNHDYN)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZSPDSI0(JROF,JLEV)=-YDCPG_OPTS%ZBETADT*ZSIPR(JROF,JLEV)*YDCPG_OPTS%ZDT*ZFM
        ZSVDSI0(JROF,JLEV)=-YDCPG_OPTS%ZBETADT*ZSIVD(JROF,JLEV)*YDCPG_OPTS%ZDT*ZFM
      ENDDO
    ENDDO
  ENDIF
  DO JROF=KST,KEND
    ZSPSI0(JROF)= -YDCPG_OPTS%ZBETADT*ZSISP(JROF)*YDCPG_OPTS%ZDT*ZFM
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       7.    NONLINEAR TENDENCY AT  TIME T
!              -----------------------------

!        7.1   Momentum equation.

DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    ZUM(JROF,JLEV)=ZFM*YDCPG_OPTS%ZDT*YDCPG_TND%TNDU(JROF,JLEV)
    ZVM(JROF,JLEV)=ZFM*YDCPG_OPTS%ZDT*YDCPG_TND%TNDV(JROF,JLEV)
  ENDDO
ENDDO
! Add 'ratath' and 'ratatx' curvature terms:
DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    ZUM(JROF,JLEV)=ZUM(JROF,JLEV)+ZFM*YDCPG_OPTS%ZDT*(PKENE(JROF,JLEV)*YDVARS%GEOMETRY%RATATX%P(JROF))
    ZVM(JROF,JLEV)=ZVM(JROF,JLEV)-ZFM*YDCPG_OPTS%ZDT*(PKENE(JROF,JLEV)*YDVARS%GEOMETRY%RATATH%P(JROF))
  ENDDO
ENDDO

!        7.2   Continuity equation.

! * Add the vertical integral of divergence with the "lrubc" and "delta m=1"
!   contributions in the continuity equation.
DO JROF=KST,KEND
  ZSPM(JROF)=-ZFM*YDCPG_OPTS%ZDT*YDCTY%PSDVBC(JROF,NFLEVG)/PRES0(JROF,NFLEVG)  
ENDDO

!        7.3   Temperature and NH variables equations:

DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    ZTM(JROF,JLEV)=ZFM*YDCPG_OPTS%ZDT*YDCPG_TND%TNDT(JROF,JLEV)
  ENDDO
  IF(YDDYNA%LNHDYN)THEN !!! LNHEE
    DO JROF=KST,KEND
      ZSPDM(JROF,JLEV)=ZFM*YDCPG_OPTS%ZDT*YDCPG_TND%TNDPD(JROF,JLEV)
      ZSVDM(JROF,JLEV)=ZFM*YDCPG_OPTS%ZDT*YDCPG_TND%TNDVD(JROF,JLEV)
    ENDDO
  ENDIF
  IF(YDDYNA%LNHQE .AND. YDDYNA%LNHQE_SOLVER_QE)THEN
    DO JROF=KST,KEND
      ZSPDM(JROF,JLEV)=0.0_JPRB
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*       8.    TEMPORAL ADVANCE
!              ----------------

!     This part of code is now very similar to LATTEX_DNT resp. LATTES dataflow.
!     Here we mix precomputed or stored quantities to produce RHS of system.

!     P/C formulations is
      
!     (I - dt L) X(t+dt(n)) =  X(t-dt) + 2dt A(t) + 2 dt M(t)
!                  + dt ( L(t-dt) - 2 L(t) ) +
!                  + dt ( R(t+dt(n-1)) + R(t-dt) - 2 R(t) ) + phys_tendency  

!     M = nonlinear model 
!     L = linear model    
!     R = (M-L) = iterated nonlinear residual
!     X = vector of prognostic variables

!     During predictor we precompute quantity PXRHS such that the scheme can be
!     than written as

!     (I - dt L) X(t+dt(n)) = PXRHS + dt ( R(t+dt(n-1))

!     The problematic term here is R(t-dt). To avoid coplete computation of
!     M(t-dt) we rather use 2 arrays in GMV structure to transfer already
!     computed M(t) into M(t-dt). Those arrays are PXNLT9 and PCXNLT9 and
!     they are 2 due to need to perform Asseline filter on M in a same way
!     as it is done for X. This is to assure consistency between X and M.
!    ---------------------------------------------------------------------

! nonlinear residual R=dt(M-L)
IF( YDDYNA%LPC_FULL )THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZURES0(JROF,JLEV)=ZUM(JROF,JLEV)-ZUSI0(JROF,JLEV)
      ZVRES0(JROF,JLEV)=ZVM(JROF,JLEV)-ZVSI0(JROF,JLEV)
      ZTRES0(JROF,JLEV)=ZTM(JROF,JLEV)-ZTSI0(JROF,JLEV)
    ENDDO
  ENDDO
  IF(YDDYNA%LNHDYN)THEN !!! LNHEE
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZSPDRES0(JROF,JLEV)=ZSPDM(JROF,JLEV)-ZSPDSI0(JROF,JLEV)
        ZSVDRES0(JROF,JLEV)=ZSVDM(JROF,JLEV)-ZSVDSI0(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
  DO JROF=KST,KEND
    ZSPRES0(JROF)=ZSPM(JROF)-ZSPSI0(JROF)
  ENDDO
ENDIF ! LPC_FULL

! second of time filter
IF( YDDYNA%LPC_FULL.AND.NCURRENT_ITER == 0 )THEN
  CALL GPTF2PC(&
   ! --- INPUT --------------------------------------------------
   & YDGEOMETRY,YDDYN,YDDYNA,KST,KEND,&
   & YDVARS%UNL%T9,YDVARS%VNL%T9,YDVARS%TNL%T9,&
   & YDVARS%SPDNL%T9,YDVARS%VWVNL%T9,&
   & YDVARS%SPNL2%T9 ,YDVARS%NHXNL%T9,&
   & ZURES0  ,ZVRES0   ,ZTRES0  ,ZSPDRES0  ,ZSVDRES0  ,&
   & ZSPRES0 ,PNHXT0    ,&
   ! --- OUTPUT --------------------------------------------------
   & YDVARS%CUNL%T9,YDVARS%CVNL%T9,YDVARS%CTNL%T9,&
   & YDVARS%CSPDNL%T9,YDVARS%CVWVNL%T9,&
   & YDVARS%CSPNL2%T9,YDVARS%CNHXNL%T9)
ENDIF

! 3D arrays
IF( YDDYNA%LPC_FULL.AND.NCURRENT_ITER == 0 )THEN

  ! right hand side of corrector step (this quantity is used
  ! during corrector and is overwritten at the beginnig of next time step) 
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      YDVARS%CURHS%T9(JROF,JLEV) =&
       & YDVARS%U%T1(JROF,JLEV)+ZUADV(JROF,JLEV) + ZFTEND*(&
       & 2.0_JPRB*ZUM(JROF,JLEV)&! 2 dt M(t)
       & + YDCPG_SL2%USI(JROF,JLEV)&! dt(L(t-dt) - 2 L(t))
       & + YDVARS%CUNL%T9(JROF,JLEV)&
       & - 2.0_JPRB*ZURES0(JROF,JLEV)&! dt( R(t-dt) - 2 R(t))
       & )
      YDVARS%CVRHS%T9(JROF,JLEV) =&
       & YDVARS%V%T1(JROF,JLEV)+ZVADV(JROF,JLEV) + ZFTEND*(&
       & 2.0_JPRB*ZVM(JROF,JLEV)&! 2 dt M(t)
       & + YDCPG_SL2%VSI(JROF,JLEV)&! dt(L(t-dt) - 2 L(t))
       & + YDVARS%CVNL%T9(JROF,JLEV)&
       & - 2.0_JPRB*ZVRES0(JROF,JLEV)&! dt( R(t-dt) - 2 R(t))
       & )
      YDVARS%CTRHS%T9(JROF,JLEV) =&
       & YDVARS%T%T1(JROF,JLEV)+ZTADV(JROF,JLEV) + ZFTEND*(&
       & 2.0_JPRB*ZTM(JROF,JLEV)&! 2 dt M(t)
       & + YDCPG_SL2%TSI(JROF,JLEV)&! dt(L(t-dt) - 2 L(t))
       & + YDVARS%CTNL%T9(JROF,JLEV)&
       & - 2.0_JPRB*ZTRES0(JROF,JLEV)&! dt( R(t-dt) - 2 R(t))
       & )
    ENDDO
  ENDDO

  IF(YDDYNA%LNHDYN)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        YDVARS%CSPDRHS%T9(JROF,JLEV) =&
         & YDVARS%SPD%T1(JROF,JLEV)+ZSPDADV(JROF,JLEV) + ZFTEND*(&
         & 2.0_JPRB*ZSPDM(JROF,JLEV)&! 2 dt M(t)
         & + YDCPG_SL2%PDSI(JROF,JLEV)&! dt(L(t-dt) - 2 L(t))
         & + YDVARS%CSPDNL%T9(JROF,JLEV)&
         & - 2.0_JPRB*ZSPDRES0(JROF,JLEV)&! dt( R(t-dt) - 2 R(t))
         & )
      ENDDO
    ENDDO
  ELSEIF (YDDYNA%LNHQE .AND. YDDYNA%LNHQE_SOLVER_QE) THEN
    YDVARS%CSPDRHS%T9(KST:KEND,1:NFLEVG)=0.0_JPRB 
  ENDIF
  IF(YDDYNA%LNHDYN)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        YDVARS%CSVDRHS%T9(JROF,JLEV) =&
         & YDVARS%SVD%T1(JROF,JLEV)+ZSVDADV(JROF,JLEV) + ZFTEND*(&
         & 2.0_JPRB*ZSVDM(JROF,JLEV)&! 2 dt M(t)
         & + YDCPG_SL2%VDSI(JROF,JLEV)&! dt(L(t-dt) - 2 L(t))
         & + YDVARS%CVWVNL%T9(JROF,JLEV)&
         & - 2.0_JPRB*ZSVDRES0(JROF,JLEV)&! dt( R(t-dt) - 2 R(t))
         & )
      ENDDO
    ENDDO
  ENDIF
                        
ENDIF ! Predictor of LPC_FULL


! ordinary time step 
IF( NCURRENT_ITER == 0 )THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      YDVARS%U%T1(JROF,JLEV)=YDVARS%U%T1(JROF,JLEV)&
       & +2.0_JPRB*ZFTEND*ZUM(JROF,JLEV)+ZUADV(JROF,JLEV)
      YDVARS%V%T1(JROF,JLEV)=YDVARS%V%T1(JROF,JLEV)&
       & +2.0_JPRB*ZFTEND*ZVM(JROF,JLEV)+ZVADV(JROF,JLEV)
      YDVARS%T%T1(JROF,JLEV)=YDVARS%T%T1(JROF,JLEV)&
       & +2.0_JPRB*ZFTEND*ZTM(JROF,JLEV)+ZTADV(JROF,JLEV)
    ENDDO
  ENDDO
  IF(YDDYNA%LNHDYN)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        !!!! LNHEE --------------------------------------------
        YDVARS%SPD%T1(JROF,JLEV)=YDVARS%SPD%T1(JROF,JLEV)&
         & +2.0_JPRB*ZFTEND*ZSPDM(JROF,JLEV)+ZSPDADV(JROF,JLEV)
        !------------------------------------------------------
        YDVARS%SVD%T1(JROF,JLEV)=YDVARS%SVD%T1(JROF,JLEV)&
         & +2.0_JPRB*ZFTEND*ZSVDM(JROF,JLEV)+ZSVDADV(JROF,JLEV)
      ENDDO
    ENDDO
  ELSEIF (YDDYNA%LNHQE .AND. YDDYNA%LNHQE_SOLVER_QE) THEN
    YDVARS%SPD%T1(KST:KEND,1:NFLEVG)=0.0_JPRB  
  ENDIF
ENDIF

! 2D arrays
IF( YDDYNA%LPC_FULL.AND.NCURRENT_ITER==0 )THEN
  DO JROF=KST,KEND
    YDVARS%CSPRHS%T9(JROF) = YDVARS%SP%T1(JROF) + ZFTEND*(&
     & 2.0_JPRB*ZSPM(JROF)&! 2 dt M(t)
     & + YDCPG_SL2%SPSI(JROF)&! dt(L(t-dt) - 2 L(t))
     & + YDVARS%CSPNL2%T9(JROF)&
     & - 2.0_JPRB*ZSPRES0(JROF)&! dt( R(t-dt) - 2 R(t))
     & )
  ENDDO
ENDIF

! first part of time filter 
IF( YDDYNA%LPC_FULL.AND.NCURRENT_ITER == 0)THEN
  CALL GPTF1PC(&
   ! --- INPUT ---------------------------------------------------------
   & YDGEOMETRY,YDDYN,YDDYNA,KST,KEND,&
   & YDVARS%CUNL%T9,YDVARS%CVNL%T9,YDVARS%CTNL%T9,&
   & YDVARS%CSPDNL%T9,YDVARS%CVWVNL%T9,&
   & YDVARS%CSPNL2%T9,YDVARS%CNHXNL%T9,&
   & ZURES0  ,ZVRES0   ,ZTRES0  ,ZSPDRES0  ,ZSVDRES0  ,&
   & ZSPRES0 ,PNHXT0    ,&
   ! --- OUTPUT --------------------------------------------------
   & YDVARS%UNL%T9,YDVARS%VNL%T9,YDVARS%TNL%T9,&
   & YDVARS%SPDNL%T9,YDVARS%VWVNL%T9,&
   & YDVARS%SPNL2%T9 ,YDVARS%NHXNL%T9)
ENDIF

! ordinary time step
IF( NCURRENT_ITER==0 )THEN
  DO JROF=KST,KEND
    YDVARS%SP%T1(JROF)=YDVARS%SP%T1(JROF)+2.0_JPRB*ZFTEND*ZSPM(JROF)
  ENDDO
ENDIF

! corrector time step
IF( YDDYNA%LPC_FULL.AND.NCURRENT_ITER > 0) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      YDVARS%U%T1(JROF,JLEV)=&
       & YDVARS%CURHS%T9(JROF,JLEV)+ZFTEND*ZURES0(JROF,JLEV) 
      YDVARS%V%T1(JROF,JLEV)=&
       & YDVARS%CVRHS%T9(JROF,JLEV)+ZFTEND*ZVRES0(JROF,JLEV) 
      YDVARS%T%T1(JROF,JLEV)=&
       & YDVARS%CTRHS%T9(JROF,JLEV)+ZFTEND*ZTRES0(JROF,JLEV) 
    ENDDO
  ENDDO
  IF(YDDYNA%LNHDYN)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        !!!! LNHEE --------------------------------------------
        YDVARS%SPD%T1(JROF,JLEV)=YDVARS%CSPDRHS%T9(JROF,JLEV) & 
         & + ZFTEND*ZSPDRES0(JROF,JLEV) 
        !------------------------------------------------------
        YDVARS%SVD%T1(JROF,JLEV)=YDVARS%CSVDRHS%T9(JROF,JLEV) &
         & + ZFTEND*ZSVDRES0(JROF,JLEV) 
      ENDDO
    ENDDO
  ELSEIF (YDDYNA%LNHQE .AND. YDDYNA%LNHQE_SOLVER_QE) THEN 
    YDVARS%SPD%T1(KST:KEND,1:NFLEVG)=0.0_JPRB
  ENDIF
  DO JROF=KST,KEND
    YDVARS%SP%T1(JROF)=YDVARS%CSPRHS%T9(JROF)+ ZFTEND*ZSPRES0(JROF)
  ENDDO
ENDIF

! evolution of aux qantities for NH divergence variable d4
IF (YDDYNA%LNHDYN .AND. (YDDYNA%NVDVAR==4 .OR. YDDYNA%NVDVAR == 5)) THEN

  IF (YDDYNA%LPC_FULL) THEN
    IF( NCURRENT_ITER  == 0 )THEN
      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          YDVARS%NHX%T1(JROF,JLEV)= - YDVARS%CNHXNL%T9(JROF,JLEV) +&
           & 2.0_JPRB*PNHXT0(JROF,JLEV) 
          YDVARS%SVD%T1(JROF,JLEV)=YDVARS%SVD%T1(JROF,JLEV)+&
           & 2.0_JPRB*(PNHXT0(JROF,JLEV)-YDVARS%CNHXNL%T9(JROF,JLEV))
        ENDDO
      ENDDO
    ELSE
      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          YDVARS%NHX%T1(JROF,JLEV)=PNHXT0(JROF,JLEV)
          YDVARS%SVD%T1(JROF,JLEV)=YDVARS%SVD%T1(JROF,JLEV)+&
           & PNHXT0(JROF,JLEV)-YDVARS%CNHXNL%T9(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF
  ELSE
    ! normal SI step
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        YDVARS%NHX%T1(JROF,JLEV)= - PNHXT9(JROF,JLEV) +&
         & 2.0_JPRB*PNHXT0(JROF,JLEV) 
        YDVARS%SVD%T1(JROF,JLEV)=YDVARS%SVD%T1(JROF,JLEV)+&
         & 2.0_JPRB*(PNHXT0(JROF,JLEV)-PNHXT9(JROF,JLEV))
      ENDDO
    ENDDO
  ENDIF

ENDIF

! correct SI correction with factor ZFTEND since it is added to the RHS in
! gpendtr routine
DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    YDCPG_SL2%USI(JROF,JLEV)=ZFTEND*YDCPG_SL2%USI(JROF,JLEV)
    YDCPG_SL2%VSI(JROF,JLEV)=ZFTEND*YDCPG_SL2%VSI(JROF,JLEV)
    YDCPG_SL2%TSI(JROF,JLEV)=ZFTEND*YDCPG_SL2%TSI(JROF,JLEV)
  ENDDO
ENDDO
IF(YDDYNA%LNHDYN)THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      !!!! LNHEE -----------------------------------------------
      YDCPG_SL2%PDSI(JROF,JLEV)=ZFTEND*YDCPG_SL2%PDSI(JROF,JLEV)
      !---------------------------------------------------------
      YDCPG_SL2%VDSI(JROF,JLEV)=ZFTEND*YDCPG_SL2%VDSI(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF
DO JROF=KST,KEND
  YDCPG_SL2%SPSI(JROF)=ZFTEND*YDCPG_SL2%SPSI(JROF)
ENDDO


! artificially add to the RHS quantity +dt L X(+) 
! PXT1 arrays then contain explicit guess of X+
! It could be used to call lagged physics.
! this quantity is then sustracted in GPENDTR in order to get correct RHS.
IF( YDDYNA%LPC_FULL.AND.NCURRENT_ITER > 0 )THEN

  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      YDVARS%U%T1(JROF,JLEV)=&
       & YDVARS%U%T1(JROF,JLEV) - YDCPG_SL2%USI(JROF,JLEV)
      YDVARS%V%T1(JROF,JLEV)=&
       & YDVARS%V%T1(JROF,JLEV) - YDCPG_SL2%VSI(JROF,JLEV)
      YDVARS%T%T1(JROF,JLEV)=&
       & YDVARS%T%T1(JROF,JLEV) - YDCPG_SL2%TSI(JROF,JLEV)
    ENDDO
  ENDDO
  IF(YDDYNA%LNHDYN)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        !!!! LNHEE ----------------------------------------------------------------
        YDVARS%SPD%T1(JROF,JLEV)=YDVARS%SPD%T1(JROF,JLEV)-YDCPG_SL2%PDSI(JROF,JLEV)
        !--------------------------------------------------------------------------
        YDVARS%SVD%T1(JROF,JLEV)=YDVARS%SVD%T1(JROF,JLEV)-YDCPG_SL2%VDSI(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
  DO JROF=KST,KEND
    YDVARS%SP%T1(JROF)=YDVARS%SP%T1(JROF) - YDCPG_SL2%SPSI(JROF)
  ENDDO

ENDIF


! store value of advected GFL array into auxiliary PC scheme buffer
! this has to be done in order to perform on this quantity coupling
! each corrector to have biperiodic array before spectral transforms 

! Here assumption is that content of GFL array is not changed. So, please
! do not use for lagged physics (for that purpose please move this part of the
! code into CPGLAG routine).
IF (YDDYNA%LPC_FULL) THEN
  CALL CPEULDYN_LPCFULL (YDGEOMETRY, YGFL, YDML_DYN, KST, KEND, PGFLPC,YDVARS)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPEULDYN',1,ZHOOK_HANDLE)
END SUBROUTINE CPEULDYN

