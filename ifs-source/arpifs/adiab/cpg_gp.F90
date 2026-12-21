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

SUBROUTINE CPG_GP(YDGEO, YDCPG_BNDS, YDCPG_OPTS, YDCPG_TND, YDCPG_MISC, YDCPG_GPAR, YDCPG_DYN0, &
& YDCPG_DYN9, YDHGRAD, YDMF_PHYS_SURF, YDVARS, YDMODEL, YDCPG_SL2, YDPGTERM, YDDDH)

!**** *CPG_GP* - Grid point calculations:
!                initial part of not lagged grid-point calculations.

!     Purpose.
!     --------
!           Grid point calculations:
!           initial part of not lagged grid-point calculations.
!           - get data in buffers.
!           - multiply p-order horizontal derivatives by M**p.
!           - second part of the temporal filter.
!           - grid-point calculations for nudging.
!           - calls some GP... routines to initialise some auxiliary variables.
!           - sets-up and PB2.

!           Abbreviation "vwv" stands for "vertical wind variable".

!**   Interface.
!     ----------
!        *CALL* *CPG_GP(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        LD_DFISTEP   : 'D' -> DFI computations
!        KST       : first element of work.
!        KEND      : last element of work.
!        KSTC,KENDC: the same as KST,KEND but including zone C for ALADIN.
!        KBL       : block number.
!        KSTGLO    : global offset.
!        LDLFSTEP  : .T.: first time-step?
!        LDLDIAB   : .T. if complete physics is activated and predictor step.
!        PDT       : For a leap-frog scheme (three time level scheme):
!                     'dt' at the first time-step, '2 dt' otherwise.
!                    For a 2TL SL scheme: timestep 'dt'.
!        PTE       : 1. or 0. according to different configurations.
!        KIBL      : index into YRGSGEOM/YRCSGEOM types in YDGEO

!     INPUT/OUTPUT:
!     -------------
!        PGFL      : unified_treatment grid-point fields at t
!        PGMV      : upper air GMV variables at time t and t-dt.
!        PGMVS     : surface GMV variables at time t and t-dt.
!        YDPGTERM  : pressure gradient quantities, only used if LPGFSF=T
!        PGMVTNDSL : GMV(t+dt,F)-GMV(t or t-dt,O) for DDH
!        PGFLTNDSL : GFL(t+dt,F)-GFL(t or t-dt,O) for DDH

!     OUTPUT:
!     -------
!        POROGL    : zonal component of "grad(surf orography)"
!        POROGM    : meridian component of "grad(surf orography)"
!        PRE0      : hydrostatic pressure "prehyd" at half levels at time t.
!        PRE0L     : zonal component of "grad prehyds" at t.
!        PRE0M     : meridian component of "grad prehyds" at t.
!        PRE0F     : hydrostatic pressure "prehyd" at full levels at time t.
!        PNHPRE0F  : "pre" at full levels (time t).
!        PNHPRE0H  : "pre" at half levels (time t).
!        PXYB0     : contains pressure depth, "delta", "alpha" at t.
!        PUVH0     : horizontal wind at time t at half levels.
!        PHIF0     : geopotential height "gz" at t at full levels.
!        PRCP0     : contains "cp", "R" and "Kap=R/Cp" at t.
!        PCTY0     : contains vertical velocities, vertical integral of divergence at t.
!        PGWFT0    : [Gw] at full layers at t.
!        PKENE0    : kinetic energy at t.
!        PRE9      : hydrostatic pressure "prehyd" at half levels at t-dt.
!        PRE9F     : hydrostatic pressure "prehyd" at full levels at time t-dt.
!        PNHPRE9F  : "pre" at full levels (time t-dt).
!        PNHPRE9H  : "pre" at half levels (time t-dt).
!        PXYB9     : contains pressure depth, "delta", "alpha" at t-dt.
!        PHI9      : geopotential height "gz" at t-dt at half levels.
!        PHIF9     : geopotential height "gz" at t-dt at full levels.
!        PRCP9     : contains "cp", "R" and "Kap=R/Cp" at t-dt.
!        PGWFT9    : [Gw] at full levels at t-dt.
!        PGPAR     : surface fields for AROME.
!        PB2       : "SLB2" buffer.
!        PGMVT1    : upper air GMV variables at t+dt.
!        PGMVT1S   : surface GMV variables at t+dt.
!        PGFLT1    : GFL variables at t+dt.
!        PKOZO     : fields for photochemistery of ozon.
!        PQS       : specific humidity at surface level.
!        PQICE     : specific humidity of solid water for radiation.
!        PQLI      : specific humidity of liquid water for radiation.
!        PQRAIN    : specific humidity of rain for radiation.
!        PQSNOW    : specific humidity of snow for radiation.
!        PQGRAUPEL : specific humidity of graupel for radiation.
!        PATND     : adiabatic Lagrangian tendencies.
!        PDBBC     : [D (Gw)_surf / Dt]_adiab.
!        PRDPHI    : HYD: not used.
!                    NHEE: contains pre/(R T prehyd [Delta log(prehyd)]) at t.
!                    NHQE: contains 1/(R Tt [Delta log(prehyd)]) at t.
!                    "R" is the version of R (may be Rdry or Rmoist) used in the definition of vertical divergence "dver".
!        PGWT0     : [Gw] at t (LGWADV=T only).
!        PGWT9     : [Gw] at t-dt (LGWADV=T only).
!                    for PGWT0 and PGWT9:
!                    * half level 0 to nflevg-1 values if LVFE_GW=F.
!                    * full level 1 to nflevg values if LVFE_GW=T.
!        PGWS      : [Gw]_surf at t (LRDBBC only).
!        PGWFL     : zonal comp grad(Gw) at full level at t.
!        PGWFM     : meridian comp grad(Gw) at full level at t.
!        PNHXT0    : term 'NHX' at t.
!        PNHXT9    : term 'NHX' at t-dt.
!        PNHYT0    : term 'NHY' at t.    (NHY = gW - gw)
!        PNHYT9    : term 'NHY' at t-dt. (NHY = gW - gw)
!        PQCHA0L   : zonal comp grad(log(pre/prehyd)).
!        PQCHA0M   : merid comp grad(log(pre/prehyd)).
!        PEXTRA    : additional quantity for diagnostics.
!        YDDDH     : diagnostic superstructure

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        K. YESSAD, after parts 1, 2 and 3 of old CPG.
!        Original : 16-08-2001

! Modifications
! -------------
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Sep 2008): prune enhanced diffusion (lfrein).
!   F. Bouyssel (Nov 2008): Removal of LPROCLD protection
!   K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!   K. Yessad (Dec 2008): remove dummy CDLOCK
!   K. Yessad (March 2009): correct false comments for LRWSDLG=T
!   K. Yessad (Aug 2009): remove LPC_OLD in TL and AD codes.
!   K. Yessad (Nov 2009): cleanings, DT/Dt now pre-computed in CPG_GP.
!   K. Yessad (Nov 2009): prune lpc_old.
!   K. Yessad (Dec 2009): LRWSDLW,LRWSDLR,LRWSDLG=T,T,T in NH model for LGWADV=F.
!   A. Alias  (Mar 2011) No nudging of SST when LSME=.T.
!   K. Yessad (Nov 2011): various contributions.
!   N. Wedi   (Nov 2011): add LGRADSP
!   M. Ahlgrimm  31-Oct-2011 add rain, snow and PEXTRA to DDH output
!   K. Yessad (Nov 2012): simplify testings.
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   P. Smolikova and J. Vivoda (Oct 2013): new options for VFE-NH
!   K. Yessad (July 2014): Move some variables.
!   K. Yessad (Dec 2016): Prune obsolete options.
!   K. Yessad (June 2017): Introduce NHQE model.
!   K. Yessad (Feb 2018): remove deep-layer formulations.
!   R. Roehrig (Sept 2018): add argument to CP_FORCING + add possibility to
!                           impose (time-evolving) surface pressure in MUSC
!   R. El Khatib 27-02-2019 Use pointer function SC2PRG to avoid bounds violation
!   F. Voitus (Dec 2019): NVDVAR=5.
!   P. Smolikova (Sep 2020): Remove obsolete calculations in hyd.model.
!   I. Polichtchouk & F. Vana (Oct-2020): LPGFSF with LPGREUSE
!   I. Polichtchouk (Jul 2021): Add LSACC option
!   D. Nemec (July 2021): Add PQGRAUPEL.
!   R. El Khatib 08-Aug-2023 Bugfix : do not initialize not-associated pointers
! End Modifications
!     ------------------------------------------------------------------

USE TYPE_MODEL              , ONLY : MODEL
USE GEOMETRY_MOD            , ONLY : GEOMETRY
USE CPG_TYPE_MOD            , ONLY : CPG_DYN_TYPE, CPG_GPAR_TYPE, CPG_MISC_TYPE, CPG_TND_TYPE
USE CPG_SL2_TYPE_MOD        , ONLY : CPG_SL2_TYPE
USE CPG_OPTS_TYPE_MOD       , ONLY : CPG_BNDS_TYPE, CPG_OPTS_TYPE
USE YOMDGRADIENT_TYPE_MOD   , ONLY : GRADIENT_TYPE
USE MF_PHYS_SURFACE_TYPE_MOD, ONLY : MF_PHYS_SURF_TYPE
USE FIELD_VARIABLES_MOD     , ONLY : FIELD_VARIABLES
USE DDH_MIX                 , ONLY : TYP_DDH
USE PARKIND1                , ONLY : JPIM, JPRB
USE YOMHOOK                 , ONLY : DR_HOOK, LHOOK, JPHOOK
USE INTDYN_MOD              , ONLY : TPG_TYPE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)          ,INTENT(IN)               :: YDGEO
TYPE(CPG_BNDS_TYPE)     ,INTENT(IN)               :: YDCPG_BNDS
TYPE(CPG_OPTS_TYPE)     ,INTENT(IN)               :: YDCPG_OPTS
TYPE(CPG_TND_TYPE)      ,INTENT(INOUT)            :: YDCPG_TND
TYPE(CPG_MISC_TYPE)     ,INTENT(INOUT)            :: YDCPG_MISC
TYPE(CPG_GPAR_TYPE)     ,INTENT(INOUT)            :: YDCPG_GPAR
TYPE(CPG_DYN_TYPE)      ,INTENT(INOUT)            :: YDCPG_DYN0
TYPE(CPG_DYN_TYPE)      ,INTENT(INOUT)            :: YDCPG_DYN9
TYPE(GRADIENT_TYPE)     ,INTENT(INOUT)            :: YDHGRAD
TYPE(MF_PHYS_SURF_TYPE) ,INTENT(INOUT)            :: YDMF_PHYS_SURF
TYPE(FIELD_VARIABLES)   ,INTENT(INOUT)            :: YDVARS
TYPE(MODEL)             ,INTENT(IN)               :: YDMODEL
TYPE(CPG_SL2_TYPE)      ,INTENT(INOUT)            :: YDCPG_SL2
TYPE(TPG_TYPE)          ,INTENT(INOUT)            :: YDPGTERM
TYPE(TYP_DDH)           ,INTENT(INOUT)            :: YDDDH

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cp_forcing.intfb.h"
#include "cp_forcing_ps.intfb.h"
#include "gpinislb_part1_expl.intfb.h"
#include "gpinislb_part2_expl.intfb.h"
#include "gpinislb_part3_expl.intfb.h"
#include "gpinozst.intfb.h"
#include "gpmpfc_expl.intfb.h"
#include "gpnspng_expl.intfb.h"
#include "gp_spv.intfb.h"
#include "gptf2_expl_2tl.intfb.h"
#include "gptf2_expl_3tl_part1.intfb.h"
#include "gptf2_expl_3tl_part2.intfb.h"
#include "updsst.intfb.h"
#include "cpg_gp_hyd.intfb.h"
#include "cpg_gp_nhee.intfb.h"
#include "cpg_gp_nhqe.intfb.h"
#include "cpg_gp_sacc.intfb.h"
#include "cpg_gp_nhhy.intfb.h"

!     ------------------------------------------------------------------

REAL (KIND=JPRB) :: Z_GDW_T0 (YDGEO%YRDIM%NPROMA,YDGEO%YRDIMV%NFLEVG)
REAL (KIND=JPRB) :: Z_GWHT_T0 (YDGEO%YRDIM%NPROMA,0:YDGEO%YRDIMV%NFLEVG)
REAL (KIND=JPRB) :: Z_OROGLL_T0 (YDGEO%YRDIM%NPROMA)
REAL (KIND=JPRB) :: Z_OROGLM_T0 (YDGEO%YRDIM%NPROMA)
REAL (KIND=JPRB) :: Z_OROGMM_T0 (YDGEO%YRDIM%NPROMA)

INTEGER(KIND=JPIM) :: JROF,IFLAG, JGFL
LOGICAL :: LLSTR
REAL(KIND=JPRB) :: ZEPS


REAL(KIND=JPRB) :: ZGM2

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_GP', 0, ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEO%YRDIM, YDDIMV=>YDGEO%YRDIMV, YDGEM=>YDGEO%YRGEM, YDPARAR=>YDMODEL%YRML_PHY_MF%YRPARAR, &
& YDDPHY=>YDMODEL%YRML_PHY_G%YRDPHY, YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY, YGFL=>YDMODEL%YRML_GCONF%YGFL,                      &
& YDCVER=>YDGEO%YRVERT_GEOM%YRCVER,                                                                                     &
& YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY, YDARPHY=>YDMODEL%YRML_PHY_MF%YRARPHY, YDDYN=>YDMODEL%YRML_DYN%YRDYN,                     &
& YDSIMPHL=>YDMODEL%YRML_PHY_MF%YRSIMPHL, YDPHLC=>YDMODEL%YRML_PHY_SLIN%YRPHLC, YDDYNA=>YDMODEL%YRML_DYN%YRDYNA)

ASSOCIATE(YQ=>YGFL%YQ, NPROMA=>YDDIM%NPROMA, NFLEVG=>YDDIMV%NFLEVG, NTOZ1D=>YDDPHY%NTOZ1D, NTOZ2D=>YDDPHY%NTOZ2D, &
& NTOZ3D=>YDDPHY%NTOZ3D, NCURRENT_ITER=>YDDYN%NCURRENT_ITER, LEO3CH=>YDEPHY%LEO3CH, RSTRET=>YDGEM%RSTRET,         &
& LSPHLC=>YDPHLC%LSPHLC, LSIMPH=>YDSIMPHL%LSIMPH, LMSE=>YDARPHY%LMSE, LMPA=>YDARPHY%LMPA, LMPHYS=>YDPHY%LMPHYS)

ASSOCIATE(KLON => YDCPG_OPTS%KLON, KST => YDCPG_BNDS%KIDIA, KEND => YDCPG_BNDS%KFDIA, KFLEVG => YDCPG_OPTS%KFLEVG, &
 & KBL=>YDCPG_BNDS%KBL, KSTGLO=>YDCPG_BNDS%KSTGLO)


!     ------------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
LLSTR=(ABS(RSTRET-1.0_JPRB)>ZEPS)

!     ------------------------------------------------------------------

!*       1.    INTERFACE TO GLOBAL ARRAYS/WORK FILES.
!              --------------------------------------

!*     1.3   SPONGE AT THE TOP OF THE MODEL (ACADEMIC SIMULATIONS).

! new sponge for 2D and 3D models (grid-point GFL only).
IF (YDMODEL%YRML_DYN%YRSPNG%LNSPONGE) THEN

!$ACDC ABORT {

  CALL GPNSPNG_EXPL (YDMODEL%YRML_DYN%YRSPNG, NPROMA, NFLEVG, KST, KEND, YDVARS)

!$ACDC }

ENDIF

!*     1.4   PART 2 OF TIME FILTER.

IF(NCURRENT_ITER == 0) THEN
  IF (YDDYNA%LTWOTL) THEN

!$ACDC PARALLEL, TARGET=OpenMP/OpenMPSingleColumn/OpenACCSingleColumn, NAME=GPTF2_EXPL_2TL {

    CALL GPTF2_EXPL_2TL (YDGEO, KST, KEND, YDCPG_OPTS%LFSTEP, &
     & P0U=YDVARS%U%T0, P0V=YDVARS%V%T0, P9U=YDVARS%U%T9, P9V=YDVARS%V%T9)

!$ACDC }

  ELSE

!$ACDC ABORT {

    CALL GPTF2_EXPL_3TL_PART1 (YDGEO, YDMODEL%YRML_GCONF, YDDYN, YDDYNA, KST, KEND, YDCPG_OPTS%LFSTEP, &
    & P0SP=YDVARS%SP%T0, P0SPL=YDVARS%SP%DL, P0SPM=YDVARS%SP%DM, P9SP=YDVARS%SP%T9, P9SPL=YDVARS%SP%DL9,    &
    & P9SPM=YDVARS%SP%DM9, P0DIV=YDVARS%DIV%T0, P0NHX=YDVARS%NHX%T0, P0SPD=YDVARS%SPD%T0,                   &
    & P0SPDL=YDVARS%SPD%DL, P0SPDM=YDVARS%SPD%DM, P0SVD=YDVARS%SVD%T0, P0SVDL=YDVARS%SVD%DL,                &
    & P0SVDM=YDVARS%SVD%DM, P0T=YDVARS%T%T0, P0TL=YDVARS%T%DL, P0TM=YDVARS%T%DM, P0U=YDVARS%U%T0,           &
    & P0V=YDVARS%V%T0, P9DIV=YDVARS%DIV%T9, P9NHX=YDVARS%NHX%T9, P9SPD=YDVARS%SPD%T9, P9SPDL=YDVARS%SPD%DL9,&
    & P9SPDM=YDVARS%SPD%DM9, P9SVD=YDVARS%SVD%T9, P9SVDL=YDVARS%SVD%DL9, P9SVDM=YDVARS%SVD%DM9,             &
    & P9T=YDVARS%T%T9, P9TL=YDVARS%T%DL9, P9TM=YDVARS%T%DM9, P9U=YDVARS%U%T9, P9V=YDVARS%V%T9)

    CALL GPTF2_EXPL_3TL_PART2 (YDGEO, YDDYN, KST, KEND, YDCPG_OPTS%LFSTEP, YDVARS)

!$ACDC }

  ENDIF
ENDIF

!$ACDC PARALLEL, TARGET=OpenMP/OpenMPSingleColumn/OpenACCSingleColumn, NAME=MAP_FACTOR {

!*     1.5   MAP FACTOR AND SURFACE PRESSURE VARIABLES.

YDCPG_DYN0%OROGL(KST:KEND)=YDVARS%GEOMETRY%OROGL%T0(KST:KEND)*YDVARS%GEOMETRY%GM%T0(KST:KEND)
YDCPG_DYN0%OROGM(KST:KEND)=YDVARS%GEOMETRY%OROGM%T0(KST:KEND)*YDVARS%GEOMETRY%GM%T0(KST:KEND)

IF(YDDYNA%LNHDYN) THEN
  DO JROF=KST,KEND
    ZGM2 = YDVARS%GEOMETRY%GM%T0(JROF)**2
    Z_OROGLL_T0(JROF)=YDVARS%GEOMETRY%OROGLL%T0(JROF)*ZGM2
    Z_OROGMM_T0(JROF)=YDVARS%GEOMETRY%OROGMM%T0(JROF)*ZGM2
    Z_OROGLM_T0(JROF)=YDVARS%GEOMETRY%OROGLM%T0(JROF)*ZGM2
  ENDDO
ENDIF

!$ACDC }

IF (LLSTR .AND. (.NOT.YDDYNA%LPGFSF)) THEN
  IFLAG=0
  CALL GPMPFC_EXPL (YDVARS, YDMODEL%YRML_GCONF, YDDYN, YDDYNA, YDCPG_OPTS, YDCPG_BNDS, IFLAG, YDVARS%GEOMETRY%GM%T0)
ENDIF

!$ACDC PARALLEL, TARGET=OpenMP/OpenMPSingleColumn/OpenACCSingleColumn, NAME=GP_SPV {

CALL GP_SPV(YDGEO, YDDYN, YDDYNA, YDSIMPHL, .FALSE., KST, KEND, YDVARS%SP%T0, YDVARS%SP%DL, &
& YDVARS%SP%DM, YDVARS%SP%T9,  YDVARS%SP%DL9, YDVARS%SP%DM9, YDCPG_DYN0%PRE, YDCPG_DYN0%PREL,    &
& YDCPG_DYN0%PREM, YDCPG_DYN9%PRE, YDCPG_DYN9%PREL, YDCPG_DYN9%PREM)

IF (YDCPG_OPTS%LSFORC .AND. YDCPG_OPTS%LSPS_FRC) THEN
  CALL CP_FORCING_PS(YDGEO, KST, KEND, YDCPG_DYN0%PRE)
ENDIF

!$ACDC }

IF (NCURRENT_ITER == 0) THEN

!*     1.6   SURFACE VARIABLES.

  IF (YDCPG_OPTS%LDIAB.OR.LSPHLC.OR.LSIMPH) THEN

!$ACDC PARALLEL, TARGET=OpenMP/OpenMPSingleColumn/OpenACCSingleColumn, NAME=SETZERO {

    YDCPG_MISC%QS(KST:KEND)=0.0_JPRB

!$ACDC }

    IF(YDCPG_OPTS%LFSTEP .AND. .NOT. YDDYNA%LTWOTL) THEN

!$ACDC PARALLEL, TARGET=UpdateView, NAME=SET9TO0 {

      CALL YDMF_PHYS_SURF%SET9TO0 ()

!$ACDC }

    ENDIF
  ENDIF

!*     1.8   OZON PHYSICO-CHEMICAL PROPERTIES AND SUBGRID SURFACE TEMPERATURE.

  IF (YDCPG_OPTS%LDIAB) THEN
    IF(NTOZ3D > 0.OR.NTOZ2D > 0.OR.NTOZ1D > 0.AND.(.NOT.LEO3CH)) THEN

!$ACDC ABORT {
      CALL GPINOZST (YDGEO, YDMODEL%YRML_CHEM%YROZO, YDDPHY, KST, KEND, YDCPG_BNDS%KSTGLO, YDCPG_MISC%KOZO)


!$ACDC }

    ENDIF
  ENDIF

!*     1.9  NUDGING.

 IF (YDCPG_OPTS%LNUDG.AND.(.NOT.LMSE)) THEN

!$ACDC ABORT {

    CALL UPDSST(YDMODEL%YRML_AOC%YRMCC, YDMODEL%YRML_PHY_MF%YRPHY1, NPROMA, KST, KEND, YDCPG_OPTS%NFNUDG,   &
    & YDCPG_OPTS%YRSURF_DIMS%YSP_SBD%NLEVS, YDCPG_BNDS%KBL, YDCPG_OPTS%XPNUDG, YDMF_PHYS_SURF%GSP_RR%PT_T0, &
    & YDMF_PHYS_SURF%GSP_SB%PT_T0, YDMF_PHYS_SURF%GSP_RR%PW_T0, YDMF_PHYS_SURF%GSP_SB%PQ_T0,                &
    & YDMF_PHYS_SURF%GSP_SG%PF_T0, YDMF_PHYS_SURF%GSP_SG%PA_T0, YDMF_PHYS_SURF%GSP_SG%PR_T0,                &
    & YDMF_PHYS_SURF%GSP_RR%PIC_T0, YDMF_PHYS_SURF%GSP_SB%PTL_T0, YDMF_PHYS_SURF%GSD_VF%PLSM,               &
    & YDMF_PHYS_SURF%GSD_VF%PALBF, YDMF_PHYS_SURF%GSD_VF%PEMISF, YDMF_PHYS_SURF%GSD_VF%PZ0F,                &
    & YDMF_PHYS_SURF%GSD_VV%PZ0H, YDMF_PHYS_SURF%GSD_VV%PD2, YDMF_PHYS_SURF%GSD_VV%PIVEG)

!$ACDC }

 ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       2.    INTERFACE TO GLOBAL ARRAYS/WORK FILES.
!              --------------------------------------

!     ------------------------------------------------------------------

!*       3.    INITIALISE AUXILIARY VARIABLES.
!              -------------------------------

IF (YDDYNA%LNHQE) THEN

!$ACDC ABORT {

  CALL CPG_GP_NHQE(YDGEO, YDCPG_BNDS, YDCPG_OPTS, YDVARS, YDCPG_DYN0, YDCPG_DYN9, &
  & YDMODEL, Z_OROGLL_T0, Z_OROGMM_T0, Z_OROGLM_T0, Z_GDW_T0, Z_GWHT_T0, YDCPG_TND)

!$ACDC }

ELSEIF (YDDYNA%LNHEE) THEN

!$ACDC ABORT {

  CALL CPG_GP_NHEE(YDGEO, YDCPG_BNDS, YDCPG_OPTS, YDVARS, YDCPG_DYN0, YDCPG_DYN9, &
  & YDMODEL, YDHGRAD, Z_OROGLL_T0, Z_OROGMM_T0, Z_OROGLM_T0, Z_GDW_T0, Z_GWHT_T0, YDCPG_TND)

!$ACDC }

ELSEIF (YDDYNA%LNHHY) THEN

!$ACDC ABORT {

  ! * NHHY Blended model:
  CALL CPG_GP_NHHY(YDGEO, YDCPG_BNDS, YDCPG_OPTS, YDVARS, YDCPG_DYN0, YDCPG_DYN9, &
  & YDMODEL, Z_OROGLL_T0, Z_OROGMM_T0, Z_OROGLM_T0,Z_GDW_T0, Z_GWHT_T0, YDCPG_TND)

!$ACDC }

ELSEIF (YDDYNA%LSACC) THEN

!$ACDC ABORT {

  CALL CPG_GP_SACC(YDGEO, YDCPG_BNDS, YDCPG_OPTS, YDVARS, YDCPG_DYN0, YDCPG_DYN9, YDMODEL, &
   & YDPGTERM%PHI0H, YDPGTERM%PHI0FL, YDPGTERM%PHI0FM, Z_GWHT_T0, YDPGTERM%RT0L, YDPGTERM%RT0M, YDCPG_TND)

!$ACDC }

ELSE

  ! * Hydrostatic model:
  CALL CPG_GP_HYD(YDGEO, YDCPG_BNDS, YDCPG_OPTS, YDVARS, YDCPG_DYN0, YDCPG_DYN9, YDMODEL, &
  & Z_OROGLL_T0, Z_OROGMM_T0, Z_OROGLM_T0, Z_GDW_T0, Z_GWHT_T0, YDPGTERM, YDCPG_TND)

ENDIF

!     ------------------------------------------------------------------

!*       4.    TIME DIMENSION.
!              ---------------

!$ACDC PARALLEL, TARGET=OpenMP/OpenMPSingleColumn/OpenACCSingleColumn, NAME=GPINISLB_PART1_EXPL {

CALL GPINISLB_PART1_EXPL (YDGEO, YGFL, YDDYN, YDDYNA, KST, KEND, YDCPG_OPTS%ZTE, YDVARS%U%T9, YDVARS%V%T9,&
& YDVARS%T%T9, YDVARS%SPD%T9, YDVARS%SVD%T9, YDCPG_DYN9%NHX, YDVARS%SP%T9, YDVARS%U%T1, YDVARS%V%T1,           &
& YDVARS%T%T1, YDVARS%SPD%T1, YDVARS%SVD%T1, YDVARS%NHX%T1, YDVARS%SP%T1, YDCPG_MISC%QICE, YDCPG_MISC%QLI,     &
& YDCPG_MISC%QRAIN, YDCPG_MISC%QSNOW, YDCPG_MISC%QGRAUPEL, PL0=YDVARS%L%T0, PL9=YDVARS%L%T9, PI0=YDVARS%I%T0,  &
& PI9=YDVARS%I%T9,  PR0=YDVARS%R%T0, PR9=YDVARS%R%T9, PS0=YDVARS%S%T0, PS9=YDVARS%S%T9, PG0=YDVARS%G%T0, PG9=YDVARS%G%T9) 

!$ACDC }

CALL GPINISLB_PART2_EXPL (YDDYN, YDDYNA, YDCPG_BNDS, YDCPG_OPTS, YDVARS)

!$ACDC PARALLEL, TARGET=OpenMP/OpenMPSingleColumn/OpenACCSingleColumn, NAME=GPINISLB_PART3_EXPL {

CALL GPINISLB_PART3_EXPL (YDGEO, YDDYNA, KST, KEND, YDCPG_DYN0%CTY%VVEL (:, 1:), YDCPG_DYN0%PREF, &
& YDCPG_SL2%VVEL (:, :),  YDCPG_SL2%GWF (:, :), YDCPG_SL2%GDW (:, :), YDCPG_SL2%GWS (:, :),            &
& YDCPG_DYN0%GWFT, Z_GDW_T0, Z_GWHT_T0(:, NFLEVG))

!$ACDC }

IF (NCURRENT_ITER == 0) THEN
  IF (YDCPG_OPTS%LDIAB.OR.LSIMPH) THEN

!$ACDC PARALLEL, TARGET=UpdateView/OpenMPMethod/OpenACCMethod, NAME=SET1TO9 {

    CALL YDMF_PHYS_SURF%SET1TO9 ()

!$ACDC }

  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       5.    TENDENCIES FOR 1D MODEL.
!              ------------------------

! Add large scale forcing for SCUM (Single Column Unified Model)
! - incrementation of PATND for GMV variables.
! - fills ZATND_Q for humidity.

IF (YDCPG_OPTS%LSFORC) THEN

!$ACDC ABORT {

  IF (NCURRENT_ITER > 0 .AND. YDMODEL%YRML_DYN%YRDYNA%LPC_FULL) THEN
    ! this call to CP_FORCING has not been well checked for the corrector step,
    !  but the corrector step cannot work for GFL variables.
    CALL ABOR1('CPG_GP: part 5')
  ENDIF

  IF (YQ%MP /= YQ%MP1) THEN
    CALL ABOR1('CPG_GP: CP_FORCING NEEDS DOUBLE CHECK ON Q POINTER. REK')
  ENDIF
  CALL CP_FORCING(YDGEO, YDMODEL, YDCPG_OPTS, YDCPG_BNDS, YDCPG_DYN0, YDCPG_TND, YDVARS, YDDDH)

!$ACDC }

ENDIF


END ASSOCIATE
END ASSOCIATE
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('CPG_GP', 1, ZHOOK_HANDLE)

END SUBROUTINE CPG_GP
