! (C) Copyright 1989- Meteo-France.

!OCL  NOEVAL
SUBROUTINE CPDYDDH(YDCST, YDVAB, YDCVER, YDCPG_OPTS, YDCPG_BNDS, YDML_GCONF, YDDPHY, YDML_DIAG, YDPHY,        &
& YDDYNA, POMEGA, PFPLCL, PFPLCN, PFPLCG, PFPLSL, PFPLSN, PFPLSG, PQVS, PTSFC, PRH, PNEB, &
& PQL, PQI, PQR, PQS, PQG, PEXT, PCOVPTOT, YDCPG_DYN0, YDVARS, YDCPG_TNDSI_DDH, YDCPG_TNDHD_DDH,      &
& YDCPG_TND, PUZ, PVM, PDHCV, PENTRA, PENTRV, YDDDH)
!---------------------------------------------------------------------------
!**** *CPDYDDH*  - CALCUL DES VARIABLES ET FLUX/TENDANCES DYNAMIQUES
!                  DIAGNOSTICS PAR DOMAINES HORIZONTAUX (DDH)

!                  COMPUTATION OF VARIABLES AND FLUX/DYNAMICAL TENDENCIES
!                  HORIZONTAL DOMAINS DIAGNOSTICS ("DDH" PACKAGE)
!---------------------------------------------------------------------------
!     BUT/ PURPOSE:
!     -------------

!     Fait les calculs dynamiques pour   |  Does dynamical calculations for
!     les diagnostics "DDH".             |  the DDH package.
!     Principalement, fait le calcul     |  Does principally the computation
!     des variables DDH atmospheriques   |  of DDH atmospheric variables at
!     a l'instant courant.               |  the current instant.

!     Pour une variable X, on part de    |  For a variable X, one starts from
!     la forme flux de l'equation        |  the flux form of its temporal
!     d'evolution temporelle de X, qui   |  evolution equation, which evaluates
!     consiste a evaluer le membre de    |  the RHS of the equation of
!     droite de l'equation de            |
!      " (1/g) d ( (d prehyd / d eta) X) / dt ".

!     Ce membre de droite fait           |  This RHS involves not only some
!     intervenir, outre des              |  physical contributions (not
!     contributions physiques (pas       |  computed here but in CPPHDDH),
!     traitees ici mais dans CPPHDDH),   |  but also the following dynamical
!     les contributions dynamiques       |  contributions:
!     suivantes:                         |
!     - les divergences des flux         |  - horizontal fluxes divergences.
!       horizontaux.                     |
!     - les divergences des flux         |  - vertical fluxes divergences
!       verticaux (ce qui est stocke ici |    (what is stored are actually
!       ce sont les flux verticaux).     |    vertical fluxes).
!     - les tendances adiabatiques       |  - adiabatic Lagrangian tendencies
!       lagrangiennes "DX/Dt"            |    "DX/Dt".
!     - les termes lies a "delta m=1"    |  - "delta m=1" additional terms
!       (la vitesse verticale "EVEL" est |    (vertical velocity "EVEL"
!       supposee avoir ete modifiee par  |    is assumed to have been
!       la routine CPMVPPS).             |    modified in routine CPMVVPS).
!     Il faut remarquer que ces          |  It has to be noticed that these
!     diagnostics sont pleinement        |  diagnostics are fully consistent
!     coherents avec une formulation     |  with an Eulerian discretisation
!     eulerienne des equations avec      |  of equations with an explicit
!     traitement explicite pour le terme |  treatment of Coriolis term.
!     de Coriolis. Les divergences de    |  Flux divergences related to
!     flux liees a la diffusion          |  horizontal diffusion and semi-
!     horizontale et a la correction de  |  implicit scheme corrections are
!     semi-implicite ne sont pas         |  not available here.
!     disponibles ici.                   |

!     Les variables X traitees ici:      |  Variables diagnosed are:
!      * X = 1 (cf. eq de continuite)    |  * X = 1 (cf. continuity eqn)
!      * X = q                           |  * X = q
!      * X = vec(V), traitee dans un     |  * X = vec(V), in a local repere
!        repere local lie aux lat-lon    |    defined by the true geographical
!        geographiques.                  |    lat-lon coordinates.
!      * X = 0.5*vec(V)*vec(V)           |  * X = 0.5*vec(V)*vec(V)
!        (energie cinetique)             |    (kinetic energy)
!      * X = cp*T                        |  * X = cp*T
!      * X = cp*T +gz +0.5*vec(V)*vec(V) |  * X = cp*T +gz +0.5*vec(V)*vec(V)
!        (enthalpie)                     |    (enthalpy)
!      * X = ql (eau liquide)            |  * X = ql (liquid water)
!      * X = qi (glace)                  |  * X = qi (ice)
!      * X = MT (moment cinetique)       |  * X = MT (kinetic momentum)
!               MT = vec(r) wedge ( vec(Omega) wedge vec(r) + vec(V) )
!        traitee dans un repere fixe     |    in a fixed equatorial repere.
!        equatorial.                     |
!        (vec(r) = r vec(k))             |    (vec(r) = r vec(k))
!      * X = S (entropie)                |  * X = S (entropy)
!     Les tendances lagrangiennes        |  Lagrangian adiabatic tendencies
!     adiabatiques "(DX/Dt)_adiab"       |  "(DX/Dt)_adiab" are assumed to be
!     sont supposees etre nulles pour    |  zero for the following variables:
!     les variables suivantes:           |
!      * X = 1 (cf. eq de continuite)    |  * X = 1 (cf. continuity eqn)
!      * X = q                           |  * X = q
!      * X = cp*T +gz +0.5*vec(V)*vec(V) |  * X = cp*T +gz +0.5*vec(V)*vec(V)
!        (enthalpie)                     |    (enthalpy)
!      * X = ql (eau liquide)            |  * X = ql (liquid water)
!      * X = qi (glace)                  |  * X = qi (ice)
!      * X = qr (pluie)                  |  * X = qr (rain)
!      * X = qs (neige)                  |  * X = qs (snow)
!      * X = qg (gresil)                 |  * X = qg (graupel)
!      * X = S (entropie)                |  * X = S (entropy)
!     Pour l'energie cinetique,          |  For kinetic energy,
!     "(D (0.5*vec(V)*vec(V))/Dt)_adiab" |  "(D (0.5*vec(V)*vec(V))/Dt)_adiab"
!     est calcule par:                   |  is computed as:
!     "vec(V)*(D vec(V))/Dt)_adiab"      |  "vec(V)*(D vec(V))/Dt)_adiab"
!     Pour l'equation du vent et de      |  For wind and kinetic energy
!     l'energie cinetique la friction    |  equations, Rayleigh friction is
!     de Rayleigh est ici ignoree.       |  omitted here.

!     Surveiller le positionnement des   |  Check fields positions with the
!     champs au moyen de l'indicateur    |  index integer "IDHCV".
!     "IDHCV".

!     Remarques supplementaires:         |  Additional remarks:

!     Le codage des termes sous          |  Code for terms under "delta m=1"
!     "delta m=1" semble douteux, le RHS |  seem suspicious, the RHS of
!     de l'equation de membre de gauche  |  equation, the LHS of which is
!             " (1/g) d ( (d prehyd / d eta) X) / dt ".
!     fait apparaitre "- X d Fp / d eta".|  yields the term "- X d Fp / d eta".
!     La forme discretisee devrait donc  |  Its discretised form then sould
!     faire apparaitre 0 si NDPSFI=0 et  |  yield "0" if NDPSFI=0 and
!     "-X[l] (Fp[lbar]-Fp[lbar-1])"      |  "-X[l] (Fp[lbar]-Fp[lbar-1])"
!     si NDPSFI=1.                       |  if NDPSFI=1.
!     De plus ce code ne semble pas      |  Furthermore this code does not seem
!     convenablement remis a jour vis    |  to have been properly updated
!     a vis des modifications            |  relatively to the modifications
!     de la formulation "delta m=1"      |  of the "delta m=1" formulation
!     introduites dans cy29t3.           |  introduced in cy29t3.

!     Modele non hydrostatique:          |  Non hydrostatic model:
!     le code a ete mis a jour pour les  |  the code has been updated for
!     variables presentes dans un modele |  the variables present in a
!     hydrostatique, mais les            |  hydrostatic model, but diagnostics
!     diagnostics pour les variables     |  relative to pressure departure
!     liees a "pre-prehyd" et la         |  and vertical divergence variables
!     divergence verticale n'ont pas ete |  have not yet been introduced.
!     encore introduits.                 |

!     Notations:                         |  Notations:
!     * prehyd: pression hydrostatique.  |  * prehyd: hydrostatic pressure.
!     * prehyds: pression hydrostatique  |  * prehyds: surface hydrostatic
!       de surface.                      |    pressure.
!     * pre: pression totale.            |  * pre: total pressure.
!     * grad: operateur gradient         |  * grad: is the
!       horizontal                       |    "horizontal gradient" operator:
!                  (grad X = vnabla X = M vnabla' X).
!     * (theta,lambda) sont les          |  * (theta,lambda) are the
!       coordonnees geographiques        |    geographical lat-lon coordinates
!       lat-lon du point.                |    of the grid-point.

!     ARGUMENTS D ENTREE / INPUT
!     --------------------------

!      KPROMA         : horizontal dimension.
!      KPROMNH        : horizontal dimension for arrays used only in NH model.
!      KSTART         : start of work.
!      KPROF          : working length.
!      KFLEV          : number of levels.

!      YDGSGEOM       : structure for geographical sphere horizontal geometry.
!      YDCSGEOM       : structure for computational sphere horizontal geometry.
!      PXYB           : contains pressure depth, "delta", "alpha".
!      PRCP           : contains "cp", "R" and "Kap=R/Cp".
!      PAPHI          : geopotential height "gz" at half levels.
!      PAPHIF         : geopotential height "gz" at full levels.
!      PAPHIFL        : zonal component of " grad (gz) " at full levels.
!      PAPHIFM        : meridian component of " grad (gz) " at full levels.
!      PKENE          : kinetic energy at full levels.
!      PRTL, PRTM     : components of "grad RT" at full levels.
!      PORL, PORM     : components of "grad Phi_s". 
!      PSPL, PSPM     : components of "grad prehyds" of surface hydrostatic pressure.
!      PAPRS          : hydrostatic pressure at half levels.
!      PAPRSF         : hydrostatic pressure at full levels.
!      PNHPREF        : "pre" at full levels (time t).
!      PNHPREH        : "pre" at half levels (time t).
!      PQCHAL         : zonal comp grad(log(pre/prehyd)).
!      PQCHAM         : merid comp grad(log(pre/prehyd)).
!      PCTY           : contains vertical velocities, vertical integral of divergence.
!      POMEGA         : "omega" at full levels, including the "lrubc" and "delta m=1" effects.
!      PFPLCL         : convective liquid rainfall flux, at half levels.
!      PFPLCN         : convective snow rainfall flux, at half levels.
!      PFPLCG         : convective graupel rainfall flux, at half levels.
!      PFPLSL         : stratiform liquid rainfall flux, at half levels.
!      PFPLSN         : stratiform snow rainfall flux, at half levels.
!      PFPLSG         : stratiform graupel rainfall flux, at half levels.
!      PQVS           : surface vapour specific humidity "q[surf]".
!      PTSFC          : surface temperature "T[surf]".
!      PRH            : relative humidity "RH" at full levels.
!      PNEB           : cloud fraction "q_a" at full levels.
!      PQL            : liquid water "q_l" at full levels.
!      PQI            : ice water "q_i" at full levels.
!      PQR            : rain "q_r" at full levels.
!      PQS            : snow "q_s" at full levels.
!      PQG            : graupel "q_g" at full levels.
!      PEXT           : extra GFL at full levels.
!      PCOVPTOT       : precip fraction 
!      PGFL           : GFL variables (note that PQL to PEXT may differ from PGFL content).
!      PGMV           : GMV variables.
!      PGMVTNDSI      : tendencies of the semi-implicit scheme for the 
!                       horizontal wind components and for temperature
!      PGMVTNDHD      : tendencies of the horizontal diffusion scheme for the 
!                       horizontal wind components and for temperature
!      PGFLTNDHD      : tendencies of the horizontal diffusion scheme for the 
!                       specific humidity spectrally treated
!      PATND          : adiabatic Lagrangian tendencies.


!     SORTIES / OUTPUT
!     ----------------
!       PUZ, PVM      : horizontal wind components in a geographical local
!                       repere (i.e. the unit vector vec(j) is directed towards
!                       the true North pole).
!       PDHCV         : result array containing flux divergences and fluxes.
!                       Entering this routine this array is assumed to be
!                       pre-initialised with zeros.
!       PENTRA        : specific entropy of dry air "Sd", at full levels.
!       PENTRV        : specific entropy of water vapour "Sv", at full levels.

!     ORIGINAL
!     --------
!     91-03-04, Alain Joly.

!     MODIFICATIONS
!     -------------
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   17-09-2008   O. Riviere New data flux for diag. if LFLEXDIA=.TRUE.
!   K. Yessad (Dec 2008): remove dummy CDLOCK
!   K. Yessad (March 2009): correct false comments for LRWSDLG=T
!   O.Riviere (Sept 09) : add Hail for DDH under LFLEXDIA
!   Y. Seity (Jan 11) bf for AROME runs without hail
!   K. Yessad (Nov 2009): DT/Dt now pre-computed in CPG_GP.
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   K. Yessad (Nov 2011): various modifications.
!   M. Ahlgrimm  31-Oct-2011 add rain, snow and PEXTRA to DDH output
!   M. Ahlgrimm Apr 2014: Add lake variables and precip fraction to DDH output
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   K. Yessad (July 2014): Move some variables.
!   R. El Khatib 03-Sep-2014 vectorizations
!   Y. Seity 25-Sep-2014 Bf if LAROME (missing fields)
!   Y. Seity 11-Oct-2016 Bf if LAROME (VNT already written under apl_arome)
!   K. Yessad (Feb 2018): remove deep-layer formulations.
!   M. Hrastinski Sep-2019: TKE and TTE terms for ALARO DDH (tendencies,
!                           horiz. and vert. fluxes, upper and bottom BC)
!   D. Nemec (July 2021): Add graupel (variables: PQG, PFPLSG and PFPLCG)
!     ------------------------------------------------------------------

USE CPG_OPTS_TYPE_MOD     , ONLY : CPG_OPTS_TYPE, CPG_BNDS_TYPE
USE MODEL_DIAGNOSTICS_MOD , ONLY : MODEL_DIAGNOSTICS_TYPE
USE MODEL_GENERAL_CONF_MOD, ONLY : MODEL_GENERAL_CONF_TYPE
USE YOMPHY                , ONLY : JPHYARO, TPHY
USE YOMVERT               , ONLY : TVAB
USE YOMDYNA               , ONLY : TDYNA
USE PARKIND1              , ONLY : JPIM, JPRB
USE YOMHOOK               , ONLY : DR_HOOK, JPHOOK, LHOOK
USE YOMCST                , ONLY : TCST
USE YOMLUN                , ONLY : NULOUT
USE YOMCT0                , ONLY : NUNDEFLD
USE YOMCVER               , ONLY : TCVER
USE YOMDPHY               , ONLY : TDPHY
USE DDH_MIX               , ONLY : ADD_FIELD_3D, NEW_ADD_FIELD_3D, TYP_DDH
USE CPG_TYPE_MOD          , ONLY : CPG_DYN_TYPE, CPG_TND_TYPE
USE CPG_DDH_TND_TYPE_MOD  , ONLY : CPG_TNDHD_DDH_TYPE, CPG_TNDSI_DDH_TYPE
USE FIELD_VARIABLES_MOD   , ONLY : FIELD_VARIABLES

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TCST)                    ,INTENT(IN)     :: YDCST
TYPE(TVAB)                    ,INTENT(IN)     :: YDVAB
TYPE(TCVER)                   ,INTENT(IN)     :: YDCVER
TYPE(CPG_OPTS_TYPE)           ,INTENT(IN)     :: YDCPG_OPTS
TYPE(CPG_BNDS_TYPE)           ,INTENT(IN)     :: YDCPG_BNDS
TYPE(MODEL_GENERAL_CONF_TYPE) ,INTENT(IN)     :: YDML_GCONF
TYPE(TDPHY)                   ,INTENT(IN)     :: YDDPHY
TYPE(MODEL_DIAGNOSTICS_TYPE)  ,INTENT(IN)     :: YDML_DIAG
TYPE(TPHY)                    ,INTENT(IN)     :: YDPHY
TYPE(TDYNA)                   ,INTENT(IN)     :: YDDYNA
REAL(KIND=JPRB)               ,INTENT(IN)     :: POMEGA(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB)               ,INTENT(IN)     :: PFPLCL(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB)               ,INTENT(IN)     :: PFPLCN(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB)               ,INTENT(IN)     :: PFPLCG(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB)               ,INTENT(IN)     :: PFPLSL(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB)               ,INTENT(IN)     :: PFPLSN(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB)               ,INTENT(IN)     :: PFPLSG(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB)               ,INTENT(IN)     :: PQVS(YDCPG_OPTS%KLON) 
REAL(KIND=JPRB)               ,INTENT(IN)     :: PTSFC(YDCPG_OPTS%KLON) 
REAL(KIND=JPRB)               ,INTENT(IN)     :: PRH(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB)               ,INTENT(IN)     :: PNEB(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB)               ,INTENT(IN)     :: PQL(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB)               ,INTENT(IN)     :: PQI(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB)               ,INTENT(IN)     :: PQR(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB)               ,INTENT(IN)     :: PQS(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB)               ,INTENT(IN)     :: PQG(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB)               ,INTENT(IN)     :: PEXT(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG,YDDPHY%NVEXTR)
REAL(KIND=JPRB)               ,INTENT(IN)     :: PCOVPTOT(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG,1) 
TYPE(CPG_DYN_TYPE)            ,INTENT(IN)     :: YDCPG_DYN0
TYPE(FIELD_VARIABLES)         ,INTENT(IN)     :: YDVARS
TYPE(CPG_TNDSI_DDH_TYPE)      ,INTENT(IN)     :: YDCPG_TNDSI_DDH
TYPE(CPG_TNDHD_DDH_TYPE)      ,INTENT(IN)     :: YDCPG_TNDHD_DDH
TYPE(CPG_TND_TYPE)            ,INTENT(IN)     :: YDCPG_TND
REAL(KIND=JPRB)               ,INTENT(INOUT)  :: PUZ(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB)               ,INTENT(INOUT)  :: PVM(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB)               ,INTENT(INOUT)  :: PDHCV(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG,YDML_DIAG%YRMDDH%NDHCVSU) 
REAL(KIND=JPRB)               ,INTENT(INOUT)  :: PENTRA(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB)               ,INTENT(INOUT)  :: PENTRV(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
TYPE(TYP_DDH)                 ,INTENT(INOUT)  :: YDDDH 
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZT_EVEL(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB) :: ZT_PSDIV(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB) :: ZT_DIVDP(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB) :: ZT_DELP(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG) 
REAL(KIND=JPRB) :: ZT_RDELP(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG) 

REAL(KIND=JPRB) :: ZCPT(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZGKEU(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG), ZGKEV(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZSLON(YDCPG_OPTS%KLON), ZCLON(YDCPG_OPTS%KLON)
REAL(KIND=JPRB) :: ZM1(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG), ZM2(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG), ZM3(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZRTZON(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG), ZRTMER(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZPHILZ(YDCPG_OPTS%KLON), ZPHILM(YDCPG_OPTS%KLON)
REAL(KIND=JPRB) :: ZFPSUM(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZFPTOT(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZDELLT(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZENTR(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZENTRL(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG), ZENTRS(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZDELPREV(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZRHSK(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZRHSME(YDCPG_OPTS%KLON)
REAL(KIND=JPRB) :: ZRHSU(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZRHSV(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZRHSZO(YDCPG_OPTS%KLON)
REAL(KIND=JPRB) :: ZEVELH(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZAPRSF(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZAPRS(YDCPG_OPTS%KLON,0:YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZQCHAL(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZQCHAM(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: Z_CP_TIMES_CONV(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG)
REAL(KIND=JPRB) :: ZTMPAF(YDCPG_OPTS%KLON,YDCPG_OPTS%KFLEVG) 

INTEGER(KIND=JPIM) :: IDHCV, JLEV, JROF, JEXT

REAL(KIND=JPRB) :: ZADPHI, ZADVLNT, ZADVP,&
 & ZADVQL, ZADVQI, ZADVQR, ZADVQS, ZADVQG, ZADVQV,&
 & ZADVT, ZCVMCD, &
 & ZDPREM, ZDPREZ, ZDPSFI, ZENTRA,&
 & ZENTRA0, ZENTRA00, ZENTRAS, ZENTRL0, ZENTRL00,&
 & ZENTRS0, ZENTRS00, ZENTRV, ZENTRV0, ZENTRV00,&
 & ZENTRVS, ZLTBOT, ZLTHL, ZLTTOP, ZORMER, ZORZON,&
 & ZPFIS2, ZPREV, ZPREVS, ZQTHRES,&
 & ZUSA, ZUS2RG, ZUSRG, ZADVTKE, ZADVTTE

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPDYDDH',0,ZHOOK_HANDLE)
ASSOCIATE(YG=>YDML_GCONF%YGFL%YG, YH=>YDML_GCONF%YGFL%YH, YI=>YDML_GCONF%YGFL%YI,    YL=>YDML_GCONF%YGFL%YL,         &
& YQ=>YDML_GCONF%YGFL%YQ, YR=>YDML_GCONF%YGFL%YR, YS=>YDML_GCONF%YGFL%YS,   YTKE=>YDML_GCONF%YGFL%YTKE,              &
& YTTE=>YDML_GCONF%YGFL%YTTE,   NFTHER=>YDML_GCONF%YRDIMF%NFTHER,   NVEXTR=>YDDPHY%NVEXTR, NVECOUT=>YDDPHY%NVECOUT,  &
& LFLEXDIA=>YDML_DIAG%YRLDDH%LFLEXDIA, LHDENT=>YDML_DIAG%YRLDDH%LHDENT, LHDHKS=>YDML_DIAG%YRLDDH%LHDHKS,             &
& LHDLIST=>YDML_DIAG%YRLDDH%LHDLIST, LHDMCI=>YDML_DIAG%YRLDDH%LHDMCI, LRHDDDH=>YDML_DIAG%YRLDDH%LRHDDDH,             &
& LRSIDDH=>YDML_DIAG%YRLDDH%LRSIDDH, LRSLDDH=>YDML_DIAG%YRLDDH%LRSLDDH, LDDH_OMP=>YDML_DIAG%YRLDDH%LDDH_OMP,         &
& NDHAHKD=>YDML_DIAG%YRMDDH%NDHAHKD,   NDHAMCD=>YDML_DIAG%YRMDDH%NDHAMCD, NDHAVD=>YDML_DIAG%YRMDDH%NDHAVD,           &
& NDHBHKD=>YDML_DIAG%YRMDDH%NDHBHKD,   NDHBMCD=>YDML_DIAG%YRMDDH%NDHBMCD, NDHVHK=>YDML_DIAG%YRMDDH%NDHVHK,           &
& NDHVMC=>YDML_DIAG%YRMDDH%NDHVMC, NDHVV=>YDML_DIAG%YRMDDH%NDHVV,   RSTATI=>YDML_GCONF%YRRIP%RSTATI,                 &
& LHDPAS=>YDML_DIAG%YRSDDH%LHDPAS, LHDQLN=>YDML_DIAG%YRSDDH%LHDQLN, NHDPASVA=>YDML_DIAG%YRSDDH%NHDPASVA,             &
& NHDQLNVA=>YDML_DIAG%YRSDDH%NHDQLNVA, L3MT=>YDPHY%L3MT, LSTRAPRO=>YDPHY%LSTRAPRO,   NDPSFI=>YDPHY%NDPSFI,           &
& NPHY=>YDPHY%NPHY, LPTKE=>YDPHY%LPTKE, LGRAPRO=>YDPHY%LGRAPRO,   LCOEFK_PTTE=>YDPHY%LCOEFK_PTTE)
!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.


!     ------------------------------------------------------------------
!*    0.- INITIALISATIONS DE SECURITE / SAFETY SET-UP.
!         AFIN DE CONTOURNER LE MESSAGE DE WARNING PRODUIT PAR
!         LE LOGICIEL DE CONTROLE DES INITIALISATIONS DE VARIABLES
!         EN CAS DE VARIABLES INITIALISEES A L'INTERIEUR DE
!         TESTS IF-ENDIF, ON PORTE UNE VALEUR QUELCONQUE
!         DANS LESDITES VARIABLES.

ZENTRA0=0.0_JPRB
ZENTRV0=0.0_JPRB
ZQTHRES=0.0_JPRB
IDHCV=0

ZT_EVEL(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,0:YDCPG_OPTS%KFLEVG)=YDCPG_DYN0%CTY%EVEL(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,0:YDCPG_OPTS%KFLEVG)
ZT_PSDIV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,0:YDCPG_OPTS%KFLEVG)=YDCPG_DYN0%CTY%PSDIV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,0:YDCPG_OPTS%KFLEVG)
ZT_DIVDP(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=YDCPG_DYN0%CTY%DIVDP(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)

ZT_DELP(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=YDCPG_DYN0%XYB%DELP(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
ZT_RDELP(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=YDCPG_DYN0%XYB%RDELP(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)

! * Calcul des epaisseurs de pression hydrostatique virtuelle sur les couches:
!   Computation of virtual hydrostatic pressure depths at full levels:
!   "Delta prehydv = Delta prehyd".

ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZT_DELP(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)

! * Variable intermediaire contenant / intermediate variable containing:
!    "(etapt d prehyd/d eta)_[lbar]".
IF (YDCVER%LVERTFE) THEN
  ! * Top and surface:
  ZEVELH(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,0)=0.0_JPRB     ! lrubc=t, ndpsfi=1 not yet coded
  ZEVELH(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,YDCPG_OPTS%KFLEVG)=0.0_JPRB ! lrubc=t, ndpsfi=1 not yet coded
  ! * half levels 1 to L-1:
  DO JLEV=1,YDCPG_OPTS%KFLEVG-1
    ZEVELH(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,JLEV)=&
     & 0.5_JPRB*(ZT_EVEL(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,JLEV)+ZT_EVEL(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,JLEV+1))  
  ENDDO
ELSE
  ZEVELH(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,0:YDCPG_OPTS%KFLEVG)=ZT_EVEL(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,0:YDCPG_OPTS%KFLEVG)
ENDIF

! * Total pressure or hydrostatic pressure according to LNHDYN:
IF (YDDYNA%LNHDYN) THEN
  ZAPRSF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=YDCPG_DYN0%NHPREF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
  ZAPRS(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,0:YDCPG_OPTS%KFLEVG)=YDCPG_DYN0%NHPREH(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,0:YDCPG_OPTS%KFLEVG)
  ZQCHAL(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=YDCPG_DYN0%QCHAL(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
  ZQCHAM(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=YDCPG_DYN0%QCHAM(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
ELSE
  ZAPRSF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=YDCPG_DYN0%PREF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
  ZAPRS(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,0:YDCPG_OPTS%KFLEVG)=YDCPG_DYN0%PRE(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,0:YDCPG_OPTS%KFLEVG)
  ZQCHAL(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=0.0_JPRB
  ZQCHAM(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=0.0_JPRB
ENDIF

! * "cp*(conversion term)" (in the RHS of cp*T equation):
DO JLEV=1,YDCPG_OPTS%KFLEVG
  DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
    Z_CP_TIMES_CONV(JROF,JLEV)=YDCPG_DYN0%RCP%CP(JROF,JLEV)*YDCPG_TND%TNDT(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------
!*    1.- CALCUL DES VARIABLES DYNAMIQUES / DYNAMICAL VARIABLES COMPUTATIONS.

ZUSA=1.0_JPRB/YDCST%RA
ZUSRG = 1.0_JPRB/YDCST%RG
ZCVMCD = YDCST%RCPV - YDCST%RCPD
ZDPSFI = REAL(NDPSFI,JPRB)

! * Calcul des composantes du vent geographique dans un repere local lie au
!   vrai pole nord.
!   Computation of geographical wind components in a local repere, the ordinate
!   of which is directed towards the true North pole.

IF ( LHDHKS .OR. LHDMCI .OR. LHDENT ) THEN
  DO JLEV = 1, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
      PUZ(JROF,JLEV) =YDVARS%GEOMETRY%GNORDM%P(JROF)*YDVARS%U%T0(JROF,JLEV)-YDVARS%GEOMETRY%GNORDL%P(JROF)*YDVARS%V%T0(JROF,JLEV)
      PVM(JROF,JLEV) =YDVARS%GEOMETRY%GNORDL%P(JROF)*YDVARS%U%T0(JROF,JLEV)+YDVARS%GEOMETRY%GNORDM%P(JROF)*YDVARS%V%T0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! * Calcul du gradient horizontal de l'energie cinetique.
!   Computation of the horizontal gradient of kinetic energy.

IF ( LHDHKS ) THEN
  IF ( YDDYNA%LSLAG ) THEN
    DO JLEV = 1, YDCPG_OPTS%KFLEVG
      DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
        ZGKEU(JROF,JLEV) = 0.0_JPRB
        ZGKEV(JROF,JLEV) = 0.0_JPRB
      ENDDO
    ENDDO
  ELSE
    DO JLEV = 1, YDCPG_OPTS%KFLEVG
      DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
        ZGKEU(JROF,JLEV) = - YDVARS%V%T0(JROF,JLEV)* YDVARS%VOR%T0(JROF,JLEV)&
         & + YDVARS%V%T0(JROF,JLEV)*YDVARS%V%DL(JROF,JLEV)&
         & + YDVARS%U%T0(JROF,JLEV)*YDVARS%U%DL(JROF,JLEV)&
         & - YDCPG_DYN0%KENE(JROF,JLEV)*YDVARS%GEOMETRY%RATATX%P(JROF)  
        ZGKEV(JROF,JLEV) = YDVARS%V%T0(JROF,JLEV)* YDVARS%DIV%T0(JROF,JLEV)&
         & - YDVARS%V%T0(JROF,JLEV)*YDVARS%U%DL(JROF,JLEV)&
         & + YDVARS%U%T0(JROF,JLEV)*YDVARS%V%DL(JROF,JLEV)&
         & + YDCPG_DYN0%KENE(JROF,JLEV)*YDVARS%GEOMETRY%RATATH%P(JROF)  
      ENDDO
    ENDDO
  ENDIF
ENDIF

! * Calcul de "cp T" sur les couches.
!   Computation of "cp T" at full levels.

IF ( LHDHKS ) THEN
  DO JLEV = 1, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
      ZCPT(JROF,JLEV) = YDCPG_DYN0%RCP%CP(JROF,JLEV)*YDVARS%T%T0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! * Calculs relatifs a l'entropie.
!    On calcule d'abord des entropies de reference (variables ZENTR..00
!    et ZENTR..0) puis on calcule:
!    - l'entropie de l'air sec (PENTRA).
!    - l'entropie de la vapeur d'eau (PENTRV).
!    - l'entropie de l'air humide (ZENTR).
!    - l'entropie de l'eau liquide (ZENTRL).
!    - l'entropie de la glace (ZENTRS).
!   Computations involving entropy.
!    One first computes some reference entropies ((variables ZENTR..00
!    and ZENTR..0), one then computes:
!    - dry air entropy (PENTRA).
!    - water vapour entropy (PENTRV).
!    - moist air entropy (ZENTR).
!    - liquid water entropy (ZENTRL).
!    - solid water entropy (ZENTRS).
!   Entropy = cp T + R log(pre), with "pre"=total pressure.

IF ( LHDENT ) THEN
  DO JLEV = 2, YDCPG_OPTS%KFLEVG-1
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
      ZDELLT(JROF,JLEV) = ( YDVARS%T%T0(JROF,JLEV+1)-YDVARS%T%T0(JROF,JLEV-1) ) /&
       & (2.0_JPRB*YDVARS%T%T0(JROF,JLEV))  
    ENDDO
  ENDDO
  DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
    ZDELLT(JROF,1) = - 0.5_JPRB + YDVARS%T%T0(JROF,2)/(2.0_JPRB*YDVARS%T%T0(JROF,1))
    ZDELLT(JROF,YDCPG_OPTS%KFLEVG) = - (0.5_JPRB*YDVARS%T%T0(JROF,YDCPG_OPTS%KFLEVG-1)-PTSFC(JROF)) /&
     & YDVARS%T%T0(JROF,YDCPG_OPTS%KFLEVG) - 0.5_JPRB  
  ENDDO
! * THE REFERENCE SPECIFIC ENTROPIES
  ZENTRA00 = 6775._JPRB
  ZENTRV00 = 10320._JPRB
  ZENTRL00 = 3517._JPRB
  ZENTRS00 = 2296._JPRB
  ZENTRA0 = -YDCST%RCPD*LOG(YDCST%RTT)+YDCST%RD*LOG(YDCST%RATM)+ZENTRA00
  ZENTRV0 = -YDCST%RCPV*LOG(YDCST%RTT)+YDCST%RV*LOG(YDCST%RATM)+ZENTRV00
  ZENTRL0 = -YDCST%RCW*LOG(YDCST%RTT)+ZENTRL00
  ZENTRS0 = -YDCST%RCS*LOG(YDCST%RTT)+ZENTRS00
! * THE THRESHOLD VALUE AVOIDING NEGATIVE HUMIDITY
  ZQTHRES = 1.E-12_JPRB
! * CALCULATION OF THE SPECIFIC ENTROPIES
  DO JLEV = 1, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
      ZPREV = MAX(ZQTHRES,YDVARS%Q%T0(JROF,JLEV))*YDCST%RV*ZAPRSF(JROF,JLEV)/YDCPG_DYN0%RCP%R(JROF,JLEV)
      ZENTRA = YDCST%RCPD*LOG(YDVARS%T%T0(JROF,JLEV))-&
       & YDCST%RD*LOG(ZAPRSF(JROF,JLEV)-ZPREV)+ZENTRA0  
      ZENTRV = YDCST%RCPV*LOG(YDVARS%T%T0(JROF,JLEV))-YDCST%RV*LOG(ZPREV)+ZENTRV0
      ZENTR(JROF,JLEV) = ZENTRA+(ZENTRV-ZENTRA)*YDVARS%Q%T0(JROF,JLEV)
      PENTRA(JROF,JLEV) = ZENTRA
      PENTRV(JROF,JLEV) = ZENTRV
    ENDDO
  ENDDO
  DO JLEV=1,YDCPG_OPTS%KFLEVG-1
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
      ZLTHL = LOG((YDVARS%T%T0(JROF,JLEV)+YDVARS%T%T0(JROF,JLEV))/2.0_JPRB)
      ZENTRL(JROF,JLEV) = YDCST%RCW*ZLTHL + ZENTRL0
      ZENTRS(JROF,JLEV) = YDCST%RCS*ZLTHL + ZENTRS0
    ENDDO
  ENDDO
  DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
    ZLTTOP = LOG(YDVARS%T%T0(JROF,1))
    ZLTBOT = LOG(PTSFC(JROF))
    ZENTRL(JROF,0) = YDCST%RCW*ZLTTOP + ZENTRL0
    ZENTRL(JROF,YDCPG_OPTS%KFLEVG) = YDCST%RCW*ZLTBOT + ZENTRL0
    ZENTRS(JROF,0) = YDCST%RCS*ZLTBOT + ZENTRS0
    ZENTRS(JROF,YDCPG_OPTS%KFLEVG) = YDCST%RCS*ZLTBOT + ZENTRS0
  ENDDO
! * TOTAL FLUX OF PRECIPITATIONS
  DO JLEV=0, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
      ZFPTOT(JROF,JLEV) = PFPLCL(JROF,JLEV) + PFPLCN(JROF,JLEV) + PFPLCG(JROF,JLEV) + &
       &                  PFPLSL(JROF,JLEV) + PFPLSN(JROF,JLEV) + PFPLSG(JROF,JLEV) 
    ENDDO
  ENDDO
ENDIF

! * Calcul des trois composantes M1, M2 et M3 du moment angulaire,
!   puis des composantes de "grad (RT)" dans un repere local lie au
!   vrai pole nord.
!   Computation of the three components M1, M2 et M3 of angular moment,
!   then computation of the components of "grad (RT)" in a local repere,
!   the ordinate of which is directed towards the true North pole.

IF ( LHDMCI ) THEN
  DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
    ZSLON(JROF) = SIN(YDVARS%GEOMETRY%GELAM%P(JROF)+YDCST%ROMEGA*(RSTATI-YDCPG_OPTS%NSSSSS))
    ZCLON(JROF) = COS(YDVARS%GEOMETRY%GELAM%P(JROF)+YDCST%ROMEGA*(RSTATI-YDCPG_OPTS%NSSSSS))
  ENDDO
  DO JLEV=1, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
      ZM1(JROF,JLEV) = YDCST%RA*( PVM(JROF,JLEV)*ZSLON(JROF)&
       & -(PUZ(JROF,JLEV)+YDCST%RA*YDCST%ROMEGA*YDVARS%GEOMETRY%GSQM2%P(JROF))*&
       & YDVARS%GEOMETRY%GEMU%P(JROF)*ZCLON(JROF) )  
      ZM2(JROF,JLEV) = YDCST%RA*( -PVM(JROF,JLEV)*ZCLON(JROF)&
       & -(PUZ(JROF,JLEV)+YDCST%RA*YDCST%ROMEGA*YDVARS%GEOMETRY%GSQM2%P(JROF))*&
       & YDVARS%GEOMETRY%GEMU%P(JROF)*ZSLON(JROF) )  
      ZM3(JROF,JLEV) = YDCST%RA*(PUZ(JROF,JLEV)&
       & +YDCST%RA*YDCST%ROMEGA*YDVARS%GEOMETRY%GSQM2%P(JROF))*YDVARS%GEOMETRY%GSQM2%P(JROF)  
      ZRTZON(JROF,JLEV) = YDVARS%GEOMETRY%GNORDM%P(JROF)*YDCPG_DYN0%RTL(JROF,JLEV) -&
       & YDVARS%GEOMETRY%GNORDL%P(JROF)*YDCPG_DYN0%RTM(JROF,JLEV)  
      ZRTMER(JROF,JLEV) = YDVARS%GEOMETRY%GNORDL%P(JROF)*YDCPG_DYN0%RTL(JROF,JLEV) +&
       & YDVARS%GEOMETRY%GNORDM%P(JROF)*YDCPG_DYN0%RTM(JROF,JLEV)  
    ENDDO
  ENDDO
ENDIF

! * Calcul de "(Delta prehyd) X" sur les couches, pour
!   X = 1; (-1/g); q; Ugeo; Vgeo; (U**2+V**2)/2; cp*T; g*z; RH; ql; qi; qa;
!   omega; M1; M2; M3; S.
!   Computation of "(Delta prehyd) X" at full levels,
!   for X = 1; (-1/g); q; Ugeo; Vgeo; (U**2+V**2)/2; cp*T; g*z; RH; ql; qi; qa;
!   omega; M1; M2; M3; S.

IF ( LHDHKS ) THEN
  IF(LFLEXDIA) THEN
    IF (LDDH_OMP) THEN
      CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZDELPREV,'VPP',YDDDH)
      ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
       & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDCPG_DYN0%PHIF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
      CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VEP',YDDDH)
      ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
       & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*PRH(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
      CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VHR',YDDDH)
      IF (YDCPG_OPTS%LAROME) THEN
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
        & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%Q%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
        CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VQV',YDDDH)
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
        & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*PUZ(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
        CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VUU',YDDDH)
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
        & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*PVM(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
        CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VVV',YDDDH)
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
        & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDCPG_DYN0%KENE(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
        CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VKK',YDDDH)
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
        & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*ZCPT(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
        CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VCT',YDDDH)
      ENDIF
    ELSE
     CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZDELPREV,'VPP','V','ARP',.TRUE.,.TRUE.)
     ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
      & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDCPG_DYN0%PHIF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
     CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VEP','V','ARP',.TRUE.,.TRUE.)
     ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
      & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*PRH(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
     CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VHR','V','ARP',.TRUE.,.TRUE.)
     IF (YDCPG_OPTS%LAROME) THEN
       ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
        & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%Q%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
       CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VQV','V','ARP',.TRUE.,.TRUE.)
       ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
        & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*PUZ(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
       CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VUU','V','ARP',.TRUE.,.TRUE.)
       ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
        & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*PVM(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
       CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VVV','V','ARP',.TRUE.,.TRUE.)
       ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
        & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDCPG_DYN0%KENE(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
       CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VKK','V','ARP',.TRUE.,.TRUE.)
       ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
        & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*ZCPT(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
       CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VCT','V','ARP',.TRUE.,.TRUE.)
     ENDIF
    ENDIF
  ELSE
    IDHCV=0
    DO JLEV = 1, YDCPG_OPTS%KFLEVG
      DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!       VPP
        PDHCV(JROF,JLEV,IDHCV+1) = ZDELPREV(JROF,JLEV)
!       VQV
        PDHCV(JROF,JLEV,IDHCV+2) = YDVARS%Q%T0(JROF,JLEV)*ZDELPREV(JROF,JLEV)
!       VUU
        PDHCV(JROF,JLEV,IDHCV+3) = PUZ(JROF,JLEV)*ZDELPREV(JROF,JLEV)
!       VVV
        PDHCV(JROF,JLEV,IDHCV+4) = PVM(JROF,JLEV)*ZDELPREV(JROF,JLEV)
!       VKK
        PDHCV(JROF,JLEV,IDHCV+5) = YDCPG_DYN0%KENE(JROF,JLEV)*ZDELPREV(JROF,JLEV)
!       VCT
        PDHCV(JROF,JLEV,IDHCV+6) = ZCPT(JROF,JLEV)*ZDELPREV(JROF,JLEV)
!       VEP
        PDHCV(JROF,JLEV,IDHCV+7) = YDCPG_DYN0%PHIF(JROF,JLEV)*ZDELPREV(JROF,JLEV)
!       VHR
        PDHCV(JROF,JLEV,IDHCV+8) = PRH(JROF,JLEV)*ZDELPREV(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
    
  SELECT CASE (NPHY)
    CASE(JPHYARO)
      IF (LFLEXDIA) THEN
        IF (LDDH_OMP) THEN
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
           & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*PQL(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VQL',YDDDH)
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
           & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*PQI(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VQI',YDDDH)
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
           & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%R%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VQR',YDDDH)
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
           & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%S%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VQS',YDDDH)
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
           & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%G%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VQG',YDDDH)
          IF (YH%MP /= NUNDEFLD ) THEN
            ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
            & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%H%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
            CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VQH',YDDDH)
          ENDIF
          !ZTMPAF(KSTART:KPROF,1:KFLEV)= &
          ! & ZDELPREV(KSTART:KPROF,1:KFLEV)*PNEB(KSTART:KPROF,1:KFLEV)
          !CALL NEW_ADD_FIELD_3D(ZTMPAF,'VNT',YDDDH)
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
           & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*POMEGA(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VOM',YDDDH)
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
           & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%TKE%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VKE',YDDDH)
        ELSE
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
           & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*PQL(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VQL','V','ARP',.TRUE.,.TRUE.)
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
           & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*PQI(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VQI','V','ARP',.TRUE.,.TRUE.)
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
           & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%R%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VQR','V','ARP',.TRUE.,.TRUE.)
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
           & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%S%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VQS','V','ARP',.TRUE.,.TRUE.)
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
           & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%G%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VQG','V','ARP',.TRUE.,.TRUE.)
          IF (YH%MP /= NUNDEFLD ) THEN
             ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
             & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%H%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
             CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VQH','V','ARP',.TRUE.,.TRUE.)
          ENDIF 
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
           & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*PNEB(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VNT','V','ARP',.TRUE.,.TRUE.)
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
           & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*POMEGA(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VOM','V','ARP',.TRUE.,.TRUE.)
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
          & ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%TKE%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VKE','V','ARP',.TRUE.,.TRUE.)
        ENDIF
      ELSE
         DO JLEV = 1, YDCPG_OPTS%KFLEVG
          DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!           VQL
            PDHCV(JROF,JLEV,IDHCV+9) = PQL(JROF,JLEV)*ZDELPREV(JROF,JLEV)
!           VQI 
            PDHCV(JROF,JLEV,IDHCV+10) = PQI(JROF,JLEV)*ZDELPREV(JROF,JLEV)
!           VQR
            PDHCV(JROF,JLEV,IDHCV+11) = YDVARS%R%T0(JROF,JLEV)*ZDELPREV(JROF,JLEV)
!           VQS
            PDHCV(JROF,JLEV,IDHCV+12) = YDVARS%S%T0(JROF,JLEV)*ZDELPREV(JROF,JLEV)
!           VQG
            PDHCV(JROF,JLEV,IDHCV+13) = YDVARS%G%T0(JROF,JLEV)*ZDELPREV(JROF,JLEV)
!           VNT
            PDHCV(JROF,JLEV,IDHCV+9+NHDQLNVA+NHDPASVA)&
             & =PNEB(JROF,JLEV)*ZDELPREV(JROF,JLEV)  
!           VOM
!            PDHCV(JROF,JLEV,IDHCV+10+NHDQLNVA+NHDPASVA)&
!             & =POMEGA(JROF,JLEV)*ZDELPREV(JROF,JLEV)  
            PDHCV(JROF,JLEV,IDHCV+10+NHDQLNVA+NHDPASVA)=0.0_JPRB
!           VTE
            PDHCV(JROF,JLEV,IDHCV+11+NHDQLNVA+NHDPASVA)&
             & = YDVARS%TKE%T0(JROF,JLEV)*ZDELPREV(JROF,JLEV)
          ENDDO
        ENDDO
      ENDIF
      
    CASE DEFAULT
      IF(LFLEXDIA) THEN
        IF(L3MT.OR.LSTRAPRO) THEN
          IF (LDDH_OMP) THEN
            !VQR
            ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
            &ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%R%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
            CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VQR',YDDDH)
            !VQS
            ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
            &ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%S%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
            CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VQS',YDDDH)
            !VQG
            ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
            &ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%G%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
            CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VQG',YDDDH)
          ELSE 
            !VQR
            ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
            &ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%R%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
            CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VQR','V','ARP',.TRUE.,.TRUE.)
            !VQS
            ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
            &ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%S%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
            CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VQS','V','ARP',.TRUE.,.TRUE.)
            !VQG
            ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
            &ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*YDVARS%G%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
            CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VQG','V','ARP',.TRUE.,.TRUE.)
          ENDIF  
        ENDIF
        IF (LDDH_OMP) THEN
          !VOM
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
          &ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*POMEGA(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'VOM',YDDDH)
        ELSE 
          !VOM
          ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=&
          &ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*POMEGA(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
          CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'VOM','V','ARP',.TRUE.,.TRUE.)
        ENDIF
      ELSE
      
        IF(LHDQLN) THEN
          DO JLEV = 1, YDCPG_OPTS%KFLEVG
            DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!             VQL
              PDHCV(JROF,JLEV,IDHCV+9)=PQL(JROF,JLEV)*ZDELPREV(JROF,JLEV)
!             VQI
              PDHCV(JROF,JLEV,IDHCV+10)=PQI(JROF,JLEV)*ZDELPREV(JROF,JLEV)
            ENDDO
          ENDDO
!         VQR, VQS and VQG
          IF ( L3MT.OR.LSTRAPRO )THEN
            DO JLEV = 1, YDCPG_OPTS%KFLEVG
              DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
                PDHCV(JROF,JLEV,IDHCV+11)=YDVARS%R%T0(JROF,JLEV)*ZDELPREV(JROF,JLEV)
                PDHCV(JROF,JLEV,IDHCV+12)=YDVARS%S%T0(JROF,JLEV)*ZDELPREV(JROF,JLEV)
                IF(LGRAPRO) THEN
                  PDHCV(JROF,JLEV,IDHCV+13)=YDVARS%G%T0(JROF,JLEV)*ZDELPREV(JROF,JLEV)
                ENDIF
              ENDDO
            ENDDO
          ELSE
            DO JLEV = 1, YDCPG_OPTS%KFLEVG
              DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
                PDHCV(JROF,JLEV,IDHCV+11)=PQR(JROF,JLEV)*ZDELPREV(JROF,JLEV)
                PDHCV(JROF,JLEV,IDHCV+12)=PQS(JROF,JLEV)*ZDELPREV(JROF,JLEV)
              ENDDO
            ENDDO
          ENDIF
        ENDIF
        IF ( LHDPAS ) THEN
!         VEXT
          IF(.NOT.(NUNDEFLD == 1 .AND. NVEXTR == 1))THEN
            DO JLEV = 1, YDCPG_OPTS%KFLEVG
              DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
                IF (NVECOUT > 0) THEN
                  ! First place in extra/passive variables reserved for precip fraction
                  PDHCV(JROF,JLEV,IDHCV+8+NHDQLNVA+1)=PCOVPTOT(JROF,JLEV,1)*ZDELPREV(JROF,JLEV)
                ENDIF
                IF(.NOT.(NUNDEFLD == 1 .AND. NVEXTR == 1))THEN
                  DO JEXT=1,NVEXTR
                    PDHCV(JROF,JLEV,IDHCV+8+NHDQLNVA+NVECOUT+JEXT)=PEXT(JROF,JLEV,JEXT)*ZDELPREV(JROF,JLEV)
                  ENDDO
                ELSE
                  ! For bounds-checking case when there are no real extra variables - DS
                  DO JEXT=1,NVEXTR
                    PDHCV(JROF,JLEV,IDHCV+8+NHDQLNVA+NVECOUT+JEXT)=0.0_JPRB
                  ENDDO
                ENDIF
              ENDDO
            ENDDO
          ENDIF
        ENDIF
        DO JLEV = 1, YDCPG_OPTS%KFLEVG
          DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!           VNT
            PDHCV(JROF,JLEV,IDHCV+9+NHDQLNVA+NHDPASVA)&
             & =PNEB(JROF,JLEV)*ZDELPREV(JROF,JLEV)  
!           VOM
            PDHCV(JROF,JLEV,IDHCV+10+NHDQLNVA+NHDPASVA)&
             & =POMEGA(JROF,JLEV)*ZDELPREV(JROF,JLEV)  
          ENDDO
        ENDDO

        IF (LPTKE) THEN
          DO JLEV=1,YDCPG_OPTS%KFLEVG
            DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
              ! TKE
              PDHCV(JROF,JLEV,IDHCV+10+NHDQLNVA+NHDPASVA+1)=YDVARS%TKE%T0(JROF,JLEV)*ZDELPREV(JROF,JLEV)
            ENDDO
          ENDDO

          IF (LCOEFK_PTTE) THEN
            DO JLEV=1,YDCPG_OPTS%KFLEVG
              DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
                ! TTE
                PDHCV(JROF,JLEV, IDHCV+10+NHDQLNVA+NHDPASVA+2) = YDVARS%TTE%T0(JROF,JLEV)*ZDELPREV(JROF,JLEV)
              ENDDO
            ENDDO
          ENDIF

        ENDIF

      ENDIF
  END SELECT
ENDIF

IF ( LHDMCI ) THEN
  IDHCV=NDHVHK
  DO JLEV=1, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!     VA1
      PDHCV(JROF,JLEV,IDHCV+1) = ZM1(JROF,JLEV)*ZDELPREV(JROF,JLEV)
!     VA2
      PDHCV(JROF,JLEV,IDHCV+2) = ZM2(JROF,JLEV)*ZDELPREV(JROF,JLEV)
!     VA3
      PDHCV(JROF,JLEV,IDHCV+3) = ZM3(JROF,JLEV)*ZDELPREV(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

IF ( LHDENT ) THEN
  IDHCV=NDHVHK+NDHVMC
  DO JLEV = 1, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!     VSS
      PDHCV(JROF,JLEV,IDHCV+1) = ZENTR(JROF,JLEV)*ZDELPREV(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------
!*    2.- CALCUL DES TENDANCES DYNAMIQUES / DYNAMICAL TENDENCIES COMPUTATIONS

! 2.1/
! * Calcul du flux total de precipitations "Fp" sur les intercouches
!   pour traiter le cas "delta m=1".
! * Computation of the total rainfall flux "Fp" at half levels
!   to treat the case "delta m=1".

IF(NDPSFI == 1)THEN
  DO JLEV = 0, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
      ZFPSUM(JROF,JLEV) =&
       & ( PFPLCL(JROF,JLEV) + PFPLCN(JROF,JLEV) + PFPLCG(JROF,JLEV)&
       & + PFPLSL(JROF,JLEV) + PFPLSN(JROF,JLEV) + PFPLSG(JROF,JLEV) )  
    ENDDO
  ENDDO
ELSE
  DO JLEV = 0, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
      ZFPSUM(JROF,JLEV) = 0.0_JPRB
    ENDDO
  ENDDO
ENDIF

! 2.3/
! * Calcul sur les couches de/ computation at full levels of:
!    " - (1/g) grad { vec(V) X (Delta prehyd) } "
!    for X = 1; q; Ugeo; Vgeo; (U**2+V**2)/2; cp*T; g*z; ql; qi; M1; M2; M3; S.
!   Calcul sur les couches de/ computation at full levels of:
!    " - (1/g) (Delta prehyd) (DX/Dt)_adiab "
!    for X = Ugeo; Vgeo; 0.5*(U**2+V**2); cp*T; M1; M2; M3.

! 2.3.1/
! -- Variables "X" autres que "M1", "M2", "M3" et "S".
!    Variables "X" other than "M1", "M2", "M3" and "S".

IF ( LHDHKS ) THEN
  IDHCV=NDHVV

! 2.3.1.1/
! RHS de l'equation du vent horizontal.
! RHS for horizontal wind equation.

  DO JLEV=1,YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
      ZRHSU(JROF,JLEV)=YDCPG_TND%TNDU(JROF,JLEV)
      ZRHSV(JROF,JLEV)=YDCPG_TND%TNDV(JROF,JLEV)
      ZRHSZO(JROF)=YDVARS%GEOMETRY%GNORDM%P(JROF)*ZRHSU(JROF,JLEV)-YDVARS%GEOMETRY%GNORDL%P(JROF)*ZRHSV(JROF,JLEV)
      ZRHSME(JROF)=YDVARS%GEOMETRY%GNORDL%P(JROF)*ZRHSU(JROF,JLEV)+YDVARS%GEOMETRY%GNORDM%P(JROF)*ZRHSV(JROF,JLEV)
      ZRHSU(JROF,JLEV)=ZRHSZO(JROF)
      ZRHSV(JROF,JLEV)=ZRHSME(JROF)
    ENDDO
  ENDDO

! 2.3.1.2/
! RHS de l'equation de l'energie cinetique.
! RHS for kinetic energy equation.

  DO JLEV=1,YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
      ZRHSK(JROF,JLEV)=YDVARS%U%T0(JROF,JLEV)*YDCPG_TND%TNDU(JROF,JLEV)&
       & +YDVARS%V%T0(JROF,JLEV)*YDCPG_TND%TNDV(JROF,JLEV)
    ENDDO
  ENDDO

! 2.3.1.3/
! Le calcul et stockage des divergences de flux.
! Computation and storage of flux divergences.

! 2.3.1.3.a/ "X"=1.

  DO JLEV = 1, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!     TPPDIVFLUHOR
      PDHCV(JROF,JLEV,IDHCV+1) = -ZUSRG*ZT_DIVDP(JROF,JLEV)
    ENDDO
  ENDDO

! 2.3.1.3.b/ "X"=q.

  DO JLEV = 1, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!     TQVDIVFLUHOR
      IF(YQ%LCDERS) THEN
        ZADVQV =  YDVARS%U%T0(JROF,JLEV)*YDVARS%Q%DL(JROF,JLEV)+YDVARS%V%T0(JROF,JLEV)*YDVARS%Q%DM(JROF,JLEV)
      ELSE
        ZADVQV = 0.0_JPRB
      ENDIF
      PDHCV(JROF,JLEV,IDHCV+2) = ZUSRG*(YDVARS%Q%T0(JROF,JLEV)*&
       & (-ZT_DIVDP(JROF,JLEV))-ZT_DELP(JROF,JLEV)*ZADVQV)  
    ENDDO
  ENDDO

! 2.3.1.3.c/ "X"=vec(V).

  DO JLEV = 1, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!     TUUDIVFLUHOR
      PDHCV(JROF,JLEV,IDHCV+3) = ZUSRG*(PUZ(JROF,JLEV)*&
       & (-ZT_DIVDP(JROF,JLEV))-ZT_DELP(JROF,JLEV)*&
       & (YDVARS%GEOMETRY%GNORDM%P(JROF)*ZGKEU(JROF,JLEV)-YDVARS%GEOMETRY%GNORDL%P(JROF)*ZGKEV(JROF,JLEV)))  
!     TVVDIVFLUHOR
      PDHCV(JROF,JLEV,IDHCV+4) = ZUSRG*(PVM(JROF,JLEV)*&
       & (-ZT_DIVDP(JROF,JLEV))-ZT_DELP(JROF,JLEV)*&
       & (YDVARS%GEOMETRY%GNORDL%P(JROF)*ZGKEU(JROF,JLEV)+YDVARS%GEOMETRY%GNORDM%P(JROF)*ZGKEV(JROF,JLEV)))  
!     TUUFFVGADPSG
      PDHCV(JROF,JLEV,IDHCV+5) = ZDELPREV(JROF,JLEV)*ZUSRG*ZRHSU(JROF,JLEV)
!     TUUFFVGADPSG
      PDHCV(JROF,JLEV,IDHCV+6) = ZDELPREV(JROF,JLEV)*ZUSRG*ZRHSV(JROF,JLEV)
    ENDDO
  ENDDO

! 2.3.1.3.d/ "X"= 0.5 (U**2+V**2).

  DO JLEV = 1, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!     TKKDIVFLUHOR
      PDHCV(JROF,JLEV,IDHCV+7) = ZUSRG*(YDCPG_DYN0%KENE(JROF,JLEV)*&
       & (-ZT_DIVDP(JROF,JLEV))-ZT_DELP(JROF,JLEV)*&
       & (ZGKEU(JROF,JLEV)*YDVARS%U%T0(JROF,JLEV)+ZGKEV(JROF,JLEV)*YDVARS%V%T0(JROF,JLEV)))  
!     TKKCONVERSI1
      PDHCV(JROF,JLEV,IDHCV+8) = ZDELPREV(JROF,JLEV)*ZUSRG*ZRHSK(JROF,JLEV)
    ENDDO
  ENDDO

! 2.3.1.3.e/ "X"= cp*T.

! TCTDIVFLUHOR
  IF(YQ%LCDERS) THEN
    DO JLEV = 1, YDCPG_OPTS%KFLEVG
      DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
        ZADVQV =  YDVARS%U%T0(JROF,JLEV)*YDVARS%Q%DL(JROF,JLEV)+YDVARS%V%T0(JROF,JLEV)*YDVARS%Q%DM(JROF,JLEV)
        ZADVT =  YDVARS%U%T0(JROF,JLEV)*YDVARS%T%DL(JROF,JLEV) +YDVARS%V%T0(JROF,JLEV)*YDVARS%T%DM(JROF,JLEV)
        PDHCV(JROF,JLEV,IDHCV+9) = ZUSRG*(ZCPT(JROF,JLEV)*&
         & (-ZT_DIVDP(JROF,JLEV))-ZT_DELP(JROF,JLEV)*&
         & (YDCPG_DYN0%RCP%CP(JROF,JLEV)*ZADVT+YDVARS%T%T0(JROF,JLEV)*ZCVMCD*ZADVQV))  
!       TCTCONVERSI2
        PDHCV(JROF,JLEV,IDHCV+10) = ZDELPREV(JROF,JLEV)*ZUSRG*&
         & Z_CP_TIMES_CONV(JROF,JLEV)  
      ENDDO
    ENDDO
  ELSE
    DO JLEV = 1, YDCPG_OPTS%KFLEVG
      DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
        ZADVQV = 0.0_JPRB
        ZADVT =  YDVARS%U%T0(JROF,JLEV)*YDVARS%T%DL(JROF,JLEV) +YDVARS%V%T0(JROF,JLEV)*YDVARS%T%DM(JROF,JLEV)
        PDHCV(JROF,JLEV,IDHCV+9) = ZUSRG*(ZCPT(JROF,JLEV)*&
         & (-ZT_DIVDP(JROF,JLEV))-ZT_DELP(JROF,JLEV)*&
         & (YDCPG_DYN0%RCP%CP(JROF,JLEV)*ZADVT+YDVARS%T%T0(JROF,JLEV)*ZCVMCD*ZADVQV))  
!       TCTCONVERSI2
        PDHCV(JROF,JLEV,IDHCV+10) = ZDELPREV(JROF,JLEV)*ZUSRG*&
         & Z_CP_TIMES_CONV(JROF,JLEV)  
      ENDDO
    ENDDO
  ENDIF
  IF(NDPSFI == 1) THEN
    ! K.Y.: this code does not seem to have been properly updated
    !       relatively to the modifications of the "delta m=1"
    !       formulation introduced in cy29t3.
    DO JLEV = 2, YDCPG_OPTS%KFLEVG-1
      DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!       TCTCONVERSI3 for layers 2 to L-1 if "ndpsfi=1".
        PDHCV(JROF,JLEV,IDHCV+11) =&
         & 0.5_JPRB*(ZFPSUM(JROF,JLEV)+ZFPSUM(JROF,JLEV-1))&
         & *(YDCPG_DYN0%PHI(JROF,JLEV)-YDCPG_DYN0%PHI(JROF,JLEV-1)&
         & +0.5_JPRB*(YDCPG_DYN0%KENE(JROF,JLEV+1)-YDCPG_DYN0%KENE(JROF,JLEV-1)))  
      ENDDO
    ENDDO
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!     TCTCONVERSI3 for layer l=1 if "ndpsfi=1".
      PDHCV(JROF,1,IDHCV+11) =0.5_JPRB*ZFPSUM(JROF,1)&
       & *(YDCPG_DYN0%PHI(JROF,1)-YDCPG_DYN0%PHI(JROF,0)&
       & +YDCPG_DYN0%KENE(JROF,2)-YDCPG_DYN0%KENE(JROF,1))  
!     TCTCONVERSI3 for layer l=L if "ndpsfi=1".
      PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+11) =&
       & 0.5_JPRB*(ZFPSUM(JROF,YDCPG_OPTS%KFLEVG)+ZFPSUM(JROF,YDCPG_OPTS%KFLEVG-1))&
       & *(YDCPG_DYN0%PHI(JROF,YDCPG_OPTS%KFLEVG)-YDCPG_DYN0%PHI(JROF,YDCPG_OPTS%KFLEVG-1)&
       & -2.0_JPRB*YDCPG_DYN0%KENE(JROF,YDCPG_OPTS%KFLEVG))  
    ENDDO
  ELSE
    DO JLEV = 1, YDCPG_OPTS%KFLEVG
      DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!       TCTCONVERSI3 if "ndpsfi=0".
        PDHCV(JROF,JLEV,IDHCV+11) = 0.0_JPRB
      ENDDO
    ENDDO
  ENDIF

! 2.3.1.3.f/ "X"= gz.

  DO JLEV = 1, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!     TEPDIVFLUHOR
!     On suppose que c'est "cp*T + gz + 0.5*(U**2+V**2)" qui est la
!     quantite energetique conservee, donc on a besoin de calculer la
!     divergence des flux horizontaux et le gradient horizontal de "gz".
!     One assumes that the energetic quantity which is conserved is
!     "cp*T + gz + 0.5*(U**2+V**2)", so one has to compute the
!     horizontal flux divergence and the horizontal gradient of "gz".
      ZADPHI=YDVARS%U%T0(JROF,JLEV)*YDCPG_DYN0%PHIFL(JROF,JLEV)+YDVARS%V%T0(JROF,JLEV)*YDCPG_DYN0%PHIFM(JROF,JLEV)
      PDHCV(JROF,JLEV,IDHCV+12) = ZUSRG*(YDCPG_DYN0%PHIF(JROF,JLEV)*&
       & (-ZT_DIVDP(JROF,JLEV))-ZT_DELP(JROF,JLEV)*ZADPHI)  
    ENDDO
  ENDDO

! 2.3.1.3.g/ "X"= 1 (addendum).

  IF (LFLEXDIA) THEN
    ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*ZUSRG
    IF (LDDH_OMP) THEN
      CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'PPP',YDDDH,CDTYPE='T')
    ELSE
      CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'PPP','T','ARP',.TRUE.,.TRUE.)
    ENDIF
  ELSE
    DO JLEV = 1, YDCPG_OPTS%KFLEVG
      DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!       PPP
        PDHCV(JROF,JLEV,IDHCV+13) = ZDELPREV(JROF,JLEV)*ZUSRG
      ENDDO
    ENDDO
  ENDIF


! 2.3.1.3.h/ "X"= ql.

  IF(LHDQLN) THEN
    DO JLEV = 1, YDCPG_OPTS%KFLEVG
      DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!       TQLDIVFLUHOR
        IF(YL%LCDERS) THEN
          ZADVQL =  YDVARS%U%T0(JROF,JLEV)*YDVARS%L%DL(JROF,JLEV)+&
           & YDVARS%V%T0(JROF,JLEV)*YDVARS%L%DM(JROF,JLEV)
        ELSE
          ZADVQL=0.0_JPRB
        ENDIF
        PDHCV(JROF,JLEV,IDHCV+14) = ZUSRG*(PQL(JROF,JLEV)*&
         & (-ZT_DIVDP(JROF,JLEV))-ZT_DELP(JROF,JLEV)*ZADVQL)  
      ENDDO
    ENDDO
  ENDIF

! 2.3.1.3.i/ "X"= qi.

  IF(LHDQLN) THEN
    DO JLEV = 1, YDCPG_OPTS%KFLEVG
      DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!       TQIDIVFLUHOR
        IF(YI%LCDERS) THEN
          ZADVQI =  YDVARS%U%T0(JROF,JLEV)*YDVARS%I%DL(JROF,JLEV)+&
           & YDVARS%V%T0(JROF,JLEV)*YDVARS%I%DM(JROF,JLEV)
        ELSE
          ZADVQI=0.0_JPRB
        ENDIF
        PDHCV(JROF,JLEV,IDHCV+15) = ZUSRG*(PQI(JROF,JLEV)*&
         & (-ZT_DIVDP(JROF,JLEV))-ZT_DELP(JROF,JLEV)*ZADVQI)  
      ENDDO
    ENDDO
  ENDIF

! 2.3.1.3.j/ "X"= qr.

  IF(LHDQLN) THEN
!   TQRDIVFLUHOR
    IF(YR%LCDERS) THEN
      DO JLEV = 1, YDCPG_OPTS%KFLEVG
        DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
          ZADVQR =  YDVARS%U%T0(JROF,JLEV)*YDVARS%R%DL(JROF,JLEV)+&
           & YDVARS%V%T0(JROF,JLEV)*YDVARS%R%DM(JROF,JLEV)
          PDHCV(JROF,JLEV,IDHCV+16) = ZUSRG*(PQR(JROF,JLEV)*&
           & (-ZT_DIVDP(JROF,JLEV))-ZT_DELP(JROF,JLEV)*ZADVQR)  
        ENDDO
      ENDDO
    ELSE
      DO JLEV = 1, YDCPG_OPTS%KFLEVG
        DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
          ZADVQR=0.0_JPRB
          PDHCV(JROF,JLEV,IDHCV+16) = ZUSRG*(PQR(JROF,JLEV)*&
           & (-ZT_DIVDP(JROF,JLEV))-ZT_DELP(JROF,JLEV)*ZADVQR)  
        ENDDO
      ENDDO
    ENDIF
  ENDIF

! 2.3.1.3.k/ "X"= qs.

  IF(LHDQLN) THEN
    ! TQSDIVFLUHOR
    IF(YS%LCDERS) THEN
      DO JLEV = 1, YDCPG_OPTS%KFLEVG
        DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
          ZADVQS =  YDVARS%U%T0(JROF,JLEV)*YDVARS%S%DL(JROF,JLEV)+&
           & YDVARS%V%T0(JROF,JLEV)*YDVARS%S%DM(JROF,JLEV)
          PDHCV(JROF,JLEV,IDHCV+17) = ZUSRG*(PQS(JROF,JLEV)*&
           & (-ZT_DIVDP(JROF,JLEV))-ZT_DELP(JROF,JLEV)*ZADVQS)  
        ENDDO
      ENDDO
    ELSE
      DO JLEV = 1, YDCPG_OPTS%KFLEVG
        DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
          ZADVQS=0.0_JPRB
          PDHCV(JROF,JLEV,IDHCV+17) = ZUSRG*(PQS(JROF,JLEV)*&
           & (-ZT_DIVDP(JROF,JLEV))-ZT_DELP(JROF,JLEV)*ZADVQS)  
        ENDDO
      ENDDO
    ENDIF
  ENDIF

! 2.3.1.3.l/ "X"= qg.

  IF(LHDQLN) THEN
!       TQGDIVFLUHOR
    IF(YG%LCDERS) THEN
      DO JLEV = 1, YDCPG_OPTS%KFLEVG
        DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
          ZADVQG =  YDVARS%U%T0(JROF,JLEV)*YDVARS%G%DL(JROF,JLEV)+&
           & YDVARS%V%T0(JROF,JLEV)*YDVARS%G%DM(JROF,JLEV)
          PDHCV(JROF,JLEV,IDHCV+18) = ZUSRG*(PQG(JROF,JLEV)*&
           & (-ZT_DIVDP(JROF,JLEV))-ZT_DELP(JROF,JLEV)*ZADVQG)  
        ENDDO
      ENDDO
    ELSE
      DO JLEV = 1, YDCPG_OPTS%KFLEVG
        DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
          ZADVQG=0.0_JPRB
          PDHCV(JROF,JLEV,IDHCV+18) = ZUSRG*(PQG(JROF,JLEV)*&
           & (-ZT_DIVDP(JROF,JLEV))-ZT_DELP(JROF,JLEV)*ZADVQG)  
        ENDDO
      ENDDO
    ENDIF
  ENDIF


  ! TKE + TTE 
  IF (LPTKE) THEN

!   2.3.1.3.m/ "X"=tke

    DO JLEV = 1, YDCPG_OPTS%KFLEVG
      DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!       TTKDIVFLUHOR
        IF(YTKE%LCDERS) THEN
          ZADVTKE =  YDVARS%U%T0(JROF,JLEV)*YDVARS%TKE%DL(JROF,JLEV)+&
           & YDVARS%V%T0(JROF,JLEV)*YDVARS%TKE%DM(JROF,JLEV)
        ELSE
          ZADVTKE=0.0_JPRB
        ENDIF
        PDHCV(JROF,JLEV,IDHCV+18) = ZUSRG*(-YDVARS%TKE%T0(JROF,JLEV)*&
         & ZT_DIVDP(JROF,JLEV)-ZT_DELP(JROF,JLEV)*ZADVTKE)
      ENDDO
    ENDDO

    IF (LCOEFK_PTTE) THEN 

!   2.3.1.3.n/ "X"=tte

      DO JLEV = 1, YDCPG_OPTS%KFLEVG
        DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!         TTTDIVFLUHOR
          IF(YTTE%LCDERS) THEN
            ZADVTTE =  YDVARS%U%T0(JROF,JLEV)*YDVARS%TTE%DL(JROF,JLEV)+&
             & YDVARS%V%T0(JROF,JLEV)*YDVARS%TTE%DM(JROF,JLEV)
          ELSE
            ZADVTTE=0.0_JPRB
          ENDIF
          PDHCV(JROF,JLEV,IDHCV+19) = ZUSRG*(-YDVARS%TTE%T0(JROF,JLEV)*&
           & ZT_DIVDP(JROF,JLEV)-ZT_DELP(JROF,JLEV)*ZADVTTE)
        ENDDO
      ENDDO

    ENDIF ! LCOEFK_PTTE

  ENDIF ! LPTKE

ENDIF

! 2.3.2/
! -- Variables "X" = "M1", "M2", "M3".

IF ( LHDMCI ) THEN

! * Code not updated for NH model.

  IDHCV=NDHVV+NDHAHKD
  DO JLEV = 1, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!     DIVERGENCE OF ANGULAR MOMENTUM
!       Only the term M div(v delta p) is computed, the remaining term
!       delta p v.grad M can be computed as soon as the gradient of velocity
!       is available.

!     grad deltaP ON THE REAL SPHERE
      ZDPREZ = YDVAB%VDELB(JLEV)*(YDVARS%GEOMETRY%GNORDM%P(JROF)*YDCPG_DYN0%PREL(JROF)-YDVARS%GEOMETRY%GNORDL%P(JROF)*YDCPG_DYN0%PREM(JROF))
      ZDPREM = YDVAB%VDELB(JLEV)*(YDVARS%GEOMETRY%GNORDL%P(JROF)*YDCPG_DYN0%PREL(JROF)+YDVARS%GEOMETRY%GNORDM%P(JROF)*YDCPG_DYN0%PREM(JROF))

      PDHCV(JROF,JLEV,IDHCV+1) = - ZUSRG * ZM1(JROF,JLEV)*&
       & (ZT_DIVDP(JROF,JLEV)+ZDPREZ*YDCST%RA*YDCST%ROMEGA*YDVARS%GEOMETRY%GSQM2%P(JROF))  
      PDHCV(JROF,JLEV,IDHCV+2) = - ZUSRG * ZM2(JROF,JLEV)*&
       & (ZT_DIVDP(JROF,JLEV)+ZDPREZ*YDCST%RA*YDCST%ROMEGA*YDVARS%GEOMETRY%GSQM2%P(JROF))  
      PDHCV(JROF,JLEV,IDHCV+3) = -ZUSRG * ZM3(JROF,JLEV)*&
       & (ZT_DIVDP(JROF,JLEV)+ZDPREZ*YDCST%RA*YDCST%ROMEGA*YDVARS%GEOMETRY%GSQM2%P(JROF))  
!     ANGULAR MOMENTUM TENDENCY DUE TO ADJUSTMENT
      PDHCV(JROF,JLEV,IDHCV+4) = ZUSRG * YDCST%RA * (&
       & - ZSLON(JROF)*(ZT_DELP(JROF,JLEV)*ZRTMER(JROF,JLEV)+&
       & YDCPG_DYN0%RCP%R(JROF,JLEV)*YDVARS%T%T0(JROF,JLEV)*ZDPREM)&
       & + ZCLON(JROF)*YDVARS%GEOMETRY%GEMU%P(JROF)*(ZT_DELP(JROF,JLEV)*ZRTZON(JROF,&
       & JLEV)+&
       & YDCPG_DYN0%RCP%R(JROF,JLEV)*YDVARS%T%T0(JROF,JLEV)*ZDPREZ) )  
      PDHCV(JROF,JLEV,IDHCV+5) = ZUSRG * YDCST%RA * (&
       & ZCLON(JROF)*(ZT_DELP(JROF,JLEV)*ZRTMER(JROF,JLEV)+&
       & YDCPG_DYN0%RCP%R(JROF,JLEV)*YDVARS%T%T0(JROF,JLEV)*ZDPREM)&
       & + ZSLON(JROF)*YDVARS%GEOMETRY%GEMU%P(JROF)*(ZT_DELP(JROF,JLEV)*ZRTZON(JROF,&
       & JLEV)+&
       & YDCPG_DYN0%RCP%R(JROF,JLEV)*YDVARS%T%T0(JROF,JLEV)*ZDPREZ) )  
      PDHCV(JROF,JLEV,IDHCV+6) = ZUSRG * YDCST%RA *&
       & YDVARS%GEOMETRY%GSQM2%P(JROF)*(-ZT_DELP(JROF,JLEV)*ZRTZON(JROF,JLEV)-&
       & YDCPG_DYN0%RCP%R(JROF,JLEV)*YDVARS%T%T0(JROF,JLEV)*ZDPREZ)  
!     NONAXIAL MOMENTS TENDENCY
      PDHCV(JROF,JLEV,IDHCV+7) =   ZUSRG*ZT_DELP(JROF,JLEV)*YDCST%RA**2 *&
       & YDCST%ROMEGA**2 *YDVARS%GEOMETRY%GEMU%P(JROF)*YDVARS%GEOMETRY%GSQM2%P(JROF)*ZSLON(JROF)  
      PDHCV(JROF,JLEV,IDHCV+8) = - ZUSRG*ZT_DELP(JROF,JLEV)*YDCST%RA**2 *&
       & YDCST%ROMEGA**2 *YDVARS%GEOMETRY%GEMU%P(JROF)*YDVARS%GEOMETRY%GSQM2%P(JROF)*ZCLON(JROF)  
    ENDDO
  ENDDO
ENDIF

! 2.3.3/
! -- Variable "X" = "S".

IF ( LHDENT ) THEN
  IDHCV=NDHVV+NDHAHKD+NDHAMCD

  DO JLEV = 1, YDCPG_OPTS%KFLEVG
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!     HORIZONTAL DIVERGENCE OF ENTROPY
      IF(YQ%LCDERS) THEN
        ZADVQV =  YDVARS%U%T0(JROF,JLEV)*YDVARS%Q%DL(JROF,JLEV)+YDVARS%V%T0(JROF,JLEV)*YDVARS%Q%DM(JROF,JLEV)
      ELSE
        ZADVQV = 0.0_JPRB
      ENDIF
      ZADVLNT =  (YDVARS%U%T0(JROF,JLEV)*YDVARS%T%DL(JROF,JLEV) +&
       & YDVARS%V%T0(JROF,JLEV)*YDVARS%T%DM(JROF,JLEV))/YDVARS%T%T0(JROF,JLEV)  
      ZADVP = YDVARS%U%T0(JROF,JLEV)*(YDCPG_DYN0%XYB%RTGR(JROF,JLEV)*YDCPG_DYN0%PREL(JROF)+ZQCHAL(JROF,JLEV))&
       & +YDVARS%V%T0(JROF,JLEV)*(YDCPG_DYN0%XYB%RTGR(JROF,JLEV)*YDCPG_DYN0%PREM(JROF)+ZQCHAM(JROF,JLEV))
      PDHCV(JROF,JLEV,IDHCV+1)= ZUSRG*(ZENTR(JROF,JLEV)*&
       & (-ZT_DIVDP(JROF,JLEV))&
       & -ZT_DELP(JROF,JLEV)*((PENTRV(JROF,JLEV)-PENTRA(JROF,JLEV))*&
       & ZADVQV+YDCPG_DYN0%RCP%CP(JROF,JLEV)*ZADVLNT-YDCPG_DYN0%RCP%R(JROF,JLEV)*ZADVP))  
    ENDDO
  ENDDO

! TENDENCY OF ENTROPY DUE TO TRANSPORT OF ENERGY BY PRECIPITATION
  IF (NDPSFI == 1) THEN
    ! K.Y.: this code does not seem to have been properly updated
    !       relatively to the modifications of the "delta m=1"
    !       formulation introduced in cy29t3.
    DO JLEV = 1, YDCPG_OPTS%KFLEVG
      DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
        PDHCV(JROF,JLEV,IDHCV+2) =&
         & -(ZFPTOT(JROF,JLEV)+ZFPTOT(JROF,JLEV-1)) *&
         & (YDCPG_DYN0%PHI(JROF,JLEV)-YDCPG_DYN0%PHI(JROF,JLEV-1))/(2.0_JPRB*YDVARS%T%T0(JROF,JLEV))  
      ENDDO
    ENDDO
  ELSE
    DO JLEV = 1, YDCPG_OPTS%KFLEVG
      DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
        PDHCV(JROF,JLEV,IDHCV+2) =&
         & ( PENTRA(JROF,JLEV)*(ZFPTOT(JROF,JLEV)-ZFPTOT(JROF,JLEV-1))&
         & + YDCST%RCPD*0.5_JPRB*ZDELLT(JROF,JLEV)*&
         & (ZFPTOT(JROF,JLEV)+ZFPTOT(JROF,JLEV-1)) )  
      ENDDO
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------
!*    3.- CALCUL DES FLUX VERTICAUX DYNAMIQUES
!         DYNAMICAL VERTICAL FLUXES COMPUTATIONS

! * Calcul sur les intercouches de/ computation at half levels of:
!    " (1/g) X etapt (d prehyd / d eta) "
!   for X = 1; q; Ugeo; Vgeo; (U**2+V**2)/2; cp*T; ql; qi; M1; M2; M3; S.

! 3.1/
! -- Variables "X" autres que "M1", "M2", "M3" et "S".
!    Variables "X" other than "M1", "M2", "M3" and "S".

IF ( LHDHKS ) THEN
  IDHCV=NDHVV + NDHAVD

! * CONDITION A LA LIMITE INFERIEURE / BOTTOM BOUNDARY CONDITION

!   Hypotheses faites ici / Assumptions for bottom values:
!   (U,V)_[bottom]=(U,V)_[l=L]
!   T_[bottom]=T_[surf]; cp_[bottom]=cpd+(cpv-cpd)*q_[surf]
!   q_[bottom]=q_[surf]; ql_[bottom]=ql_[l=L]; qi_[bottom]=qi_[l=L]

  DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!   FPPFLUVERTDYN
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+1) = ZEVELH(JROF,YDCPG_OPTS%KFLEVG)*ZUSRG
!   FQVFLUVERTDYN
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+2) = ZEVELH(JROF,YDCPG_OPTS%KFLEVG)*PQVS(JROF)*ZUSRG
!   FUUFLUVERTDYN
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+3) = 0.0_JPRB
!   FVVFLUVERTDYN
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+4) = 0.0_JPRB
!   FUUFLUDUAPLUI
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+5) = 0.0_JPRB
!   FVVFLUDUAPLUI
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+6) = 0.0_JPRB
!   FKKFLUVERTDYN
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+7) = 0.0_JPRB
!   FKKFLUDUAPLUI
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+8) = 0.0_JPRB
!   FCTFLUVERTDYN
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+9) = ZEVELH(JROF,YDCPG_OPTS%KFLEVG)*&
     & (YDCST%RCPD + ZCVMCD*PQVS(JROF))*PTSFC(JROF)*ZUSRG  
!   FEPCONVERSIFL
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+10) = - YDCPG_DYN0%PHI(JROF,YDCPG_OPTS%KFLEVG)*ZT_PSDIV(JROF,YDCPG_OPTS%KFLEVG)*ZUSRG
    IF(LHDQLN) THEN
!     FQLFLUVERTDYN
      PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+11) = 0.0_JPRB
!     FQIFLUVERTDYN
      PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+12) = 0.0_JPRB
!     FQRFLUVERTDYN
      PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+13) = 0.0_JPRB
!     FQSFLUVERTDYN
      PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+14) = 0.0_JPRB
!     FQGFLUVERTDYN
      PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+15) = 0.0_JPRB
    ENDIF
    ! TKE + TTE
    IF (LPTKE) THEN
!     FTKFLUVERTDYN    
      PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+16) = 0.0_JPRB
      IF (LCOEFK_PTTE) THEN
!       FTTFLUVERTDYN
        PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+17) = 0.0_JPRB
      ENDIF
    ENDIF
  ENDDO

! * INTERNIVEAUX NORMAUX / HALF LEVELS

  ZUS2RG = 0.5_JPRB*ZUSRG
  ZPFIS2 = 0.5_JPRB*ZDPSFI
  ! K.Y.: lines containing "ZDPSFI":
  !       this code does not seem to have been properly updated
  !       relatively to the modifications of the "delta m=1"
  !       formulation introduced in cy29t3.
  DO JLEV = 1, YDCPG_OPTS%KFLEVG-1
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!     FPPFLUVERTDYN
      PDHCV(JROF,JLEV,IDHCV+1) = ZEVELH(JROF,JLEV)*ZUSRG
!     FQVFLUVERTDYN
      PDHCV(JROF,JLEV,IDHCV+2) = ZUS2RG*( YDVARS%Q%T0(JROF,JLEV)+&
       & YDVARS%Q%T0(JROF,JLEV+1) )*ZEVELH(JROF,JLEV)  
!     FUUFLUVERTDYN
      PDHCV(JROF,JLEV,IDHCV+3) = ZUS2RG*( PUZ(JROF,JLEV)+&
       & PUZ(JROF,JLEV+1) )*ZEVELH(JROF,JLEV)  
!     FVVFLUVERTDYN
      PDHCV(JROF,JLEV,IDHCV+4) = ZUS2RG*( PVM(JROF,JLEV)+&
       & PVM(JROF,JLEV+1) )*ZEVELH(JROF,JLEV)  
!     FUUFLUDUAPLUI
      PDHCV(JROF,JLEV,IDHCV+5) = ZPFIS2*( PUZ(JROF,JLEV)+&
       & PUZ(JROF,JLEV+1) )*ZFPSUM(JROF,JLEV)  
!     FVVFLUDUAPLUI
      PDHCV(JROF,JLEV,IDHCV+6) = ZPFIS2*( PVM(JROF,JLEV)+&
       & PVM(JROF,JLEV+1) )*ZFPSUM(JROF,JLEV)  
!     FKKFLUVERTDYN
      PDHCV(JROF,JLEV,IDHCV+7) = ZUS2RG*( YDCPG_DYN0%KENE(JROF,JLEV)+&
       & YDCPG_DYN0%KENE(JROF,JLEV+1) )*ZEVELH(JROF,JLEV)  
!     FKKFLUDUAPLUI
      PDHCV(JROF,JLEV,IDHCV+8) = ZPFIS2*( YDCPG_DYN0%KENE(JROF,JLEV)+&
       & YDCPG_DYN0%KENE(JROF,JLEV+1) )*ZFPSUM(JROF,JLEV)  
!     FCTFLUVERTDYN
      PDHCV(JROF,JLEV,IDHCV+9) = ZUS2RG*( ZCPT(JROF,JLEV)+&
       & ZCPT(JROF,JLEV+1) )*ZEVELH(JROF,JLEV)  
!     FEPCONVERSIFL
      PDHCV(JROF,JLEV,IDHCV+10) = -YDCPG_DYN0%PHI(JROF,JLEV)*ZT_PSDIV(JROF,JLEV)*ZUSRG
    ENDDO
  ENDDO
  IF(LHDQLN) THEN
    DO JLEV = 1, YDCPG_OPTS%KFLEVG-1
      DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!       FQLFLUVERTDYN
        PDHCV(JROF,JLEV,IDHCV+11) = ZUS2RG*( PQL(JROF,JLEV)+&
         & PQL(JROF,JLEV+1) )*ZEVELH(JROF,JLEV)  
!       FQIFLUVERTDYN
        PDHCV(JROF,JLEV,IDHCV+12) = ZUS2RG*( PQI(JROF,JLEV)+&
         & PQI(JROF,JLEV+1) )*ZEVELH(JROF,JLEV)  
!       FQRFLUVERTDYN
        PDHCV(JROF,JLEV,IDHCV+13) = ZUS2RG*( PQR(JROF,JLEV)+&
         & PQR(JROF,JLEV+1) )*ZEVELH(JROF,JLEV)
!       FQSFLUVERTDYN
        PDHCV(JROF,JLEV,IDHCV+14) = ZUS2RG*( PQS(JROF,JLEV)+&
         & PQS(JROF,JLEV+1) )*ZEVELH(JROF,JLEV)
!       FQGFLUVERTDYN
        PDHCV(JROF,JLEV,IDHCV+15) = ZUS2RG*( PQG(JROF,JLEV)+&
         & PQG(JROF,JLEV+1) )*ZEVELH(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
  ! TKE + TTE
  IF (LPTKE) THEN
    DO JLEV=1,YDCPG_OPTS%KFLEVG-1
      DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!       FTKFLUVERTDYN
        PDHCV(JROF,JLEV,IDHCV+16) = ZUS2RG*( YDVARS%TKE%T0(JROF,JLEV)+&
         & YDVARS%TKE%T0(JROF,JLEV+1) )*ZEVELH(JROF,JLEV)
      ENDDO
    ENDDO
    IF (LCOEFK_PTTE) THEN
      DO JLEV=1,YDCPG_OPTS%KFLEVG-1
        DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!         FTTFLUVERTDYN
          PDHCV(JROF,JLEV,IDHCV+17) = ZUS2RG*( YDVARS%TTE%T0(JROF,JLEV)+&
           & YDVARS%TTE%T0(JROF,JLEV+1) )*ZEVELH(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

! * CONDITION A LA LIMITE SUPERIEURE (SEMI-IMPOSEE POUR GAGNER DU TEMPS)
!   TOP BOUNDARY CONDITION

!   Hypotheses faites ici / Assumptions for top values:
!   (U,V)_[top]=(U,V)_[l=1]
!   T_[top]=T_[l=1]; q_[top]=q_[l=1]; ql_[top]=ql_[l=1]; qi_[top]=qi_[l=1]

  DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!   FPPFLUVERTDYN
    PDHCV(JROF,0,IDHCV+1) = ZEVELH(JROF,0)*ZUSRG
!   AUTRES FLUX VERTICAUX AU SOMMET
!   FQVFLUVERTDYN
    PDHCV(JROF,0,IDHCV+2) = 0.0_JPRB
!   FUUFLUVERTDYN
    PDHCV(JROF,0,IDHCV+3) = 0.0_JPRB
!   FVVFLUVERTDYN
    PDHCV(JROF,0,IDHCV+4) = 0.0_JPRB
!   FUUFLUDUAPLUI
    PDHCV(JROF,0,IDHCV+5) = 0.0_JPRB
!   FVVFLUDUAPLUI
    PDHCV(JROF,0,IDHCV+6) = 0.0_JPRB
!   FKKFLUVERTDYN
    PDHCV(JROF,0,IDHCV+7) = 0.0_JPRB
!   FKKFLUDUAPLUI
    PDHCV(JROF,0,IDHCV+8) = 0.0_JPRB
!   FCTFLUVERTDYN
    PDHCV(JROF,0,IDHCV+9) = 0.0_JPRB
!   FEPCONVERSIFL
    PDHCV(JROF,0,IDHCV+10) = -YDCPG_DYN0%PHI(JROF,0)*ZT_PSDIV(JROF,0)*ZUSRG
    IF(LHDQLN) THEN
!     FQLFLUVERTDYN
      PDHCV(JROF,0,IDHCV+11) = 0.0_JPRB
!     FQIFLUVERTDYN
      PDHCV(JROF,0,IDHCV+12) = 0.0_JPRB
!     FQRFLUVERTDYN
      PDHCV(JROF,0,IDHCV+13) = 0.0_JPRB
!     FQSFLUVERTDYN
      PDHCV(JROF,0,IDHCV+14) = 0.0_JPRB
!     FQGFLUVERTDYN
      PDHCV(JROF,0,IDHCV+15) = 0.0_JPRB
    ENDIF
    ! TKE + TTE
    IF (LPTKE) THEN
!     FTKFLUVERTDYN    
      PDHCV(JROF,0,IDHCV+16) = 0.0_JPRB
      IF (LCOEFK_PTTE) THEN
!       FTTFLUVERTDYN
        PDHCV(JROF,0,IDHCV+17) = 0.0_JPRB
      ENDIF
    ENDIF
  ENDDO
ENDIF

! 3.2/
! -- Variables "X" = "M1", "M2", "M3".
!    Variables "X" = "M1", "M2", "M3".

IF ( LHDMCI ) THEN
  IDHCV=NDHVV+NDHAVD+NDHBHKD

! * Code not updated for NH model.

! * CONDITION A LA LIMITE INFERIEURE / BOTTOM BOUNDARY CONDITION

  DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!   FA1FLUVERTDYN
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+1) = - ZUSRG*YDCST%RA**2 *YDCST%ROMEGA*&
     & YDVARS%GEOMETRY%GEMU%P(JROF)*YDVARS%GEOMETRY%GSQM2%P(JROF)*ZCLON(JROF)*ZT_EVEL(JROF,YDCPG_OPTS%KFLEVG)  
!   FA2FLUVERTDYN
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+2) = - ZUSRG*YDCST%RA**2 *YDCST%ROMEGA*&
     & YDVARS%GEOMETRY%GEMU%P(JROF)*YDVARS%GEOMETRY%GSQM2%P(JROF)*ZSLON(JROF)*ZT_EVEL(JROF,YDCPG_OPTS%KFLEVG)  
!   FA3FLUVERTDYN
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+3) =   ZUSRG*YDCST%RA**2 *YDCST%ROMEGA*&
     & YDVARS%GEOMETRY%GSQM2%P(JROF)*YDVARS%GEOMETRY%GSQM2%P(JROF)*ZT_EVEL(JROF,YDCPG_OPTS%KFLEVG)  
!   FA1GRAV
!   FA2GRAV
!   FA3GRAV
    ZORZON = YDVARS%GEOMETRY%GNORDM%P(JROF)*YDCPG_DYN0%OROGL(JROF)-YDVARS%GEOMETRY%GNORDL%P(JROF)*YDCPG_DYN0%OROGM(JROF)
    ZORMER = YDVARS%GEOMETRY%GNORDL%P(JROF)*YDCPG_DYN0%OROGL(JROF)+YDVARS%GEOMETRY%GNORDM%P(JROF)*YDCPG_DYN0%OROGM(JROF)
    ZPHILZ(JROF) = ZORZON
    ZPHILM(JROF) = ZORMER
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+4) = ZUSRG*YDCST%RA*YDCPG_DYN0%PRE(JROF,YDCPG_OPTS%KFLEVG)*&
     & ( ZORMER*ZSLON(JROF)-ZORZON*ZCLON(JROF)*YDVARS%GEOMETRY%GEMU%P(JROF))  
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+5) = ZUSRG*YDCST%RA*YDCPG_DYN0%PRE(JROF,YDCPG_OPTS%KFLEVG)*&
     & (-ZORMER*ZCLON(JROF)-ZORZON*ZSLON(JROF)*YDVARS%GEOMETRY%GEMU%P(JROF))  
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+6) = ZUSRG*YDCST%RA*YDCPG_DYN0%PRE(JROF,YDCPG_OPTS%KFLEVG)*ZORZON*YDVARS%GEOMETRY%GSQM2%P(JROF)
!   FA1FLUDUAPLUI
!   FA2FLUDUAPLUI
!   FA3FLUDUAPLUI
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+7) = -YDCST%RA**2 *YDCST%ROMEGA*ZFPSUM(JROF,YDCPG_OPTS%KFLEVG)*&
     & YDVARS%GEOMETRY%GEMU%P(JROF)*YDVARS%GEOMETRY%GSQM2%P(JROF)*ZCLON(JROF)  
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+8) = -YDCST%RA**2 *YDCST%ROMEGA*ZFPSUM(JROF,YDCPG_OPTS%KFLEVG)*&
     & YDVARS%GEOMETRY%GEMU%P(JROF)*YDVARS%GEOMETRY%GSQM2%P(JROF)*ZSLON(JROF)  
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+9) =  YDCST%RA**2 *YDCST%ROMEGA*ZFPSUM(JROF,YDCPG_OPTS%KFLEVG)*&
     & YDVARS%GEOMETRY%GSQM2%P(JROF)*YDVARS%GEOMETRY%GSQM2%P(JROF)  
  ENDDO

! * INTERNIVEAUX NORMAUX / HALF LEVELS

  DO JLEV = YDCPG_OPTS%KFLEVG-1, 1, -1
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
      ZUS2RG = 0.5_JPRB*ZUSRG
!     FA1FLUVERTDYN
!     FA2FLUVERTDYN
!     FA3FLUVERTDYN
      PDHCV(JROF,JLEV,IDHCV+1) = ZUS2RG*ZT_EVEL(JROF,JLEV)*&
       & (ZM1(JROF,JLEV+1)+ZM1(JROF,JLEV))  
      PDHCV(JROF,JLEV,IDHCV+2) = ZUS2RG*ZT_EVEL(JROF,JLEV)*&
       & (ZM2(JROF,JLEV+1)+ZM2(JROF,JLEV))  
      PDHCV(JROF,JLEV,IDHCV+3) = ZUS2RG*ZT_EVEL(JROF,JLEV)*&
       & (ZM3(JROF,JLEV+1)+ZM3(JROF,JLEV))  
!     FA1GRAV
!     FA2GRAV
!     FA3GRAV
      ZPHILZ(JROF) = ZPHILZ(JROF) +ZRTZON(JROF,JLEV+1)*YDCPG_DYN0%XYB%LNPR(JROF,JLEV+1)
      ZPHILM(JROF) = ZPHILM(JROF) +ZRTMER(JROF,JLEV+1)*YDCPG_DYN0%XYB%LNPR(JROF,JLEV+1)
      PDHCV(JROF,JLEV,IDHCV+4) = ZUSRG*YDCST%RA*YDCPG_DYN0%PRE(JROF,JLEV)*&
       & (ZPHILM(JROF)*ZSLON(JROF)-ZPHILZ(JROF)*ZCLON(JROF)*&
       & YDVARS%GEOMETRY%GEMU%P(JROF))  
      PDHCV(JROF,JLEV,IDHCV+5) = ZUSRG*YDCST%RA*YDCPG_DYN0%PRE(JROF,JLEV)*&
       & (-ZPHILM(JROF)*ZCLON(JROF)-ZPHILZ(JROF)*ZSLON(JROF)*&
       & YDVARS%GEOMETRY%GEMU%P(JROF))  
      PDHCV(JROF,JLEV,IDHCV+6) = ZUSRG*YDCST%RA*YDCPG_DYN0%PRE(JROF,JLEV)*&
       & ZPHILZ(JROF)*YDVARS%GEOMETRY%GSQM2%P(JROF)  
!     FA1FLUDUAPLUI
!     FA2FLUDUAPLUI
!     FA3FLUDUAPLUI
      PDHCV(JROF,JLEV,IDHCV+7) = 0.5_JPRB*ZFPSUM(JROF,JLEV)*&
       & (ZM1(JROF,JLEV)+ZM1(JROF,JLEV+1))  
      PDHCV(JROF,JLEV,IDHCV+8) = 0.5_JPRB*ZFPSUM(JROF,JLEV)*&
       & (ZM2(JROF,JLEV)+ZM2(JROF,JLEV+1))  
      PDHCV(JROF,JLEV,IDHCV+9) = 0.5_JPRB*ZFPSUM(JROF,JLEV)*&
       & (ZM3(JROF,JLEV)+ZM3(JROF,JLEV+1))  
    ENDDO
  ENDDO

! * CONDITION A LA LIMITE SUPERIEURE (SEMI-IMPOSEE POUR GAGNER DU TEMPS)
!   TOP BOUNDARY CONDITION

!   Hypotheses faites ici / Assumptions for top values:
!   (M1,M2,M3)_[top]=(M1,M2,M3)_[l=1]

  DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
    PDHCV(JROF,0,IDHCV+1) = 0.0_JPRB
    PDHCV(JROF,0,IDHCV+2) = 0.0_JPRB
    PDHCV(JROF,0,IDHCV+3) = 0.0_JPRB
    PDHCV(JROF,0,IDHCV+4) = 0.0_JPRB
    PDHCV(JROF,0,IDHCV+5) = 0.0_JPRB
    PDHCV(JROF,0,IDHCV+6) = 0.0_JPRB
    PDHCV(JROF,0,IDHCV+7) = 0.0_JPRB
    PDHCV(JROF,0,IDHCV+8) = 0.0_JPRB
    PDHCV(JROF,0,IDHCV+9) = 0.0_JPRB
  ENDDO
ENDIF

! 3.3/
! -- Variable "X" = "S".

IF ( LHDENT ) THEN
  IDHCV=NDHVV+NDHAVD+NDHBHKD+NDHBMCD

! * CONDITION A LA LIMITE INFERIEURE / BOTTOM BOUNDARY CONDITION

!   Hypotheses faites ici / Assumptions for bottom values:
!   S_[bottom]=S_[surf]=Sd_[surf]+(Sv_[surf]-Sd_[surf])*q_[surf]

  DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!   FSSFLUVERTDYN
    ZPREVS = MAX(ZQTHRES,PQVS(JROF))&
     & *YDCST%RV*ZAPRS(JROF,YDCPG_OPTS%KFLEVG)/(YDCST%RD+(YDCST%RV-YDCST%RD)*PQVS(JROF))  
    ZENTRAS = YDCST%RCPD*LOG(PTSFC(JROF))-YDCST%RD*LOG(ZAPRS(JROF,YDCPG_OPTS%KFLEVG)-ZPREVS)+ZENTRA0
    ZENTRVS = YDCST%RCPV*LOG(PTSFC(JROF))-YDCST%RV*LOG(ZPREVS)+ZENTRV0
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+1) = ZUSRG*ZEVELH(JROF,YDCPG_OPTS%KFLEVG)*&
     & (ZENTRAS+(ZENTRVS-ZENTRAS)*PQVS(JROF))  
!   FSSPRECISS
    PDHCV(JROF,YDCPG_OPTS%KFLEVG,IDHCV+2) =&
     & ZENTRL(JROF,YDCPG_OPTS%KFLEVG)*(PFPLCL(JROF,YDCPG_OPTS%KFLEVG)+PFPLSL(JROF,YDCPG_OPTS%KFLEVG)) +&
     & ZENTRS(JROF,YDCPG_OPTS%KFLEVG)*(PFPLCN(JROF,YDCPG_OPTS%KFLEVG)+PFPLSN(JROF,YDCPG_OPTS%KFLEVG) + &
     &                     PFPLCG(JROF,YDCPG_OPTS%KFLEVG)+PFPLSG(JROF,YDCPG_OPTS%KFLEVG))
  ENDDO

! * INTERNIVEAUX NORMAUX / HALF LEVELS

  ZUS2RG = 0.5_JPRB*ZUSRG
  DO JLEV = 1, YDCPG_OPTS%KFLEVG-1
    DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!     FSSFLUVERTDYN
      PDHCV(JROF,JLEV,IDHCV+1) = ZUS2RG*(ZENTR(JROF,JLEV)+&
       & ZENTR(JROF,JLEV+1))*ZEVELH(JROF,JLEV)  
!     FSSPRECISS
      PDHCV(JROF,JLEV,IDHCV+2) =&
       & ZENTRL(JROF,JLEV)*(PFPLCL(JROF,JLEV)+PFPLSL(JROF,JLEV)) +&
       & ZENTRS(JROF,JLEV)*(PFPLCN(JROF,JLEV)+PFPLSN(JROF,JLEV) + &
       &                    PFPLCG(JROF,JLEV)+PFPLSG(JROF,JLEV))  
    ENDDO
  ENDDO

! * CONDITION A LA LIMITE SUPERIEURE (SEMI-IMPOSEE POUR GAGNER DU TEMPS)
!   TOP BOUNDARY CONDITION

!   Hypotheses faites ici / Assumptions for top values:
!   S_[top]=S_[l=1]

  DO JROF=YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA
!   FSSFLUVERTDYN
    PDHCV(JROF,0,IDHCV+1) = 0.0_JPRB
!   FSSPRECISS
    PDHCV(JROF,0,IDHCV+2) = 0.0_JPRB
  ENDDO
ENDIF

!     ------------------------------------------------------------------
!*    4.- TENDANCES DYNAMIQUES DU SEMI-IMPLICITES/
!         SEMI-IMPLICIT DYNAMICAL TENDENCIES

IF (LRSIDDH) THEN
  IF (LFLEXDIA) THEN
    IF (LDDH_OMP) THEN
      ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*(&
      & YDCPG_TNDSI_DDH%U%T1(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)+YDCPG_TNDSI_DDH%U%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG))
      CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'TUUSI',YDDDH)
      ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*(&
      & YDCPG_TNDSI_DDH%V%T1(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)+YDCPG_TNDSI_DDH%V%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG))
      CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'TVVSI',YDDDH)
      IF (NFTHER > 0) THEN
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*(&
        & YDCPG_TNDSI_DDH%T%T1(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)+YDCPG_TNDSI_DDH%T%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG))
        CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'TTTSI',YDDDH)
      ENDIF
      IF (YDDYNA%LNHDYN) THEN
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*(&
        &YDCPG_TNDSI_DDH%PD%T1(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)+YDCPG_TNDSI_DDH%PD%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG))
        CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'TPDSI',YDDDH)
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*(&
        & YDCPG_TNDSI_DDH%VD%T1(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)+YDCPG_TNDSI_DDH%VD%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG))
        CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'TVDSI',YDDDH)
      ENDIF
    ELSE
      ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*(&
      & YDCPG_TNDSI_DDH%U%T1(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)+YDCPG_TNDSI_DDH%U%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG))
      CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TUUSI','T','ARP',.TRUE.,.TRUE.)
      ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*(&
      & YDCPG_TNDSI_DDH%V%T1(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)+YDCPG_TNDSI_DDH%V%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG))
      CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TVVSI','T','ARP',.TRUE.,.TRUE.)
      IF (NFTHER > 0) THEN
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*(&
        & YDCPG_TNDSI_DDH%T%T1(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)+YDCPG_TNDSI_DDH%T%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG))
        CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TTTSI','T','ARP',.TRUE.,.TRUE.)
      ENDIF
      IF (YDDYNA%LNHDYN) THEN
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*(&
        & YDCPG_TNDSI_DDH%PD%T1(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)+YDCPG_TNDSI_DDH%PD%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG))
        CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TPDSI','T','ARP',.TRUE.,.TRUE.)
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*(&
        & YDCPG_TNDSI_DDH%VD%T1(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)+YDCPG_TNDSI_DDH%VD%T0(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG))
        CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TVDSI','T','ARP',.TRUE.,.TRUE.)
      ENDIF
    ENDIF
  ENDIF
ENDIF


!     ------------------------------------------------------------------
!*    5.- TENDANCES DYNAMIQUES DE LA DIFFUSION HORIZONTALE/
!         DYNAMICAL TENDENCIES OF HORIZONTAL DIFFUSION

IF (LRHDDDH) THEN
  IF (LFLEXDIA) THEN
    IF (LDDH_OMP) THEN
      ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*&
      & YDCPG_TNDHD_DDH%U(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
      CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'TUUHD',YDDDH)
      ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*&
      & YDCPG_TNDHD_DDH%V(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
      CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'TVVHD',YDDDH)
      IF (NFTHER > 0) THEN
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*&
        & YDCPG_TNDHD_DDH%T(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
        CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'TTTHD',YDDDH)
      ENDIF
      IF (YDDYNA%LNHDYN) THEN
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*&
        & YDCPG_TNDHD_DDH%PD(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
        CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'TPDHD',YDDDH)
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*&
        & YDCPG_TNDHD_DDH%VD(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
        CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'TVDHD',YDDDH)
      ENDIF
      IF (YDDYNA%LNHX) THEN
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*&
        & YDCPG_TNDHD_DDH%NHX(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
        CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'TNHXHD',YDDDH)
      ENDIF
      ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*&
      & YDCPG_TNDHD_DDH%Q(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
      CALL NEW_ADD_FIELD_3D(YDML_DIAG%YRMDDH,ZTMPAF,'TQVHD',YDDDH)
    ELSE
      ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*&
      & YDCPG_TNDHD_DDH%U(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
      CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TUUHD','T','ARP',.TRUE.,.TRUE.)
      ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*&
      & YDCPG_TNDHD_DDH%V(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
      CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TVVHD','T','ARP',.TRUE.,.TRUE.)
      IF (NFTHER > 0) THEN
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*&
        & YDCPG_TNDHD_DDH%T(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
        CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TTTHD','T','ARP',.TRUE.,.TRUE.)
      ENDIF
      IF (YDDYNA%LNHDYN) THEN
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*&
        & YDCPG_TNDHD_DDH%PD(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
        CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TPDHD','T','ARP',.TRUE.,.TRUE.)
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*&
        & YDCPG_TNDHD_DDH%VD(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
        CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TVDHD','T','ARP',.TRUE.,.TRUE.)
      ENDIF
      IF (YDDYNA%LNHX) THEN
        ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*&
        & YDCPG_TNDHD_DDH%NHX(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
        CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TNHXHD','T','ARP',.TRUE.,.TRUE.)
      ENDIF
      ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)=ZDELPREV(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)*&
      & YDCPG_TNDHD_DDH%Q(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)
      CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TQVHD','T','ARP',.TRUE.,.TRUE.)
    ENDIF
  ENDIF
ENDIF


!     ------------------------------------------------------------------

IF (LRSLDDH) THEN
  IF (.NOT. LDDH_OMP) THEN
    ZTMPAF(YDCPG_BNDS%KIDIA:YDCPG_BNDS%KFDIA,1:YDCPG_OPTS%KFLEVG)= 0.0_JPRB
    CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TSLUADV','T','ARP',.TRUE.,.TRUE.,LDSLFD=.TRUE.)
    CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TSLVADV','T','ARP',.TRUE.,.TRUE.,LDSLFD=.TRUE.)
    IF (NFTHER > 0) THEN
      CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TSLTADV','T','ARP',.TRUE.,.TRUE.,LDSLFD=.TRUE.)
    ENDIF
    IF (YDDYNA%LNHDYN) THEN
      CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TSLPDADV','T','ARP',.TRUE.,.TRUE.,LDSLFD=.TRUE.)
      CALL ADD_FIELD_3D(YDML_DIAG%YRLDDH,ZTMPAF,'TSLVDADV','T','ARP',.TRUE.,.TRUE.,LDSLFD=.TRUE.)
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*    6.- VERIFICATION/MAINTENANCE EVENTUELLE
!         ADDITIONAL CHECK

IF ( LHDLIST ) THEN
  WRITE (NULOUT,*) ' DDH * CPDYDDH IDHCV=',IDHCV
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPDYDDH',1,ZHOOK_HANDLE)
END SUBROUTINE CPDYDDH

