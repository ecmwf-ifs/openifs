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

!option! -O nomove
SUBROUTINE LARMES_RK(YDGEOMETRY, YDGEOMVARS, YDCST, YDRIP, YDML_DYN, YDCPG_OPTS, YDCPG_BNDS, YDSL,  &
& YDCPG_SL1, YDCPG_SL2, YDMASK_SL2, YDA_KVSEPC, YDA_KVSEPL, PSCO, PLEV, PCCO, PUF, PVF, &
& PWF, KL0, KLH0, KLEV, PLSCAW, PRSCAW)  

!----compiled for Cray with -hcontiguous----

!**** *LARMES_RK - semi-LAgrangian scheme:
!                Research of the origin point on the Sphere by 4th order Runge-Kutta method.

!     Purpose.
!     --------

!      The computation of the location of the interpolation point of
!     the lagrangian trajectory is performed by an 4th order Runge-Kutta 
!     method. 
!     Note the final trajectory is composite of four different trajectories on great circle.
!     Finally we find the departure (origin) point "O".

!**   Interface.
!     ----------
!        *CALL* *LARMES_RK(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST      - first element of arrays where computations are performed.
!          KEND    - depth of work.
!          YDSL     - SL_STRUCT definition
!          KSTABUF  - for a latitude IGL, KSTABUF(IGL) is the
!                     address of the element corresponding to
!                     (ILON=1,IGL) in the NPROMA arrays.
!          PLSDEPI  - (Number of points by latitude) / (2 * PI) .
!          KIBL     - index into YRCSGEOM/YRGSGEOM instances in YDGEOMETRY

!        INPUT/OUTPUT:
!          KVSEPC   - vertical separation (used in S/L adjoint, cubic interp.)
!          KVSEPL   - vertical separation (used in S/L adjoint, linear interp.)

!        OUTPUT:
!          PSCO     - information about geographic position of interpol. point.
!          PLEV     - vertical coordinate of the interpolation point.
!          PCCO     - information about comput. space position of interpol. point.
!          PUF      - U-comp of "(a/rs)*wind" necessary to
!                     find the position of the origin point,
!                     in a local repere linked to computational sphere.
!          PVF      - V-comp of "(a/rs)*wind" necessary to
!                     find the position of the origin point,
!                     in a local repere linked to computational sphere.
!          PWF      - interpolated etadot used to find the vertical displacement.
!          KL0      - index of the four western points
!                     of the 16 points interpolation grid.
!          KLH0     - second value of index of the four western points
!                     of the 16 points interpolation grid if needed.
!          KLEV     - lower level of the vertical interpolation
!                     grid needed for vertical interpolations.
!          PLSCAW   - linear weights (distances) for interpolations.
!          PRSCAW   - non-linear weights for interpolations.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls  LARCINA
!        Is called by LAPINEA (3D model)

!     Reference.
!     ----------

!     Author.
!     -------
!      F. VANA  after LARMES
!      Original : MARCH 2018

!     Modifications.
!     --------------
!   F. Vana October 2018: Extended LSLDP_CURV.
!   F. Vana 22-Feb-2019: Make the scheme implicit following Lobatto IIIA type
!   F. Vana 11-Jan-2023: Use pointer function SC2PRG
!   F. Vana 21-Mar-2023: Option LSLDP_CURV_FIX.

! End Modifications
!     ------------------------------------------------------------------

USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : DR_HOOK, JPHOOK, LHOOK

USE MODEL_DYNAMICS_MOD     , ONLY : MODEL_DYNAMICS_TYPE
USE GEOMETRY_MOD           , ONLY : GEOMETRY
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
TYPE(CPG_SL_MASK_TYPE)    ,INTENT(INOUT)  :: YDMASK_SL2
TYPE(FIELD_2IM_ARRAY)     ,INTENT(INOUT)  :: YDA_KVSEPC
TYPE(FIELD_2IM_ARRAY)     ,INTENT(INOUT)  :: YDA_KVSEPL
REAL(KIND=JPRB)           ,INTENT(INOUT)  :: PSCO(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTSCO%NDIM)
REAL(KIND=JPRB)           ,INTENT(INOUT)  :: PLEV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)           ,INTENT(INOUT)  :: PCCO(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTCCO%NDIM)
REAL(KIND=JPRB)           ,INTENT(OUT)    :: PUF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)           ,INTENT(OUT)    :: PVF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)           ,INTENT(OUT)    :: PWF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
INTEGER(KIND=JPIM)        ,INTENT(INOUT)  :: KL0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,0:3)
INTEGER(KIND=JPIM)        ,INTENT(INOUT)  :: KLH0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,0:3)
INTEGER(KIND=JPIM)        ,INTENT(INOUT)  :: KLEV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)           ,INTENT(INOUT)  :: PLSCAW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTLSCAW%NDIM)
REAL(KIND=JPRB)           ,INTENT(INOUT)  :: PRSCAW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDML_DYN%YYTRSCAW%NDIM)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IHVI
INTEGER(KIND=JPIM) :: IROT
INTEGER(KIND=JPIM) :: ISTESB(YDGEOMETRY%YRDIM%NPROMA)
INTEGER(KIND=JPIM) :: ISTEST(YDGEOMETRY%YRDIM%NPROMA)
INTEGER(KIND=JPIM) :: ITIP
INTEGER(KIND=JPIM) :: JITER
INTEGER(KIND=JPIM) :: JLEV
INTEGER(KIND=JPIM) :: JROF
INTEGER(KIND=JPIM) :: IDEP (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: INOWENO (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

LOGICAL :: LLINTV
LOGICAL :: LLO
LOGICAL :: LLSLHD, LLSLHDQUAD

REAL(KIND=JPRB) :: ZDTS22, ZDTS62, ZDTSA
REAL(KIND=JPRB) :: ZINT
REAL(KIND=JPRB) :: ZLEVB, ZLEVO, ZLEVT
REAL(KIND=JPRB) :: ZNOR2
REAL(KIND=JPRB) :: ZPU, ZPV
REAL(KIND=JPRB) :: ZSPHSV
REAL(KIND=JPRB) :: ZVETAON, ZVETAOX

REAL(KIND=JPRB) :: ZPW0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZWFSM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZUF0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZVF0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZZF0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZWF0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZU0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZV0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZZ0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPU0, ZPV0, ZPZ0, ZFAC

REAL(KIND=JPRB),PARAMETER :: ZEPS=100._JPRB*EPSILON(1._JPRB)

! Stage wind in Cartesian space
REAL(KIND=JPRB) :: ZUS(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,3)
REAL(KIND=JPRB) :: ZVS(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,3)
REAL(KIND=JPRB) :: ZZS(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,3)
REAL(KIND=JPRB) :: ZWS(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,3)


REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

! unused arguments in call to LARCINA:
! a) input arrays - will not be used since LSLHD was set to .FALSE.
!    in LAPINEA before call to LARMES_RK/ELARMES_RK => dimensions can be
!    contracted
REAL(KIND=JPRB) :: ZUN_KAPPA(1),ZUN_KAPPAT(1),ZUN_KAPPAM(1),ZUN_KAPPAH(1)

REAL(KIND=JPRB) :: ZDSTRET, ZDEPI

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcina.intfb.h"
#include "lamaxwind.intfb.h"
#include "latrajout.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARMES_RK',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDVETA=>YDGEOMETRY%YRVERT_GEOM%YRVETA, YDDYN=>YDML_DYN%YRDYN,     &
& YDDYNA=>YDML_DYN%YRDYNA)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, LFINDVSEP=>YDDYN%LFINDVSEP, LSVTSM=>YDDYN%LSVTSM, NITMP=>YDDYN%NITMP, &
& VETAON=>YDDYN%VETAON, VETAOX=>YDDYN%VETAOX, NPROMA=>YDGEOMETRY%YRDIM%NPROMA, &
& RSTRET=>YDGEM%RSTRET, RDTS22=>YDRIP%RDTS22, RDTS62=>YDRIP%RDTS62, RDTSA=>YDRIP%RDTSA, &
& RTDT=>YDRIP%RTDT, KST=>YDCPG_BNDS%KIDIA, KEND=>YDCPG_BNDS%KFDIA, LSLDP_CURV_FIX=>YDDYN%LSLDP_CURV_FIX)


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

!*       1.1   Test that wind is not too strong.

CALL LAMAXWIND (YDML_DYN, YDCST, NPROMA, NFLEVG, KST, KEND, YDCPG_SL2%URL, YDCPG_SL2%VRL, &
              & YDGEOMVARS%RCOLON%P, YDGEOMVARS%GEMU%P)

!*       1.2   Miscellaneous preliminary initialisations.

ZDSTRET=2.0_JPRB*RSTRET
ZDEPI=2.0_JPRB*YDCST%RPI

! in practical LLO.OR.LELTRA should now be always T for SL2TL.
IF (YDDYNA%LTWOTL) THEN
  LLO=.NOT.YDDYNA%LELTRA
ELSE
  LLO=.FALSE.
ENDIF

IF(LLO.OR.YDDYNA%LELTRA) THEN
  ZDTS22=RDTS22*4._JPRB
  ZDTSA=RDTSA*2._JPRB
  ZDTS62=RDTS62*4._JPRB
ELSE
  ! this case may occur only for SL3TL scheme.
  IF (YDDYNA%LTWOTL) CALL ABOR1(' LARMES_RK 1.2 ')
  ZDTS22=RDTS22
  ZDTSA=RDTSA
  ZDTS62=RDTS62
ENDIF

! deactivate computation of SLHD weights
LLSLHD     =.FALSE.
LLSLHDQUAD =.FALSE.

!*       1.3   Computation of weights for smooth interpolation at arrival point.

IF(LSVTSM .OR. YDDYNA%LRALTVDISP .OR. YDDYNA%LELTRA) THEN
  CALL ABOR1('NOT CODED')
ENDIF

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------



ZLEVT=YDVETA%VETAF(0)
ZLEVB=YDVETA%VETAF(NFLEVG+1)
ZVETAON=(1.0_JPRB-VETAON)*YDVETA%VETAH(0)+VETAON*YDVETA%VETAF(1)
ZVETAOX=(1.0_JPRB-VETAOX)*YDVETA%VETAH(NFLEVG)+VETAOX*YDVETA%VETAF(NFLEVG)

! Preparatory stage setting values for 1-th iteration
DO JLEV=1,NFLEVG
  DO JROF=KST,KEND

    ! * computations on horizontal plans.

    ! convert arrival point wind to Cartesian space for later averaging
    ! Arrival point wind
    ZPU0= +YDCPG_SL2%URL(JROF,JLEV)*YDGEOMVARS%GNORDM%P(JROF)&
     &    -YDCPG_SL2%VRL(JROF,JLEV)*YDGEOMVARS%GNORDL%P(JROF)  
    ZPV0= +YDCPG_SL2%URL(JROF,JLEV)*YDGEOMVARS%GNORDL%P(JROF)&
     &    +YDCPG_SL2%VRL(JROF,JLEV)*YDGEOMVARS%GNORDM%P(JROF)
    ! Arrival point wind converted to Cartesian space
    ZU0(JROF,JLEV)=-ZPU0*YDGEOMVARS%GESLO%P(JROF)             &
     &             -ZPV0*YDGEOMVARS%GECLO%P(JROF)*YDGEOMVARS%GEMU%P(JROF)
    ZV0(JROF,JLEV)= ZPU0*YDGEOMVARS%GECLO%P(JROF)             &
     &             -ZPV0*YDGEOMVARS%GESLO%P(JROF)*YDGEOMVARS%GEMU%P(JROF)
    ZZ0(JROF,JLEV)= ZPV0*YDGEOMVARS%GSQM2%P(JROF)

    ZPU=YDCPG_SL2%URL(JROF,JLEV)
    ZPV=YDCPG_SL2%VRL(JROF,JLEV)

    ZNOR2=( ZPU*ZPU + ZPV*ZPV )
    PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COPHI)=1.0_JPRB-ZDTS22*ZNOR2
    ZSPHSV=ZDTSA*(1.0_JPRB-ZDTS62*ZNOR2)
    ZINT=(ZPU*YDGEOMVARS%GNORDL%P(JROF)+ZPV*YDGEOMVARS%GNORDM%P(JROF))*ZSPHSV  
    PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINLA)= &
     & YDGEOMVARS%GEMU%P(JROF)*PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COPHI)-ZINT*YDGEOMVARS%GSQM2%P(JROF)
    PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COSCO)= &
     & YDGEOMVARS%GSQM2%P(JROF)*PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COPHI)+ZINT*YDGEOMVARS%GEMU%P(JROF)
    PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINCO)=-( ZPU*YDGEOMVARS%GNORDM%P(JROF)&
     & -ZPV*YDGEOMVARS%GNORDL%P(JROF) )*ZSPHSV  

    ! * computations on a vertical.
    ZPW0(JROF,JLEV)=YDCPG_SL2%WRL(JROF,JLEV)
    ZLEVO=YDVETA%VETAF(JLEV)-RTDT*ZPW0(JROF,JLEV)
    ZLEVO=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO))
    PLEV(JROF,JLEV)=ZLEVO

  ENDDO
ENDDO

! Interpolation

IHVI=0
ITIP=1
LLINTV=.TRUE.
IROT = 0 

! Extra interpolation for t+dt extrapolated wind.
! Used for stages 1 (half) and 3 (full)
CALL LARCINA(YDGEOMETRY,YDCST,YDML_DYN,KST,KEND,YDSL,IHVI,LFINDVSEP,LLSLHD,LLSLHDQUAD,LLINTV,&
 & ITIP,IROT,.FALSE.,&
 & PSCO,PLEV,&
 & ZUN_KAPPA,ZUN_KAPPAT,ZUN_KAPPAM,ZUN_KAPPAH,&
 & YDCPG_SL2%STDDISU,YDCPG_SL2%STDDISV,YDCPG_SL2%STDDISW,&
 & YDCPG_SL1%UR00%P,YDCPG_SL1%VR00%P,YDCPG_SL1%ZR00%P,YDCPG_SL1%WR00%P,&
 & YDMASK_SL2%P,YDA_KVSEPC%P,YDA_KVSEPL%P,PCCO,&
 & ZUS(:,:,3),ZVS(:,:,3),ZZS(:,:,3),ZWS(:,:,3),ZWFSM,&
 & KL0,KLH0,KLEV,PLSCAW,PRSCAW,IDEP,INOWENO,&
 & YDGEOMVARS%RCOLON%P,YDGEOMVARS%RSILON%P,YDGEOMVARS%GECLO%P,YDGEOMVARS%GEMU%P,YDGEOMVARS%GESLO%P,YDGEOMVARS%GSQM2%P)  

IF (NITMP==1) THEN
  ! Create middle wind (only used when L2TLFF = true)

  ! Interpolation to complete extrapolated wind by SETTLS
  CALL LARCINA(YDGEOMETRY,YDCST,YDML_DYN,KST,KEND,YDSL,IHVI,LFINDVSEP,LLSLHD,LLSLHDQUAD,LLINTV,&
   & ITIP,IROT,.FALSE.,&
   & PSCO,PLEV,&
   & ZUN_KAPPA,ZUN_KAPPAT,ZUN_KAPPAM,ZUN_KAPPAH,&
   & YDCPG_SL2%STDDISU,YDCPG_SL2%STDDISV,YDCPG_SL2%STDDISW,&
   & YDCPG_SL1%UR0%P,YDCPG_SL1%VR0%P,YDCPG_SL1%ZR0%P,YDCPG_SL1%WR0%P,&
   & YDMASK_SL2%P,YDA_KVSEPC%P,YDA_KVSEPL%P,PCCO,&
   & ZUF0,ZVF0,ZZF0,ZWF0,ZWFSM,&
   & KL0,KLH0,KLEV,PLSCAW,PRSCAW,IDEP,INOWENO,&
   & YDGEOMVARS%RCOLON%P,YDGEOMVARS%RSILON%P,YDGEOMVARS%GECLO%P,YDGEOMVARS%GEMU%P,YDGEOMVARS%GESLO%P,YDGEOMVARS%GSQM2%P)  

  ! Stage 2 (middle point, t+0.5dt)
  ! Averaging wind by SETTLS to arrival point in Cartesian space

  DO JLEV = 1, NFLEVG
    DO JROF = KST, KEND
      ZUS(JROF,JLEV,2)=0.5_JPRB*(ZUF0(JROF,JLEV)+ZU0(JROF,JLEV))
      ZVS(JROF,JLEV,2)=0.5_JPRB*(ZVF0(JROF,JLEV)+ZV0(JROF,JLEV))
      ZZS(JROF,JLEV,2)=0.5_JPRB*(ZZF0(JROF,JLEV)+ZZ0(JROF,JLEV))
      ZWS(JROF,JLEV,2)=0.5_JPRB*(ZWF0(JROF,JLEV)+YDCPG_SL2%WRL(JROF,JLEV))
    ENDDO
  ENDDO

  ! * save (zpu,zpv) in (puf,pvf) with a rotation. (only used when L2TLFF = true)
  ! We use values from stage 2 Z[x]S(:,:,2) being appropriate to t+dt/2

  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ! Convert Departure wind back to lat,lon (ref to Arrival point)
      ZPU = -ZUS(JROF,JLEV,2)*YDGEOMVARS%GESLO%P(JROF)                     &
       &    +ZVS(JROF,JLEV,2)*YDGEOMVARS%GECLO%P(JROF)
      ZPV = -ZUS(JROF,JLEV,2)*YDGEOMVARS%GECLO%P(JROF)*YDGEOMVARS%GEMU%P(JROF) &
       &    -ZVS(JROF,JLEV,2)*YDGEOMVARS%GESLO%P(JROF)*YDGEOMVARS%GEMU%P(JROF) &
       &    +ZZS(JROF,JLEV,2)*YDGEOMVARS%GSQM2%P(JROF)
      ! ensure the converted quantity is conserved
      ZFAC=ZUS(JROF,JLEV,2)*ZUS(JROF,JLEV,2) &
       &  +ZVS(JROF,JLEV,2)*ZVS(JROF,JLEV,2) &
       &  +ZZS(JROF,JLEV,2)*ZZS(JROF,JLEV,2)
      IF ((ZFAC > ZEPS).AND.LSLDP_CURV_FIX) THEN
        ZFAC=SQRT(ZFAC/MAX(ZEPS,(ZPU*ZPU+ZPV*ZPV)))
        ZPU=ZFAC*ZPU
        ZPV=ZFAC*ZPV
      ENDIF
      ! * save (zpu,zpv) in (puf,pvf) with a rotation.
      PUF(JROF,JLEV)= ZPU*YDGEOMVARS%GNORDM%P(JROF)+ZPV*YDGEOMVARS%GNORDL%P(JROF)
      PVF(JROF,JLEV)=-ZPU*YDGEOMVARS%GNORDL%P(JROF)+ZPV*YDGEOMVARS%GNORDM%P(JROF)
    ENDDO
  ENDDO

ENDIF


!  Iterations starts


DO JITER=2,NITMP

  !*       2.1   DETERMINATION OF THE MEDIUM POINT "M" OR THE ORIGIN POINT "O".

  ! Computation of the norm of the real "(a/rs)*wind" vector.
  ! Computation of the angle (PHI=DT . NORM OF V ON RADIUS)**2
  ! then computation of the coordinates of the medium point "M".
  ! If (LLO=T or LELTRA=T) the origin point "O" is computed
  ! instead of the medium point "M".

  ISTEST(:)=0
  ISTESB(:)=0


  ! STAGE 1 (arrival point, t+dt) ============================================================

  ! Second interpolation to complete extrapolated wind by SETTLS
  CALL LARCINA(YDGEOMETRY,YDCST,YDML_DYN,KST,KEND,YDSL,IHVI,LFINDVSEP,LLSLHD,LLSLHDQUAD,LLINTV,&
   & ITIP,IROT,.FALSE.,&
   & PSCO,PLEV,&
   & ZUN_KAPPA,ZUN_KAPPAT,ZUN_KAPPAM,ZUN_KAPPAH,&
   & YDCPG_SL2%STDDISU,YDCPG_SL2%STDDISV,YDCPG_SL2%STDDISW,&
   & YDCPG_SL1%UR0%P,YDCPG_SL1%VR0%P,YDCPG_SL1%ZR0%P,YDCPG_SL1%WR0%P,&
   & YDMASK_SL2%P,YDA_KVSEPC%P,YDA_KVSEPL%P,PCCO,&
   & ZUF0,ZVF0,ZZF0,ZWF0,ZWFSM,&
   & KL0,KLH0,KLEV,PLSCAW,PRSCAW,IDEP,INOWENO,&
   & YDGEOMVARS%RCOLON%P,YDGEOMVARS%RSILON%P,YDGEOMVARS%GECLO%P,YDGEOMVARS%GEMU%P,YDGEOMVARS%GESLO%P,YDGEOMVARS%GSQM2%P)  

  IF (JITER == 2) THEN
    ! Stage 2 (middle point, t+0.5dt)
    ! Averaging wind by SETTLS to arrival point in Cartesian space
 
    DO JLEV = 1, NFLEVG
      DO JROF = KST, KEND
        ZUS(JROF,JLEV,2)=0.5_JPRB*(ZUF0(JROF,JLEV)+ZU0(JROF,JLEV))
        ZVS(JROF,JLEV,2)=0.5_JPRB*(ZVF0(JROF,JLEV)+ZV0(JROF,JLEV))
        ZZS(JROF,JLEV,2)=0.5_JPRB*(ZZF0(JROF,JLEV)+ZZ0(JROF,JLEV))
        ZWS(JROF,JLEV,2)=0.5_JPRB*(ZWF0(JROF,JLEV)+YDCPG_SL2%WRL(JROF,JLEV))
      ENDDO
    ENDDO
  ENDIF

  ! Extrapolating wind by SETTLS to arrival point in Cartesian space

  DO JLEV = 1, NFLEVG
    DO JROF = KST, KEND
      ZUS(JROF,JLEV,1)=ZUF0(JROF,JLEV)-ZUS(JROF,JLEV,3)+ZU0(JROF,JLEV)
      ZVS(JROF,JLEV,1)=ZVF0(JROF,JLEV)-ZVS(JROF,JLEV,3)+ZV0(JROF,JLEV)
      ZZS(JROF,JLEV,1)=ZZF0(JROF,JLEV)-ZZS(JROF,JLEV,3)+ZZ0(JROF,JLEV)
      ZWS(JROF,JLEV,1)=ZWF0(JROF,JLEV)-ZWS(JROF,JLEV,3)+YDCPG_SL2%WRL(JROF,JLEV)
    ENDDO
  ENDDO


  ! STAGE 2 (midpoint, t+0.5dt) ==============================================================
  ! Here we however compute the departure point position using then obvious SETTLS averaging into M

  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND

      ! * computations on horizontal plans.
      ZPU0=(5._JPRB*ZUS(JROF,JLEV,1)+8._JPRB*ZUS(JROF,JLEV,2)-ZUS(JROF,JLEV,3))/12._JPRB
      ZPV0=(5._JPRB*ZVS(JROF,JLEV,1)+8._JPRB*ZVS(JROF,JLEV,2)-ZVS(JROF,JLEV,3))/12._JPRB
      ZPZ0=(5._JPRB*ZZS(JROF,JLEV,1)+8._JPRB*ZZS(JROF,JLEV,2)-ZZS(JROF,JLEV,3))/12._JPRB
      ! Convert wind back to lat,lon at Arrival point
      ZPU = -ZPU0*YDGEOMVARS%GESLO%P(JROF)                     &
       &    +ZPV0*YDGEOMVARS%GECLO%P(JROF)
      ZPV = -ZPU0*YDGEOMVARS%GECLO%P(JROF)*YDGEOMVARS%GEMU%P(JROF) &
       &    -ZPV0*YDGEOMVARS%GESLO%P(JROF)*YDGEOMVARS%GEMU%P(JROF) &
       &    +ZPZ0*YDGEOMVARS%GSQM2%P(JROF)
      ! ensure the converted quantity is conserved
      ZFAC=ZPU0*ZPU0 + ZPV0*ZPV0 + ZPZ0*ZPZ0
      IF ((ZFAC > ZEPS).AND.LSLDP_CURV_FIX) THEN
        ZFAC=SQRT(ZFAC/MAX(ZEPS,(ZPU*ZPU+ZPV*ZPV)))
        ZPU=ZFAC*ZPU
        ZPV=ZFAC*ZPV
      ENDIF

      ZNOR2             =(ZPU*ZPU+ZPV*ZPV)
      PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COPHI) =1.0_JPRB-ZDTS22*ZNOR2
      ZSPHSV            =ZDTSA*(1.0_JPRB-ZDTS62*ZNOR2)
      ZINT              =ZPV*ZSPHSV
      PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINLA) = &
       &  YDGEOMVARS%GEMU%P(JROF)*PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COPHI)-ZINT*YDGEOMVARS%GSQM2%P(JROF)
      PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COSCO) = &
       &  YDGEOMVARS%GSQM2%P(JROF)*PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COPHI)+ZINT*YDGEOMVARS%GEMU%P(JROF)
      PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINCO) =-ZPU*ZSPHSV

      ! * computations on a vertical.
      ZPW0(JROF,JLEV)=(5._JPRB*ZWS(JROF,JLEV,1)+8._JPRB*ZWS(JROF,JLEV,2)-ZWS(JROF,JLEV,3))/12._JPRB
      ZLEVO=YDVETA%VETAF(JLEV)-RTDT*ZPW0(JROF,JLEV)
      ISTEST(JROF)=ISTEST(JROF)-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5_JPRB)))
      ISTESB(JROF)=ISTESB(JROF)-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5_JPRB)))
      ZLEVO=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO))
      IF(LLO.OR.YDDYNA%LELTRA) THEN
        PLEV(JROF,JLEV)=ZLEVO
      ELSE
        PLEV(JROF,JLEV)=0.5_JPRB*(ZLEVO+YDVETA%VETAF(JLEV))
      ENDIF

    ENDDO
  ENDDO

  ! Interpolation for stage 2
  CALL LARCINA(YDGEOMETRY,YDCST,YDML_DYN,KST,KEND,YDSL,IHVI,LFINDVSEP,LLSLHD,LLSLHDQUAD,LLINTV,&
   & ITIP,IROT,.FALSE.,&
   & PSCO,PLEV,&
   & ZUN_KAPPA,ZUN_KAPPAT,ZUN_KAPPAM,ZUN_KAPPAH,&
   & YDCPG_SL2%STDDISU,YDCPG_SL2%STDDISV,YDCPG_SL2%STDDISW,&
   & YDCPG_SL1%UR0%P,YDCPG_SL1%VR0%P,YDCPG_SL1%ZR0%P,YDCPG_SL1%WR0%P,&
   & YDMASK_SL2%P,YDA_KVSEPC%P,YDA_KVSEPL%P,PCCO,&
   & ZUF0,ZVF0,ZZF0,ZWF0,ZWFSM,&
   & KL0,KLH0,KLEV,PLSCAW,PRSCAW,IDEP,INOWENO,&
   & YDGEOMVARS%RCOLON%P,YDGEOMVARS%RSILON%P,YDGEOMVARS%GECLO%P,YDGEOMVARS%GEMU%P,YDGEOMVARS%GESLO%P,YDGEOMVARS%GSQM2%P)  
  ! New wind stage 2
  ! Stage 2 (middle point, t+0.5dt)
  ! Averaging wind by SETTLS to arrival point in Cartesian space

  DO JLEV = 1, NFLEVG
    DO JROF = KST, KEND
      ZUS(JROF,JLEV,2)=0.5_JPRB*(ZUF0(JROF,JLEV)+ZU0(JROF,JLEV))
      ZVS(JROF,JLEV,2)=0.5_JPRB*(ZVF0(JROF,JLEV)+ZV0(JROF,JLEV))
      ZZS(JROF,JLEV,2)=0.5_JPRB*(ZZF0(JROF,JLEV)+ZZ0(JROF,JLEV))
      ZWS(JROF,JLEV,2)=0.5_JPRB*(ZWF0(JROF,JLEV)+YDCPG_SL2%WRL(JROF,JLEV))
    ENDDO
  ENDDO

  IF (JITER==NITMP) THEN
    ! * save (zpu,zpv) in (puf,pvf) with a rotation. (only used when L2TLFF = true)
    ! We use values from stage 2 Z[x]S(:,:,2) being appropriate to t+dt/2

    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ! Convert Departure wind back to lat,lon (ref to Arrival point)
        ZPU = -ZUS(JROF,JLEV,2)*YDGEOMVARS%GESLO%P(JROF)                     &
         &    +ZVS(JROF,JLEV,2)*YDGEOMVARS%GECLO%P(JROF)
        ZPV = -ZUS(JROF,JLEV,2)*YDGEOMVARS%GECLO%P(JROF)*YDGEOMVARS%GEMU%P(JROF) &
         &    -ZVS(JROF,JLEV,2)*YDGEOMVARS%GESLO%P(JROF)*YDGEOMVARS%GEMU%P(JROF) &
         &    +ZZS(JROF,JLEV,2)*YDGEOMVARS%GSQM2%P(JROF)
        ! ensure the converted quantity is conserved
        ZFAC=ZUS(JROF,JLEV,2)*ZUS(JROF,JLEV,2) &
         & + ZVS(JROF,JLEV,2)*ZVS(JROF,JLEV,2) &
         & + ZZS(JROF,JLEV,2)*ZZS(JROF,JLEV,2)
        IF ((ZFAC > ZEPS).AND.LSLDP_CURV_FIX) THEN
          ZFAC=SQRT(ZFAC/MAX(ZEPS,(ZPU*ZPU+ZPV*ZPV)))
          ZPU=ZFAC*ZPU
          ZPV=ZFAC*ZPV
        ENDIF
        ! * save (zpu,zpv) in (puf,pvf) with a rotation.
        PUF(JROF,JLEV)= ZPU*YDGEOMVARS%GNORDM%P(JROF)+ZPV*YDGEOMVARS%GNORDL%P(JROF)
        PVF(JROF,JLEV)=-ZPU*YDGEOMVARS%GNORDL%P(JROF)+ZPV*YDGEOMVARS%GNORDM%P(JROF)
      ENDDO
    ENDDO
  ENDIF



  ! STAGE 3 (departure point, t) =============================================================
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND

      ! * computations on horizontal plans.
      ZPU0=(ZUS(JROF,JLEV,1)+4._JPRB*ZUS(JROF,JLEV,2)+ZUS(JROF,JLEV,3))/6._JPRB
      ZPV0=(ZVS(JROF,JLEV,1)+4._JPRB*ZVS(JROF,JLEV,2)+ZVS(JROF,JLEV,3))/6._JPRB
      ZPZ0=(ZZS(JROF,JLEV,1)+4._JPRB*ZZS(JROF,JLEV,2)+ZZS(JROF,JLEV,3))/6._JPRB
      ! Convert wind back to lat,lon at Arrival point
      ZPU = -ZPU0*YDGEOMVARS%GESLO%P(JROF)                     &
       &    +ZPV0*YDGEOMVARS%GECLO%P(JROF)
      ZPV = -ZPU0*YDGEOMVARS%GECLO%P(JROF)*YDGEOMVARS%GEMU%P(JROF) &
       &    -ZPV0*YDGEOMVARS%GESLO%P(JROF)*YDGEOMVARS%GEMU%P(JROF) &
       &    +ZPZ0*YDGEOMVARS%GSQM2%P(JROF)
      ! ensure the converted quantity is conserved
      ZFAC=ZPU0*ZPU0 + ZPV0*ZPV0 + ZPZ0*ZPZ0
      IF ((ZFAC > ZEPS).AND.LSLDP_CURV_FIX) THEN
        ZFAC=SQRT(ZFAC/MAX(ZEPS,(ZPU*ZPU+ZPV*ZPV)))
        ZPU=ZFAC*ZPU
        ZPV=ZFAC*ZPV
      ENDIF

      ZNOR2             =(ZPU*ZPU+ZPV*ZPV)
      PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COPHI) =1.0_JPRB-ZDTS22*ZNOR2
      ZSPHSV            =ZDTSA*(1.0_JPRB-ZDTS62*ZNOR2)
      ZINT              =ZPV*ZSPHSV
      PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINLA) = &
       &  YDGEOMVARS%GEMU%P(JROF)*PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COPHI)-ZINT*YDGEOMVARS%GSQM2%P(JROF)
      PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COSCO) = &
       &  YDGEOMVARS%GSQM2%P(JROF)*PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COPHI)+ZINT*YDGEOMVARS%GEMU%P(JROF)
      PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINCO) =-ZPU*ZSPHSV

      ! * computations on a vertical.
      ZPW0(JROF,JLEV)=(ZWS(JROF,JLEV,1)+4._JPRB*ZWS(JROF,JLEV,2)+ZWS(JROF,JLEV,3))/6._JPRB
      ZLEVO=YDVETA%VETAF(JLEV)-RTDT*ZPW0(JROF,JLEV)
      ISTEST(JROF)=ISTEST(JROF)-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5_JPRB)))
      ISTESB(JROF)=ISTESB(JROF)-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5_JPRB)))
      ZLEVO=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO))
      PLEV(JROF,JLEV)=ZLEVO

      ! trajectory vertical velocity
      IF (YDDYNA%LSLDIA.AND.(JITER==NITMP)) THEN
        ! re-create the fictious vertical velocity corresponding to the medium point
        PWF(JROF,JLEV)=(YDVETA%VETAF(JLEV)-PLEV(JROF,JLEV))/RTDT
      ENDIF

    ENDDO
  ENDDO

  ! Interpolation for stage 3
  IF (JITER /= NITMP) THEN
    CALL LARCINA(YDGEOMETRY,YDCST,YDML_DYN,KST,KEND,YDSL,IHVI,LFINDVSEP,LLSLHD,LLSLHDQUAD,LLINTV,&
     & ITIP,IROT,.FALSE.,&
     & PSCO,PLEV,&
     & ZUN_KAPPA,ZUN_KAPPAT,ZUN_KAPPAM,ZUN_KAPPAH,&
     & YDCPG_SL2%STDDISU,YDCPG_SL2%STDDISV,YDCPG_SL2%STDDISW,&
     & YDCPG_SL1%UR00%P,YDCPG_SL1%VR00%P,YDCPG_SL1%ZR00%P,YDCPG_SL1%WR00%P,&
     & YDMASK_SL2%P,YDA_KVSEPC%P,YDA_KVSEPL%P,PCCO,&
     & ZUS(:,:,3),ZVS(:,:,3),ZZS(:,:,3),ZWS(:,:,3),ZWFSM,&
     & KL0,KLH0,KLEV,PLSCAW,PRSCAW,IDEP,INOWENO,&
     & YDGEOMVARS%RCOLON%P,YDGEOMVARS%RSILON%P,YDGEOMVARS%GECLO%P,YDGEOMVARS%GEMU%P,YDGEOMVARS%GESLO%P,YDGEOMVARS%GSQM2%P)  
    ! New wind stage 3 overwrites Z[x]S
  ENDIF

  IF (JITER == NITMP) THEN
    CALL LATRAJOUT (YDCST, YDDYNA%LRPRSLTRJ, NPROMA, NFLEVG, KST, KEND, ISTEST, &
                  & ISTESB, ZPW0, YDGEOMVARS%RCOLON%P, YDGEOMVARS%GEMU%P)
  ENDIF

ENDDO   ! end of JITER

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IF (.NOT.(LLO.OR.YDDYNA%LELTRA)) THEN
  ! this case may occur only for SL3TL scheme.
  IF (YDDYNA%LTWOTL) CALL ABOR1(' LARMES_RK 3 ')

  ZVETAON=(1.0_JPRB-VETAON)*YDVETA%VETAH(0)+VETAON*YDVETA%VETAF(1)
  ZVETAOX=(1.0_JPRB-VETAOX)*YDVETA%VETAH(NFLEVG)+VETAOX*YDVETA%VETAF(NFLEVG)

  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND

      ! computations on horizontal plans.

      PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINLA)= &
       & 2.0_JPRB*PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COPHI)*PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINLA)&
       & -YDGEOMVARS%GEMU %P(JROF)
      PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINCO)= &
       & 2.0_JPRB*PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COPHI)*PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINCO)
      PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COSCO)= &
       & 2.0_JPRB*PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COPHI)*PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COSCO)&
       & -YDGEOMVARS%GSQM2%P(JROF)

      ! computations on a vertical.

      PLEV(JROF,JLEV)=2.0_JPRB*PLEV(JROF,JLEV)-YDVETA%VETAF(JLEV)
      PLEV(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,PLEV(JROF,JLEV)))

      ! Computation of the angle <0,G>.

      PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COPHI)= &
       & 2.0_JPRB*PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COPHI)*PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COPHI) &
       & -1.0_JPRB

    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LARMES_RK',1,ZHOOK_HANDLE)
END SUBROUTINE LARMES_RK

