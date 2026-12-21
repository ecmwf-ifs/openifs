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

SUBROUTINE SPCSINEW(&
 ! --- INPUT -----------------------------------------------------------------
 & YDCST,YDGEOMETRY,YDLDDH,YDRIP,YDDYN,YDDYNA,KM,KMLOC,KSTA,KEND,LDONEM,LDOHD,&
 & LESIDG,PLAPDI,PLAPIN,&
 ! --- INOUT -----------------------------------------------------------------
 & PSPVORG,PSPDIVG,PSPTG,PSPSPG,PSPSPDG,PSPSVDG,&
 & PSPTNDSI_VORG,PSPTNDSI_DIVG,PSPTNDSI_TG,PSPTNDSI_SPDG,PSPTNDSI_SVDG,&
 & KSZNISNAX,NISNAX,PSPAUXG,&
 ! --- TEMPORARY PARAMETERS --------------------------------------------------------
 & ILEN1,ILEN2,SIHEGTRA,SIHEG2TRA,SIHEGBTRA,SIHEGB2TRA,&
 & SIMITRA,SIMOTRA,SIFACITRA)

!**** *SPCSI* - SPECTRAL SPACE SEMI-IMPLICIT COMPUTATIONS FOR HYD MODEL.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCSI(..)

!        Explicit arguments :
!        --------------------
!            KM      - Zonal wavenumber 
!            KMLOC   - Zonal wavenumber (DM-local numbering)
!            KSTA    - First column processed
!            KEND    - Last column processed
!            LDONEM  - T if only one m if processed
!            LDOHD   - T if CDCONF eq A and NSPEC2 > 0 
!            LESIDG  - T if LELAM on stretched grid
!            PLAPDI  - Uniform access to YDLAP%RLAPDI for GM and LAM 
!            PLAPIN  - Uniform access to YDLAP%RLAPIN for GM and LAM
!            PSPVORG - Vorticity columns
!            PSPDIVG - Divergence columns
!            PSPTG   - Temperature columns
!            PSPSPG  - Surface Pressure 
!            PSPSPDG - Pressure departure variable columns 
!            PSPSVDG - Vertical divergence variable columns
!            KSZNISNAX     - Size of array NISNAX
!            NISNAX        - NSMAX-IM for GM, NISNAX for LAM
!            PSPAUXG       - Auxilliary array for LIMPF case
!            PSPTNDSI_VORG - [D vor/Dt]_SI SI tendencies for DDH
!            PSPTNDSI_DIVG - [D div/Dt]_SI SI tendencies for DDH
!            PSPTNDSI_TG   - [D T/Dt]_SI SI tendencies for DDH
!            PSPTNDSI_SPDG - Pressure departure variable (Qcha) SI tendencies for DDH
!            PSPTNDSI_SVDG - Vertical divergence variable (d4) SI tendencies for DDH
!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-11-24 (before 1997 spcsi.F was part of spc.F)

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      N.Wedi        08-Mar-2005 remove mass correction      
!      K.Yessad 09-Dec-2004: move mass correction in SPCMASCOR + cleanings.
!      K. Yessad 15-May-2006: memory optimisations for stretched geometry
!      N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!      K. Yessad (Aug 2009): remove LSITRIC option.
!      F. Voitus: add DDH diagnostics.
!      T.Wilhelmsson 09-09-25: Remove LFULLM requirement for LIMPF
!      K. Yessad (Feb 2012): tests on LL3D, LLDOSI in the caller, simplifications.
!      P. Marguinaud (Nov 2012): Fix unallocated array arguments
!      P. Marguinaud (Sep 2012) : Make PSPAUXG optional
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden (May 2016): Removed redundant geometry arguments
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMMP0       , ONLY : MYSETV
USE YOMDYN       , ONLY : TDYN
USE YOMDYNA      , ONLY : TDYNA
USE YOMLDDH      , ONLY : TLDDH
USE YOMRIP       , ONLY : TRIP
USE YOMCST       , ONLY : TCST
USE SIGAM_MOD    , ONLY : SIGAM_GP_OPENMP 
USE SITNU_MOD    , ONLY : SITNU_GP_OPENMP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TCST)         ,INTENT(IN)               :: YDCST
TYPE(GEOMETRY)     ,INTENT(IN)               :: YDGEOMETRY
TYPE(TLDDH)        ,INTENT(IN)               :: YDLDDH
TYPE(TRIP)         ,INTENT(IN)               :: YDRIP
TYPE(TDYN)         ,INTENT(IN)               :: YDDYN
TYPE(TDYNA)        ,INTENT(IN)               :: YDDYNA
INTEGER(KIND=JPIM) ,INTENT(IN)               :: KM
INTEGER(KIND=JPIM) ,INTENT(IN)               :: KMLOC
INTEGER(KIND=JPIM) ,INTENT(IN)               :: KSTA 
INTEGER(KIND=JPIM) ,INTENT(IN)               :: KEND 
LOGICAL            ,INTENT(IN)               :: LDONEM
LOGICAL            ,INTENT(IN)               :: LDOHD
LOGICAL            ,INTENT(IN)               :: LESIDG
REAL(KIND=JPRB)    ,INTENT(IN)               :: PLAPDI(:) 
REAL(KIND=JPRB)    ,INTENT(IN)               :: PLAPIN(:) 
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPVORG(:,:) 
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPDIVG(:,:) 
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPTG(:,:) 
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPSPG(:) 
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPSPDG(:,:)
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPSVDG(:,:)
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPTNDSI_VORG(:,:)
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPTNDSI_DIVG(:,:)
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPTNDSI_TG(:,:)
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPTNDSI_SPDG(:,:)
REAL(KIND=JPRB)    ,INTENT(INOUT)            :: PSPTNDSI_SVDG(:,:)
INTEGER(KIND=JPIM) ,INTENT(IN)               :: KSZNISNAX
INTEGER(KIND=JPIM) ,INTENT(IN)               :: NISNAX(0:KSZNISNAX)
REAL(KIND=JPRB)    ,INTENT(IN)               :: PSPAUXG(:,:) 
INTEGER(KIND=JPIM) ,INTENT(IN)      :: ILEN1
INTEGER(KIND=JPIM) ,INTENT(IN)      :: ILEN2
REAL(KIND=JPRB)    ,INTENT(IN)      :: SIHEGTRA(:,:,:)
REAL(KIND=JPRB)    ,INTENT(IN)      :: SIHEG2TRA(YDGEOMETRY%YRDIM%NSMAX+1,&
                                          &YDGEOMETRY%YRDIMV%NFLEVG,2:3)
REAL(KIND=JPRB)    ,INTENT(IN)      :: SIHEGBTRA(:,:,:)
REAL(KIND=JPRB)    ,INTENT(IN)      :: SIHEGB2TRA(YDGEOMETRY%YRDIM%NSMAX+1,&
                                          &YDGEOMETRY%YRDIMV%NFLEVG,2:3)
REAL(KIND=JPRB)    ,INTENT(IN)      :: SIMITRA(YDGEOMETRY%YRDIMV%NFLEVG,&
                                          &YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)    ,INTENT(IN)      :: SIMOTRA(YDGEOMETRY%YRDIMV%NFLEVG,&
                                                &YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)    ,INTENT(IN)      :: SIFACITRA(YDGEOMETRY%YRDIMV%NFLEVG,&
                                                &YDGEOMETRY%YRDIMV%NFLEVG)
!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSDIVP(KSTA:KEND,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSPDIVP(KSTA:KEND,YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZZSPDIVG(KSTA:KEND,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZZSPTG(KSTA:KEND,YDGEOMETRY%YRDIMV%NFLEVG)

!temporary workaround to ensure bit reproducibility!
REAL(KIND=JPRB) :: ZZBUFFIN(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZBUFFOUT(YDGEOMETRY%YRDIMV%NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZZBUFFINDYN(YDGEOMETRY%YRDIMV%NFLEVG,KEND+1) 
REAL(KIND=JPRB) :: ZZBUFFOUTDYN(YDGEOMETRY%YRDIMV%NFLEVG,KEND+1)
INTEGER(KIND=JPIM):: JSP1,JLEV1

REAL(KIND=JPRB) :: ZALPHA (KMLOC:YDGEOMETRY%YRDIM%NSMAX+1)
REAL(KIND=JPRB) :: ZDENIM (KMLOC:YDGEOMETRY%YRDIM%NSMAX+1)
REAL(KIND=JPRB) :: ZEPSI  (KMLOC:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) :: ZFPLUS (KMLOC:YDGEOMETRY%YRDIM%NSMAX+1)
REAL(KIND=JPRB) :: ZFMINUS(KMLOC:YDGEOMETRY%YRDIM%NSMAX+1)
REAL(KIND=JPRB) :: ZEM, ZAL, ZEN, ZF, ZTEMP, ILO, JL 

REAL(KIND=JPRB) :: ZSDIV  (KSTA:KEND,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZHELP  (KSTA:KEND,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZST    (KSTA:KEND,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSP    (       KSTA:KEND)

INTEGER(KIND=JPIM) :: ISPCOL, JLEV, JN, JSP,IOFF

REAL(KIND=JPRB), ALLOCATABLE :: ZPD(:), ZPE(:), ZPF(:)

REAL(KIND=JPRB) :: ZBDT, ZBDT2
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE,ZHOOK_HANDLE2
CHARACTER         :: CLSPCO
INTEGER(KIND=JPIM):: ILSPCO

!temporary workaround for bit reproducibility
CHARACTER         :: CLTPBC
INTEGER(KIND=JPIM):: ILTPBC
CHARACTER         :: CLAIFBC
INTEGER(KIND=JPIM):: ILAIFBC
CHARACTER         :: CLMXCP
INTEGER(KIND=JPIM):: ILMXCP

INTEGER(KIND=JPIM)::ISPCOL2,II
REAL(KIND=JPRB) :: ZBUFF(2*(YDGEOMETRY%YRDIM%NSMAX+1),YDGEOMETRY%YRDIMV%NFLEVG)

!     ------------------------------------------------------------------

#include "mxmaop2new.h"
#include "mxmaop2.h"
#include "abor1.intfb.h"
#include "simpliconew.h"
#include "spcimpfsolvenew.intfb.h"
#include "spcsidg_part0new.intfb.h"
#include "spcsidg_part1new.intfb.h"
#include "spcsidg_part2new.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SPCSINEW',0,ZHOOK_HANDLE)
CALL GET_ENVIRONMENT_VARIABLE("limpfnew",CLSPCO,ILSPCO)
IF (ILSPCO==0) CLSPCO='f'
CALL GET_ENVIRONMENT_VARIABLE("transposebitcomp",CLTPBC,ILTPBC)
IF (ILTPBC==0) CLTPBC='t'
CALL GET_ENVIRONMENT_VARIABLE("arrayifbitcomp",CLAIFBC,ILAIFBC)
IF (ILAIFBC==0) CLAIFBC='t'
CALL GET_ENVIRONMENT_VARIABLE("mxmaopcopie",CLMXCP,ILMXCP)
IF (ILMXCP==0) CLMXCP='f'
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP,  &
 & YDLAP=>YDGEOMETRY%YRLAP, YDSPGEOM=>YDGEOMETRY%YSPGEOM)
ASSOCIATE(NSMAX=>YDDIM%NSMAX, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL,&
 & LIMPF=>YDDYN%LIMPF, LSIDG=>YDDYN%LSIDG, RBTS2=>YDDYN%RBTS2, &
 & SIHEG=>YDDYN%SIHEG, SIHEG2=>YDDYN%SIHEG2, SIMI=>YDDYN%SIMI, SIMO=>YDDYN%SIMO, &
 & SIVP=>YDDYN%SIVP, &
 & RSTRET=>YDGEM%RSTRET, &
 & LRSIDDH=>YDLDDH%LRSIDDH, &
 & NPTRSV=>YDMP%NPTRSV, NPTRSVF=>YDMP%NPTRSVF, NSPEC2V=>YDMP%NSPEC2V, &
 & NSPEC2VF=>YDMP%NSPEC2VF,  NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2,&
 & TDT=>YDRIP%TDT, &
 & SCGMAP=>YDSPGEOM%SCGMAP,ESCGMAP=>YDSPGEOM%ESCGMAP)
!     ------------------------------------------------------------------

!*       0.    TESTINGS.
!              ---------

IF (LESIDG) THEN
  ALLOCATE(ZPD(1:YDGEOMETRY%YRDIM%NSPEC))
  ALLOCATE(ZPE(1:YDGEOMETRY%YRDIM%NSPEC))
  ALLOCATE(ZPF(1:YDGEOMETRY%YRDIM%NSPEC))
ENDIF

!     ------------------------------------------------------------------

!*       1.    MEMORY TRANSFER.
!              ----------------

IF (LRSIDDH) THEN
  ! DDH memory transfer
  PSPTNDSI_DIVG(KSTA:KEND,1:NFLEVG)=-PSPDIVG(KSTA:KEND,1:NFLEVG)
  PSPTNDSI_TG  (KSTA:KEND,1:NFLEVG)=-PSPTG  (KSTA:KEND,1:NFLEVG)
  !the case of surface pressure has not been treated yet
ENDIF
IF (LHOOK) CALL DR_HOOK('SPCSINEW_cp1',0,ZHOOK_HANDLE2)

!$OMP PARALLEL DO PRIVATE(JSP,JLEV) 
  DO JLEV=1,NFLEVG
    DO JSP=KSTA,KEND
      ZZSPDIVG(JSP,JLEV)=PSPDIVG(JSP,JLEV)
      ZZSPTG(JSP,JLEV)=PSPTG(JSP,JLEV)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

IF (LHOOK) CALL DR_HOOK('SPCSINEW_cp1',1,ZHOOK_HANDLE2)
!     ------------------------------------------------------------------

!*       2.    SEMI-IMPLICIT SPECTRAL COMPUTATIONS.
!              ------------------------------------

!*        2.1  Preliminary initialisations.
!modif deb
IF (LDONEM) THEN
  IOFF=NPTRSVF(MYSETV)-1
ELSE
  IOFF=NPTRSV(MYSETV)-1
ENDIF
!modif fin
ISPCOL=KEND-KSTA+1
ZBDT=RBTS2*TDT
ZBDT2=(ZBDT*RSTRET)**2

IF (LIMPF .AND. (.NOT. (CLSPCO=='f'))) THEN
  ZEM=REAL(KM,JPRB)
  ZAL=2.0_JPRB*ZBDT*YDCST%ROMEGA*ZEM
  ILO=KM
  IF (KM == 0) THEN
    ZALPHA(0)=0.0_JPRB
    ZDENIM(0)=0.0_JPRB
    ZEPSI(0)=0.0_JPRB
    ILO=1
  ENDIF
  DO JL=ILO,NSMAX
    ZEN=REAL(JL,JPRB)
    ZALPHA(JL)=ZAL/(ZEN*(ZEN+1.0_JPRB))
    ZDENIM(JL)=1.0_JPRB/(1.0_JPRB+ZALPHA(JL)**2)
    ZEPSI(JL)=SQRT((ZEN*ZEN-ZEM*ZEM)/(4.0_JPRB*ZEN*ZEN-1.0_JPRB))
  ENDDO
  ZALPHA(NSMAX+1)=0.0_JPRB
  ZDENIM(NSMAX+1)=0.0_JPRB

  IF (KM == 0) THEN
    ZFPLUS(0)=0.0_JPRB
    ZFMINUS(0)=0.0_JPRB
  ENDIF
  ZF=2.0_JPRB*ZBDT*YDCST%ROMEGA
  DO JL=ILO,NSMAX-1
    ZEN=REAL(JL,JPRB)
    ZFPLUS(JL)=ZF*ZEN*ZEPSI(JL+1)/(ZEN+1.0_JPRB)
    ZFMINUS(JL)=ZF*(ZEN+1.0_JPRB)*ZEPSI(JL)/ZEN
  ENDDO
  ZEN=REAL(NSMAX,JPRB)
  ZFPLUS(NSMAX)=0.0_JPRB
  ZFMINUS(NSMAX)=ZF*(ZEN+1.0_JPRB)*ZEPSI(NSMAX)/ZEN
  ZFPLUS(NSMAX+1)=0.0_JPRB
  ZFMINUS(NSMAX+1)=0.0_JPRB
ENDIF
!*        2.3  Computes right-hand side of Helmholtz equation.

IF( .NOT.LDONEM ) CALL GSTATS(1655,0) ! Main routines and loops in SIGAM chain are parallel

CALL SIGAM_GP_OPENMP(YDCST,YDGEOMETRY,YDDYN,ISPCOL,NFLEVG,1,ISPCOL,ZSDIV,ZZSPTG,PSPSPG(KSTA:KEND))

IF( .NOT.LDONEM ) CALL GSTATS(1655,1)

IF( .NOT.LDONEM ) CALL GSTATS(1656,0)

IF (LSIDG .OR. LESIDG) THEN
CALL SPCSIDG_PART0NEW(YDGEOMETRY, YDDYN, YDRIP, KSTA, KEND, ZSDIV,&
     &ZZSPDIVG, KM , IOFF, PLAPDI, PLAPIN)
ELSE

  ! Case of No Stretching
!$OMP PARALLEL DO PRIVATE(JSP,JLEV)
  DO JLEV=1,NFLEVG
    DO JSP=KSTA,KEND
      ZSDIV(JSP,JLEV)=ZZSPDIVG(JSP,JLEV)-ZBDT*PLAPDI(IOFF+JSP)*ZSDIV(JSP,JLEV)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

ENDIF

!        Add [F] * result to rhs of Helmholtz equation

IF (LIMPF) THEN
!$OMP PARALLEL DO PRIVATE(JSP,JLEV)
  DO JLEV=1,NFLEVG
    DO JSP=KSTA,KEND
      ZSDIV(JSP,JLEV)=ZSDIV(JSP,JLEV) + PSPAUXG(JSP,JLEV)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF
IF( .NOT.LDONEM ) CALL GSTATS(1656,1)

!*        2.4  Solve Helmholtz equation

!           Current space --> vertical eigenmodes space.

IF( .NOT.LDONEM ) CALL GSTATS(1660,0) ! MXMAOP Call to SGEMMX Parallelised

if (CLTPBC=='t') then
!temporary workaround for bit reproduibility
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP1,JLEV1)
DO JSP1=KSTA,KEND
  DO JLEV1=1,NFLEVG
    ZZBUFFIN(JLEV1,JSP1)=ZSDIV(JSP1,JLEV1)
  ENDDO
ENDDO
!$OMP END PARALLEL DO

if (CLAIFBC=='t') then
 if (CLMXCP=='t') then
  CALL MXMAOP2NEW(SIMI,1,NFLEVG,ZZBUFFIN,1,NFLEVG,ZZBUFFOUTDYN(:,KSTA:KEND),1,NFLEVG,&
   & NFLEVG,NFLEVG,ISPCOL)
 else
  CALL MXMAOP2(SIMI,1,NFLEVG,ZZBUFFIN,1,NFLEVG,ZZBUFFOUTDYN(:,KSTA:KEND),1,NFLEVG,&
   & NFLEVG,NFLEVG,ISPCOL)
 endif
else
 if (CLMXCP=='t') then
  CALL MXMAOP2NEW(SIMI,1,NFLEVG,ZZBUFFIN,1,NFLEVG,ZZBUFFOUT,1,NFLEVG,&
   & NFLEVG,NFLEVG,ISPCOL)
 else
  CALL MXMAOP2(SIMI,1,NFLEVG,ZZBUFFIN,1,NFLEVG,ZZBUFFOUT,1,NFLEVG,&
   & NFLEVG,NFLEVG,ISPCOL)
 endif
endif

if (CLAIFBC=='t') then
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP1,JLEV1)
DO JSP1=KSTA,KEND
  DO JLEV1=1,NFLEVG
      ZSDIVP(JSP1,JLEV1)=ZZBUFFOUTDYN(JLEV1,JSP1)
  ENDDO
ENDDO
!$OMP END PARALLEL DO
else
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP1,JLEV1)
DO JSP1=KSTA,KEND
  DO JLEV1=1,NFLEVG
      ZSDIVP(JSP1,JLEV1)=ZZBUFFOUT(JLEV1,JSP1)
  ENDDO
ENDDO
!$OMP END PARALLEL DO
endif

else
!roundup differences due to matrix transpose
 CALL MXMAOP2(ZSDIV,1,ISPCOL,SIMITRA,1,NFLEVG,ZSDIVP,1,ISPCOL,&
 & ISPCOL,NFLEVG,NFLEVG) 

endif

IF( .NOT.LDONEM ) CALL GSTATS(1660,1)

IF (LSIDG .OR. LESIDG) THEN

    CALL SPCSIDG_PART1NEW(YDGEOMETRY,YDDYN,KSTA,KEND,ZSDIVP,&
         &ZSPDIVP,KM,KMLOC,LSIDG,KSZNISNAX,NISNAX,SIHEGTRA,SIHEG2TRA)

ELSE
  !             Case with NO Stretching :

  IF (LIMPF) THEN

    !               Solve complex pentadiagonal system
    if (CLSPCO=='t') then

      CALL SIMPLICONEW(KM,NSMAX,NFLEVG,NFLEVG,ZALPHA(KM),&
       & ZDENIM(KM),ZFPLUS(KM),ZFMINUS(KM),SIVP,YDLAP%RLAPDI(0:NSMAX),&
       & ZBDT2,ZSDIVP,ZSPDIVP)

    else

      CALL SPCIMPFSOLVENEW(YDGEOMETRY,YDRIP,YDDYN,YDDYNA%LNHDYN,YDDYNA%LNHX,LDONEM,&
        &ZSDIVP,ZSPDIVP)

    endif
  ELSE

    !                 Inversion of a diagonal system (Helmholtz equation)
    !                 --> (SIMI*DIVprim(t+dt)).
    !$OMP PARALLEL DO PRIVATE(JLEV,JSP)
    DO JLEV=1,NFLEVG
      DO JSP=KSTA,KEND
        ZSPDIVP(JSP,JLEV)=ZSDIVP(JSP,JLEV)&
         & /(1.0_JPRB-ZBDT2*SIVP(JLEV)*PLAPDI(IOFF+JSP))  
      ENDDO
    ENDDO
    !$OMP END PARALLEL DO
!paralléliser ?
  ENDIF
ENDIF

!           Vertical eigenmodes space --> current space.

IF( .NOT.LDONEM ) CALL GSTATS(1660,0) ! MXMAOP Calls SGEMMX in parallel region

if (CLTPBC=='t') then
!temporary workaround for bit reproducibility
if (CLAIFBC=='t') then
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP1,JLEV1)
DO JSP1=KSTA,KEND
  DO JLEV1=1,NFLEVG
      ZZBUFFINDYN(JLEV1,JSP1)=ZSPDIVP(JSP1,JLEV1)
  ENDDO
ENDDO
!$OMP END PARALLEL DO 
else
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP1,JLEV1)
DO JSP1=KSTA,KEND
  DO JLEV1=1,NFLEVG
      ZZBUFFIN(JLEV1,JSP1)=ZSPDIVP(JSP1,JLEV1)
  ENDDO
ENDDO
!$OMP END PARALLEL DO
endif

 if (CLAIFBC=='t') then
 if (CLMXCP=='t') then
  CALL MXMAOP2NEW(SIMO,1,NFLEVG,ZZBUFFINDYN(:,KSTA:KEND),1,NFLEVG,ZZBUFFOUTDYN(:,KSTA:KEND),1,NFLEVG,&
   & NFLEVG,NFLEVG,ISPCOL)
 else
  CALL MXMAOP2(SIMO,1,NFLEVG,ZZBUFFINDYN(:,KSTA:KEND),1,NFLEVG,ZZBUFFOUTDYN(:,KSTA:KEND),1,NFLEVG,&
   & NFLEVG,NFLEVG,ISPCOL)
 endif
 else
 if (CLMXCP=='t') then
  CALL MXMAOP2NEW(SIMO,1,NFLEVG,ZZBUFFIN,1,NFLEVG,ZZBUFFOUT,1,NFLEVG,&
   & NFLEVG,NFLEVG,ISPCOL)
 else
  CALL MXMAOP2(SIMO,1,NFLEVG,ZZBUFFIN,1,NFLEVG,ZZBUFFOUT,1,NFLEVG,&
   & NFLEVG,NFLEVG,ISPCOL)
 endif
 endif

if (CLAIFBC=='t') then
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP1,JLEV1)
DO JSP1=KSTA,KEND
  DO JLEV1=1,NFLEVG
    ZZSPDIVG(JSP1,JLEV1)=ZZBUFFOUTDYN(JLEV1,JSP1)
  ENDDO
ENDDO
!$OMP END PARALLEL DO
else
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP1,JLEV1)
DO JSP1=KSTA,KEND
  DO JLEV1=1,NFLEVG
    ZZSPDIVG(JSP1,JLEV1)=ZZBUFFOUT(JLEV1,JSP1)
  ENDDO
ENDDO
!$OMP END PARALLEL DO
endif

else
!roundup differences due to matrix transpose
 CALL MXMAOP2(ZSPDIVP,1,ISPCOL,SIMOTRA,1,NFLEVG,ZZSPDIVG,1,&
  & ISPCOL,ISPCOL,NFLEVG,NFLEVG) 

endif
IF( .NOT.LDONEM ) CALL GSTATS(1660,1)

IF (LSIDG) THEN

  CALL SPCSIDG_PART2NEW(YDGEOMETRY,KSTA,KEND,ZZSPDIVG,ZHELP,&
    &KM,KMLOC,LSIDG,KSZNISNAX,NISNAX,SCGMAP(:,1),SCGMAP(:,2),SCGMAP(:,3))

ELSEIF (LESIDG) THEN

   DO JN=1,YDGEOMETRY%YRDIM%NSPEC
    ZPD(JN)=ESCGMAP(1) 
    ZPE(JN)=ESCGMAP(2)
    ZPF(JN)=ESCGMAP(3)
  ENDDO
  CALL SPCSIDG_PART2NEW(YDGEOMETRY,KSTA,KEND,ZZSPDIVG,ZHELP,&
    &KM,KMLOC,.FALSE.,KSZNISNAX,NISNAX,ZPD,ZPE,ZPF)

ELSE

  !       ZSPDIV=(DIVprim(t+dt)) --> ZSPDIVG=(GMBAR**2 * DIVprim(t+dt)) .

  IF( .NOT.LDONEM ) CALL GSTATS(1656,0)
IF (LHOOK) CALL DR_HOOK('BOUCLE_SIMPLE',0,ZHOOK_HANDLE2)
!$OMP PARALLEL DO PRIVATE(JSP,JLEV)
  DO JLEV=1,NFLEVG
    DO JSP=KSTA,KEND
      ZHELP(JSP,JLEV)=ZZSPDIVG(JSP,JLEV)*RSTRET*RSTRET
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
IF (LHOOK) CALL DR_HOOK('BOUCLE_SIMPLE',1,ZHOOK_HANDLE2)
  IF( .NOT.LDONEM ) CALL GSTATS(1656,1)

ENDIF

!       If LSIDG:
!         (GM**2 * DIVprim(t+dt)) --> [ tau * (GM**2 * DIVprim(t+dt)) ]
!                                 and [  nu * (GM**2 * DIVprim(t+dt)) ]
!       or if not LSIDG:
!         (GMBAR**2 * DIVprim(t+dt)) --> [ tau * (GMBAR**2 * DIVprim(t+dt)) ]
!                                    and [  nu * (GMBAR**2 * DIVprim(t+dt)) ]

IF( .NOT.LDONEM ) CALL GSTATS(1657,0)  ! Main routines and loops in SITNU chain are parallel

CALL SITNU_GP_OPENMP(YDCST,YDGEOMETRY,YDDYN,ISPCOL,NFLEVG,1,ISPCOL,ZHELP,ZST,ZSP)

IF( .NOT.LDONEM ) CALL GSTATS(1657,1)

!*       2.5  Increment Temperature and surface pressure

IF( .NOT.LDONEM ) CALL GSTATS(1656,0)

!$OMP PARALLEL PRIVATE(JSP,JLEV)
!!$OMP DO
DO JLEV=1,NFLEVG
  PSPDIVG(KSTA:KEND,JLEV)=ZZSPDIVG(KSTA:KEND,JLEV)
  DO JSP=KSTA,KEND
    PSPTG(JSP,JLEV)=ZZSPTG(JSP,JLEV)-ZBDT*ZST(JSP,JLEV)
  ENDDO
ENDDO
!$OMP DO SIMD
DO JSP=KSTA,KEND
  PSPSPG(JSP)=PSPSPG(JSP)-ZBDT*ZSP(JSP)
ENDDO
!$OMP END PARALLEL

IF( .NOT.LDONEM ) CALL GSTATS(1656,1)

IF (LESIDG) THEN
  DEALLOCATE(ZPD,ZPE,ZPF)
ENDIF

!provisoire!
!DEALLOCATE(ZZBUFFINDYN)
!DEALLOCATE(ZZBUFFOUTDYN)
!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF SI TERM AT t+dt FOR DDH.
!              ---------------------------------------

IF (LRSIDDH) THEN
  PSPTNDSI_DIVG(1:NFLEVG,KSTA:KEND)=PSPTNDSI_DIVG(1:NFLEVG,KSTA:KEND)&
   & + PSPDIVG(1:NFLEVG,KSTA:KEND)
  PSPTNDSI_TG(1:NFLEVG,KSTA:KEND)=PSPTNDSI_TG(1:NFLEVG,KSTA:KEND)&
   & + PSPTG(1:NFLEVG,KSTA:KEND)
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPCSINEW',1,ZHOOK_HANDLE)
END SUBROUTINE SPCSINEW

