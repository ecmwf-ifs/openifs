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

SUBROUTINE CUMCPL(YDCST, YDCPG_OPTS, YDCPG_BNDS, YDRIP, YDPHY, YDMF_PHYS_OUT, PSTRTU, PSTRTV, PTSUR, &
& PUCLS, PVCLS)

!**** *CUMCPL* - CUMUL OF COUPLED FIELDS.

!     Purpose.
!     --------
!           DIAGNOSTICS OF PHYSICAL SURFACE FLUXES.

!**   Interface.
!     ----------
!        *CALL* *CUMCPL*

!        Explicit arguments :
!        --------------------

!       KLEVCO                 - dimension for PFRTH,PFRSO.
!       KSTA                   - first element of work.
!       KEND                   - last element of work.
!       KSTGLO                 - global offset.
!       KTS                    - NUMBER OF SURFACE TEMPERATURES (INPUT)
!       FLUXES COMING FROM THE PHYSICAL PARAMETERIZATIONS:

!       PSTRTU(NPROMM)              - FLUX TURBULENT DE QTE DE MVT "U" (INPUT)
!       PSTRTV(NPROMM)              - FLUX TURBULENT DE QTE DE MVT "V" (INPUT)
!       PFRTH (NPROMM,0:KLEVCO,KTS+1) - FLUX DE RAYONNEMENT THERMIQUE    (INPUT)
!       PFRSO (NPROMM,0:KLEVCO,KTS+1) - FLUX DE RAYONNEMENT SOLAIRE.     (INPUT)
!       PFCLL (NPROMM,KTS+1) - FLUX DE CHALEUR LATENTE EAU.     (INPUT)
!       PFCLN (NPROMM,KTS+1) - FLUX DE CHALEUR LATENTE NEIGE    (INPUT)
!       PFCS  (NPROMM,KTS+1) - FLUX DE CHALEUR SENSIBLE         (INPUT)
!       PFEVL (NPROMM,KTS+1) - FLUX D'EVAPORATION EAU           (INPUT)
!       PFEVN (NPROMM,KTS+1) - FLUX D'EVAPORATION NEIGE         (INPUT)
!       PFPLCL(NPROMM)              - PRECIP. CONVECTIVES LIQUIDES.    (INPUT)
!       PFPLCN(NPROMM)              - PRECIP. CONVECTIVES NEIGEUSES.   (INPUT)
!       PFPLSL(NPROMM)              - PRECIP. STRATIFORMES LIQUIDES.   (INPUT)
!       PFPLSN(NPROMM)              - PRECIP. STRATIFORMES NEIGEUSES.  (INPUT)
!       PRUISS(NPROMM)              - RUISSELLEMENT SURFACE            (INPUT)
!       PRUISP(NPROMM)              - RUISSELLEMENT PROFONDEUR         (INPUT)
!       PTSUR(NPROMM)               - TEMPERATURE SURFACE              (INPUT)
!       PDNSHF(NPROMM)              - DERIVATIVE OF NONSOLAR FLUX      (INPUT)
!       PALB(NPROMM)                - SURFACE ALBEDO                   (INPUT)
!       PUCLS(NPROMM)               - U-COMPONENT OF WIND AT 10 METERS (INPUT)
!       PVCLS(NPROMM)               - V-COMPONENT OF WIND AT 10 METERS (INPUT)
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        CNRM/GMGEC/EAC/JPh Piedelievre
!        Original : 00-11-29 from CUMCODM

!     Modifications.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     K. Yessad (Dec 2008): remove dummy CDLOCK + cleanings
!     A.Alias    13-Oct-2009 Add fields for IPCC AR5 (E.Maisonnave)
!     K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE PARKIND1         , ONLY : JPIM, JPRB
USE YOMHOOK          , ONLY : DR_HOOK, JPHOOK, LHOOK
USE CPG_OPTS_TYPE_MOD, ONLY : CPG_BNDS_TYPE, CPG_OPTS_TYPE
USE YOMCST           , ONLY : TCST
USE YOMRIP           , ONLY : TRIP
USE YOMCPL           , ONLY : FCCHAS, FCCHSS, FCHUML, FCHUMN, FCHUMS, FCRSOS, FCRUIS, FCSTSU, FCSTSV, FCSUBL, FCTSFL, FCTSTS, FCTSUR2, FCWIMO
USE YOMPHY           , ONLY : TPHY
USE MF_PHYS_TYPE_MOD , ONLY : MF_PHYS_OUT_TYPE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TCST)             ,INTENT(IN)  :: YDCST
TYPE(CPG_OPTS_TYPE)    ,INTENT(IN)  :: YDCPG_OPTS
TYPE(CPG_BNDS_TYPE)    ,INTENT(IN)  :: YDCPG_BNDS
TYPE(TRIP)             ,INTENT(IN)  :: YDRIP
TYPE(TPHY)             ,INTENT(IN)  :: YDPHY
TYPE(MF_PHYS_OUT_TYPE) ,INTENT(IN)  :: YDMF_PHYS_OUT
REAL(KIND=JPRB)        ,INTENT(IN)  :: PSTRTU(YDCPG_OPTS%KLON) 
REAL(KIND=JPRB)        ,INTENT(IN)  :: PSTRTV(YDCPG_OPTS%KLON) 
REAL(KIND=JPRB)        ,INTENT(IN)  :: PTSUR(YDCPG_OPTS%KLON) 
REAL(KIND=JPRB)        ,INTENT(IN)  :: PUCLS(YDCPG_OPTS%KLON)
REAL(KIND=JPRB)        ,INTENT(IN)  :: PVCLS(YDCPG_OPTS%KLON)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IBEG, IEND, ISTA, JROF, JTS

LOGICAL :: LL_LMCCIC
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CUMCPL', 0, ZHOOK_HANDLE)
ASSOCIATE(TSTEP=>YDRIP%TSTEP, NPROMM=>YDCPG_OPTS%KLON, LSOLV=>YDPHY%LSOLV)
!     ------------------------------------------------------------------

LL_LMCCIC=.TRUE.

!     CUMUL

ISTA=YDCPG_BNDS%KIDIA
IEND=YDCPG_BNDS%KFDIA
IBEG=YDCPG_BNDS%KSTGLO-1
DO JROF=ISTA,IEND
  FCSTSU(IBEG+JROF)=FCSTSU(IBEG+JROF)+PSTRTU(JROF)*TSTEP
  FCSTSV(IBEG+JROF)=FCSTSV(IBEG+JROF)+PSTRTV(JROF)*TSTEP
  IF(LSOLV) THEN
    FCRUIS(IBEG+JROF)=FCRUIS(IBEG+JROF)+YDMF_PHYS_OUT%RUISP(JROF)*TSTEP
  ELSE
    FCRUIS(IBEG+JROF)=FCRUIS(IBEG+JROF)+(YDMF_PHYS_OUT%RUISS(JROF)+YDMF_PHYS_OUT%RUISP(JROF))*TSTEP
  ENDIF
  FCHUML(IBEG+JROF)=FCHUML(IBEG+JROF)+(YDMF_PHYS_OUT%FPLCL(JROF,YDCPG_OPTS%KFLEVG)+YDMF_PHYS_OUT%FPLSL(JROF,YDCPG_OPTS%KFLEVG))*TSTEP
  FCHUMN(IBEG+JROF)=FCHUMN(IBEG+JROF)+(YDMF_PHYS_OUT%FPLCN(JROF,YDCPG_OPTS%KFLEVG)+YDMF_PHYS_OUT%FPLSN(JROF,YDCPG_OPTS%KFLEVG))*TSTEP
  FCTSUR2(IBEG+JROF)=FCTSUR2(IBEG+JROF)+(PTSUR(JROF)-YDCST%RTT)*TSTEP
  IF(LL_LMCCIC) THEN
! we store here the albedo and derivative of non solar heat flux
    FCTSTS(IBEG+JROF)=FCTSTS(IBEG+JROF)+YDMF_PHYS_OUT%ALB(JROF)*TSTEP
    FCTSFL(IBEG+JROF)=FCTSFL(IBEG+JROF)+YDMF_PHYS_OUT%DRNSHF(JROF)*TSTEP
  ELSE
! we store the temperature variance and covariance with heat flux
    FCTSTS(IBEG+JROF)=FCTSTS(IBEG+JROF)+(PTSUR(JROF)-YDCST%RTT)&
     & *(PTSUR(JROF)-YDCST%RTT)*TSTEP  
    FCTSFL(IBEG+JROF)=FCTSFL(IBEG+JROF)+(PTSUR(JROF)-YDCST%RTT)&
     & *(YDMF_PHYS_OUT%FRTH(JROF,YDCPG_OPTS%KFLEVG,1)+YDMF_PHYS_OUT%FCLL(JROF,1)+YDMF_PHYS_OUT%FCLN(JROF,1)&
     & +YDMF_PHYS_OUT%FCS(JROF,1))*TSTEP  
  ENDIF
  FCWIMO(IBEG+JROF)=FCWIMO(IBEG+JROF)+TSTEP*SQRT(PUCLS(JROF)*PUCLS(JROF)+&
                                             &  PVCLS(JROF)*PVCLS(JROF))
  FCSUBL(IBEG+JROF)=FCSUBL(IBEG+JROF)+TSTEP*YDMF_PHYS_OUT%FEVN(JROF,1)
ENDDO

DO JTS=1,YDCPG_OPTS%KTSSG+1
  DO JROF=ISTA,IEND
    FCCHAS(IBEG+JROF,JTS)=FCCHAS(IBEG+JROF,JTS)&
     & +(YDMF_PHYS_OUT%FRTH(JROF,YDCPG_OPTS%KFLEVG,JTS)+YDMF_PHYS_OUT%FCLL(JROF,JTS)&
     & + YDMF_PHYS_OUT%FCLN(JROF,JTS)+YDMF_PHYS_OUT%FCS(JROF,JTS))*TSTEP  
    FCRSOS(IBEG+JROF,JTS)=FCRSOS(IBEG+JROF,JTS)+YDMF_PHYS_OUT%FRSO(JROF,YDCPG_OPTS%KFLEVG,JTS)*TSTEP
    FCHUMS(IBEG+JROF,JTS)=FCHUMS(IBEG+JROF,JTS)&
     & +(YDMF_PHYS_OUT%FPLCL(JROF,YDCPG_OPTS%KFLEVG)+YDMF_PHYS_OUT%FPLCN(JROF,YDCPG_OPTS%KFLEVG)+YDMF_PHYS_OUT%FPLSL(JROF,YDCPG_OPTS%KFLEVG)+YDMF_PHYS_OUT%FPLSN(JROF,YDCPG_OPTS%KFLEVG)&
     & + YDMF_PHYS_OUT%FEVL(JROF,JTS)+YDMF_PHYS_OUT%FEVN(JROF,JTS))*TSTEP  
    IF(LL_LMCCIC) THEN
! CA2 modif Laurent Terray=====> we store here the evaporation
      FCCHSS(IBEG+JROF,JTS)=FCCHSS(IBEG+JROF,JTS)&
       & +(YDMF_PHYS_OUT%FEVL(JROF,JTS)+YDMF_PHYS_OUT%FEVN(JROF,JTS))*TSTEP  
    ELSE
! we store the sensible heat flux
      FCCHSS(IBEG+JROF,JTS)=FCCHSS(IBEG+JROF,JTS)+YDMF_PHYS_OUT%FCS(JROF,JTS)*TSTEP
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CUMCPL', 1, ZHOOK_HANDLE)
END SUBROUTINE CUMCPL

