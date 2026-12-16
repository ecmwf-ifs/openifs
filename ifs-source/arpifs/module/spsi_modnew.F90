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

MODULE SPSI_MODNEW
  IMPLICIT NONE
  ABSTRACT INTERFACE
    SUBROUTINE SPNSI(&
   ! --- INPUT -----------------------------------------------------------------
   & YDCST,YDGEOMETRY,YDLDDH,YDRIP,YDDYN,YDDYNA,KM,KMLOC,KSTA,KEND,LDONEM,LDOHD,&
   & LESIDG,PLAPDI,PLAPIN,&
   ! --- INOUT -----------------------------------------------------------------
   & PSPVORG,PSPDIVG,PSPTG,PSPSPG,PSPSPDG,PSPSVDG,&
   & PSPTNDSI_VORG,PSPTNDSI_DIVG,PSPTNDSI_TG,PSPTNDSI_SPDG,PSPTNDSI_SVDG,&
   & KSZNISNAX,NISNAX,PSPAUXG,&
   & ILEN1,ILEN2,SIHEGTRA,SIHEG2TRA,SIHEGBTRA,SIHEGB2TRA,&
   & SIMITRA,SIMOTRA,SIFACITRA)
      USE GEOMETRY_MOD , ONLY : GEOMETRY
      USE PARKIND1     , ONLY : JPIM, JPRB
      USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
      USE YOMMP0       , ONLY : MYSETV
      USE YOMDYN       , ONLY : TDYN
      USE YOMDYNA      , ONLY : TDYNA
      USE YOMLDDH      , ONLY : TLDDH
      USE YOMRIP       , ONLY : TRIP
      USE YOMCST       , ONLY : TCST
      TYPE(TCST)         ,INTENT(IN)      :: YDCST
      TYPE(GEOMETRY)     ,INTENT(IN)      :: YDGEOMETRY
      TYPE(TLDDH)        ,INTENT(IN)      :: YDLDDH
      TYPE(TRIP)         ,INTENT(IN)      :: YDRIP
      TYPE(TDYN)         ,INTENT(IN)      :: YDDYN
      TYPE(TDYNA)        ,INTENT(IN)      :: YDDYNA
      INTEGER(KIND=JPIM) ,INTENT(IN)      :: KM
      INTEGER(KIND=JPIM) ,INTENT(IN)      :: KMLOC
      INTEGER(KIND=JPIM) ,INTENT(IN)      :: KSTA 
      INTEGER(KIND=JPIM) ,INTENT(IN)      :: KEND 
      LOGICAL            ,INTENT(IN)      :: LDONEM
      LOGICAL            ,INTENT(IN)      :: LDOHD
      LOGICAL            ,INTENT(IN)      :: LESIDG
      REAL(KIND=JPRB)    ,INTENT(IN)      :: PLAPDI(:) 
      REAL(KIND=JPRB)    ,INTENT(IN)      :: PLAPIN(:) 
      REAL(KIND=JPRB)    ,INTENT(INOUT)   :: PSPVORG(:,:) 
      REAL(KIND=JPRB)    ,INTENT(INOUT)   :: PSPDIVG(:,:) 
      REAL(KIND=JPRB)    ,INTENT(INOUT)   :: PSPTG(:,:) 
      REAL(KIND=JPRB)    ,INTENT(INOUT)   :: PSPSPG(:) 
      REAL(KIND=JPRB)    ,INTENT(INOUT)   :: PSPSPDG(:,:)
      REAL(KIND=JPRB)    ,INTENT(INOUT)   :: PSPSVDG(:,:)
      REAL(KIND=JPRB)    ,INTENT(INOUT)   :: PSPTNDSI_VORG(:,:)
      REAL(KIND=JPRB)    ,INTENT(INOUT)   :: PSPTNDSI_DIVG(:,:)
      REAL(KIND=JPRB)    ,INTENT(INOUT)   :: PSPTNDSI_TG(:,:)
      REAL(KIND=JPRB)    ,INTENT(INOUT)   :: PSPTNDSI_SPDG(:,:)
      REAL(KIND=JPRB)    ,INTENT(INOUT)   :: PSPTNDSI_SVDG(:,:)
      INTEGER(KIND=JPIM) ,INTENT(IN)      :: KSZNISNAX
      INTEGER(KIND=JPIM) ,INTENT(IN)      :: NISNAX(0:KSZNISNAX)
      REAL(KIND=JPRB)    ,INTENT(IN)      :: PSPAUXG(:,:)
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

    END SUBROUTINE SPNSI
  END INTERFACE

END MODULE SPSI_MODNEW
