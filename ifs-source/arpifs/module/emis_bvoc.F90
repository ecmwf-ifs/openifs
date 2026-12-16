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

MODULE EMIS_BVOC

!!****  * MODULE EMIS_BVOC
!!
!!     declare field definition and switches for online biogenic emissions computation
!!
!!    AUTHOR
!!    ------
!!    V. Huijnen (KNMI)
!!
!!
!!    MODIFICATIONS
!!    -------------
!!    Original   Oct 2022
!!
!!-------------------------------------------------------------------------------

USE  PARKIND1 ,ONLY : JPIM, JPRB

IMPLICIT NONE
SAVE


  !-----------------------------------------------------------------------
  ! Emission configuration switches (TBC) - 
  !-----------------------------------------------------------------------
  ! LBVOC_EMIS: Copy of swith LCHEM_ONLINE_BVOC
  LOGICAL  ::  LBVOC_EMIS = .FALSE.
   
  ! Number of emission fields possibly available 
  INTEGER (KIND=JPIM), PARAMETER :: NEMIS_BVOC_DEFAULT = 10_JPIM
  ! Max. number of trace gases in the mechanism that depend on a single BVOC emission output
  INTEGER (KIND=JPIM), PARAMETER :: NEMIS_LUMP_DEFAULT = 10_JPIM

  ! Number of emission fields actually to be ported to and from ECLand. 
  ! Default is one, but if actually used it should be the same or less than NEMIS_BVOC_DEFAULT
  INTEGER (KIND=JPIM) :: NEMIS_BVOC = 1
  !-----------------------------------------------------------------------
  !     Emission field names
  !-----------------------------------------------------------------------
  CHARACTER(len=8), DIMENSION(NEMIS_BVOC_DEFAULT) :: EMIS_BVOC_NAMES= &
     & (/'    ISOP' & !1  isoprene
     &  ,'    APIN' & !2  alpha-pinene
     &  ,'    BPIN' & !3  beta-pinene
     &  ,'   OTERP' & !4  Other monoterpenes
     &  ,'   CH3OH' & !5  methanol
     &  ,'CH3COCH3' & !6  acetone
     &  ,'      CO' & !7  carbon monoxide
     &  ,'STRESVOC' & !8  Stress VOC
     &  ,'BIDIRVOC' & !9  Bidirectional VOC
     &  ,'OTHERVOC'/) !10 Other VOC
     

  !-----------------------------------------------------------------------
  !     Emission field indices
  !-----------------------------------------------------------------------
  INTEGER (KIND=JPIM), PARAMETER :: IISOP_BVOC=1
  INTEGER (KIND=JPIM), PARAMETER :: IAPIN_BVOC=2
  INTEGER (KIND=JPIM), PARAMETER :: IBPIN_BVOC=3
  INTEGER (KIND=JPIM), PARAMETER :: IOTERP_BVOC=4
  INTEGER (KIND=JPIM), PARAMETER :: ICH3OH_BVOC=5
  INTEGER (KIND=JPIM), PARAMETER :: IACET_BVOC=6
  INTEGER (KIND=JPIM), PARAMETER :: ICO_BVOC=7
  INTEGER (KIND=JPIM), PARAMETER :: ISTRESS_BVOC=8
  INTEGER (KIND=JPIM), PARAMETER :: IBIDIR_BVOC=9
  INTEGER (KIND=JPIM), PARAMETER :: IOTHER_BVOC=10

  !-----------------------------------------------------------------------
  !     Conversion table between BVOC module output and tracers in chemistry scheme
  !-----------------------------------------------------------------------
  INTEGER (KIND=JPIM), DIMENSION(NEMIS_LUMP_DEFAULT,NEMIS_BVOC_DEFAULT) :: BVOC_TO_CHEM
  REAL    (KIND=JPRB), DIMENSION(NEMIS_LUMP_DEFAULT,NEMIS_BVOC_DEFAULT) :: BVOC_TO_CHEM_FRAC
  INTEGER (KIND=JPIM), DIMENSION(NEMIS_BVOC_DEFAULT) :: NBVOC_TO_CHEM

  !-----------------------------------------------------------------------
  !    Number of days for LAI from previous time step
  !-----------------------------------------------------------------------
  INTEGER (KIND=JPIM) :: DELTA_DAY_LAI_EMIS_BVOC



END MODULE EMIS_BVOC
