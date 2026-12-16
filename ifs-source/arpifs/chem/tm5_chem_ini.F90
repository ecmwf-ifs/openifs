! (C) Copyright 2009- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE TM5_CHEM_INI(YGFL,YDCHEM,YDCOMPO)

!**   DESCRIPTION 
!     ----------
!
!   TM5 routine for IFS chemistry: Checking tracer indices,
!      and initialization of 
!      - chem-rates lookup-table
!      - photolysis lookup-table
!      - chemistry budget preparations
!      - stratospheric boundary conditions for CH4
!      - stratospheric HNO3 BC  
!      - preparation of computation of heterogeneous rates for n2o5 (outdated).
!
!
!**   INTERFACE.
!     ----------
!          *CHEM_TM5* IS CALLED FROM *CHEM_MAIN*.

! INPUTS: none
! -------
!
! OUTPUTS: none
! -------
!
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2009-09-10



USE YOM_YGFL , ONLY : TYPE_GFLD
USE YOMCHEM  , ONLY : TCHEM
USE YOMCOMPO , ONLY : TCOMPO
USE PARKIND1  ,ONLY : JPIM, JPRM, JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK, JPHOOK


IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

!INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON , KLEV


! * LOCAL 
TYPE(TYPE_GFLD),INTENT(IN)      :: YGFL
TYPE(TCHEM),    INTENT(IN)      :: YDCHEM
TYPE(TCOMPO),   INTENT(IN)      :: YDCOMPO
REAL(KIND=JPHOOK)               :: ZHOOK_HANDLE


!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
#include "abor1.intfb.h"
#include "tm5_inirates.intfb.h"

! chemistry scheme name - this will later also come from external input

IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI',0,ZHOOK_HANDLE)

 ! Some checking
 CALL TRACER_IDX_CHECK(YGFL,YDCHEM,YDCOMPO)

 ! Prepare / READ in photolysis table
 CALL PHOTOLYSIS_INI

 ! initialize table needed for budget evaluation
 CALL IFS_INI_BUDGET(YGFL,YDCHEM)

 ! Calculate look up tables rate constants
 CALL TM5_INIRATES

 ! climatological stratospheric boundary conditions for HNO3 and CH4
 CALL BOUNDARY_HNO3

 CALL BOUNDARY_CH4STRAT

IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI',1,ZHOOK_HANDLE)

CONTAINS

!       CHeck correct tracer indices
!       -----------------------------------------------------------
SUBROUTINE TRACER_IDX_CHECK(YGFL,YDCHEM, YDCOMPO)


USE TM5_TRACERS    , ONLY : &
 &  IO3,      IH2O2,    ICH4,    ICO,     INOX,  INO3_A,   IPSC,   IPB210,    &
 &  IHNO3,    ICH3O2H,  ICH2O,   IPAR,    IETH,  IOLE,     IALD2,  IPAN,      &
 &  IROOH,    ICH3O2NO2,IORGNTR, IISOP,   ISO2,  IDMS,     INH3,   ISO4,      &
 &  INH4,     IMSA,     IMGLY,   IO3S,    IRN222,INO,      IHO2,   ICH3O2,    &
 &  IOH,      IHONO,    INO2,    INO3,    IN2O5, IHNO4,    IC2O3,  IROR,      &
 &  IRXPAR,   IXO2,     IXO2N,   INH2,    ICH3OH,IHCOOH,   IMCOOH, IC2H6,     &
 &  IETHOH,   IC3H8,    IC3H6,   ITERP,   IISPD, IACET,    IACO2,  IHYPROPO2, &
 &  IIC3H7O2, ISO3,     IHCN,    ICH3CN,  IXYL,  ITOL,     IAROO2, IHPALD1,   &
 &  IHPALD2,  IISOPOOH, IGLY,    IGLYALD, IHYAC, IISOPBO2, IISOPDO2, &
 &  ISOG1,    ISOG2A,   ISOG2B,  IVSO2

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY : TYPE_GFLD
USE YOMCHEM  , ONLY : TCHEM
USE YOMCOMPO , ONLY : TCOMPO

IMPLICIT NONE

! Local parameters

! * counters
TYPE(TYPE_GFLD),INTENT(IN)   :: YGFL
TYPE(TCHEM),    INTENT(IN)   :: YDCHEM
TYPE(TCOMPO),   INTENT(IN)   :: YDCOMPO

INTEGER(KIND=JPIM) :: JL
LOGICAL            :: LLFOUND,LLFOUND_B, LLFOUND_C
REAL(KIND=JPHOOK)                :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI:TRACER_IDX_CHECK',0,ZHOOK_HANDLE)
ASSOCIATE(NCHEM=>YGFL%NCHEM, YCHEM=>YGFL%YCHEM)
   DO JL = 1,NCHEM  
      LLFOUND = .FALSE.
     SELECT CASE ( TRIM( YCHEM(JL)%CNAME ) ) 
       CASE ('O3')    ; LLFOUND = ( IO3 == JL )
       CASE ('NOx')   ; LLFOUND = ( INOX ==  JL )
       CASE ('H2O2')  ; LLFOUND = (IH2O2 == JL ) 
       CASE ('CH4')   ; LLFOUND = (ICH4 == JL )
       CASE ('CO')    ; LLFOUND = (ICO == JL )      
       CASE ('HNO3')  ; LLFOUND = (IHNO3 == JL )
       CASE ('CH3OOH'); LLFOUND = (ICH3O2H == JL )
       CASE ('CH2O')  ; LLFOUND = (ICH2O == JL )
       CASE ('PAR')   ; LLFOUND = (IPAR == JL )
       CASE ('ETH','C2H4')   ; LLFOUND = (IETH == JL )
       CASE ('OLE')   ; LLFOUND = (IOLE == JL )
       CASE ('ALD2')  ; LLFOUND = (IALD2 == JL)
       CASE ('PAN')   ; LLFOUND = (IPAN == JL )
       CASE ('ROOH')  ; LLFOUND = (IROOH == JL)
       CASE ('ORGNTR','ONIT'); LLFOUND = (IORGNTR == JL )
       CASE ('CH3O2NO2'); LLFOUND = (ICH3O2NO2 == JL )
       CASE ('ISOP','C5H8')  ; LLFOUND = (IISOP == JL )
       CASE ('SO2')   ; LLFOUND = (ISO2 == JL )
       CASE ('SO3')   ; LLFOUND = (ISO3 == JL )
       CASE ('DMS')   ; LLFOUND = (IDMS == JL )
       CASE ('NH3')   ; LLFOUND = (INH3 == JL )
       CASE ('SO4')   ; LLFOUND = (ISO4 == JL )
       CASE ('NH4')   ; LLFOUND = (INH4 == JL )
       CASE ('MSA')   ; LLFOUND = (IMSA == JL )
       CASE ('MGLY','CH3COCHO')  ; LLFOUND = (IMGLY == JL )
       CASE ('O3S')   ; LLFOUND = (IO3S == JL )
       CASE ('Rn')    ; LLFOUND = (IRN222 == JL )
       CASE ('Pb')    ; LLFOUND = (IPB210 == JL )
       CASE ('NO')    ; LLFOUND = (INO == JL )
       CASE ('HO2')   ; LLFOUND = (IHO2 == JL )
       CASE ('CH3O2') ; LLFOUND = (ICH3O2 == JL )
       CASE ('OH')    ; LLFOUND = (IOH == JL )
       CASE ('NO2')   ; LLFOUND = (INO2 == JL )
       CASE ('NO3')   ; LLFOUND = (INO3 == JL )
       CASE ('HONO')  ; LLFOUND = (IHONO == JL )       
       CASE ('N2O5')  ; LLFOUND = (IN2O5 == JL )
       CASE ('HNO4','HO2NO2')  ; LLFOUND = (IHNO4 == JL )
       CASE ('C2O3')  ; LLFOUND = (IC2O3 == JL )
       CASE ('ROR')   ; LLFOUND = (IROR == JL )
       CASE ('RXPAR') ; LLFOUND = (IRXPAR == JL )
       CASE ('XO2')   ; LLFOUND = (IXO2 == JL )
       CASE ('XO2N')  ; LLFOUND = (IXO2N == JL )
       CASE ('NH2')   ; LLFOUND = (INH2 == JL )
       CASE ('PSC')   ; LLFOUND = (IPSC == JL )
       CASE ('CH3OH') ; LLFOUND = (ICH3OH == JL )
       CASE ('HCOOH') ; LLFOUND = (IHCOOH == JL )
       CASE ('MCOOH') ; LLFOUND = (IMCOOH == JL )
       CASE ('C2H6')  ; LLFOUND = (IC2H6 == JL )
       CASE ('ETHOH','C2H5OH')  ; LLFOUND = (IETHOH == JL )
       CASE ('C3H8')  ; LLFOUND = (IC3H8 == JL )
       CASE ('C3H6')  ; LLFOUND = (IC3H6 == JL )
       CASE ('TERP','C10H16')  ; LLFOUND = (ITERP == JL )
       CASE ('ISPD')  ; LLFOUND = (IISPD == JL )
       CASE ('NO3_A') ; LLFOUND = (INO3_A == JL )
       CASE ('ACET','CH3COCH3')    ; LLFOUND = (IACET == JL )
       CASE ('ACO2')     ; LLFOUND = (IACO2 == JL )
       CASE ('HYPROPO2') ; LLFOUND = (IHYPROPO2 == JL )
       CASE ('IC3H7O2')  ; LLFOUND = (IIC3H7O2 == JL )
       CASE ('HCN')     ; LLFOUND = (IHCN == JL )
       CASE ('CH3CN')   ; LLFOUND = (ICH3CN == JL )
       CASE ('XYL')     ; LLFOUND = (IXYL == JL )
       CASE ('TOL')     ; LLFOUND = (ITOL == JL )
       CASE ('AROO2')   ; LLFOUND = (IAROO2 == JL )
       CASE ('HPALD1')  ; LLFOUND = (IHPALD1 == JL )
       CASE ('HPALD2')  ; LLFOUND = (IHPALD2 == JL )
       CASE ('ISOPOOH') ; LLFOUND = (IISOPOOH == JL )
       CASE ('GLY')     ; LLFOUND = (IGLY == JL )
       CASE ('GLYALD')  ; LLFOUND = (IGLYALD == JL ) 
       CASE ('HYAC')    ; LLFOUND = (IHYAC == JL )
       CASE ('ISOPBO2') ; LLFOUND = (IISOPBO2 == JL ) 
       CASE ('ISOPDO2') ; LLFOUND = (IISOPDO2 == JL )                                                
       CASE ('SOG1')    ; LLFOUND = (iSOG1 == JL )
       CASE ('SOG2A')   ; LLFOUND = (iSOG2A == JL )
       CASE ('SOG2B')   ; LLFOUND = (iSOG2B == JL )
       CASE ('NOXA')    ; LLFOUND = .TRUE. 
       CASE ('CO_A_50') ; LLFOUND = .TRUE. 
       CASE ('CO_A_25') ; LLFOUND = .TRUE. 
       CASE ('PM10')    ; LLFOUND = .TRUE. 
       CASE ('PM25')    ; LLFOUND = .TRUE. 
       CASE ('VSO2') 
         LLFOUND = .TRUE.
         IVSO2 = JL
       CASE DEFAULT
         WRITE(NULOUT,*) 'ERROR tm5_chem_ini: no matching tracer name for '//TRIM(YCHEM(JL)%CNAME)
         CALL ABOR1('tm5_chem_ini: No matching tracer name available')
     END SELECT
 
     IF (.NOT. LLFOUND ) THEN 
       WRITE(NULOUT,*) 'ERROR tm5_chem_ini: Wrong tracer index or status for  '//TRIM(YCHEM(JL)%CNAME)
       CALL ABOR1('tm5_chem_ini: wrong tracer index tracer name')
     ENDIF   
  ENDDO

! Also various checks in the inverse: tracers present in input table file  
! This version also requires SO3 (not OCS!) available in the list of trace gases
  LLFOUND   = .FALSE.
  DO JL = 1, NCHEM
    IF (TRIM(YCHEM(JL)%CNAME) == 'SO3'  )   LLFOUND = .TRUE.
  ENDDO
  
  IF (.NOT. LLFOUND ) THEN
     CALL ABOR1('ERROR tm5_chem_ini: SO3 not defined in table-file')
  ENDIF   


! SOA chemistry also requires new XYL and TOL tracers
  LLFOUND   = .FALSE.
  LLFOUND_B = .FALSE.
  DO JL = 1, NCHEM
    IF (TRIM(YCHEM(JL)%CNAME) == 'XYL' )    LLFOUND  = .TRUE.
    IF (TRIM(YCHEM(JL)%CNAME) == 'TOL'  )    LLFOUND_B= .TRUE.
  ENDDO
  
  IF (YDCOMPO%LAERSOA .AND. YDCOMPO%LAERSOA_COUPLED) THEN
  
    LLFOUND   = .FALSE.
    LLFOUND_B = .FALSE.
    LLFOUND_C = .FALSE.
    DO JL = 1, NCHEM
      IF (TRIM(YCHEM(JL)%CNAME) == 'SOG1' )    LLFOUND  = .TRUE.
      IF (TRIM(YCHEM(JL)%CNAME) == 'SOG2A' )   LLFOUND_B= .TRUE.
      IF (TRIM(YCHEM(JL)%CNAME) == 'SOG2B'  )  LLFOUND_C= .TRUE.
    ENDDO
    IF (.NOT. LLFOUND .OR. .NOT. LLFOUND_B) THEN
       CALL ABOR1('ERROR tm5_chem_ini: SOG1 and/or SOG2A not defined in table-file, while LAERSOA=true')
     ENDIF   
    IF (.NOT. LLFOUND_C ) THEN
      CALL ABOR1('ERROR tm5_chem_ini: SOG2B not defined in table-file, while LAERSOA=true')
    ENDIF   
  ENDIF

! VSO2 tracer checking: Make sure to set the efold-time to zero, if running with CB05-chemistry
  IF (YDCHEM%LCHEM_VSO2_COUPLE ) THEN
    IF (IVSO2 > 0) THEN
      YCHEM(IVSO2)%REFOLD=0.0_JPRB
    ELSE
      CALL ABOR1('ERROR tm5_chem_ini: VSO2 coupling activated but no VSO2 tracer defined')
    ENDIF   
  ENDIF


END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI:TRACER_IDX_CHECK',1,ZHOOK_HANDLE)
END SUBROUTINE TRACER_IDX_CHECK


!       Initialize new photolysis routine
!       -----------------------------------------------------------
SUBROUTINE PHOTOLYSIS_INI
USE TM5_PHOTOLYSIS , ONLY : WAVE_FULL, DWAVE_FULL, WAVE, DWAVE, MAXWAV,  &
     &   NWAV_NO2,NWAV_CO,NWAV_HNO3,NWAV_O3,NWAV_PAN,NWAV_H2O2,NWAV_N2O5,NWAV_CH2O,&
     &   NWAV_NO3,NWAV_ACET, &
     &   CS_RAY, PHI0, RD, FLUX, NTEMP_MAX, &
     &   XS_O3_LOOK,XS_HNO3_LOOK,XS_PAN_LOOK,QY_O3_LOOK,XS_H2O2_LOOK, &
     &   XS_N2O5_LOOK,XS_NO2_LOOK,QY_NO2_LOOK,QY_CO_LOOK,XS_NO3_LOOK, XS_CH2O_LOOK, &
     &   A1_ACET,A2_ACET,A3_ACET,A4_ACET, &
     &   SCA,ABS_EFF, GFAC, EXT , PN_REF 
  
USE YOMLUN             , ONLY : NULOUT
USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK, JPHOOK

IMPLICIT NONE

! Local parameters
INTEGER(KIND=JPIM), PARAMETER  :: IUTMP=77
INTEGER(KIND=JPIM)             :: IK, IWAV, JL
REAL(KIND=JPRB)                :: ZWL,ZX
LOGICAL                        :: LLFILEOK
REAL(KIND=JPHOOK)                :: ZHOOK_HANDLE

!TM5 photolysis info file
CHARACTER(LEN=27) :: CL_TM5_PHOTO_LOOKUP='tropo_look_up_cbmhybrid.dat'
!TM5 extraterrestrial flux:
CHARACTER(LEN=21) :: CL_TM5_EXTRATERRESTRIAL='OMI.data.extraterrest'
!TM5 aerosol:
CHARACTER(LEN=18) :: CL_TM5_AEROSOL='aerosol_reduce.dat'
#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI:PHOTOLYSIS_INI',0,ZHOOK_HANDLE)

DO IK=1,13 
  WAVE_FULL(IK)=1._JPRB/(56250._JPRB-500._JPRB*IK) 
ENDDO 
          
DO IK=14,45 
 WAVE_FULL(IK)=1._JPRB/(49750._JPRB-(IK-13)*500._JPRB) 
ENDDO 

DO IK=46,68 
  WAVE_FULL(IK)=(266._JPRB+(IK-13))*1.E-7_JPRB
ENDDO 

DO IK=69,71 
  WAVE_FULL(IK)=(320.5_JPRB+2.*(IK-68))*1.E-7_JPRB 
ENDDO 
DO IK=72,176 
  WAVE_FULL(IK)=(325._JPRB+5._JPRB*(IK-71))*1.E-7_JPRB 
ENDDO 
   
DO IK=2,MAXWAV-1 
   DWAVE_FULL(IK)=0.5_JPRB*(WAVE_FULL(IK+1)-WAVE_FULL(IK-1))
ENDDO                 
DWAVE_FULL(1)    = DWAVE_FULL(2) 
DWAVE_FULL(MAXWAV) = DWAVE_FULL(MAXWAV-1) 
! select a subset from the full spctral grid to remove the first band      
WAVE=WAVE_FULL(14:135)
DWAVE=DWAVE_FULL(14:135)


!---------------------------------------------------------------------  
!     Rayleigh scattering cross sections                                
!     emp. formula of Nicolet   plan. space sci.32, 1467f (1984)        
!---------------------------------------------------------------------  
                                                                        
DO  IK=1,MAXWAV           
  ZWL=WAVE(IK)*1.E4_JPRB      
  ZX=0.389*ZWL+0.09426_JPRB/ZWL-0.3228_JPRB      
  CS_RAY(IK)=4.02E-28_JPRB/ZWL**(4._JPRB+ZX)     
ENDDO

!---------------------------------------------------------------------
!        QUANTUM YIELD OF METHYGLYOXAL S. KOCH and G. K. MOORTGAT       
!        J Phys Chem, 102, 9142-9153, 1998.
!
! JEW: the qy_ch3cocho array has been reduced to 52 bins to represent the pressure.
!      dep. spectral bins ONLY !!   
!---------------------------------------------------------------------

! Calculate co-efficients for METHYGLYOXAL qy outside loop
PHI0 = 1. 
RD = 0.      

! for wave < 380nm qy is essentially = 1.0.
DO IK = 1,39
  IF(IK<32) THEN
     PHI0(IK) = 1
  ELSEIF(IK>=32) THEN
     PHI0(IK) = 8.15E-9_JPRB * EXP(7131._JPRB/WAVE(IK+37_JPIM)*1.E-7_JPRB)
  ENDIF
  RD(IK)   = 7.34E-9_JPRB * EXP(8793._JPRB/WAVE(IK+37_JPIM)*1.E-7_JPRB)
ENDDO  
      
DO IK = 40,52
  PHI0(IK) = 3.63E-7_JPRB * EXP(5693._JPRB/WAVE(IK+37_JPIM)*1.E-7_JPRB) 
  RD(IK)   = 1.93E4_JPRB*EXP(-5639._JPRB/WAVE(IK+37_JPIM)*1.E-7_JPRB)
ENDDO  
   
!--------------------------------------------------------------         
!    Read and store temperature dependent cross-section values
!--------------------------------------------------------------         
LLFILEOK=.FALSE.
INQUIRE(FILE=TRIM(CL_TM5_PHOTO_LOOKUP),EXIST=LLFILEOK )
IF(.NOT. LLFILEOK)THEN
  WRITE(NULOUT,*) 'ERROR tm5_chem_ini: Cannot read TM5 file '//TRIM(CL_TM5_PHOTO_LOOKUP)
  CALL ABOR1('tm5_chem_ini: photo inputfile does not exist.')
ELSE
  WRITE(NULOUT,*) 'INFO tm5_chem_ini: Opening TM5 file '//TRIM(CL_TM5_PHOTO_LOOKUP) 
  OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
   & FILE=TRIM(CL_TM5_PHOTO_LOOKUP))          

READ(IUTMP,*)
READ(IUTMP,*)  
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*) (XS_O3_LOOK(IWAV,IK),IWAV=1,MAXWAV)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*) (XS_NO2_LOOK(IWAV,IK),IWAV=1,NWAV_NO2)
ENDDO 
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*) (XS_HNO3_LOOK(IWAV,IK),IWAV=1,NWAV_HNO3)
ENDDO 
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*) (XS_H2O2_LOOK(IWAV,IK),IWAV=1,NWAV_H2O2)
ENDDO 
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
 READ(IUTMP,*) (XS_N2O5_LOOK(IWAV,IK),IWAV=1,NWAV_N2O5)
ENDDO 
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
 READ(IUTMP,*) (XS_CH2O_LOOK(IWAV,IK),IWAV=1,NWAV_CH2O)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
 READ(IUTMP,*) (XS_PAN_LOOK(IWAV,IK),IWAV=1,NWAV_PAN)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
 READ(IUTMP,*) (XS_NO3_LOOK(IWAV,IK),IWAV=1,NWAV_NO3)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
 READ(IUTMP,*) (QY_O3_LOOK(IWAV,IK),IWAV=1,NWAV_O3)
ENDDO 
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*)(QY_NO2_LOOK(IWAV,IK),IWAV=1,NWAV_NO2)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*)(QY_CO_LOOK(IWAV,IK),IWAV=1,NWAV_CO)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*)(A1_ACET(IWAV,IK),IWAV=1,NWAV_ACET)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*)(A2_ACET(IWAV,IK),IWAV=1,NWAV_ACET)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*)(A3_ACET(IWAV,IK),IWAV=1,NWAV_ACET)
ENDDO
READ(IUTMP,*)
DO IK=1,NTEMP_MAX
  READ(IUTMP,*)(A4_ACET(IWAV,IK),IWAV=1,NWAV_ACET)
ENDDO      
CLOSE(IUTMP)
 
ENDIF
      
! put constants in correct units

A1_ACET=A1_ACET*1E-18_JPRB
A2_ACET=A2_ACET*1E-17_JPRB
A4_ACET=A4_ACET*1E-15_JPRB      
      
!--------------------------------------------------------------         
!    Read and store temperature dependent cross-section values
!    
!----- extraterrestrial flux from input file ------------------
LLFILEOK=.FALSE.
INQUIRE(FILE=TRIM(CL_TM5_EXTRATERRESTRIAL),EXIST=LLFILEOK )
IF(.NOT. LLFILEOK)THEN
  WRITE(NULOUT,*) 'ERROR tm5_chem_ini: Cannot read TM5 file '//TRIM(CL_TM5_EXTRATERRESTRIAL)
  CALL ABOR1('tm5_chem_ini: extraterrestrial inputfile does not exist.')
ELSE
  WRITE(NULOUT,*) 'INFO tm5_chem_ini: Opening TM5 file '//TRIM(CL_TM5_EXTRATERRESTRIAL) 
  OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
   & FILE=TRIM(CL_TM5_EXTRATERRESTRIAL))          
  READ(IUTMP,*)            
  READ(IUTMP,*) FLUX
  CLOSE(IUTMP)
ENDIF

      
!************************************************************************** 
!     aerosol data from: "Models for Aerosols of the Lower Atmosphere   
!     and the Effects of Humidity Variations on their Optical Properties
!     E. P. Shettle and R. W. Fenn (1979), Environmental Research Paper 
!     No. 676        
!************************************************************************** 
LLFILEOK=.FALSE.
INQUIRE(FILE=TRIM(CL_TM5_AEROSOL),EXIST=LLFILEOK )
IF(.NOT. LLFILEOK)THEN
  WRITE(NULOUT,*) 'ERROR tm5_chem_ini: Cannot read TM5 file '//TRIM(CL_TM5_AEROSOL)
  CALL ABOR1('tm5_chem_ini: aerosol inputfile does not exist.')
ELSE
  WRITE(NULOUT,*) 'INFO tm5_chem_ini: Opening TM5 file '//TRIM(CL_TM5_AEROSOL) 
  OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
   & FILE=TRIM(CL_TM5_AEROSOL))          
  DO JL = 1,4
    READ(IUTMP,*)
    DO IK = 1,8
      READ(IUTMP,*)
      READ(IUTMP,'(6(1X,F7.5))')(EXT(IWAV,IK,JL),IWAV=1,MAXWAV) 
      READ(IUTMP,'(6(1X,F7.5))')(ABS_EFF(IWAV,IK,JL),IWAV=1,MAXWAV)
      READ(IUTMP,'(6(1X,F7.5))')(GFAC(IWAV,IK,JL),IWAV=1,MAXWAV)
      DO IWAV=1,MAXWAV
        SCA(IWAV,IK,JL) = EXT(IWAV,IK,JL) - ABS_EFF(IWAV,IK,JL)
      ENDDO
    ENDDO
  ENDDO
  CLOSE(IUTMP) 

  DO IWAV=1,MAXWAV
    DO IK=1,8
      DO JL=1,4
        SCA(IWAV,IK,JL) = SCA(IWAV,IK,JL)/PN_REF(JL)*1.E-5_JPRB
        ABS_EFF(IWAV,IK,JL) = ABS_EFF(IWAV,IK,JL)/PN_REF(JL)*1.E-5_JPRB
      ENDDO 
    ENDDO 
  ENDDO      

ENDIF  

!VH - file format(6(1X,F7.5))

WRITE(NULOUT,*) 'INFO tm5_chem_ini: Finished reading TM5 photolysis input files ' 


IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI:PHOTOLYSIS_INI',1,ZHOOK_HANDLE)
END SUBROUTINE PHOTOLYSIS_INI



SUBROUTINE IFS_INI_BUDGET(YGFL,YDCHEM)

!**   DESCRIPTION 
!     ----------
!
!    routine for initializing the chemical budget information table
!
!
!
!**   INTERFACE.
!     ----------
!          *IFS_INI_BUDGET* IS CALLED FROM *TM5_CHEM_INI*.
!
USE TM5_TRACERS    , ONLY : &
 &  IO3,      IH2O2,   ICH4,     ICO,    IHNO3,   ICH3O2H,   ICH2O,    IPAR,      &
 &  IETH,     IOLE,    IALD2,    IPAN,   IROOH,   ICH3O2NO2, IORGNTR,  IISOP,     &
 &  ISO2,     IDMS,    INH3,     IMGLY,  IRN222,  INO,       IHO2,     IHONO,     &
 &  ICH3O2,   IOH,     INO2,     INO3,   IN2O5,   IHNO4,     IC2O3,    IROR,      &
 &  IRXPAR,   IXO2,    IXO2N,    INH2,   ICH3OH,  IHCOOH,    IMCOOH,   IC2H6,     &
 &  IETHOH,   IC3H8,   IC3H6,    ITERP,  IISPD,   IACET,     IACO2,    IHYPROPO2, &
 &  IIC3H7O2, ISO3,    IHCN,     ICH3CN, IXYL,    ITOL,      IAROO2,    &
 &  IHPALD1,  IHPALD2, IISOPOOH, IGLY,   IGLYALD, IHYAC,     IISOPBO2, IISOPDO2,  &
 &  ISOG2A
USE TM5_CHEM_MODULE    , ONLY : NRR, NRR_HET, NRJ, NREAC 

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK, JPHOOK
USE YOM_YGFL , ONLY : TYPE_GFLD
USE YOMCHEM  , ONLY : TCHEM

IMPLICIT NONE
! * LOCAL 
TYPE(TYPE_GFLD),INTENT(IN)      :: YGFL
TYPE(TCHEM),    INTENT(IN)      :: YDCHEM
REAL(KIND=JPHOOK)                 :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI:IFS_INI_BUDGET',0,ZHOOK_HANDLE)
ASSOCIATE(NCHEM=>YGFL%NCHEM, IHO2NO2=>IHNO4)


  NRR = RESHAPE((/& 
  &         INO     , IHO2     , ICH3O2    , INO2     , IHNO3    , INO2     , INO      , INO2     , IN2O5    , IHONO     , &
  &         INO     , IHO2NO2  , INO2      , IHO2NO2  , ICH3O2   , ICH3O2NO2, 1        , 1        , IO3      , ICO       , &
  &         IO3     , IH2O2    , ICH2O     , ICH4     , ICH3O2H  , IROOH    , ICH3O2   , ICH3O2   , ICH3O2   , IHO2      , &
  &         IHO2    , IOH      , ICH2O     , IALD2    , IALD2    , IC2O3    , IC2O3    , IPAN     , IC2O3    , IC2O3     , &
  &       IC2O3     , IPAR      , IROR     , IROR     , IOLE     , IO3      , INO3     , IETH     , IO3      , IMGLY     , &
  &       IISOP     , IO3       , INO3     , IXO2     , IXO2     , IXO2N    , IXO2     , IRXPAR   , IORGNTR  , IXO2N     , &
  &        IDMS     , IDMS      , IDMS     , ISO2     , INH3     , INH2     , INH2     , INH2    , INH2      , INH2      , &
  &        ICH3OH   , IHCOOH    , INO3     , INO3     , INO3     , INO3     , IMCOOH   , IC2H6   , IETHOH     ,IC3H8     , &
  &        IC3H6    , IO3       , INO3     , ITERP    , ITERP    , ITERP    , IISPD    , IISPD   , IISPD      ,IRN222    , &
  &        IO3      , 1        , IACET    , IACO2    , IACO2    , IACO2    , IACO2    , IXO2    , IXO2N      ,IIC3H7O2  , &
  &        IIC3H7O2 , IHYPROPO2, IHYPROPO2 , ISO2     , ISO3     ,  1       , IHCN     , ICH3CN   , ITOL      , IO3      , &
  &        INO3     , IXYL      , IO3      , INO3    , INO       , IAROO2   , IHO2     , IXO2      , IISOPBO2 , IISOPBO2 , &
  &        IISOPDO2 , IISOPDO2 , IISOPBO2 , IISOPBO2, IISOPDO2   , IISOPDO2 , IISOPOOH , IHPALD1   , IHPALD2  , IGLY     , &
  &        IGLYALD  , IHYAC    , ISOG2A   ,   &
         !second reaction partner (if monmolecular = 0)
  &         IO3     ,    INO    ,    INO    ,     IOH  ,    IOH   ,   IO3   , INO3     ,  INO3    ,      0  ,  IOH  , &
  &         IOH     ,    IOH    ,   IHO2    ,       0  ,   INO2   ,     0   ,    0     ,     0    ,   IHO2  ,  IOH  , &
  &         IOH     ,    IOH    ,    IOH    ,     IOH  ,    IOH   ,   IOH   , IHO2     ,  IHO2    , ICH3O2  ,  IOH  , &
  &         IHO2    ,       0   ,     INO3  ,     IOH  ,   INO3   ,   INO   ,   INO2   ,    0     ,  IC2O3  ,  IHO2 , &
  &         IHO2    ,     IOH   ,        0  ,       0  ,    IOH   ,  IOLE   ,   IOLE   ,   IOH    ,  IETH   ,  IOH  , &
  &          IOH    ,   IISOP   ,   IISOP   ,     INO  ,   IXO2   ,  INO    ,   IHO2   ,   IPAR   ,  IOH    ,  IHO2 , &
  &           IOH   ,     IOH   ,    INO3   ,     IOH  ,    IOH   ,  IOH    ,   INO    ,   INO2   ,   IHO2  ,  0    , &
  &            IOH  ,     IOH   ,     IHO2  ,  ICH3O2  ,  IC2O3   ,  IXO2   ,   IOH    ,   IOH    ,    IOH  ,  IOH  , &
  &            IOH  ,   IC3H6   ,    IC3H6  ,     IOH  ,    IO3   ,  INO3   ,   IOH    ,   IO3    ,   INO3  ,  0    , &
  &           0     ,       0   ,      IOH  ,    IHO2  , ICH3O2   ,   INO   ,  IXO2    ,   IXO2N  ,  IXO2N  ,  INO  , &
  &         IHO2    ,     INO   ,   IHO2    ,     IO3  ,      0   ,    IOH  ,     IOH  ,     IOH  ,     IOH ,  ITOL , &
  &         ITOL    ,     IOH   ,  IXYL     ,    IXYL  , IAROO2   ,  IAROO2 ,  IAROO2  ,  IAROO2  ,       0 ,    0  , &
  &             0   ,       0   ,  IHO2     ,     INO  ,   IHO2   ,   INO   ,     IOH  ,     IOH   ,    IOH ,  IOH  , &
  &           IOH   ,     IOH   ,  IOH      /),(/NREAC,2/))

  NRR_HET=(/  IN2O5,    IN2O5, IN2O5,   IHO2,   IHO2,   IHO2,   INO3,   INO3,   IH2O2,   IHONO  /)

  NRJ=(/ &
  &         IO3     , INO2    , IH2O2   , IHNO3  ,   IHNO4  ,     IN2O5, ICH2O,   ICH2O, ICH3O2H, INO3 , &
  &         INO3    , IPAN    , IPAN    , IORGNTR, ICH3O2NO2,     IALD2, IMGLY,   IROOH,       0, IISPD, &
  &         IACET   , IACET   , IISOPOOH, IHONO  ,   IGLYALD,      IGLY,  IGLY, IHPALD1, IHPALD2, IHYAC /)  
 

  
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI:IFS_INI_BUDGET',1,ZHOOK_HANDLE)
END SUBROUTINE IFS_INI_BUDGET





SUBROUTINE BOUNDARY_HNO3
!**   DESCRIPTION 
!     ----------
!
!    routine to read file with HNO3 boundary conditions in the stratosphere
!
!
!
!**   INTERFACE.
!     ----------
!          *BOUNDARY_HNO3* IS CALLED FROM *TM5_CHEM_INI*.
!
USE TM5_CHEM_MODULE    , ONLY : UARS_HNO3_O3
USE YOMLUN             , ONLY : NULOUT
USE PARKIND1           , ONLY : JPIM     ,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK, JPHOOK

IMPLICIT NONE

! Local parameters
INTEGER(KIND=JPIM), PARAMETER  :: IUTMP=77
INTEGER(KIND=JPIM)             :: IMONTH
LOGICAL                        :: LLFILEOK
REAL(KIND=JPRB),DIMENSION(180*12)::ZUARS_DATA
REAL(KIND=JPHOOK)                 :: ZHOOK_HANDLE

!TM5 uars climatology file
CHARACTER(LEN=14) :: CLTM5_UARS='uars_ratio.txt'

IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI:BOUNDARY_HNO3',0,ZHOOK_HANDLE)

!fill with dummy values
UARS_HNO3_O3 = - 999.9_JPRB

  LLFILEOK=.FALSE.
  INQUIRE(FILE=TRIM(CLTM5_UARS),EXIST=LLFILEOK )

  IF(.NOT. LLFILEOK)THEN
    WRITE(NULOUT,*) 'ERROR tm5_chem_ini: Cannot read TM5 file '//TRIM(CLTM5_UARS)
    CALL ABOR1('tm5_chem_ini: FILE tm5_fintwb does not exist.')
  ELSE
    WRITE(NULOUT,*) 'INFO tm5_chem_ini: OPENing TM5 file '//TRIM(CLTM5_UARS) 
    OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
     & FILE=TRIM(CLTM5_UARS))
    READ(IUTMP,*) ZUARS_DATA
    CLOSE(IUTMP)
    WRITE(NULOUT,*) 'INFO TM5_chem_ini: Finished READing TM5 file '//TRIM(CLTM5_UARS) 
  ENDIF

  DO IMONTH = 1,12 
    UARS_HNO3_O3(IMONTH,:)=ZUARS_DATA(1+180*(IMONTH-1):180*(IMONTH))
  ENDDO

IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI:BOUNDARY_HNO3',1,ZHOOK_HANDLE)
END SUBROUTINE BOUNDARY_HNO3


SUBROUTINE BOUNDARY_CH4STRAT
!**   DESCRIPTION 
!     ----------
!
!    routine to read file with CH4 boundary conditions in the stratosphere
!
!
!
!**   INTERFACE.
!     ----------
!          *BOUNDARY_CH4STRAT* IS CALLED FROM *TM5_CHEM_INI*.
!
USE TM5_CHEM_MODULE    , ONLY : HALOE_CH4
USE YOMLUN             , ONLY : NULOUT
USE PARKIND1           , ONLY : JPIM,JPRB
USE YOMHOOK            , ONLY : LHOOK,   DR_HOOK, JPHOOK

IMPLICIT NONE

! Local parameters
INTEGER(KIND=JPIM), PARAMETER  :: IUTMP=77
INTEGER(KIND=JPIM)             :: IMONTH,ILAT
LOGICAL                        :: LLFILEOK
REAL(KIND=JPHOOK)                :: ZHOOK_HANDLE

!TM5 HALOE CH4 climatology file
CHARACTER(LEN=17) :: CLTM5_HALOE='haloe_ch4clim.dat'

IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI:BOUNDARY_CH4STRAT',0,ZHOOK_HANDLE)

!fill with dummy values
HALOE_CH4 = - 999.9_JPRB

  LLFILEOK=.FALSE.
  INQUIRE(FILE=TRIM(CLTM5_HALOE),EXIST=LLFILEOK )

  IF(.NOT. LLFILEOK)THEN
    WRITE(NULOUT,*) 'ERROR tm5_chem_ini: Cannot read TM5 file '//TRIM(CLTM5_HALOE)
    CALL ABOR1('tm5_chem_ini: FILE haloe_ch4clim.dat does not exist.')
  ELSE
    WRITE(NULOUT,*) 'INFO tm5_chem_ini: opening TM5 file '//TRIM(CLTM5_HALOE) 
    OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
     & FILE=TRIM(CLTM5_HALOE))
    ! Altitude 1: 45 hPa
    READ(IUTMP,*)
    DO IMONTH=1,12
      READ(IUTMP,*) (HALOE_CH4(IMONTH,ILAT,1),ILAT=1,180)
    ENDDO
    ! Altitude2: 90 hPa
    READ(IUTMP,*)
    DO IMONTH=1,12
      READ(IUTMP,*) (HALOE_CH4(IMONTH,ILAT,2),ILAT=1,180)
    ENDDO
    CLOSE(IUTMP)
    WRITE(NULOUT,*) 'INFO TM5_chem_ini: Finished reading TM5 file '//TRIM(CLTM5_HALOE) 
  ENDIF

  
  ! Conversion from ppmv to ppp
  HALOE_CH4 = HALOE_CH4*1E-6_JPRB

IF (LHOOK) CALL DR_HOOK('TM5_CHEM_INI:BOUNDARY_CH4STRAT',1,ZHOOK_HANDLE)
END SUBROUTINE BOUNDARY_CH4STRAT



END SUBROUTINE TM5_CHEM_INI 


