! (C) Copyright 2009- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE BASCOE_JVINT( YDVAB, KIDIA,KFDIA,KLON, KLEV, KTROPOP_B, PDENSA, &
   & PTP, PFBEAMR,PCSZA,PALB, PHGT_BASCOE, PAJVAL)

!**   DESCRIPTION
!     ----------
!
!   Computes photodissociation rates for the stratospheric chemistry
!       on the set of KLEV vertical model levels, using an adapted
!       version of TUV
!
!
!
!**   INTERFACE.
!     ----------
!          *BASCOE_JVINT* IS CALLED FROM *CHEM_BASCOE[TM5]*.
!
! INPUTS:
! -------
! PFBEAMR                     : solar flux
! PTP     (KLON,KLEV)         : TEMPERATURE                   (K)
! PDENSA(KLON,KLEV,NABSPEC)   : Absorbing species, lowest level to compute, solar flux
! PCSZA(KLON)                 : COS of Solar Zenit Angle
! PALB(KLON)                  : Surface albedo
! KTROPOP_B                   : tropopause level including blending range
!
! OUTPUTS:
! -------
! PAJVAL(KLEV,NDISS)    : photolysis rates
!

!
!     AUTHOR.
!     -------
!        Daniele Minganti  *BIRA-IASB*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL   : 2023-09-01 (Daniele Minganti)
!        V. Huijnen : 2024-01-15 code has been moved into separate routine (this routine) 



USE PARKIND1 ,   ONLY : JPIM, JPRB
USE YOMHOOK  ,   ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCST   ,   ONLY : YRCST
USE YOMVERT  ,   ONLY : TVAB
USE BASCOE_TUV_MODULE , ONLY : nabspec, mxwvn
USE BASCOE_J_MODULE ,   ONLY : NDISS
USE BASCOE_J_EXT_MODULE, ONLY: NLEV_JVINTERP, LEV_JINTERP
USE YOMLUN    , ONLY : NULERR

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------
!-----------------------------------------------------------------------
TYPE(TVAB)     ,INTENT(IN)    :: YDVAB
INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV
INTEGER(KIND=JPIM),DIMENSION(KLON),INTENT(IN) :: KTROPOP_B
REAL(KIND=JPRB), DIMENSION(KLON,KLEV,NABSPEC),INTENT(IN) :: PDENSA
REAL(KIND=JPRB),INTENT(IN)    :: PTP(KLON,KLEV)
REAL(KIND=JPRB), INTENT(IN)   :: PFBEAMR(mxwvn)   ! solar flux
REAL(KIND=JPRB),INTENT(IN)    :: PCSZA(KLON)                  
REAL(KIND=JPRB),INTENT(IN)    :: PALB(KLON)                   
REAL(KIND=JPRB),INTENT(IN)    :: PHGT_BASCOE(KLON,KLEV)
REAL(KIND=JPRB), DIMENSION(KLON,KLEV,NDISS),INTENT(OUT) :: PAJVAL


!-----------------------------------------------------------------------
!*      0.2 Local Parameters
!-----------------------------------------------------------------------


!-----------------------------------------------------------------------
!*      0.3 Local variables
!---------------------------------------------------------------------
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

! * counters
INTEGER(KIND=JPIM) :: JK, JL, JN, JLEV_JVI, JC

!   ... stratosphere: absorbing species, lowest level to compute, solar flux
INTEGER(KIND=JPIM)     :: JBOTJ
REAL(KIND=JPRB)        :: ZALB, ZSZA

REAL(KIND=JPRB), DIMENSION(NLEV_JVINTERP,NABSPEC)   :: ZJVI_ZDENSA
REAL(KIND=JPRB), DIMENSION(KLON,NLEV_JVINTERP,NDISS):: ZJVI_ZAJVAL
REAL(KIND=JPRB)       :: ZJVI_ZHGT_BASCOE(KLON,NLEV_JVINTERP)
REAL(KIND=JPRB)       :: ZJVI_PTP(KLON,NLEV_JVINTERP)

REAL(KIND=JPRB)       :: ZDENS1(NABSPEC), ZDENS2(NABSPEC)
REAL(KIND=JPRB)       :: ZHGH1, ZHGH2, ZT1, ZT2, ZJVAL1, ZJVAL2

REAL(KIND=JPRB)       :: ZWEIGHT, ZWEIGHT_1
REAL(KIND=JPRB)       :: ZPRES(1:KLEV), ZLOGPRES(1:KLEV)
REAL(KIND=JPRB)       :: ZP1, ZP2, ZLOGP1, ZLOGP2
REAL(KIND=JPRB)       :: ZLOGLEV_JINTERP(1:NLEV_JVINTERP)
REAL(KIND=JPRB)       :: ZJP1, ZJP2, ZJLOGP1, ZJLOGP2
INTEGER(KIND=JPIM)    :: JLOW_ZPRES_IDX,JLOW_ZPRES_IDX_H(1)


!-----------------------------------------------------------------------
#include "bascoe_j_calc.intfb.h"

IF (LHOOK) CALL DR_HOOK('BASCOE_JVINT',0,ZHOOK_HANDLE )
ASSOCIATE( RPI=>YRCST%RPI)


! compute pressure at mid-levels in hPa
DO JK = 1, KLEV
  ZPRES(JK) = 0.5_JPRB * ( YDVAB%VAH(JK) + YDVAB%VAH(JK-1)  + ( YDVAB%VBH(JK) + YDVAB%VBH(JK-1) )* 101300.0_JPRB ) / 100.0_JPRB
ENDDO

! Compute logarithm of pressure
ZLOGPRES(:) = LOG(ZPRES(:))
ZLOGLEV_JINTERP(:) = LOG(LEV_JINTERP(:))

! initialize arrays for vertical interpolation
ZJVI_ZHGT_BASCOE(KIDIA:KFDIA,1:NLEV_JVINTERP) = -1000.0_JPRB
ZJVI_PTP(KIDIA:KFDIA,1:NLEV_JVINTERP)         = -1000.0_JPRB
ZJVI_ZDENSA(1:NLEV_JVINTERP,:)                = -1000.0_JPRB
ZJVI_ZAJVAL(KIDIA:KFDIA,1:NLEV_JVINTERP,:)    = -1000.0_JPRB

DO JL=KIDIA,KFDIA

  ZSZA = ACOS(PCSZA(JL))*180_JPRB/RPI

  IF( ZSZA < 96._JPRB ) THEN
    JBOTJ = KTROPOP_B(JL)             ! lowest level to compute photolysis rates, including blending range
    
    ! get the closest level to tropopuase (JBOTJ) from the NLEV_JVINTERP array of vertical levels
    JLOW_ZPRES_IDX_H = MINLOC(ABS(LEV_JINTERP(1:NLEV_JVINTERP) - ZPRES(JBOTJ)))
    JLOW_ZPRES_IDX = JLOW_ZPRES_IDX_H(1)

    ! make sure that tropopause level JLOW_ZPRES_IDX is above JBOTJ (so no extrapolation needed)
    IF ( ZPRES(JBOTJ) >= LEV_JINTERP(JLOW_ZPRES_IDX) ) THEN
      JLOW_ZPRES_IDX = JLOW_ZPRES_IDX
    ELSEIF ( ZPRES(JBOTJ) < LEV_JINTERP(JLOW_ZPRES_IDX) ) THEN
      JLOW_ZPRES_IDX = JLOW_ZPRES_IDX - 1
    ENDIF
     
    ! abort if extrapolation needed
    ! TO DO: check that tropopause pressure level makes sense (eg. not smaller than 100 hPa and not larger than 1000 hPa)
    IF ( LEV_JINTERP(JLOW_ZPRES_IDX) > ZPRES(JBOTJ) ) THEN
      WRITE(NULERR,*) 'ERROR: ZPRES(JBOTJ) > LEV_JINTERP(JLOW_ZPRES_IDX)'
      WRITE(NULERR,*) '       ZPRES(JBOTJ) = ', ZPRES(JBOTJ)
      WRITE(NULERR,*) '       LEV_JINTERP(JLOW_ZPRES_IDX) = ', LEV_JINTERP(JLOW_ZPRES_IDX)
      CALL ABOR1(' vertical interpolation: extrapolation needed ')
    ENDIF

    ! IF (LPDEFAULTALB) THEN
    !        ZALB = PPALB
    ! ELSE
    ZALB = PALB(JL)
    ! ENDIF
     
    ! if zero, replace top value of pressure array with very small number
    IF ( ANY( ZPRES(:) == 0.0_JPRB ) ) THEN
      ZPRES(1) = 1.0E-20_JPRB
    ENDIF

    
    !! vertical interpolation from L137 to LXX
    ZP1 = 1.0_JPRB
    ZP2 = 1.0_JPRB
    DO JLEV_JVI = 1, JLOW_ZPRES_IDX
      
      DO JC = 2, JBOTJ - 1
        
        ! get level of LXX closest to level in L137
        IF ( LEV_JINTERP(JLEV_JVI) < ZPRES(JC) ) THEN
          ZP1 = ZPRES(JC - 1)
          ZP2 = ZPRES(JC)
          ZLOGP1 = ZLOGPRES(JC - 1)
          ZLOGP2 = ZLOGPRES(JC)
          EXIT
        ENDIF
      ENDDO
        
        ! perform interpolation if LXX level is between the bounds of L137
        IF ( LEV_JINTERP(JLEV_JVI) >= ZP1 .AND. LEV_JINTERP(JLEV_JVI) < ZP2 ) THEN
          
          ZDENS1(1:NABSPEC) = PDENSA(JL,JC - 1,1:NABSPEC)
          ZHGH1             = PHGT_BASCOE(JL,JC - 1)
          ZT1               = PTP(JL,JC - 1)
          
          ZDENS2(1:NABSPEC) = PDENSA(JL,JC,1:NABSPEC)
          ZHGH2             = PHGT_BASCOE(JL,JC)
          ZT2               = PTP(JL,JC)
          
          ZWEIGHT_1 = ( ZLOGLEV_JINTERP(JLEV_JVI) - ZLOGP1 ) / ( ZLOGP1 - ZLOGP2 )
          ! IF ( ZWEIGHT_1 < -1.0_JPRB .OR. ZWEIGHT_1 > 0.0_JPRB ) THEN
          !   WRITE(NULERR,*) ' ZWEIGHT_1=', ZWEIGHT_1, '; LEV_JINTERP(JLEV_JVI)=',LEV_JINTERP(JLEV_JVI), &
          !     &  '; ZP1=', ZP1, '; ZP2=', ZP2
          !   CALL ABOR1(' ZWEIGHT_1 for PTP,PHGT_BASCOE and PDENSA out of range')
          ! ENDIF
          
          ! actual interpolation of temperature and height (with sanity check on height)
          ZJVI_PTP(JL,JLEV_JVI)           = ZT1               + ZWEIGHT_1 * ( ZT1 - ZT2 )
          ZJVI_ZHGT_BASCOE(JL,JLEV_JVI)   = ZHGH1             + ZWEIGHT_1 * ( ZHGH1 - ZHGH2 )
          ! IF ( ZJVI_ZHGT_BASCOE(JL,JLEV_JVI) >= ZHGH1 .OR. ZJVI_ZHGT_BASCOE(JL,JLEV_JVI) <= ZHGH2 ) THEN
          !   WRITE(NULERR,*) 'LEV_JINTERP(JLEV_JVI)=', LEV_JINTERP(JLEV_JVI), ';ZP1=',ZP1,';ZP2 =',ZP2 , & 
          !               & ';ZJVI_ZHGT_BASCOE(JL,JLEV_JVI)=', ZJVI_ZHGT_BASCOE(JL,JLEV_JVI), & 
          !               & ';ZHGH1=',ZHGH1 , ';ZHGH2=', ZHGH2, ';ZWEIGHT_1=', ZWEIGHT_1
          !   CALL ABOR1(' Error in ZWEIGHT_1 computation for vint of ZHGT_BASCOE')
          ! ENDIF
          
          ! actual interpolation of densities (when different from zero) after sanity check 
          ! (no negative densities allowed)
          DO JN = 1, NABSPEC
            ! IF ( ZDENS1(JN) < 0.0_JPRB .OR. ZDENS2(JN) < 0.0_JPRB ) THEN
            !   WRITE(NULERR,*) ' ZWEIGHT_1=', ZWEIGHT_1, '; LEV_JINTERP(JLEV_JVI)=',LEV_JINTERP(JLEV_JVI), &
            !      & '; ZP1=', ZP1, '; ZP2=', ZP2, &
            !                   & '; ZDENS1(JN)', ZDENS1(JN), '; ZDENS2(JN)', ZDENS2(JN)
            !   WRITE(NULERR,*)'JN=',JN,', JL=',JL,', JC=',JC
            !   CALL ABOR1(' ERROR - ZDENS1(JN) or ZDENS2(JN) smaller than zero')
            ! ENDIF
            IF ( ZDENS1(JN) == 0.0_JPRB .AND. ZDENS2(JN) == 0.0_JPRB ) THEN
              ZJVI_ZDENSA(JLEV_JVI,JN) = 0.0_JPRB
            ELSE
              ZJVI_ZDENSA(JLEV_JVI,JN) = ZDENS1(JN) + ZWEIGHT_1 * ( ZDENS1(JN) - ZDENS2(JN) )
            ENDIF
          ENDDO
        
        ! get value at higher bound of the L137 grid if LXX level is smaller (higher altitudes) 
        ! than higher bound from the L137 grid
        ELSEIF ( LEV_JINTERP(JLEV_JVI) < ZP1 ) THEN
          ZJVI_PTP(JL,JLEV_JVI) = PTP(JL,JC - 1)
          ZJVI_ZHGT_BASCOE(JL,JLEV_JVI) = PHGT_BASCOE(JL,JC - 1)
          ZJVI_ZDENSA(JLEV_JVI,1:NABSPEC) = PDENSA(JL,JC - 1,1:NABSPEC)
        
        ! get value at lower bound of the L137 grid if LXX level is larger (lower altitudes) 
        ! than lower bound from the L137 grid
        ELSEIF ( LEV_JINTERP(JLEV_JVI) >= ZP2 )  THEN
          ZJVI_PTP(JL,JLEV_JVI) = PTP(JL,JC)
          ZJVI_ZHGT_BASCOE(JL,JLEV_JVI) = PHGT_BASCOE(JL,JC)
          ZJVI_ZDENSA(JLEV_JVI,1:NABSPEC) = PDENSA(JL,JC,1:NABSPEC)
        
        ! unexpected situation - abort
        ELSE
        
          CALL ABOR1(' Vinterp input for BASCOE_J_CALC: Unexpected internal error')
          
        ENDIF
        
        ! sanity check on interpolated temperature values (must be within the bounds)
        ! IF ( .NOT. ZT1 <= ZJVI_PTP(JL,JLEV_JVI) <= ZT2 ) THEN
        !   WRITE(NULERR,*) 'LEV_JINTERP(JLEV_JVI)=', LEV_JINTERP(JLEV_JVI), ';ZP1=',ZP1,';ZP2 =',ZP2 , & 
        !                 & ';ZJVI_PTP(JL,JLEV_JVI)=', ZJVI_PTP(JL,JLEV_JVI), & 
        !                 & ';ZT1=',ZT1 , ';ZT2=', ZT2, ';ZWEIGHT_1=', ZWEIGHT_1
        !   CALL ABOR1(' Error in ZWEIGHT_1 computation for vint of PTP')
        ! ENDIF

        ! sanity check on interpolated densities (must be within the bounds)
        ! DO JN = 1, NABSPEC
        !   IF ( .NOT. ZDENS1(JN) <= ZJVI_ZDENSA(JLEV_JVI,JN) <=  ZDENS2(JN) ) THEN
        !     WRITE(NULERR,*) 'LEV_JINTERP(JLEV_JVI)=', LEV_JINTERP(JLEV_JVI), ';ZP1=',ZP1,';ZP2 =',ZP2 , & 
        !            & ';ZJVI_ZDENSA(JLEV_JVI,JN)=', ZJVI_ZDENSA(JLEV_JVI,JN), & 
        !            & ';ZDENS1(JN)=',ZDENS1(JN) , ';ZDENS2(JN)=', ZDENS2(JN), ';ZWEIGHT_1=', ZWEIGHT_1
        !     CALL ABOR1(' Error in ZWEIGHT_1 computation for vint of ZDENSA')
        !   ENDIF
        ! ENDDO
    
    ENDDO
    
    ! sanity check on ZJVI_PTP
    ! IF ( ANY( ZJVI_PTP(JL,1:JLOW_ZPRES_IDX) == 0.0_JPRB ) ) THEN
    !   WRITE(NULERR,*) ' ZJVI_PTP(JL,1:JLOW_ZPRES_IDX) = ', ZJVI_PTP(JL,1:JLOW_ZPRES_IDX)
    !   CALL ABOR1(' ERROR - ZJVI_PTP was not properly computed')
    ! ENDIF
    ! IF ( ANY( ZJVI_PTP(JL,1:JLOW_ZPRES_IDX) < 100.0_JPRB ) ) THEN
    !   WRITE(NULERR,*) ' ZJVI_PTP(JL,1:JLOW_ZPRES_IDX) = ', ZJVI_PTP(JL,1:JLOW_ZPRES_IDX)
    !   CALL ABOR1(' ERROR - ZJVI_PTP was not properly computed')
    ! ENDIF
    ! IF ( ANY( ZJVI_PTP(JL,1:JLOW_ZPRES_IDX) == -1000.0_JPRB ) ) THEN
    !    WRITE(NULERR,*) ' ZJVI_PTP(JL,1:JLOW_ZPRES_IDX) = ', ZJVI_PTP(JL,1:JLOW_ZPRES_IDX)
    !   CALL ABOR1(' ERROR - ZJVI_PTP was not properly computed')
    ! ENDIF
    
    ! sanity check on ZJVI_ZHGT_BASCOE
    ! IF ( ANY( ZJVI_ZHGT_BASCOE(JL,1:JLOW_ZPRES_IDX) == -1000.0_JPRB ) ) THEN
    !   WRITE(NULERR,*) ' ZJVI_ZHGT_BASCOE(JL,1:JLOW_ZPRES_IDX) = ', ZJVI_ZHGT_BASCOE(JL,1:JLOW_ZPRES_IDX)
    !   CALL ABOR1(' ERROR - ZJVI_ZHGT_BASCOE was not properly computed')
    ! ENDIF
    ! IF ( ANY( ZJVI_ZHGT_BASCOE(JL,1:JLOW_ZPRES_IDX) == 0.0_JPRB ) ) THEN
    !   WRITE(NULERR,*) ' ZJVI_ZHGT_BASCOE(JL,1:JLOW_ZPRES_IDX) = ', ZJVI_ZHGT_BASCOE(JL,1:JLOW_ZPRES_IDX)
    !   CALL ABOR1(' ERROR - ZJVI_ZHGT_BASCOE was not properly computed')
    ! ENDIF
    
    ! sanity check on ZJVI_ZDENSA
    ! IF ( ANY( ZJVI_ZDENSA(1:JLOW_ZPRES_IDX,1:NABSPEC) == -1000.0_JPRB ) ) THEN
    !   WRITE(NULERR,*) ' ZJVI_ZDENSA(1:JLOW_ZPRES_IDX,1:NABSPEC) = ', ZJVI_ZDENSA(1:JLOW_ZPRES_IDX,1:NABSPEC)
    !   CALL ABOR1(' ERROR - ZJVI_ZDENSA was not properly computed')
    ! ENDIF
    

    !
    ! computation of J rates on coarser vertical grid LXX
    !
    CALL BASCOE_J_CALC(JLOW_ZPRES_IDX , ZJVI_ZHGT_BASCOE(JL,1:JLOW_ZPRES_IDX), ZSZA, ZJVI_PTP(JL,1:JLOW_ZPRES_IDX), &
       &      ZJVI_ZDENSA(1:JLOW_ZPRES_IDX,1:NABSPEC), ZALB, PFBEAMR, ZJVI_ZAJVAL(JL,1:JLOW_ZPRES_IDX,1:NDISS) )



    
    DO JN = 1, NDISS
      DO JLEV_JVI = 1, JLOW_ZPRES_IDX
        IF(  ZJVI_ZAJVAL(JL,JLEV_JVI,JN) < 0.0_JPRB  )  THEN
          WRITE(NULERR,*) 'ZJVI_ZAJVAL(JL,JLEV_JVI,JN)=', ZJVI_ZAJVAL(JL,JLEV_JVI,JN), &
                      & '; LEV_JINTERP(JLEV_JVI)=', LEV_JINTERP(JLEV_JVI) ,'; NDISS=', NDISS
        ENDIF
      ENDDO
    ENDDO
    
    ! sanity check on interpolated J values
    ! IF( ANY( ZJVI_ZAJVAL(JL,1:JLOW_ZPRES_IDX,1:NDISS) == -1000.0_JPRB ) )  THEN
    !   WRITE(NULERR,*) ' ZJVI_ZAJVAL(JL,1:JLOW_ZPRES_IDX,1:NDISS) = ', ZJVI_ZAJVAL(JL,1:JLOW_ZPRES_IDX,1:NDISS)
    !   CALL ABOR1(' ERROR - ZJVI_ZAJVAL was not properly computed')
    ! ENDIF
    
    ! sanity check on interpolated J values
    ! IF( ANY( ZJVI_ZAJVAL(JL,1:JLOW_ZPRES_IDX,1:NDISS) < 0.0_JPRB ) )  THEN
    !   WRITE(NULERR,*) ' ZJVI_ZAJVAL(JL,1:JLOW_ZPRES_IDX,1:NDISS) = ', ZJVI_ZAJVAL(JL,1:JLOW_ZPRES_IDX,1:NDISS)
    !   CALL ABOR1(' ERROR - ZJVI_ZAJVAL smaller than zero')
    ! ENDIF
    
    !! vertical interpolation from LXX to actual model levels
    ZJP1 = 1.0_JPRB
    ZJP2 = 1.0_JPRB
    DO JC = 1, JBOTJ
      
      DO JLEV_JVI = 2, JLOW_ZPRES_IDX - 1
        
        IF ( ZPRES(JC) < LEV_JINTERP(JLEV_JVI) ) THEN
          ZJP1 = LEV_JINTERP(JLEV_JVI - 1)
          ZJP2 = LEV_JINTERP(JLEV_JVI)
          ZJLOGP1 = ZLOGLEV_JINTERP(JLEV_JVI - 1)
          ZJLOGP2 = ZLOGLEV_JINTERP(JLEV_JVI)
          EXIT
        ENDIF
      ENDDO
        
      DO JN = 1, NDISS
        
        IF ( ZPRES(JC) >= ZJP1 .AND. ZPRES(JC) < ZJP2 ) THEN
          
          ZJVAL1 = ZJVI_ZAJVAL(JL,JLEV_JVI - 1,JN)
          ZJVAL2 = ZJVI_ZAJVAL(JL,JLEV_JVI,JN)
          
          ZWEIGHT = ( ZLOGPRES(JC) - ZJLOGP1 ) / ( ZJLOGP1 - ZJLOGP2 )
          IF ( ZWEIGHT < -1.0_JPRB .OR. ZWEIGHT > 0.0_JPRB ) THEN
            WRITE(NULERR,*) ' ZWEIGHT=', ZWEIGHT, '; ZPRES(JC)=',ZPRES(JC), '; ZJP1=', ZJP1, '; ZJP2=', ZJP2
            WRITE(NULERR,*) ' ZWEIGHT=',ZWEIGHT
            CALL ABOR1(' ZWEIGHT for PAJVAL out of range')
          ENDIF
          
          PAJVAL(JL,JC,JN) = ZJVAL1 + ZWEIGHT * ( ZJVAL1 - ZJVAL2 )
          
        ELSEIF ( ZPRES(JC) < ZJP1 ) THEN
          PAJVAL(JL,JC,JN) = ZJVI_ZAJVAL(JL,JLEV_JVI - 1,JN)
        ELSEIF ( ZPRES(JC) >= ZJP2 ) THEN
          PAJVAL(JL,JC,JN) = ZJVI_ZAJVAL(JL,JLEV_JVI,JN)
        ELSE
          CALL ABOR1(' Vinterp output of BASCOE_J_CALC: Unexpected internal error')
        ENDIF

        ! sanity check on J values on L137
        ! IF ( .NOT. ZJVAL1 <= PAJVAL(JL,JC,JN) <= ZJVAL2 ) THEN
        !   WRITE(NULERR,*) 'ZPRES(JC)=', ZPRES(JC), ';ZJP1=',ZJP1,';ZJP2 =',ZJP2 , & 
        !              & ';ZAJVAL(JL,JC,JN)=', PAJVAL(JL,JC,JN), & 
        !              & ';ZJVAL1=',ZJVAL1 , ';ZJVAL2=', ZJVAL2, ';ZWEIGHT=', ZWEIGHT
        !  CALL ABOR1(' Error in ZWEIGHT computation for vint of J')
        ! ENDIF
      ENDDO
      
    ENDDO
  ENDIF
ENDDO



END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('BASCOE_JVINT',1,ZHOOK_HANDLE )

END SUBROUTINE BASCOE_JVINT

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
