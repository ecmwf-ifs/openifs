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

SUBROUTINE SUGRIB(YDEPHY,YDDPHY)

!**** *SUGRIB* - Routine to intitialize parameters for GRIB coding

!     Purpose.
!     --------
!         Set up parameters for GRIB coding including GRIB codes
!     for all parameters.

!**   Interface.
!     ----------
!        *CALL* *SUGRIB*

!        Explicit arguments :  None.
!        --------------------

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
!      Original : 88-03-01

!     Modifications.
!     --------------
!      Modified : 01-05-31 D.Richardson - ECMWF local use 18
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified : 09-03-2005 R. Buizza - Change GRIB header for VAREPS
!      K. Yessad (Jan 2010): remove useless variables.
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TCSGLEG
!      M.Leutbecher  28-Mar-2011 correction for VAREPS
!      G. Radnoti    20-Nov-2012 NWINOFF window offset for long window 4DVAR
!      R. El Khatib 27-Apr-2015 systematic inquiry of the surface
!      P. Lopez     27-Apr-2017: added lightning parameters.
!      P. Berrisford 08-Dec-2023: added startStep for accumulations
!      H. Hersbach   29-Jan-2024: added startStep for VI accumulations
!     ------------------------------------------------------------------

USE YOMDIM            , ONLY : TDIM
USE PARKIND1          , ONLY : JPIM, JPRB
USE YOMCT0            , ONLY : NCONF
USE YOMHOOK           , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMLUN            , ONLY : NULNAM, NULOUT
USE YOMPHY            , ONLY : TPHY
USE YOEPHY            , ONLY : TEPHY
USE YOMDPHY           , ONLY : TDPHY
USE YOMPPC            , ONLY : LRSACC
USE YOM_GRIB_CODES    , ONLY : NGRBMX2T, NGRBMN2T, NGRB10FG, NGRBMXTPR, NGRBMNTPR,&
 &                             NGRBSTL1, NGRBSTL2, NGRBSTL3, NGRBSTL4, NGRBSWVL1, NGRBSWVL2, NGRBSWVL3,&
 &                             NGRBSWVL4, NGRBISTL1, NGRBISTL2, NGRBISTL3, NGRBISTL4,&
 &                             NGRBLSPF,NGRBUVB,NGRBBLD,NGRBSSHF,NGRBSLHF,NGRBSSRD,NGRBSTRD,NGRBSSR,NGRBSTR,NGRBTSR,&
 &                             NGRBTTR,NGRBEWSS,NGRBNSSS,NGRBLGWS,NGRBMGWS,NGRBGWD,NGRBTSRC,NGRBTTRC,NGRBSSRC,NGRBSTRC,&
 &                             NGRBTISR,NGRBVIMD,NGRBFDIR,NGRBCDIR,NGRBSSRDC,NGRBSTRDC,NGRBSRO,NGRBSSRO,NGRBES,NGRBSMLT,&
 &                             NGRBLSP,NGRBCP,NGRBSF,NGRBE,NGRBRO,NGRBTP,NGRBCSF,NGRBLSF,NGRBPEV,&
 &                             NGRBPARCS,NGRBPAR,NGRBSUND,NGRBNEE,NGRBGPP,NGRBREC,NGRBFZRA,NGRBDSRP,NGRBMINERA,&
 &                             NGRBTIVIEG,NGRBTIVING,NGRBTIDVIWG,NGRBTIDVIG,NGRBTIVIEEN,NGRBTIVINEN,NGRBTIVIEKE,&
 &                             NGRBTIVINKE,NGRBTIVIETE,NGRBTIVINTE,NGRBTIDVIEN,NGRBTIDVIKE,NGRBTIDVITE,NGRBTIDVIWEN,&
 &                             NGRBTIDVIM,NGRBTIVIEM,NGRBTIVINM,NGRBTIDVIWV,NGRBTIDVILW,NGRBTIDVIIW,NGRBTIDVIR,&
 &                             NGRBTIDVIS,NGRBTIVIEWV,NGRBTIVINWV,NGRBTIVIELW,NGRBTIVINLW,NGRBTIVIEIW,NGRBTIVINIW,&
 &                             NGRBTIVIER,NGRBTIVINR,NGRBTIVIES,NGRBTIVINS,NGRBTIVIEOZ,NGRBTIVINOZ,NGRBTIDVIOZ,NGRBTIVISOZ
USE YOMGRIB           , ONLY : NSTEPLPP, NSTEPAC, NSTEPACML, NLOCGRB, NTOTENS, NENSFNB, NWINOFF, NWINOFF_4V,&
 &                             NBITSSH, NBITSSHLNSP, NJDIAG, NJDOMAI, NJITER, NSTREAM, NSYSTEM, NMETHOD,&
 &                             NREFERENCE, NCONSENSUS, NDWD, NMFR, NNCEP, NUKM, NLEG, NSFLEVS,&
 &                             NCYCLE, CFCLASS, CTYPE, NBITSEXPR
USE FITSPECTRUM_MOD   , ONLY : LFORCEZ, LFORCELNSP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDPHY) ,INTENT(INOUT):: YDDPHY
TYPE(TEPHY) ,INTENT(INOUT):: YDEPHY

INTEGER(KIND=JPIM) :: JC,JV,II,ITOP,IBOT
INTEGER(KIND=JPIM) :: IGRBCODES(YDDPHY%NCSS), IGRBTMP (4)
REAL(KIND=JPRB) :: ZRDA(YDDPHY%NCSS)
!REAL(KIND=JPRB) :: ZRDA(4)
REAL(KIND=JPRB) :: ZBOT,ZTOP
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
#include "surf_inq.h"

#include "namgrib.nam.h"
#include "posnam.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGRIB',0,ZHOOK_HANDLE)
ASSOCIATE(NCSS=>YDDPHY%NCSS)

!     ------------------------------------------------------------------

!*       0.    READ NAMELIST
!              -------------

NLOCGRB=1
NENSFNB=0
NTOTENS=0
NWINOFF=0
NWINOFF_4V=0
NSTREAM=0
NSYSTEM=0
NMETHOD=1
NREFERENCE=20000101
NCONSENSUS=0
NDWD=0
NMFR=0
NNCEP=0
NUKM=0
NBITSSH=16
NBITSSHLNSP=16
NBITSEXPR=-1
NJDIAG =99
NJDOMAI=99
NJITER=0
NLEG=1
CFCLASS='rd'
IF (ABS(NCONF)/100 == 8) THEN
  CTYPE='sg'
ELSE
  CTYPE='fc'
ENDIF
LFORCEZ=.TRUE.
LFORCELNSP=.TRUE.

CALL POSNAM(NULNAM,'NAMGRIB')
READ(NULNAM,NAMGRIB)

!*       0.1  CHECK STREAM IS RECOGNIZED
!             --------------------------

WRITE(NULOUT,'(''SUGRIB: NLOCGRB = '',I0,'' NSTREAM = '',I0)') NLOCGRB,NSTREAM

IF(NSTREAM == 0) THEN
  IF(NLOCGRB == 7) THEN !Sensitivity data
    NSTREAM = 1036 ! Sensitivity forecast
  ELSEIF(NLOCGRB == 9) THEN !Singular vectors and ensemble perturbations
    NSTREAM = 1035 ! Ensemble prediction system
  ELSEIF ( NLOCGRB == 15) THEN ! Seasonal forecast data
    NSTREAM = 1090 ! Seasonal forecast
  ELSEIF ( NLOCGRB == 23) THEN !Coupled atmospheric, wave and ocean means (HC)
    NSTREAM = 1200 ! Real-time Monthly forecast
  ELSEIF ( NLOCGRB == 26) THEN !MARS labelling or ensemble forecast data (HC)
    IF(NTOTENS == 0) THEN
      NSTREAM=1024 ! Daily archive hindcast
    ELSE
      NSTREAM=1039 ! Ensemble forecast hindcasts
    ENDIF
  ELSEIF ( NLOCGRB == 27 .OR. NLOCGRB == 30 ) THEN !VarEPS
    IF(NREFERENCE > 0 ) THEN
       NSTREAM=1033 ! Ensemble prediction system hindcast
    ELSE
       NSTREAM=1035 ! Ensemble prediction system
    ENDIF
  ELSEIF ( NLOCGRB == 18) THEN ! Multi-analysis ensemble data
    NSTREAM = 1037 ! Multianalysis ensemble data
  ELSE
    IF(NTOTENS == 0) THEN
      NSTREAM=1025 ! Atmospheric model
    ELSE
      NSTREAM=1035 ! Ensemble prediction system
    ENDIF
  ENDIF
ENDIF
WRITE(NULOUT,'(''SUGRIB: OUTPUT STREAM SET TO '',I6)') NSTREAM

!     ------------------------------------------------------------------


II=0

! When using grib2 multi-layer soil fields, those is kept 
! for backward compatibility (and hardcoded to 4 layers).
DO JV = 1, 3
  SELECT CASE(JV)
    CASE(1)
      IGRBTMP = (/NGRBSTL1,NGRBSTL2,NGRBSTL3,NGRBSTL4/)
      IGRBCODES(1:MIN (NCSS, 4)) = IGRBTMP (1:MIN (NCSS, 4))
      IF(NCSS==4)THEN
        CALL SURF_INQ(YDEPHY%YSURF,PRDAT=ZRDA)
      ELSE
        CALL SURF_INQ(YDEPHY%YSURF,PRDAT_4=ZRDA)
      ENDIF
    CASE(2)
      IGRBTMP = (/NGRBSWVL1,NGRBSWVL2,NGRBSWVL3,NGRBSWVL4/)
      IGRBCODES(1:MIN (NCSS, 4)) = IGRBTMP (1:MIN (NCSS, 4))
      IF(NCSS==4)THEN
        CALL SURF_INQ(YDEPHY%YSURF,PRDAW=ZRDA)
      ELSE
        CALL SURF_INQ(YDEPHY%YSURF,PRDAW_4=ZRDA)
      ENDIF
    CASE(3)
      IGRBTMP = (/NGRBISTL1,NGRBISTL2,NGRBISTL3,NGRBISTL4/)
      IGRBCODES(1:MIN (NCSS, 4)) = IGRBTMP (1:MIN (NCSS, 4))
! Should be:     CALL SURF_INQ(YDEPHY%YSURF,PRDAI=ZRDA)
      IF(NCSS==4)THEN 
        CALL SURF_INQ(YDEPHY%YSURF,PRDAW=ZRDA)
      ELSE
        CALL SURF_INQ(YDEPHY%YSURF,PRDAW_4=ZRDA)
      ENDIF
    END SELECT
    
    DO JC=1,4 !NCSS
      ZBOT = SUM(ZRDA(1:JC))
      ZTOP = ZBOT-ZRDA(JC)
      ITOP = MIN( ZTOP*100.0_JPRB+0.1_JPRB, 255._JPRB)
      IBOT = MIN( ZBOT*100.0_JPRB+0.1_JPRB, 255._JPRB)
      II=II+1
      NSFLEVS(II,1) = IGRBCODES(JC)
      NSFLEVS(II,2) = IBOT
      NSFLEVS(II,3) = ITOP
  ENDDO
ENDDO



!     ------------------------------------------------------------------


!*       3.    SET TIME OF PREVIOUS P.P. AND START OF ACCUMULATIONS TO 0 FOR GRIB CODES.
!              --------------------------------------------------

NSTEPLPP(:,2) = 0
NSTEPLPP(1,1) = NGRBMX2T
NSTEPLPP(2,1) = NGRBMN2T
NSTEPLPP(3,1) = NGRB10FG
NSTEPLPP(4,1) = NGRBMXTPR
NSTEPLPP(5,1) = NGRBMNTPR
NSTEPAC(:,2) = 0
NSTEPACML(:,2) = 0
IF(LRSACC)THEN
  NSTEPAC(1,1) = NGRBLSPF
  NSTEPAC(2,1) = NGRBUVB
  NSTEPAC(3,1) = NGRBBLD
  NSTEPAC(4,1) = NGRBSSHF
  NSTEPAC(5,1) = NGRBSLHF
  NSTEPAC(6,1) = NGRBSSRD
  NSTEPAC(7,1) = NGRBSTRD
  NSTEPAC(8,1) = NGRBSSR
  NSTEPAC(9,1) = NGRBSTR
  NSTEPAC(10,1) = NGRBTSR
  NSTEPAC(11,1) = NGRBTTR
  NSTEPAC(12,1) = NGRBEWSS
  NSTEPAC(13,1) = NGRBNSSS
  NSTEPAC(14,1) = NGRBLGWS
  NSTEPAC(15,1) = NGRBMGWS
  NSTEPAC(16,1) = NGRBGWD
  NSTEPAC(17,1) = NGRBTSRC
  NSTEPAC(18,1) = NGRBTTRC
  NSTEPAC(19,1) = NGRBSSRC
  NSTEPAC(20,1) = NGRBSTRC
  NSTEPAC(21,1) = NGRBTISR
  NSTEPAC(22,1) = NGRBVIMD
  NSTEPAC(23,1) = NGRBFDIR
  NSTEPAC(24,1) = NGRBCDIR
  NSTEPAC(25,1) = NGRBSSRDC
  NSTEPAC(26,1) = NGRBSTRDC
  NSTEPAC(27,1) = NGRBSRO
  NSTEPAC(28,1) = NGRBSSRO
  NSTEPAC(29,1) = NGRBES
  NSTEPAC(30,1) = NGRBSMLT
  NSTEPAC(31,1) = NGRBLSP
  NSTEPAC(32,1) = NGRBCP
  NSTEPAC(33,1) = NGRBSF
  NSTEPAC(34,1) = NGRBE
  NSTEPAC(35,1) = NGRBRO
  NSTEPAC(36,1) = NGRBTP
  NSTEPAC(37,1) = NGRBCSF
  NSTEPAC(38,1) = NGRBLSF
  NSTEPAC(39,1) = NGRBPEV
  NSTEPAC(40,1) = NGRBPARCS
  NSTEPAC(41,1) = NGRBPAR
  NSTEPAC(42,1) = NGRBSUND
  NSTEPAC(43,1) = NGRBNEE
  NSTEPAC(44,1) = NGRBGPP
  NSTEPAC(45,1) = NGRBREC
  NSTEPAC(46,1) = NGRBFZRA
  NSTEPAC(47,1) = NGRBDSRP
  NSTEPAC(48,1) = NGRBTIVIEG
  NSTEPAC(49,1) = NGRBTIVING
  NSTEPAC(50,1) = NGRBTIDVIWG
  NSTEPAC(51,1) = NGRBTIDVIG
  NSTEPAC(52,1) = NGRBTIVIEEN
  NSTEPAC(53,1) = NGRBTIVINEN
  NSTEPAC(54,1) = NGRBTIVIEKE
  NSTEPAC(55,1) = NGRBTIVINKE
  NSTEPAC(56,1) = NGRBTIVIETE
  NSTEPAC(57,1) = NGRBTIVINTE
  NSTEPAC(58,1) = NGRBTIDVIEN
  NSTEPAC(59,1) = NGRBTIDVIKE
  NSTEPAC(60,1) = NGRBTIDVITE
  NSTEPAC(61,1) = NGRBTIDVIWEN
  NSTEPAC(62,1) = NGRBTIDVIM
  NSTEPAC(63,1) = NGRBTIVIEM
  NSTEPAC(64,1) = NGRBTIVINM
  NSTEPAC(65,1) = NGRBTIDVIWV
  NSTEPAC(66,1) = NGRBTIDVILW
  NSTEPAC(67,1) = NGRBTIDVIIW
  NSTEPAC(68,1) = NGRBTIDVIR
  NSTEPAC(69,1) = NGRBTIDVIS
  NSTEPAC(70,1) = NGRBTIVIEWV
  NSTEPAC(71,1) = NGRBTIVINWV
  NSTEPAC(72,1) = NGRBTIVIELW
  NSTEPAC(73,1) = NGRBTIVINLW
  NSTEPAC(74,1) = NGRBTIVIEIW
  NSTEPAC(75,1) = NGRBTIVINIW
  NSTEPAC(76,1) = NGRBTIVIER
  NSTEPAC(77,1) = NGRBTIVINR
  NSTEPAC(78,1) = NGRBTIVIES
  NSTEPAC(79,1) = NGRBTIVINS
  NSTEPAC(80,1) = NGRBTIVIEOZ
  NSTEPAC(81,1) = NGRBTIVINOZ
  NSTEPAC(82,1) = NGRBTIDVIOZ
  NSTEPAC(83,1) = NGRBTIVISOZ
  NSTEPACML(1,1) = NGRBMINERA
  NSTEPACML(2,1) = NGRBMINERA + 1_JPIM
  NSTEPACML(3,1) = NGRBMINERA + 2_JPIM
  NSTEPACML(4,1) = NGRBMINERA + 3_JPIM
  NSTEPACML(5,1) = NGRBMINERA + 4_JPIM
  NSTEPACML(6,1) = NGRBMINERA + 5_JPIM
  NSTEPACML(7,1) = NGRBMINERA + 6_JPIM
  NSTEPACML(8,1) = NGRBMINERA + 7_JPIM
  NSTEPACML(9,1) = NGRBMINERA + 8_JPIM
  NSTEPACML(10,1) = NGRBMINERA + 9_JPIM
  NSTEPACML(11,1) = NGRBMINERA + 10_JPIM
  NSTEPACML(12,1) = NGRBMINERA + 11_JPIM
  NSTEPACML(13,1) = NGRBMINERA + 12_JPIM
  NSTEPACML(14,1) = NGRBMINERA + 13_JPIM
ELSE
  NSTEPAC(:,1) = -1
  NSTEPACML(:,1) = -1
ENDIF

WRITE(UNIT=NULOUT,FMT='('' NCYCLE = '',I6 )') NCYCLE
!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUGRIB',1,ZHOOK_HANDLE)
END SUBROUTINE SUGRIB
