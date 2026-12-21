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

SUBROUTINE SUGWFRIC(YDGEOMETRY,YDDYN)

!**** *SUGWFRIC*  - Prescribe vertical absorbing function

!     Purpose.
!     --------
!        Initialize vertical damping functions in  

!**   Interface.
!     ----------
!        *CALL* *SUGWFRIC

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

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
!      Fabrice Voitus  *METEO-FRANCE*
!      Original : 13-July-2021

!     Modifications.
!     --------------

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCST       , ONLY : RPI
USE YOMMP0       , ONLY : LOUTPUT, NPRINTLEV
USE YOMDYN       , ONLY : TDYN
USE YOMLUN       , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)    :: YDGEOMETRY
TYPE(TDYN)     ,INTENT(INOUT) :: YDDYN

INTEGER(KIND=JPIM) :: JLEV

REAL(KIND=JPRB)   :: ZRPLM, ZRPTOP, ZFUNC
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGWFRIC',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, STPREH=>YDGEOMETRY%YRSTA%STPREH, &
 &  RGWFRIC_MAX=>YDDYN%RGWFRIC_MAX,RGWFRIC_PLM=>YDDYN%RGWFRIC_PLM, &
 &  NLEV_GWFRIC=>YDDYN%NLEV_GWFRIC, RGWFRIC=>YDDYN%RGWFRIC, &
 &  LGWFRIC=>YDDYN%RGWFRIC)

!     ------------------------------------------------------------------

!*    1.  Initialisation
!              ------------------

NLEV_GWFRIC=0 

!*    2.  Compute absorbing vertical function
!              ------------------

IF (YDDYN%LGWFRIC) THEN
  ZRPLM = RGWFRIC_PLM  
  ZRPTOP= STPREH(0)
  IF (ZRPLM > ZRPTOP) THEN
    ! absorbing layer only for p < ZPRLM, set by namelist 
    DO JLEV=0,NFLEVG
      ZFUNC=MIN(1._JPRB,MAX(0.0_JPRB,(ZRPLM-STPREH(JLEV))/(ZRPLM-ZRPTOP)))
      RGWFRIC(JLEV)=1.0_JPRB/(1.0_JPRB+RGWFRIC_MAX*(SIN((RPI/2.0_JPRB)*ZFUNC)**2))   
      IF (STPREH(JLEV) < ZRPLM) NLEV_GWFRIC=JLEV
    ENDDO
  ELSE 
    WRITE(UNIT=NULOUT,FMT='('' NO UPPER ABSORBING APPLIED ''&
     & ,''BECAUSE THE TOP OF THE MODEL IS BELOW '',F4.2&
     & ,''hPa. LGWFRIC SET TO FALSE!'')')  ZRPLM/100._JPRB
    YDDYN%LGWFRIC=.FALSE.
  ENDIF
ENDIF

WRITE(NULOUT,FMT='('' NLEV_GWFRIC  = '',I4)') NLEV_GWFRIC
WRITE(NULOUT,'(A)')

IF ( LOUTPUT .AND. (NPRINTLEV >= 1) ) THEN
  WRITE(UNIT=NULOUT,FMT='('' UPPER ABSORBING FUNCTION : RGWFRIC(JLEV) '')')
  DO JLEV=0,NFLEVG
    WRITE(UNIT=NULOUT,FMT='(1X,I3,2X,F20.10)') JLEV,RGWFRIC(JLEV)
  ENDDO
  WRITE(NULOUT,'(A)')
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUGWFRIC',1,ZHOOK_HANDLE)

END SUBROUTINE SUGWFRIC
