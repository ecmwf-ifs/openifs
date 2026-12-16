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

SUBROUTINE SUVERTFE_COMPATIBLE(YDGEOMETRY)

!**** *SUVERTFE*  - Setup VERTical Finite Element compatible scheme

!     Purpose.
!     --------
!           Call of initialisation routines for the different 
!           versions of the vertical finite element scheme

!**   Interface.
!     ----------

!     *CALL* SUVERTFE_COMPATIBLE

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!        see below

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mariano VOITUS FABRICE
!      Original : 2022-04

!     Modifications.
!     --------------
!      
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPRB ,JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK, JPHOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY

INTEGER(KIND=JPIM) :: JR,JC
REAL(KIND=JPRB)    :: ZMRED(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPHOOK)  :: ZHOOK_HANDLE


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVERTFE_COMPATIBLE',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
ASSOCIATE(YDCVER=>YDGEOMETRY%YRVERT_GEOM%YRCVER,YDVFE=>YDGEOMETRY%YRVERT_GEOM%YRVFE)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG)


IF (YDCVER%LVFE_ECMWF) THEN

  DO JC=1,NFLEVG
    DO JR=1,NFLEVG
      YDVFE%RINTG(JR,JC)=-YDVFE%RINTE(JC,JR)*&
       & (YDVFE%RINTE(NFLEVG+1,JC)/YDVFE%RINTE(NFLEVG+1,JR)) 
    ENDDO
  ENDDO

  DO JC=1,NFLEVG
     YDVFE%RINTC(JC)=YDVFE%RINTE(NFLEVG+1,JC)
  ENDDO

ELSE ! LACE VFE operators

  DO JC=1,NFLEVG
    DO JR=1,NFLEVG
      ZMRED(JR,JC)=-YDVFE%RINTBF11(JR,JC+1)  
    ENDDO
  ENDDO
  DO JC=1,NFLEVG
    DO JR=1,NFLEVG
      YDVFE%RINTG(JR,JC)=ZMRED(JC,JR)*&
       & (YDVFE%RINTBF11(NFLEVG+1,JC+1)/YDVFE%RINTBF11(NFLEVG+1,JR+1))
    ENDDO
  ENDDO

  DO JC=1,NFLEVG
    YDVFE%RINTC(JC)=YDVFE%RINTBF11(NFLEVG+1,JC+1)
  ENDDO    

ENDIF
!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUVERTFE_COMPATIBLE',1,ZHOOK_HANDLE)
END SUBROUTINE SUVERTFE_COMPATIBLE
