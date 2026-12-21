! (C) Copyright 1989- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

SUBROUTINE EC_PHYS_LSLPHY(YDGEOMETRY, YDMODEL, YDCPG_OPTS, &
& YDCPG_BNDS, YDVARS, YDCPG_SL1, YDA_SAVTEND, YDA_GFLSLP)


!**** *EC_PHYS_LSLPHY* - Grid point calculations: get EC physical tendencies.

!     Purpose.
!     --------
!           Grid point calculations: get EC physical tendencies
!           computed at the previous time step (lagged physics)
!           to simulate a non lagged physics.

!**   Interface.
!     ----------
!        *CALL* *EC_PHYS_LSLPHY(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        KST       : first element of work.
!        KEND      : last element of work.
!        LDLSLPHY  : .T.: split physics activated.
!        LDLFSTEP  : .T.: first time-step?
!        PDTPHY    : timestep used in the physics.

!     INPUT/OUTPUT:
!     -------------
!        PULP9     : quantity in U-wind eqn for split physics to be
!                    interpolated at the origin point 
!        PVLP9     : quantity in V-wind eqn for split physics to be
!                    interpolated at the origin point 
!        PTLP9     : quantity in T eqn for split physics to be
!                    interpolated at the origin point 
!        PGFLLP9   : unified_treatment grid-point fields to be
!                    interpolated at the origin point for split physics

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!       K. YESSAD after old version of CPG. 

!     Modifications.
!     --------------
!   Original : 01-08-13
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Dec 2008): remove dummy CDLOCK + cleanings
!   K. Yessad (July 2014): Move some variables.
!   F. Vana   11-Sep-2020 Cleaning
!   F. Vana and S. Lang January 2023: SPPT updated to new seq. physics order
!     ------------------------------------------------------------------

USE GEOMETRY_MOD           , ONLY : GEOMETRY
USE TYPE_MODEL             , ONLY : MODEL
USE PARKIND1               , ONLY : JPIM, JPRB
USE YOMHOOK                , ONLY : LHOOK, DR_HOOK, JPHOOK
USE FIELD_ARRAY_MODULE     , ONLY : FIELD_4RB_ARRAY
USE CPG_OPTS_TYPE_MOD      , ONLY : CPG_OPTS_TYPE, CPG_BNDS_TYPE
USE CPG_SL1_TYPE_MOD       , ONLY : CPG_SL1B_TYPE
USE MODEL_DYNAMICS_MOD     , ONLY : MODEL_DYNAMICS_TYPE
USE FIELD_VARIABLES_MOD    , ONLY : FIELD_VARIABLES

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)                ,INTENT(IN)     :: YDGEOMETRY
TYPE(MODEL)                   ,INTENT(IN)     :: YDMODEL
TYPE(CPG_OPTS_TYPE)           ,INTENT(IN)     :: YDCPG_OPTS
TYPE(CPG_BNDS_TYPE)           ,INTENT(IN)     :: YDCPG_BNDS
TYPE(FIELD_VARIABLES)         ,INTENT(IN)     :: YDVARS
TYPE(CPG_SL1B_TYPE)           ,INTENT(INOUT)  :: YDCPG_SL1
TYPE(FIELD_4RB_ARRAY)         ,INTENT(IN)     :: YDA_SAVTEND
TYPE(FIELD_4RB_ARRAY)         ,INTENT(IN)     :: YDA_GFLSLP

!     ------------------------------------------------------------------

#include "gpaddslphy.intfb.h"

REAL(KIND=JPRB) :: ZUCOMP  
INTEGER(KIND=JPIM) :: JLEV
INTEGER(KIND=JPIM) :: JLON

REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EC_PHYS_LSLPHY',0,ZHOOK_HANDLE)
ASSOCIATE(YDRIP=>YDMODEL%YRML_GCONF%YRRIP,YGFL=>YDMODEL%YRML_GCONF%YGFL,YDDYN=>YDMODEL%YRML_DYN%YRDYN,YDDIMV=>YDGEOMETRY%YRDIMV)
ASSOCIATE(TDT=>YDRIP%TDT,TSPHY=>YDMODEL%YRML_PHY_MF%YRPHY2%TSPHY,NCURRENT_ITER=>YDDYN%NCURRENT_ITER,NSITER=>YDDYN%NSITER,NFLEVG=>YDDIMV%NFLEVG,&
& LRHS_CURV=>YDDYN%LRHS_CURV,&
& MSLB1GFLP9=>YDMODEL%YRML_DYN%YRPTRSLB1%MSLB1GFLP9,&
& MSLB1SPPTCLEARP9=>YDMODEL%YRML_DYN%YRPTRSLB1%MSLB1SPPTCLEARP9)
!     ------------------------------------------------------------------

CALL GPADDSLPHY(YDGEOMETRY, YDMODEL, YGFL, YDCPG_OPTS%LFSTEP, YDCPG_BNDS%KIDIA, YDCPG_BNDS%KFDIA, TSPHY, YDA_SAVTEND%P, YDA_GFLSLP%P, &
&   YDCPG_SL1%UP9%P, YDCPG_SL1%VP9%P, YDCPG_SL1%TP9%P, &
& YDCPG_SL1%ZVIEW(:, MSLB1GFLP9), &
& YDCPG_SL1%ZVIEW(:,MSLB1SPPTCLEARP9))

!     ------------------------------------------------------------------

IF (LRHS_CURV) THEN
  DO JLEV=1,NFLEVG
    DO JLON = YDCPG_BNDS%KIDIA, YDCPG_BNDS%KFDIA
      ZUCOMP=YDCPG_SL1%UP9%P(JLON,JLEV)
      YDCPG_SL1%ZP9%P(JLON,JLEV)=YDCPG_SL1%VP9%P(JLON,JLEV)*YDVARS%GEOMETRY%GSQM2%P(JLON)
      YDCPG_SL1%UP9%P(JLON,JLEV)=-YDCPG_SL1%UP9%P(JLON,JLEV)*YDVARS%GEOMETRY%GESLO%P(JLON) &
       &             -YDCPG_SL1%VP9%P(JLON,JLEV)*YDVARS%GEOMETRY%GECLO%P(JLON)*YDVARS%GEOMETRY%GEMU%P(JLON)
      YDCPG_SL1%VP9%P(JLON,JLEV)= ZUCOMP*YDVARS%GEOMETRY%GECLO%P(JLON) &
       &             -YDCPG_SL1%VP9%P(JLON,JLEV)*YDVARS%GEOMETRY%GESLO%P(JLON)*YDVARS%GEOMETRY%GEMU%P(JLON)
    ENDDO
  ENDDO
ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EC_PHYS_LSLPHY',1,ZHOOK_HANDLE)
END SUBROUTINE EC_PHYS_LSLPHY

