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

SUBROUTINE LATTE_STDDIS(YDGEOMETRY,YDDYNA,YDVARS,YDCPG_SL2,YDCPG_BNDS,YDCPG_OPTS,PDT)

!**** *LATTE_STDDIS* input for corrected SL scheme COMAD.
!                    Computation of the stretching/shrinking functions
!                    in the fluid (based on the derivative of the velocity,
!                    cf definition of the 1D divergence/deformation)
!                    Functions are stored in PB2 to be used later under CALL_SL.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *LATTE_STDDIS(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST      - first element of work.
!          KPROF    - depth of work.
!          PDT      - time step 
!          PGMV     - variables at time t, only wind derivatives will be used in PGMV

!        INPUT/OUTPUT:
!          PB2      - "SLBUF2" buffer.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        Original (S.Malardel): november 2013

!     Modifications.
!     --------------
!     F. Vana   26-Nov-2021   Reducing the content to a wrapper (do we really need this extra layer?)

!     ------------------------------------------------------------------

USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE YOMDYNA            , ONLY : TDYNA
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : DR_HOOK, JPHOOK, LHOOK
USE CPG_SL2_TYPE_MOD   , ONLY : CPG_SL2_TYPE
USE FIELD_VARIABLES_MOD, ONLY : FIELD_VARIABLES
USE CPG_OPTS_TYPE_MOD  , ONLY : CPG_BNDS_TYPE, CPG_OPTS_TYPE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)        ,INTENT(IN)     :: YDGEOMETRY
TYPE(TDYNA)           ,INTENT(IN)     :: YDDYNA
TYPE(FIELD_VARIABLES) ,INTENT(INOUT)  :: YDVARS
TYPE(CPG_SL2_TYPE)    ,INTENT(INOUT)  :: YDCPG_SL2
TYPE(CPG_BNDS_TYPE)   ,INTENT(IN)     :: YDCPG_BNDS
TYPE(CPG_OPTS_TYPE)   ,INTENT(IN)     :: YDCPG_OPTS
REAL(KIND=JPRB)       ,INTENT(IN)     :: PDT 
!     -------------------------------------------------------

REAL(KIND=JPHOOK)    :: ZHOOK_HANDLE

!     -------------------------------------------------------

#include "gp_stddis.intfb.h"

!     -------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LATTE_STDDIS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, NFLEVG=>YDDIMV%NFLEVG)
!     -------------------------------------------------------

!*       1.   Stretching functions computation

CALL GP_STDDIS(YDDYNA,NPROMA,YDCPG_BNDS%KIDIA,YDCPG_BNDS%KFDIA,NFLEVG,PDT,&
 & YDVARS%U%DL,YDVARS%DIV%T0,YDCPG_SL2%STDDISU,YDCPG_SL2%STDDISV,YDCPG_SL2%STDDISW)

!    --------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LATTE_STDDIS',1,ZHOOK_HANDLE)
END SUBROUTINE LATTE_STDDIS
