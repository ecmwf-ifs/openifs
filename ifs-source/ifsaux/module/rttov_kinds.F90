! Description:
!> @file
!!   Defines the KINDs used by RTTOV.
!
!> @brief
!!   Defines the KINDs used by RTTOV.
!!
!! @details
!!   The user-level interface only requires jprb, jpim and jplm.
!!   This module can be edited, for example, to run RTTOV with
!!   single precision, but such changes are not recommended.
!
! Copyright:
!    This software was developed within the context of
!    the EUMETSAT Satellite Application Facility on
!    Numerical Weather Prediction (NWP SAF), under the
!    Cooperation Agreement dated 7 September 2021, between
!    EUMETSAT and the Met Office, UK, by one or more partners
!    within the NWP SAF. The partners in the NWP SAF are
!    the Met Office, ECMWF, DWD and MeteoFrance.
!
!    Copyright 2024, EUMETSAT, All Rights Reserved.
!
MODULE rttov_kinds

  ! stjb: rttov kinds commented below because same as parkind1
  ! - and so use(ing) defs from here instead
  ! - jprv = dependent on specific RTTOV SP setting

  USE parkind1, ONLY : jpim, jpit, jpis, jpib, jprm, jprd, jprb

  IMPLICIT NONE

  ! Integer Kinds
!  INTEGER, PARAMETER :: jpim = SELECTED_INT_KIND(9)       !< Standard integer type (32-bit)
!  INTEGER, PARAMETER :: jpit = SELECTED_INT_KIND(2)       !< Tiny integer (8-bit, only used internally by RTTOV)
!  INTEGER, PARAMETER :: jpis = SELECTED_INT_KIND(4)       !< Small integer (16-bit, only used internally by RTTOV)
!  INTEGER, PARAMETER :: jpib = SELECTED_INT_KIND(12)      !< Big integer (64-bit, only used internally by RTTOV)

  ! Real Kinds
#ifdef RTTOV_KINDS_SINGLE
      INTEGER, PARAMETER :: jprv = jprm
#else
      INTEGER, PARAMETER :: jprv = jprd
#endif

!  INTEGER, PARAMETER :: jprv = SELECTED_REAL_KIND(13,300) !< Standard real type (64-bit)
!  INTEGER, PARAMETER :: jprm = SELECTED_REAL_KIND(6,37)   !< Medium real (32-bit, only used internally by RTTOV)
!  INTEGER, PARAMETER :: jprd = SELECTED_REAL_KIND(13,300) !< Double precision/64-bit (used by yomhook.F90)

  ! Logical Kinds
  INTEGER, PARAMETER :: jplm = KIND(.TRUE.)               !< Standard logical type

END MODULE rttov_kinds

