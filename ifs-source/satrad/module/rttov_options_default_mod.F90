! (C) Copyright 1989- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

module rttov_options_default_mod
! Compiler workaround. REK (11-Apr-2012)
! When open-MP is active and a structure which is using rttov_options is
! declared threadprivate, then the linker fails.
! The workaround consists in removing the pre-initialization in the definition
! of the structure rttov_options. Then we have to initialize any structure
! 'rttov_options' in the programs/subroutines where they are declared.
! Arguments in intent(in) are not concerned.
#ifdef NECSX
contains
subroutine rttov_options_default(opts)
use rttov_kinds, only : jpim, jprv
use rttov_types, only : rttov_options
type(rttov_options) :: opts
opts%ipcreg = -1_jpim
opts%cldcol_threshold=0.05_jprv
opts%addinterp  = .false.
opts%addpc      = .false.
opts%addradrec  = .false.
opts%addsolar   = .false.
opts%addaerosl  = .false.
opts%addclouds  = .false.
opts%switchrad  = .false.
opts%spacetop   = .true.
opts%lgradp     = .true.
opts%use_q2m    = .false.
opts%apply_reg_limits = .true.
opts%verbose_checkinput_warnings = .true.
opts%ozone_data = .false.
opts%co2_data   = .false.
opts%n2o_data   = .false.
opts%co_data    = .false.
opts%ch4_data   = .false.
opts%clw_data   = .false.
opts%addrefrac  = .false.
opts%do_checkinput = .true.
end subroutine rttov_options_default
#endif
End Module rttov_options_default_mod
