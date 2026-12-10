! (C) Copyright 2011- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
! 
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction

 Subroutine rttvi( &
 & knproc,kmyproc, kerr, &
 & nrttovid, nlev, nmxchan, &
 & satcoef, platform, satellite, instrument, &
 & numchans, ivch, pcwn, &
 & ntoplevels, &
 & preslev, laerosol, lcloud, ltelsem, lsolar)
 use parkind1 , only: jprb
 use rttov_options_default_mod
 use rttov_kinds, only:&
 & jpim
 integer(kind=jpim), intent(in) :: nrttovid
 integer(kind=jpim), intent(in) :: nlev
 integer(kind=jpim), intent(in) :: nmxchan
 integer(kind=jpim), intent(in) :: knproc
 integer(kind=jpim), intent(in) :: kmyproc
 integer(kind=jpim), intent(in) :: satcoef (nrttovid)
 integer(kind=jpim), intent(in) :: platform(nrttovid)
 integer(kind=jpim), intent(in) :: satellite(nrttovid)
 integer(kind=jpim), intent(in) :: instrument(nrttovid)
 logical, intent(in) :: laerosol(nrttovid)
 logical, intent(in) :: lcloud(nrttovid)
 logical, intent(in) :: ltelsem
 logical, intent(in) :: lsolar(nrttovid)
 integer(kind=jpim), intent(inout) :: numchans(nrttovid)
 integer(kind=jpim), intent(out) :: kerr(nrttovid)
 real(kind=jprb), intent(out) :: preslev(nlev)
 integer(kind=jpim), intent(inout), target :: ivch(nmxchan,nrttovid)
 real(kind=jprb), intent(out) :: pcwn(nmxchan,nrttovid)
 integer(kind=jpim), intent(inout) :: ntoplevels(nrttovid)
call abor1("rttvi should never be called with this build configuration - EXITING")
END SUBROUTINE rttvi
