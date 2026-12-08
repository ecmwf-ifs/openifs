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


!     Initialize variables that control layout of distribution
!     --------------------------------------------------------
NAMELIST/NAMPAR1/ LSPLIT,LEQ_REGIONS,NSLPAD,&
      &NSTRIN,NSTROUT,NFLDIN,NCOMBFLEN,&
      &NOUTTYPE,&
      &LSLONDEM,LSPLITOUT,NWRTOUT,&
      &LSLDEBUG,LVECADIN,&
      &LSYNC_SLCOM,LSYNC_SLCOM2,LSYNC_POSTSLCOM2,LSYNC_CALSL,LSYNC_TRANS,LGPTOT_CAP,&
      &M_BARRINC_DIWRGRID,L_GATHERV_WRGP,&
      &NDISTIO,&
      &LUSEWRGRIDALL,&
      &NTRANS_SYNC_LEVEL
!     ------------------------------------------------------------------



