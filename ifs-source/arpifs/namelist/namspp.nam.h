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

NAMELIST /NAMSPP/ LSPP, CSPP_MODEL_NAME &
                &,LRAMIDLIMIT1, LUSE_SETRAN, LNSEED_OFFS0 &
                &,XPRESS_PHR_ST &
                &,LRDPATINIT,LWRPATTRUN,NWRPATTRUN,NHOUR_PATTRUN,NSTEP_PATTRUN,LRESETSEED,LABSTIMSEED,IRESETSEEDFRQ &
                &,CLSPP_RDPATINIT,CLSPP_WRPATTRUN, NPATFR, LGPNORM_RF, ISHIFTSEED &
                &,IEZDIAG_POS &
                &,LSPG_SPP,SPGMU,SPGLAMBDA,SPGSIGMA,SPGQ,SPGADTMIN,SPGADTMAX,SPGMAXSUBSTEPS
