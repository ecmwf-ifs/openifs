# (C) Copyright 1989- ECMWF.
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# 
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction

 
# Selectively add back files that are required for forecast-only or
# OpenIFS-only but have been removed by arpifs_fc_exclude.cmake
list(APPEND arpifs.${PREC}_src
  arpifs/module/parersca.F90
  arpifs/module/varbc_class.F90
  arpifs/module/varbc_pred.F90
  arpifs/module/varbc_table.F90
  arpifs/oops/errormod_fields_mod.F90
  arpifs/oops/generic_ctlvec_mod.F90
  # Other files needed to satisfy dependencies
  arpifs/pp_obs/apache.F90
  arpifs/pp_obs/ctstar.F90
  arpifs/pp_obs/pos.F90
  arpifs/pp_obs/pos_prepgfl.F90
  arpifs/pp_obs/pp2dint.F90
  arpifs/pp_obs/ppflev.F90
  arpifs/pp_obs/ppgeop.F90
  arpifs/pp_obs/ppinit.F90
  arpifs/pp_obs/ppintp.F90
  arpifs/pp_obs/ppitpq.F90
  arpifs/pp_obs/ppleta.F90
  arpifs/pp_obs/pplteta.F90
  arpifs/pp_obs/ppltp.F90
  arpifs/pp_obs/ppltw.F90
  arpifs/pp_obs/pppmer.F90
  arpifs/pp_obs/ppq.F90
  arpifs/pp_obs/ppreq.F90
  arpifs/pp_obs/ppsta.F90
  arpifs/pp_obs/ppt.F90
  arpifs/pp_obs/ppt_old.F90
  arpifs/pp_obs/ppthpw.F90
  arpifs/pp_obs/ppuv.F90
  arpifs/pp_obs/ppvvel.F90
  arpifs/pp_obs/seapre.F90
  arpifs/pp_obs/troplev.F90
  arpifs/pp_obs/fpedrd_ll.F90
  # Other files included in previous OpenIFS releases
  arpifs/dfi/suini.F90
  arpifs/fullpos/endpos_prepgfl.F90
  arpifs/module/parcma.F90
  arpifs/module/pardim.F90
  arpifs/module/pardimo.F90
  arpifs/module/sats_mix.F90
  arpifs/module/yomancs.F90
  arpifs/module/yomcmempar.F90
  arpifs/module/yomct0.F90
  arpifs/module/yomdyncore.F90
  arpifs/module/yomlimb.F90
  arpifs/module/yomlun.F90
  arpifs/module/yommp0.F90
  arpifs/module/yommts.F90
  arpifs/module/yomsats.F90
  arpifs/module/yomsmos.F90
  arpifs/utility/posnam.F90
  arpifs/utility/posname.F90
  arpifs/dfi/dfi.F90
  # Include satrad module rttov_options_default_mod
  # which is required to satisfy a dependency in the
  # automatically generated rttvi dummy
  # Inclusion here assumes satrad project is excluded,
  # if it is not excluded a cyclic dependence will occur.
  satrad/module/rttov_options_default_mod.F90
)

ecbuild_list_add_pattern(LIST arpifs.${PREC}_src GLOB
# need to add the local copy of emos libs and forecast-only dummies
# so that arpifs can build with both forecast-only and openifs-only
  openifs/emos/*
  openifs/dummy_fc_only/*
  openifs/dummy_ifsobs/*
  openifs/var/*
)
