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

! * FLAKE PARAMETERS
!     ------------------------------------------------------------------
NAMELIST/NAMPARFLAKE/&
! * flake related (new parameterization) constants
& RC_SHAPE, RC_OC_MAXICEZ, RC_OC_MAXDEPTH, RC_CBL_1, &
& RC_CBL_2, RC_SBL_ZM_N, RC_SBL_ZM_S, RC_SBL_ZM_I, RC_RELAX_H, &
& RC_RELAX_C, RC_T_MIN, RC_T_MAX, &
& RC_B1, RC_B2, RC_S_LIN, RPHI_S_PR0_LIN, &
& RC_I_LIN, RPHI_I_PR0_LIN, RPHI_I_PR1_LIN, &
& RH_ICE_MAX, RTPL_A_T, ROPT_WAT_EXTC1_REF, ROPT_WAT_FRAC1_TRANS, &
& ROPT_WAT_EXTC1_TRANS, ROPT_WAT_EXTC2_TRANS, ROPT_WICE_EXTC1_REF, &
& ROPT_BICE_EXTC1_REF, ROPT_ICE_EXTC1_OP, RDEPTH_W_MAX, RDEPTH_W_MIN, &
& RD_C_T_DT_MAX_A, RC_I_FLK_A, RH_ICE_FUSION_A, RH_ICE_FUSION_B, &
& RT_ICE_MIN_FLK, RCONV_EQUIL_A, RCONV_EQUIL_B, &
& RCONV_EQUIL_C
!     ------------------------------------------------------------------
