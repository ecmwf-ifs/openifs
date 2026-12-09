! Description:
!> @file
!!   Defines various constants used by RTTOV
!
!> @brief
!!   Defines various constants used by RTTOV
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
MODULE rttov_const

  USE rttov_kinds, ONLY : jpim, jprv, jplm
  IMPLICIT NONE

  ! -------------------------------------------------------
  ! General
  ! -------------------------------------------------------
  ! Version number of the current code
  INTEGER(jpim), PARAMETER :: version = 14
  INTEGER(jpim), PARAMETER :: release = 0
  INTEGER(jpim), PARAMETER :: minor_version = 0

  ! Min/max version numbers of compatible coefficient files:
  !   rtcoef files with "version" outside range will be rejected
  INTEGER(jpim), PARAMETER :: rtcoef_version_compatible_min = 12
  INTEGER(jpim), PARAMETER :: rtcoef_version_compatible_max = 14
  !   aertable/hydrotable files with "version" outside range will be rejected
  INTEGER(jpim), PARAMETER :: aer_hydro_table_version_compatible_min = 4
  INTEGER(jpim), PARAMETER :: aer_hydro_table_version_compatible_max = 4
  !   MFASIS NN files with "version" outside range will be rejected
  INTEGER(jpim), PARAMETER :: mfasis_nn_version_compatible_min = 2
  INTEGER(jpim), PARAMETER :: mfasis_nn_version_compatible_max = 2
  !   PC-RTTOV files with "version" outside range will be rejected
  INTEGER(jpim), PARAMETER :: pccoef_version_compatible_min = 6
  INTEGER(jpim), PARAMETER :: pccoef_version_compatible_max = 6

  ! Filename prefixes for RTTOV coefficient files
  CHARACTER(LEN=*), PARAMETER :: aertable_filestem = 'rttov_aertable'
  CHARACTER(LEN=*), PARAMETER :: hydrotable_filestem = 'rttov_hydrotable'
  CHARACTER(LEN=*), PARAMETER :: mfasis_nn_hydro_filestem = 'rttov_mfasis_nn_hydro'
  CHARACTER(LEN=*), PARAMETER :: mfasis_nn_aer_filestem = 'rttov_mfasis_nn_aer'
  CHARACTER(LEN=*), PARAMETER :: pccoef_filestem = 'pccoef'

  ! Values for identifying RTTOV coefficient files
  CHARACTER(LEN=16), PARAMETER :: rttov_magic_string = '%RTTOV_COEFF    '
  REAL(jprv),        PARAMETER :: rttov_magic_number = 1.2345E+12_jprv

  ! Standard error unit number (for HPUX standard error unit number is 7)
  INTEGER(jpim), PARAMETER :: default_err_unit = 0

  ! Error status values
  INTEGER(jpim), PARAMETER :: errorstatus_success = 0
  INTEGER(jpim), PARAMETER :: errorstatus_fatal   = 1

  ! Allocation/deallocation flag values
  LOGICAL(jplm), PARAMETER :: alloc_flag   = .TRUE.
  LOGICAL(jplm), PARAMETER :: dealloc_flag = .FALSE.

  ! -------------------------------------------------------
  ! Precision and numerical constants
  ! -------------------------------------------------------
  ! Try to ensure this is large enough to avoid overflows in reciprocals but small enough to not affect the calculations.
  REAL(jprv), PARAMETER :: max_exp_exponent = 50._jprv   ! approx 1e22 which should be sufficiently big for most purposes
  REAL(jprv), PARAMETER :: min_exponent     = 1E-16_jprv ! approx log_10(1+2^-52) - anything raised to this power or smaller
                                                         ! should be approx equal to 1
  REAL(jprv), PARAMETER :: realtol          = 1E-15_jprv ! Tolerance for real (in)equality tests
  ! small_val is defined in rttov_transmit_thermal to avoid compiler incompatibility
  ! small_val is used in rttov_transmit_thermal to ensure small values do not result in underflows. In subsequent calculations
  ! these values are multiplied together hence the exponent of 1/3.
  ! REAL(jprv)            :: small_val = (tiny(min_exponent)) ** (0.333333_jprv) ! XLF doesn't like 1/3

  ! Non-zero coefficient bounds not set
  INTEGER(jpim), PARAMETER :: upper_layer_bound_not_set = 9999

  ! -------------------------------------------------------
  ! Physical constants
  ! -------------------------------------------------------
  ! Molecular weights  (g/mole) are calculated by adding NIST Standard Atomic Weights
  ! Molecular weight of dry air refers to US standard atmosphere 1976
  ! NIST  Standard Atomic Weight are:
  ! H    1.00794   (7)
  ! C   12.0107    (8)
  ! N   14.0067    (2)
  ! O   15.9994    (3)
  ! http://webbook.nist.gov/chemistry/form-ser.html
  REAL(jprv), PARAMETER :: mair   = 28.9644_jprv
  REAL(jprv), PARAMETER :: mh2o   = 18.01528_jprv
  REAL(jprv), PARAMETER :: mo3    = 47.9982_jprv
  REAL(jprv), PARAMETER :: mco2   = 44.0095_jprv
  REAL(jprv), PARAMETER :: mch4   = 16.04246_jprv
  REAL(jprv), PARAMETER :: mn2o   = 44.0128_jprv
  REAL(jprv), PARAMETER :: mco    = 28.0101_jprv
  REAL(jprv), PARAMETER :: mso2   = 64.064_jprv
  REAL(jprv), PARAMETER :: mo2    = 31.9988_jprv
  REAL(jprv), PARAMETER :: mno    = 30.0061_jprv
  REAL(jprv), PARAMETER :: mno2   = 46.0055_jprv
  REAL(jprv), PARAMETER :: mhno3  = 63.0128_jprv
  REAL(jprv), PARAMETER :: mocs   = 60.075_jprv
  REAL(jprv), PARAMETER :: mn2    = 28.0134_jprv
  REAL(jprv), PARAMETER :: mccl4  = 153.823_jprv
  REAL(jprv), PARAMETER :: mcfc11 = 137.368_jprv ! CFCl3
  REAL(jprv), PARAMETER :: mcfc12 = 120.914_jprv ! CF2Cl2
  REAL(jprv), PARAMETER :: mcfc14 = 88.0043_jprv ! CF4

  ! Ozone density at S.T.P in kg/m^2
  ! Reference: https://software.ecmwf.int/wiki/pages/viewpage.action?pageId=61121586
  ! [Ozone density at S.T.P.: 4.4615E-04 mol/m^2] * [O3 molecular weight: 47.9982E-03 kg/mol] = 2.1414E-05 kg/m^2
  REAL(jprv), PARAMETER :: rho_ozone_stp = 2.1414E-05_jprv

  ! Density of liquid water [kg/kg]
  REAL(jprv), PARAMETER :: rho_water = 1.E3_jprv

  ! Fundamental constants taken from http://physics.nist.gov/constants
  ! Eite Tiesinga, Peter J. Mohr, David B. Newell, and Barry N. Taylor (2019),
  ! "The 2018 CODATA Recommended Values of the Fundamental Physical Constants"
  ! (Web Version 8.0).

  ! Avogadro constant (mol^-1, exact)
  REAL(jprv), PARAMETER :: na = 6.02214076E23_jprv

  ! Universal gas constant (J/mol/K, exact)
  REAL(jprv), PARAMETER :: rgc = 8.314462618_jprv

  ! Acceleration due to gravity (m/s^2, exact)
  REAL(jprv), PARAMETER :: gravity = 9.80665_jprv

  ! Boltzman constant (J/K, exact)
  REAL(jprv), PARAMETER :: kb = 1.380649E-23_jprv

  ! Speed of light (cm/s, exact)
  REAL(jprv), PARAMETER :: speedl = 29979245800.0_jprv

  ! Planck constant: 6.62607015E-34 (J/Hz, exact, not used in RTTOV)

  ! c1 = 2hc**2; c2 = hc/k (h, c, k values are exact; c1, c2 truncated at 10sf)
  REAL(jprv), PARAMETER :: planck_c1 = 1.191042972E-05_jprv ! * mW/(m2 sr cm^-4)
  REAL(jprv), PARAMETER :: planck_c2 = 1.438776878_jprv     ! cm K

  ! Kaye & Laby latest library edition is 16e 1995, and gives
  ! * earth mean radius r= 6371.00 km (p191)
  !    [defined as [(r_equator)^2 (r_pole)]^1/3]
  REAL(jprv), PARAMETER :: pi            = 3.1415926536_jprv
  REAL(jprv), PARAMETER :: deg2rad       = pi / 180.0_jprv
  REAL(jprv), PARAMETER :: rad2deg       = 1._jprv / deg2rad
  REAL(jprv), PARAMETER :: earthradius   = 6371.00_jprv
  REAL(jprv), PARAMETER :: flatt         = 3.3528107E-3_jprv
  REAL(jprv), PARAMETER :: omega         = 7292115E-11_jprv
  REAL(jprv), PARAMETER :: eqrad         = 6378.137_jprv
  REAL(jprv), PARAMETER :: grave         = 9.7803267715_jprv
  REAL(jprv), PARAMETER :: pi_r          = 1._jprv / pi
  REAL(jprv), PARAMETER :: z4pi_r        = 0.25_jprv * pi_r
  REAL(jprv), PARAMETER :: sec_theta_eff = 1.743446796_jprv   ! theta_eff = 55 degrees

  ! The Cosmic Microwave Background Spectrum from the Full COBE FIRAS Data Set
  ! Fixsen D.J. et al Astrophysical Journal v.473, p.576 December 1996
  ! CMBR = 2.728 +- 0.004K
  REAL(jprv), PARAMETER :: tcosmic = 2.728_jprv

  ! zero temperature (K)
  REAL(jprv), PARAMETER :: t0 = 273.15_jprv

  ! standard pressure (hPa)
  REAL(jprv), PARAMETER :: p0 = 1013.25_jprv

  ! -------------------------------------------------------
  ! Satellite and instrument information
  ! -------------------------------------------------------
  ! Platform ID codes
  INTEGER(jpim), PARAMETER :: nplatforms = 87
  ! NB ID 22 was changed from "insat_3d" - use ID 40 for INSAT3
  !    IDs 41 and 45 are for ground-based and airborne sensors (experimental)
  INTEGER(jpim), PARAMETER :: &
         platform_id_noaa      = 1,  platform_id_dmsp      = 2,  platform_id_meteosat  = 3,  &
         platform_id_goes      = 4,  platform_id_gms       = 5,  platform_id_fy2       = 6,  &
         platform_id_trmm      = 7,  platform_id_ers       = 8,  platform_id_eos       = 9,  &
         platform_id_metop     = 10, platform_id_envisat   = 11, platform_id_msg       = 12, &
         platform_id_fy1       = 13, platform_id_adeos     = 14, platform_id_mtsat     = 15, &
         platform_id_coriolis  = 16, platform_id_jpss      = 17, platform_id_gifts     = 18, &
         platform_id_sentinel3 = 19, platform_id_meghatr   = 20, platform_id_kalpana   = 21, &
         platform_id_meteor    = 22, platform_id_fy3       = 23, platform_id_coms      = 24, &
         platform_id_meteorm   = 25, platform_id_gosat     = 26, platform_id_calipso   = 27, &
         platform_id_dummy     = 28, platform_id_gcomw     = 29, platform_id_nimbus    = 30, &
         platform_id_himawari  = 31, platform_id_mtg       = 32, platform_id_saral     = 33, &
         platform_id_metopsg   = 34, platform_id_landsat   = 35, platform_id_jason     = 36, &
         platform_id_gpm       = 37, platform_id_insat1    = 38, platform_id_insat2    = 39, &
         platform_id_insat3    = 40, platform_id_ground    = 41, platform_id_dscovr    = 42, &
         platform_id_clarreo   = 43, platform_id_ticfire   = 44, platform_id_aircraft  = 45, &
         platform_id_iss       = 46, platform_id_hj1       = 47, platform_id_gkompsat2 = 48, &
         platform_id_gcomc     = 49, platform_id_smos      = 50, platform_id_ors       = 51, &
         platform_id_fy4       = 52, platform_id_tropics   = 53, platform_id_gf5       = 54, &
         platform_id_hy2       = 55, platform_id_cloudsat  = 56, platform_id_cloudcore = 57, &
         platform_id_forum     = 58, platform_id_tempest   = 59, platform_id_jasoncs   = 60, &
         platform_id_electrol  = 61, platform_id_oms       = 62, platform_id_sentinel2 = 63, &
         platform_id_cloudctrl = 64, platform_id_trishna   = 65, platform_id_sbg       = 66, &
         platform_id_saphirhy  = 67, platform_id_aws       = 68, platform_id_cmimmw    = 69, &
         platform_id_earthcare = 70, platform_id_sentinl5p = 71, platform_id_polsir    = 72, &
         platform_id_oceansat  = 73, platform_id_micro2b   = 74, platform_id_gosatgw   = 75, &
         platform_id_wsfm      = 76, platform_id_co2m      = 77, platform_id_prefire   = 78, &
         platform_id_cimr      = 79, platform_id_fy4m      = 80, platform_id_jiheng    = 81, &
         platform_id_micro2c   = 82, platform_id_hyms      = 83, platform_id_smap      = 84, &
         platform_id_lstm      = 85, platform_id_geoxo     = 86, platform_id_tms       = 87

  ! Platform names
  INTEGER(jpim), PARAMETER :: len_platform = 9
  CHARACTER(LEN=len_platform), PARAMETER :: platform_name(nplatforms) = &
         (/ 'noaa     ', 'dmsp     ', 'meteosat ', 'goes     ', 'gms      ', &
            'fy2      ', 'trmm     ', 'ers      ', 'eos      ', 'metop    ', &
            'envisat  ', 'msg      ', 'fy1      ', 'adeos    ', 'mtsat    ', &
            'coriolis ', 'jpss     ', 'gifts    ', 'sentinel3', 'meghatr  ', &
            'kalpana  ', 'meteor   ', 'fy3      ', 'coms     ', 'meteor-m ', &
            'gosat    ', 'calipso  ', 'dummy    ', 'gcom-w   ', 'nimbus   ', &
            'himawari ', 'mtg      ', 'saral    ', 'metopsg  ', 'landsat  ', &
            'jason    ', 'gpm      ', 'insat1   ', 'insat2   ', 'insat3   ', &
            'ground   ', 'dscovr   ', 'clarreo  ', 'ticfire  ', 'aircraft ', &
            'iss      ', 'hj1      ', 'gkompsat2', 'gcom-c   ', 'smos     ', &
            'ors      ', 'fy4      ', 'tropics  ', 'gf5      ', 'hy2      ', &
            'cloudsat ', 'cloudcore', 'forum    ', 'tempest  ', 'jasoncs  ', &
            'electro-l', 'oms      ', 'sentinel2', 'cloudctrl', 'trishna  ', &
            'sbg      ', 'saphirhy ', 'aws      ', 'cmimmw   ', 'earthcare', &
            'sentinl5p', 'polsir   ', 'oceansat ', 'micro2b  ', 'gosat-gw ', &
            'wsfm     ', 'co2m     ', 'prefire  ', 'cimr     ', 'fy4m     ', &
            'jiheng   ', 'micro2c  ', 'hyms     ', 'smap     ', 'lstm     ', &
            'geoxo    ', 'tms      ' /)

  ! Instrument ID codes
  INTEGER(jpim), PARAMETER :: &
         inst_id_hirs       =   0, inst_id_msu      =   1, inst_id_ssu      =   2, inst_id_amsua    =   3, &
         inst_id_amsub      =   4, inst_id_avhrr    =   5, inst_id_ssmi     =   6, inst_id_vtpr1    =   7, &
         inst_id_vtpr2      =   8, inst_id_tmi      =   9, inst_id_ssmis    =  10, inst_id_airs     =  11, &
         inst_id_hsb        =  12, inst_id_modis    =  13, inst_id_atsr     =  14, inst_id_mhs      =  15, &
         inst_id_iasi       =  16, inst_id_amsre    =  17, inst_id_gmsim    =  18, inst_id_atms     =  19, &
         inst_id_mviri      =  20, inst_id_seviri   =  21, inst_id_goesim   =  22, inst_id_goessd   =  23, &
         inst_id_mtsatim    =  24, inst_id_vissr    =  25, inst_id_mvisr    =  26, inst_id_cris     =  27, &
         inst_id_crisfsr    =  28, inst_id_viirs    =  29, inst_id_windsat  =  30, inst_id_gifts    =  31, &
         inst_id_ssmt       =  32, inst_id_ssmt2    =  33, inst_id_saphir   =  34, inst_id_madras   =  35, &
         inst_id_ssmisz     =  36, inst_id_vhrr     =  37, inst_id_insatim  =  38, inst_id_insatsd  =  39, &
         inst_id_mwts       =  40, inst_id_mwhs     =  41, inst_id_iras     =  42, inst_id_mwri     =  43, &
         inst_id_abi        =  44, inst_id_mi       =  45, inst_id_msumr    =  46, inst_id_tansofts =  47, &
         inst_id_iir        =  48, inst_id_mwr      =  49, inst_id_dummyir  =  50, inst_id_dummymw  =  51, &
         inst_id_dummyhi    =  52, inst_id_dummypo  =  53, inst_id_scams    =  54, inst_id_smmr     =  55, &
         inst_id_ahi        =  56, inst_id_irs      =  57, inst_id_altika   =  58, inst_id_iasing   =  59, &
         inst_id_tm         =  60, inst_id_fci      =  61, inst_id_amsr1    =  62, inst_id_amsr2    =  63, &
         inst_id_vissr2     =  64, inst_id_slstr    =  65, inst_id_tirs     =  66, inst_id_amr      =  67, &
         inst_id_oli        =  68, inst_id_iris     =  69, inst_id_ici      =  70, inst_id_gmi      =  71, &
         inst_id_mwts2      =  72, inst_id_mwhs2    =  73, inst_id_aster    =  74, inst_id_hatpro   =  75, &
         inst_id_mtvzagy    =  76, inst_id_metimage =  77, inst_id_mws      =  78, inst_id_mwi      =  79, &
         inst_id_epic       =  80, inst_id_mrir     =  81, inst_id_si       =  82, inst_id_mrfirs   =  83, &
         inst_id_mbfiri     =  84, inst_id_lhr      =  85, inst_id_ismar    =  86, inst_id_mersi1   =  87, &
         inst_id_mersi2     =  88, inst_id_ecostres =  89, inst_id_irmss    =  90, inst_id_olci     =  91, &
         inst_id_thir       =  92, inst_id_ami      =  93, inst_id_ikfs2    =  94, inst_id_li       =  95, &
         inst_id_sgli       =  96, inst_id_hiras    =  97, inst_id_giirs    =  98, inst_id_agri     =  99, &
         inst_id_pmr        = 100, inst_id_miras    = 101, inst_id_cowvr    = 102, inst_id_tropics  = 103, &
         inst_id_vims       = 104, inst_id_dpr      = 105, inst_id_hy2mwri  = 106, inst_id_cpr      = 107, &
         inst_id_saphirng   = 108, inst_id_forum    = 109, inst_id_tempest  = 110, inst_id_marss    = 111, &
         inst_id_virr       = 112, inst_id_sirs     = 113, inst_id_hirasfsr = 114, inst_id_hrir     = 115, &
         inst_id_amrc       = 116, inst_id_msugs    = 117, inst_id_hytes    = 118, inst_id_gems1    = 119, &
         inst_id_sntnl2_msi = 120, inst_id_hyms     = 121, inst_id_tir      = 122, inst_id_sbg      = 123, &
         inst_id_gome2      = 124, inst_id_saphirhy = 125, inst_id_aws      = 126, inst_id_cmimmw   = 127, &
         inst_id_ecare_msi  = 128, inst_id_tropomi  = 129, inst_id_sentinl5 = 130, inst_id_mersill  = 131, &
         inst_id_mwts3      = 132, inst_id_hiras2   = 133, inst_id_polsir   = 134, inst_id_esmr     = 135, &
         inst_id_nems       = 136, inst_id_eccpr    = 137, inst_id_ssh      = 138, inst_id_amsuamhs = 139, &
         inst_id_mwhs2e     = 140, inst_id_sstm     = 141, inst_id_mhsm2b   = 142, inst_id_amsr3    = 143, &
         inst_id_wsfmmwi    = 144, inst_id_mwsfy3   = 145, inst_id_scr      = 146, inst_id_clim     = 147, &
         inst_id_mwiici     = 148, inst_id_tirspfire= 149, inst_id_cimr     = 150, inst_id_fy4mws   = 151, &
         inst_id_mwrirm     = 152, inst_id_mersirm  = 153, inst_id_fy3pmr   = 154, inst_id_jiheng   = 155, &
         inst_id_mersi3     = 156, inst_id_mwri2    = 157, inst_id_airs_l1c = 158, inst_id_eoir     = 159, &
         inst_id_smap       = 160, inst_id_lstm     = 161, inst_id_gxs      = 162, inst_id_tms      = 163

  INTEGER(jpim), PARAMETER :: ninst = 164
  ! List of instruments - NB HIRS is number 0
  INTEGER(jpim), PARAMETER :: len_instrument = 8
  CHARACTER(LEN=len_instrument), PARAMETER :: inst_name(0:ninst-1) =     &
          (/ 'hirs    ', 'msu     ', 'ssu     ', 'amsua   ', 'amsub   ', &
             'avhrr   ', 'ssmi    ', 'vtpr1   ', 'vtpr2   ', 'tmi     ', &
             'ssmis   ', 'airs    ', 'hsb     ', 'modis   ', 'atsr    ', &
             'mhs     ', 'iasi    ', 'amsre   ', 'imager  ', 'atms    ', &
             'mviri   ', 'seviri  ', 'imager  ', 'sounder ', 'imager  ', &
             'vissr   ', 'mvisr   ', 'cris    ', 'cris-fsr', 'viirs   ', &
             'windsat ', 'gifts   ', 'ssmt    ', 'ssmt2   ', 'saphir  ', &
             'madras  ', 'ssmisz  ', 'vhrr    ', 'imager  ', 'sounder ', &
             'mwts    ', 'mwhs    ', 'iras    ', 'mwri    ', 'abi     ', &
             'mi      ', 'msumr   ', 'tansofts', 'iir     ', 'mwr     ', &
             'dummyir ', 'dummymw ', 'dummyhi ', 'dummypo ', 'scams   ', &
             'smmr    ', 'ahi     ', 'irs     ', 'altika  ', 'iasing  ', &
             'tm      ', 'fci     ', 'amsr    ', 'amsr2   ', 'vissr   ', &
             'slstr   ', 'tirs    ', 'amr     ', 'oli     ', 'iris    ', &
             'ici     ', 'gmi     ', 'mwts2   ', 'mwhs2   ', 'aster   ', &
             'hatpro  ', 'mtvzagy ', 'metimage', 'mws     ', 'mwi     ', &
             'epic    ', 'mrir    ', 'si      ', 'mrfirs  ', 'mbfiri  ', &
             'lhr     ', 'ismar   ', 'mersi1  ', 'mersi2  ', 'ecostres', &
             'irmss   ', 'olci    ', 'thir    ', 'ami     ', 'ikfs2   ', &
             'li      ', 'sgli    ', 'hiras   ', 'giirs   ', 'agri    ', &
             'pmr     ', 'miras   ', 'cowvr   ', 'tropics ', 'vims    ', &
             'dpr     ', 'hy2mwri ', 'cpr     ', 'saphirng', 'forum   ', &
             'tempest ', 'marss   ', 'virr    ', 'sirs    ', 'hirasfsr', &
             'hrir    ', 'amrc    ', 'msugs   ', 'hytes   ', 'gems1   ', &
             'msi     ', 'hyms    ', 'tir     ', 'sbg     ', 'gome2   ', &
             'saphirhy', 'aws     ', 'cmimmw  ', 'msi     ', 'tropomi ', &
             'sentinl5', 'mersill ', 'mwts3   ', 'hiras2  ', 'polsir  ', &
             'esmr    ', 'nems    ', 'eccpr   ', 'ssh     ', 'amsuamhs', &
             'mwhs2e  ', 'sstm    ', 'mhsm2b  ', 'amsr3   ', 'wsfmmwi ', &
             'mwsfy3  ', 'scr     ', 'clim    ', 'mwiici  ', 'tirs    ', &
             'cimr    ', 'fy4mws  ', 'mwrirm  ', 'mersirm ', 'fy3pmr  ', &
             'jiheng  ', 'mersi3  ', 'mwri2   ', 'airs_l1c', 'eoir    ', &
             'smap    ', 'lstm    ', 'gxs     ', 'tms     ' /)

  ! Sensor type ID codes
  INTEGER(jpim), PARAMETER :: nsensors = 4
  INTEGER(jpim), PARAMETER :: &
         sensor_id_ir = 1, &
         sensor_id_mw = 2, &
         sensor_id_hi = 3, &
         sensor_id_po = 4

  ! Sensor type names
  CHARACTER(LEN=2), PARAMETER :: sensor_name(nsensors) = &
         (/ 'ir', 'mw', 'hi', 'po' /)

  ! Sensor types corresponding to entries in the inst_name array
  INTEGER(jpim), PARAMETER :: sensor_id(0:ninst-1) = (/ &
    sensor_id_ir, sensor_id_mw, sensor_id_ir, sensor_id_mw, sensor_id_mw, &
    sensor_id_ir, sensor_id_mw, sensor_id_ir, sensor_id_ir, sensor_id_mw, &
    sensor_id_mw, sensor_id_hi, sensor_id_mw, sensor_id_ir, sensor_id_ir, &
    sensor_id_mw, sensor_id_hi, sensor_id_mw, sensor_id_ir, sensor_id_mw, &
    sensor_id_ir, sensor_id_ir, sensor_id_ir, sensor_id_ir, sensor_id_ir, &
    sensor_id_ir, sensor_id_ir, sensor_id_hi, sensor_id_hi, sensor_id_ir, &
    sensor_id_po, sensor_id_hi, sensor_id_mw, sensor_id_mw, sensor_id_mw, &
    sensor_id_mw, sensor_id_mw, sensor_id_ir, sensor_id_ir, sensor_id_ir, &
    sensor_id_mw, sensor_id_mw, sensor_id_ir, sensor_id_mw, sensor_id_ir, &
    sensor_id_ir, sensor_id_ir, sensor_id_hi, sensor_id_ir, sensor_id_mw, &
    sensor_id_ir, sensor_id_mw, sensor_id_hi, sensor_id_po, sensor_id_mw, &
    sensor_id_mw, sensor_id_ir, sensor_id_hi, sensor_id_mw, sensor_id_hi, &
    sensor_id_ir, sensor_id_ir, sensor_id_mw, sensor_id_mw, sensor_id_ir, &
    sensor_id_ir, sensor_id_ir, sensor_id_mw, sensor_id_ir, sensor_id_hi, &
    sensor_id_mw, sensor_id_mw, sensor_id_mw, sensor_id_mw, sensor_id_ir, &
    sensor_id_mw, sensor_id_mw, sensor_id_ir, sensor_id_mw, sensor_id_mw, &
    sensor_id_ir, sensor_id_ir, sensor_id_hi, sensor_id_hi, sensor_id_ir, &
    sensor_id_hi, sensor_id_mw, sensor_id_ir, sensor_id_ir, sensor_id_ir, &
    sensor_id_ir, sensor_id_ir, sensor_id_ir, sensor_id_ir, sensor_id_hi, &
    sensor_id_ir, sensor_id_ir, sensor_id_hi, sensor_id_hi, sensor_id_ir, &
    sensor_id_ir, sensor_id_po, sensor_id_po, sensor_id_mw, sensor_id_ir, &
    sensor_id_mw, sensor_id_mw, sensor_id_mw, sensor_id_mw, sensor_id_hi, &
    sensor_id_mw, sensor_id_mw, sensor_id_ir, sensor_id_ir, sensor_id_hi, &
    sensor_id_ir, sensor_id_mw, sensor_id_ir, sensor_id_hi, sensor_id_mw, &
    sensor_id_ir, sensor_id_mw, sensor_id_ir, sensor_id_ir, sensor_id_hi, &
    sensor_id_mw, sensor_id_mw, sensor_id_mw, sensor_id_ir, sensor_id_hi, &
    sensor_id_hi, sensor_id_ir, sensor_id_mw, sensor_id_hi, sensor_id_mw, &
    sensor_id_mw, sensor_id_mw, sensor_id_mw, sensor_id_ir, sensor_id_mw, &
    sensor_id_mw, sensor_id_ir, sensor_id_mw, sensor_id_mw, sensor_id_po, &
    sensor_id_mw, sensor_id_ir, sensor_id_ir, sensor_id_mw, sensor_id_ir, &
    sensor_id_po, sensor_id_mw, sensor_id_mw, sensor_id_ir, sensor_id_mw, &
    sensor_id_mw, sensor_id_ir, sensor_id_mw, sensor_id_hi, sensor_id_ir, &
    sensor_id_po, sensor_id_ir, sensor_id_hi, sensor_id_mw /)

  ! -------------------------------------------------------
  ! ASCII coefficient file section names
  ! -------------------------------------------------------
  INTEGER(jpim), PARAMETER :: nsections = 32
  INTEGER(jpim), PARAMETER :: lensection = 34
  CHARACTER(LEN=lensection), PARAMETER :: section_types(nsections) = &
      (/ 'IDENTIFICATION                    ', 'LINE-BY-LINE                      ', &
         'README_SPECTRAL_RESPONSE_FUNCTION ', 'FUNDAMENTAL_CONSTANTS             ', &
         'FAST_MODEL_VARIABLES              ', 'FILTER_FUNCTIONS                  ', &
         'REFERENCE_PROFILE                 ', 'PROFILE_ENVELOPE                  ', &
         'FAST_COEFFICIENTS                 ', 'SOLAR_FAST_COEFFICIENTS           ', &
         'GAZ_UNITS                         ', 'PLANCK_WEIGHTED                   ', &
         'TRANSMITTANCE_TRESHOLD            ', 'SOLAR_SPECTRUM                    ', &
         'SSIREM                            ', 'IR_SEA_EMIS                       ', &
         'POLARISATION                      ', 'WATER_OPTICAL_CONSTANT            ', &
         'WAVE_SPECTRUM                     ', 'FASTEM                            ', &
         'NLTE_RADIANCE_COEFS               ', 'PRESSURE_MODULATED_CELL           ', &
         'AEROSOLS                          ', 'HYDROMETEORS                      ', &
         'MFASIS_GENERAL                    ', 'README_MFASIS                     ', &
         'MFASIS_NNS                        ', 'INSTRUMENT_NOISE                  ', &
         'PRINCOMP_PREDICTORS               ', 'PRINCOMP_EIGENVECTORS             ', &
         'PRINCOMP_COEFFICIENTS             ', 'PC_PROFILE_LIMITS                 ' /)

  ! -------------------------------------------------------
  ! Gas information
  ! -------------------------------------------------------
  ! Gas ID codes
  INTEGER(jpim), PARAMETER :: ngases_max = 9
  INTEGER(jpim), PARAMETER :: &
      gas_id_mixed       =  1, gas_id_watervapour =  2, gas_id_ozone       =  3, &
      gas_id_wvcont      =  4, gas_id_co2         =  5, gas_id_n2o         =  6, &
      gas_id_co          =  7, gas_id_ch4         =  8, gas_id_so2         =  9!, &
      ! gas_id_o2          = 10, gas_id_no          = 11, gas_id_no2         = 12, &
      ! gas_id_hno3        = 13, gas_id_ocs         = 14, gas_id_n2          = 15, &
      ! gas_id_ccl4        = 16, gas_id_cfc11       = 17, gas_id_cfc12       = 18, &
      ! gas_id_cfc14       = 19

  ! Gas names
  CHARACTER(LEN=12), PARAMETER :: gas_name(ngases_max) = &
      (/ 'Mixed_gases ', 'Water_vapour', 'Ozone       ', 'WV_Continuum', &
         'CO2         ', 'N2O         ', 'CO          ', 'CH4         ', &
         'SO2         '/) !, 'O2          ','NO          ', 'NO2         ', &
         ! 'HNO3        ', 'OCS         ', 'N2          ', 'CCl4        ', &
         ! 'CFC-11      ', 'CFC-12      ', 'CFC-14      ' /)

  ! Convenient array of gas molecular masses
  REAL(jprv), PARAMETER :: gas_mass(ngases_max) = &
      (/ mair, mh2o, mo3, mh2o, mco2, mn2o, mco, mch4, mso2 /) !, mo2, mno, &
         ! mno2, mhno3, mocs, mn2, mccl4, mcfc11, mcfc12, mcfc14 /)

  ! -------------------------------------------------------
  ! Hard limits for control of input profile
  ! -------------------------------------------------------
  ! Pressure
  REAL(jprv), PARAMETER :: pressure_top = 1.E-12_jprv ! Minimum top level pressure (hPa)
  ! Surface Pressure
  REAL(jprv), PARAMETER :: pmax   = 1100.0_jprv      ! surface pressure hPa
  REAL(jprv), PARAMETER :: pmin   = 400.0_jprv       ! hPa
  ! Temperature
  REAL(jprv), PARAMETER :: tskin_land_max = 1250.0_jprv ! K (for Tskin over land only - lavas, fires, etc)
  REAL(jprv), PARAMETER :: tmax           = 400.0_jprv  ! K (for all other input temperatures)
  REAL(jprv), PARAMETER :: tmin           = 90.0_jprv   ! K (for all input temperatures)
  ! Water vapour
  REAL(jprv), PARAMETER :: qmax   = 0.60E+06_jprv    ! ppmv over dry air / 0.373_jprv kg/kg over dry air
  REAL(jprv), PARAMETER :: qmin   = 0.1E-10_jprv     ! ppmv over dry air
  ! Water vapour limits in kg/kg over moist air (for information, not used)
  REAL(jprv), PARAMETER :: qmax_kgkg = 0.271_jprv    ! kg/kg over moist air
  REAL(jprv), PARAMETER :: qmin_kgkg = 6.23E-18_jprv ! kg/kg over moist air
  ! O3
  REAL(jprv), PARAMETER :: o3max  = 1000.0_jprv      ! ppmv dry / 1.657E-3_jprv kg/kg dry
  REAL(jprv), PARAMETER :: o3min  = 0.1E-10_jprv     ! ppmv dry
  ! CO2
  REAL(jprv), PARAMETER :: co2max = 1000.0_jprv      ! ppmv dry
  REAL(jprv), PARAMETER :: co2min = 0.1E-10_jprv     ! ppmv dry
  ! CO
  REAL(jprv), PARAMETER :: comax  = 10.0_jprv        ! ppmv dry
  REAL(jprv), PARAMETER :: comin  = 0.1E-10_jprv     ! ppmv dry
  ! N2O
  REAL(jprv), PARAMETER :: n2omax = 10.0_jprv        ! ppmv dry
  REAL(jprv), PARAMETER :: n2omin = 0.1E-10_jprv     ! ppmv dry
  ! CH4
  REAL(jprv), PARAMETER :: ch4max = 50.0_jprv        ! ppmv dry
  REAL(jprv), PARAMETER :: ch4min = 0.1E-10_jprv     ! ppmv dry
  ! SO2
  REAL(jprv), PARAMETER :: so2max = 1000.0_jprv      ! ppmv dry
  REAL(jprv), PARAMETER :: so2min = 0.1E-10_jprv     ! ppmv dry
  ! Cloud Liquid Water (for MW absorption)
  REAL(jprv), PARAMETER :: clwmax = 1.0_jprv         ! kg/kg
  REAL(jprv), PARAMETER :: clwmin = 0.0_jprv         ! kg/kg
  ! Surface Wind
  REAL(jprv), PARAMETER :: wmax   =  100.0_jprv      ! surface wind speed (m/s)
  ! Surface elevation
  REAL(jprv), PARAMETER :: elevmax = 20.0_jprv       ! km
  ! Zenith Angle
  REAL(jprv), PARAMETER :: zenmax_lo = 75.0_jprv     ! LEO/non-solar max zenith angle (deg) = secant 3.86
  REAL(jprv), PARAMETER :: zenmax_hi = 85.3_jprv     ! GEO/solar max zenith angle (deg) = secant 12
  ! Cloud Top Pressure
  REAL(jprv), PARAMETER :: ctpmax = 1100.0_jprv      ! (hPa)
  REAL(jprv), PARAMETER :: ctpmin =   50.0_jprv      ! (hPa)
  ! Magnetic field strength
  REAL(jprv), PARAMETER :: bemax = 0.7_jprv          ! (Gauss)
  REAL(jprv), PARAMETER :: bemin = 0.2_jprv          ! (Guass)
  ! Ice Water Content
  REAL(jprv), PARAMETER :: iwcmin_baum = 4.984E-5_jprv ! (g.m-3)
  REAL(jprv), PARAMETER :: iwcmax_baum = 0.1831_jprv   ! (g.m-3)

  ! -------------------------------------------------------
  ! Historical and default scaling of T and gas envelope to create limits
  ! -------------------------------------------------------
  REAL(jprv), PARAMETER :: tscale_v11 = 0.1_jprv
  REAL(jprv), PARAMETER :: gscale_v11 = 0.2_jprv
  REAL(jprv), PARAMETER :: tscale_def = 0.1_jprv
  REAL(jprv), PARAMETER :: gscale_def = 0.2_jprv

  ! -------------------------------------------------------
  ! Min/max optical depth and transmittance values
  ! -------------------------------------------------------
  ! maximum value of optical depth for transmittance calculation
  ! e(-30) -> 10**-14
  ! e(-50) -> 10**-22
#ifdef RTTOV_KINDS_SINGLE
  REAL(jprv), PARAMETER :: max_optical_depth = 30._jprv
#else
  REAL(jprv), PARAMETER :: max_optical_depth = 50._jprv
#endif
  REAL(jprv), PARAMETER :: min_tau = 1.E-8_jprv
  REAL(jprv), PARAMETER :: min_od  = 1.E-5_jprv         ! Also used by DOM

  ! -------------------------------------------------------
  ! Maximum solar zenith angle for which to apply solar calculation
  ! -------------------------------------------------------
  REAL(jprv), PARAMETER  :: max_sol_zen = 85.3_jprv ! = secant 12

  ! -------------------------------------------------------
  ! RTTOV auxiliary parameters
  ! -------------------------------------------------------
  ! Quality flag bits
  !   Optical depth prediction:
  INTEGER(jpim), PARAMETER  :: qflag_reg_limits             = 0  ! Gas op dep regression min/max limits exceeded
  INTEGER(jpim), PARAMETER  :: qflag_pc_aer_reg_limits      = 1  ! PC-RTTOV aerosol regression min/max limits exceeded
  INTEGER(jpim), PARAMETER  :: qflag_pc_hydro_reg_limits    = 2  ! PC-RTTOV hydrometeor regression min/max limits exceeded
  !   Emissivity model limits:
  INTEGER(jpim), PARAMETER  :: qflag_emis_limits            = 5  ! Emissivity model limits exceeded
  !   Hydrometeor optical property limits:
  INTEGER(jpim), PARAMETER  :: qflag_hydro_deff_limits      = 10 ! Hydrometeor Deff limits exceeded
  INTEGER(jpim), PARAMETER  :: qflag_hydro_t_limits         = 11 ! Hydrometeor temperature limits exceeded
  INTEGER(jpim), PARAMETER  :: qflag_hydro_conc_limits      = 12 ! Hydrometeor concentration limits exceeded
  !   Delta-Eddington solver limits:
  INTEGER(jpim), PARAMETER  :: qflag_delta_edd_ext_limits   = 15 ! Delta-Eddington extinction limits exceeded
  !   MFASIS-NN solver limits:
  INTEGER(jpim), PARAMETER  :: qflag_mfasis_nn_limits       = 16 ! NN input param. clipped to NN bounds and impact on
                                                                 !   accuracy expected

  ! Gas units
  INTEGER(jpim), PARAMETER :: ngas_unit = 2
  INTEGER(jpim), PARAMETER :: &
          gas_unit_ppmvdry   = 0, &  ! volume mixing ratio [10^6 mol/mol] aka [ppmv] over dry air
          gas_unit_kg_per_kg = 1, &  ! mass mixing ratio   [kg/kg]                   over wet air
          gas_unit_ppmv      = 2     ! volume mixing ratio [10^6 mol/mol] aka [ppmv] over wet air

  ! Surface types
  INTEGER(jpim), PARAMETER :: nsurftype = 2
  INTEGER(jpim), PARAMETER :: surftype_land = 0
  INTEGER(jpim), PARAMETER :: surftype_sea = 1
  INTEGER(jpim), PARAMETER :: surftype_seaice = 2

  ! Water types
  INTEGER(jpim), PARAMETER :: nwatertype = 1
  INTEGER(jpim), PARAMETER :: watertype_fresh_water = 0
  INTEGER(jpim), PARAMETER :: watertype_ocean_water = 1

  ! Interpolation modes
  !       MODE                     USER->COEF LEVEL          COEF->USER LEVEL
  !                            (profile interpolation)   (optical depth/weighting fn interpolation)
  ! interp_rochon:                    Rochon                 Rochon,     op dep
  ! interp_loglinear:                 Log-linear             Log-linear, op dep
  ! interp_rochon_loglinear:          Rochon                 Log-linear, op dep
  ! interp_rochon_wfn:                Rochon                 Rochon,     weighting fns
  ! interp_rochon_loglinear_wfn:      Rochon                 Log-linear, weighting fns
  INTEGER(jpim), PARAMETER :: ninterp_modes               = 5 ! Number of valid interpolation options
  INTEGER(jpim), PARAMETER :: interp_rochon               = 1
  INTEGER(jpim), PARAMETER :: interp_loglinear            = 2
  INTEGER(jpim), PARAMETER :: interp_rochon_loglinear     = 3
  INTEGER(jpim), PARAMETER :: interp_rochon_wfn           = 4
  INTEGER(jpim), PARAMETER :: interp_rochon_loglinear_wfn = 5

  ! Emissivity model variables
  INTEGER(jpim), PARAMETER :: max_ir_sea_emis_model      = 2 ! Highest IR sea emissivity model number available
  INTEGER(jpim), PARAMETER :: ir_emis_model_isem         = 1 ! ISEM
  INTEGER(jpim), PARAMETER :: ir_emis_model_iremis       = 2 ! IREMIS
  INTEGER(jpim), PARAMETER :: max_mw_sea_emis_model      = 3 ! Highest MW sea emissivity model number available
  INTEGER(jpim), PARAMETER :: mw_emis_model_fastem5      = 1 ! FASTEM-5
  INTEGER(jpim), PARAMETER :: mw_emis_model_fastem6      = 2 ! FASTEM-6
  INTEGER(jpim), PARAMETER :: mw_emis_model_surfem_ocean = 3 ! SURFEM-Ocean
  INTEGER(jpim), PARAMETER :: nfastem_surf_params        = 5 ! Number of FASTEM surface parameters (for land/sea-ice)

  ! Solar reflectance model variables
  INTEGER(jpim), PARAMETER :: max_solar_sea_refl_model    = 1 ! Highest solar sea reflectance model number available
  INTEGER(jpim), PARAMETER :: solar_refl_model_elfouhaily = 1 ! Elfouhaily wave spectrum
  INTEGER(jpim), PARAMETER :: solar_refl_model_no_glint   = 0 ! No sunglint model
  REAL(jprv),    PARAMETER :: min_windsp = 1.E-6_jprv         ! Minimum wind speed for sunglint model calculation

  ! Constants from Elfouhaily wave spectrum parameterisation
  ! (Numbers in parantheses refer to equations in the paper - see rttov_calc_sunglint.F90)
  INTEGER(jpim), PARAMETER :: nk_elf = 318                      ! Size of grid for Elfouhaily wave spectrum
  REAL(jprv),    PARAMETER :: cm_elf = 0.23_jprv                ! see just below (40)
  REAL(jprv),    PARAMETER :: km_elf = 2 * gravity / cm_elf**2  ! see just below (40) - this is 370 rad/m, near (24)
  REAL(jprv),    PARAMETER :: x0_elf = 2.2E4_jprv               ! (37) - for calculating kp
  REAL(jprv),    PARAMETER :: a0_elf = LOG(2._jprv) / 4         ! (59) - for calculating angular spread
  REAL(jprv),    PARAMETER :: ap_elf = 4                        ! (59) - for calculating angular spread

  ! MW CLW absorption options
  INTEGER(jpim), PARAMETER :: max_clw_perm = 3 ! Max valid value for CLW permittivity parameterisation
  INTEGER(jpim), PARAMETER :: clw_perm_liebe      = 1
  INTEGER(jpim), PARAMETER :: clw_perm_rosenkranz = 2
  INTEGER(jpim), PARAMETER :: clw_perm_tkc        = 3

  ! MW CLW absorption parameters
  ! 0.1820 is the constant in relationship between refractivity and
  ! absorption - see Liebe MPM 1989 Eq. 5a.
  REAL(jprv), PARAMETER :: liebe_refrac2abs = 0.1820_jprv
  REAL(jprv), PARAMETER :: db2np = 4.3429_jprv ! dB to Nepers
  REAL(jprv), PARAMETER :: db2np_g_r = 1 / (db2np * gravity)

  ! Liebe CLW absorption parameters
  REAL(jprv), PARAMETER :: dcoeff(8) = & ! Debye coefs
         (/ 17.1252_jprv, 134.2450_jprv, 310.2125_jprv,  5.667_jprv, &
           188.7979_jprv,  80.5419_jprv,   0.1157_jprv,  4.8417_jprv/)

  ! Coefficients for TKC permittivity parameterisation
  REAL(jprv), PARAMETER :: tkc_a_1 = 8.111E+1_jprv
  REAL(jprv), PARAMETER :: tkc_b_1 = 4.434E-3_jprv
  REAL(jprv), PARAMETER :: tkc_c_1 = 1.302E-13_jprv
  REAL(jprv), PARAMETER :: tkc_d_1 = 6.627E+2_jprv
  REAL(jprv), PARAMETER :: tkc_a_2 = 2.025E+0_jprv
  REAL(jprv), PARAMETER :: tkc_b_2 = 1.073E-2_jprv
  REAL(jprv), PARAMETER :: tkc_c_2 = 1.012E-14_jprv
  REAL(jprv), PARAMETER :: tkc_d_2 = 6.089E+2_jprv
  REAL(jprv), PARAMETER :: tkc_t_c = 1.342E+2_jprv
  REAL(jprv), PARAMETER :: tkc_s_0 = 8.7914E+1_jprv
  REAL(jprv), PARAMETER :: tkc_s_1 = -4.0440E-1_jprv
  REAL(jprv), PARAMETER :: tkc_s_2 = 9.5873E-4_jprv
  REAL(jprv), PARAMETER :: tkc_s_3 = -1.3280E-6_jprv

  ! Parameters to compute refractive index of air
  REAL(jprv), PARAMETER :: d1    = 8341.87_jprv
  REAL(jprv), PARAMETER :: d2    = 2405955.0_jprv
  REAL(jprv), PARAMETER :: d3    = 130.0_jprv
  REAL(jprv), PARAMETER :: d4    = 15996.0_jprv
  REAL(jprv), PARAMETER :: d5    = 38.9_jprv
  REAL(jprv), PARAMETER :: dco2  = 0.540_jprv
  REAL(jprv), PARAMETER :: ed1   = 96095.43_jprv
  REAL(jprv), PARAMETER :: ed2   = 0.601_jprv
  REAL(jprv), PARAMETER :: ed3   = 0.00972_jprv
  REAL(jprv), PARAMETER :: ed4   = 0.003661_jprv
  REAL(jprv), PARAMETER :: ew1   = 3.7345_jprv
  REAL(jprv), PARAMETER :: ew2   = 0.0401_jprv
  REAL(jprv), PARAMETER :: htop  = 100.0_jprv
  REAL(jprv), PARAMETER :: ctom  = 1.0E-4_jprv
  REAL(jprv), PARAMETER :: waver = 1700.0_jprv

  ! CO2 concentration assumed for atmospheric refractivity calculation
  REAL(jprv), PARAMETER :: co2_conc = 376._jprv

  ! Lambertian effective angle coefficients
  REAL(jprv), PARAMETER :: theta_eff_coef(7) = &
      [1.029024_jprv, -0.367866_jprv, 0.344010_jprv, -0.219791_jprv, &
       0.078976_jprv, -0.014515_jprv, 0.001061_jprv]

  ! Parameters for solar overcast radiance calculation
  REAL(jprv), PARAMETER :: overcast_albedo_wvn = 10000._jprv ! Wavenumber (cm-1) at which albedo changes
  REAL(jprv), PARAMETER :: overcast_albedo1    = 0.7_jprv    ! Overcast albedo for wvn > limit
  REAL(jprv), PARAMETER :: overcast_albedo2    = 0.6_jprv    ! Overcast albedo for wvn <= limit

  ! Parameters for Rayleigh scattering parameterization taken from Bucholtz 1995
  REAL(jprv), PARAMETER :: ray_ps = 1013.25_jprv, & ! Standard pressure (hPa) and temperature (K)
                           ray_ts = 288.15_jprv     !   at which parameterisation is computed

  REAL(jprv), PARAMETER :: ray_min_wlm = 0.2_jprv,         & ! Parameterisation valid for 0.2-4.0um
                           ray_max_wlm = 3.0_jprv,         & !   but we'll only allow Rayleigh up to 3um
                           ray_scs_wlm = 0.5_jprv,         & ! Wavelength limit: below 0.5um the
                           ray_scs_a1x = 3.01577E-28_jprv, & !   first set of parameters a1-d1 are used
                           ray_scs_a1b = 7.68246E-4_jprv,  & !   while above this a2-d2 are used.
                           ray_scs_b1  = -3.55212_jprv,    & !   a1x is for scattering cross-section
                           ray_scs_c1  = -1.35579_jprv,    & !   a1b is for scattering coefficient
                           ray_scs_d1  = -0.11563_jprv,    &
                           ray_scs_a2x = 4.01061E-28_jprv, &
                           ray_scs_a2b = 10.21675E-4_jprv, &
                           ray_scs_b2  = -3.99668_jprv,    &
                           ray_scs_c2  = -1.10298E-3_jprv, &
                           ray_scs_d2  = -2.71393E-2_jprv

  INTEGER(jpim), PARAMETER :: nray_depol = 36
  REAL(jprv),    PARAMETER :: ray_depol_wvl(nray_depol) = &
    [0.200_jprv, 0.205_jprv, 0.210_jprv, 0.215_jprv, 0.220_jprv, 0.225_jprv, &
     0.230_jprv, 0.240_jprv, 0.250_jprv, 0.260_jprv, 0.270_jprv, 0.280_jprv, &
     0.290_jprv, 0.300_jprv, 0.310_jprv, 0.320_jprv, 0.330_jprv, 0.340_jprv, &
     0.350_jprv, 0.360_jprv, 0.370_jprv, 0.380_jprv, 0.390_jprv, 0.400_jprv, &
     0.450_jprv, 0.500_jprv, 0.550_jprv, 0.600_jprv, 0.650_jprv, 0.700_jprv, &
     0.750_jprv, 0.800_jprv, 0.850_jprv, 0.900_jprv, 0.950_jprv, 1.000_jprv]

  REAL(jprv),    PARAMETER :: ray_depol_gamma(nray_depol) = &
    [2.326E-2_jprv, 2.241E-2_jprv, 2.156E-2_jprv, 2.100E-2_jprv, 2.043E-2_jprv, 1.986E-2_jprv, &
     1.930E-2_jprv, 1.872E-2_jprv, 1.815E-2_jprv, 1.758E-2_jprv, 1.729E-2_jprv, 1.672E-2_jprv, &
     1.643E-2_jprv, 1.614E-2_jprv, 1.614E-2_jprv, 1.586E-2_jprv, 1.557E-2_jprv, 1.557E-2_jprv, &
     1.528E-2_jprv, 1.528E-2_jprv, 1.528E-2_jprv, 1.499E-2_jprv, 1.499E-2_jprv, 1.499E-2_jprv, &
     1.471E-2_jprv, 1.442E-2_jprv, 1.442E-2_jprv, 1.413E-2_jprv, 1.413E-2_jprv, 1.413E-2_jprv, &
     1.413E-2_jprv, 1.384E-2_jprv, 1.384E-2_jprv, 1.384E-2_jprv, 1.384E-2_jprv, 1.384E-2_jprv]

  ! -------------------------------------------------------
  ! Polarisation definitions
  ! -------------------------------------------------------
  INTEGER(jpim), PARAMETER :: pol_id_unpol        = 0 ! average of vertical and horizontal (unpolarised)
  INTEGER(jpim), PARAMETER :: pol_id_qv           = 1 ! QV: nominal vertical at nadir, rotating with view angle
  INTEGER(jpim), PARAMETER :: pol_id_qh           = 2 ! QH: nominal horizontal at nadir, rotating with view angle
  INTEGER(jpim), PARAMETER :: pol_id_v            = 3 ! vertical
  INTEGER(jpim), PARAMETER :: pol_id_h            = 4 ! horizontal
  INTEGER(jpim), PARAMETER :: pol_id_stokes3      = 5 ! + 45 minus -45 (3rd stokes vector)
  INTEGER(jpim), PARAMETER :: pol_id_stokes4      = 6 ! left circular - right circular (4th stokes vector)
  INTEGER(jpim), PARAMETER :: pol_id_vh_fixed_mix = 7 ! mixture of V and H according to angles pol_phi in rtcoef file:
                                                      !   Tb = Tb_H * cos(pol_phi)^2 + Tb_V * sin(pol_phi)^2

  ! pol_v and pol_h give proportion of v and h pol to use in emissivity calculation
  ! pol_s3 adds the 3rd/4th stokes vectors
  REAL(jprv), PARAMETER :: pol_v(3,8) = RESHAPE( &
      (/ 0.5_jprv, 0.0_jprv, 0.0_jprv, &
         0.0_jprv, 0.0_jprv, 1.0_jprv, &
         0.0_jprv, 1.0_jprv, 0.0_jprv, &
         1.0_jprv, 0.0_jprv, 0.0_jprv, &
         0.0_jprv, 0.0_jprv, 0.0_jprv, &
         0.0_jprv, 0.0_jprv, 0.0_jprv, &
         0.0_jprv, 0.0_jprv, 0.0_jprv, &
         1.0_jprv, 0.0_jprv, 0.0_jprv  /), (/3,8/) )
  REAL(jprv), PARAMETER :: pol_h(3,8) = RESHAPE( &
      (/ 0.5_jprv, 0.0_jprv, 0.0_jprv, &
         0.0_jprv, 1.0_jprv, 0.0_jprv, &
         0.0_jprv, 0.0_jprv, 1.0_jprv, &
         0.0_jprv, 0.0_jprv, 0.0_jprv, &
         1.0_jprv, 0.0_jprv, 0.0_jprv, &
         0.0_jprv, 0.0_jprv, 0.0_jprv, &
         0.0_jprv, 0.0_jprv, 0.0_jprv, &
         1.0_jprv, 0.0_jprv, 0.0_jprv  /), (/3,8/) )
  REAL(jprv), PARAMETER :: pol_s3(0:1,8) = RESHAPE( &
      (/ 0.0_jprv, 0.0_jprv, &
         0.0_jprv, 0.0_jprv, &
         0.0_jprv, 0.0_jprv, &
         0.0_jprv, 0.0_jprv, &
         0.0_jprv, 0.0_jprv, &
         1.0_jprv, 0.0_jprv, &
         0.0_jprv, 1.0_jprv, &
         0.0_jprv, 0.0_jprv  /), (/2,8/) )

  ! -------------------------------------------------------
  ! General scattering parameters
  ! -------------------------------------------------------

  ! Thermal/solar scattering solvers
  INTEGER(jpim), PARAMETER :: max_thermal_solver       = 3 ! Number of thermal scattering solvers
  INTEGER(jpim), PARAMETER :: thermal_solver_dom       = 1
  INTEGER(jpim), PARAMETER :: thermal_solver_chou      = 2
  INTEGER(jpim), PARAMETER :: thermal_solver_delta_edd = 3
  INTEGER(jpim), PARAMETER :: max_solar_solver         = 2 ! Number of solar scattering solvers
  INTEGER(jpim), PARAMETER :: solar_solver_dom         = 1
  INTEGER(jpim), PARAMETER :: solar_solver_mfasis_nn   = 2

  ! Discrete Ordinates
  INTEGER(jpim), PARAMETER :: dom_min_nstr = 2     ! Min number of DOM streams allowed

  ! MFASIS

  ! MFASIS-NN file types
  INTEGER(jpim), PARAMETER :: mfasis_file_type_hydro = 1
  INTEGER(jpim), PARAMETER :: mfasis_file_type_aer = 2

  ! Activation functions used in MFASIS-NN (CSt: following LMU convention at the moment)
  INTEGER(jpim), PARAMETER :: mfasis_nn_actfunc_lin = 0
  INTEGER(jpim), PARAMETER :: mfasis_nn_actfunc_relu = 1
  INTEGER(jpim), PARAMETER :: mfasis_nn_actfunc_elu = 2
  INTEGER(jpim), PARAMETER :: mfasis_nn_actfunc_softplus = 3
  INTEGER(jpim), PARAMETER :: mfasis_nn_actfunc_csu = 99

  ! Parameters for delta-Eddington solver

  ! Maximum optical depth for delta-Eddington solver
  REAL(jprv), PARAMETER :: max_optical_depth_delta_edd = 30._jprv
  ! Minimum extinction for delta-Eddington solver
  REAL(jprv), PARAMETER :: min_ext_delta_edd = 1.E-10_jprv
  ! Maximum extinction for delta-Eddington solver
  REAL(jprv), PARAMETER :: max_ext_delta_edd = 20._jprv
  ! Minimum single scattering albedo processed by delta-Eddington solver
  REAL(jprv), PARAMETER :: min_ssa_delta_edd = 1.E-3_jprv
  ! Minimum value of delta ensuring numerical stability in delta-Eddington solver
  REAL(jprv), PARAMETER :: min_delta_delta_edd = 1.E-8_jprv
  ! Minimum value of h ensuring numerical stability in delta-Eddington solver
  REAL(jprv), PARAMETER :: min_h_delta_edd = 1.E-5_jprv
  ! Threshold for stability in delta-Eddington integration of source terms
  REAL(jprv), PARAMETER :: stable_thresh_delta_edd = 1.E-3_jprv

  ! Parameters for radar solver

  ! Minimum allowable reflectivity output
  REAL(jprv), PARAMETER :: min_reflectivity = -999.0_jprv
  ! Minimum allowable hydrometeor fraction in radar simulator
  REAL(jprv), PARAMETER :: min_hydro_frac_radar = 1.E-4_jprv

  ! Dimension IDs for optical property tables
  INTEGER(jpim), PARAMETER :: scatt_dim_temperature  = 1
  INTEGER(jpim), PARAMETER :: scatt_dim_density      = 2
  INTEGER(jpim), PARAMETER :: scatt_dim_rel_humidity = 3
  INTEGER(jpim), PARAMETER :: scatt_dim_deff         = 4
  
  ! -------------------------------------------------------
  ! Aerosols
  ! -------------------------------------------------------

  INTEGER(jpim), PARAMETER :: aertable_id_opac = 1 ! ID for OPAC aertable files
  INTEGER(jpim), PARAMETER :: aertable_id_cams = 2 ! ID for CAMS aertable files
  INTEGER(jpim), PARAMETER :: aertable_id_icon = 3 ! ID for ICON aertable files
  INTEGER(jpim), PARAMETER :: aertable_id_user = 0 ! ID for user aertable files

  INTEGER(jpim), PARAMETER :: naer_opac = 13 ! Number of species in OPAC aerosol files
  INTEGER(jpim), PARAMETER :: naer_cams = 9  ! Number of species in CAMS aerosol files
  INTEGER(jpim), PARAMETER :: naer_icon = 7  ! Number of species in ICON aerosol files

  ! Constants for relative humidity calculation for aerosols
  REAL(jprv), PARAMETER :: e00 = 611.21_jprv
  REAL(jprv), PARAMETER :: t00 = 273.16_jprv
  REAL(jprv), PARAMETER :: ti  = t00 - 23.0_jprv

  ! OPAC Aerosols
  CHARACTER(LEN=4), PARAMETER :: aer_opac_name(naer_opac) = &
    (/ 'inso', 'waso', 'soot', 'ssam', 'sscm', 'minm', 'miam', &
       'micm', 'mitr', 'suso', 'vola', 'vapo', 'asdu' /)

  INTEGER(jpim), PARAMETER :: &   ! Indices of OPAC aerosol types
      aer_opac_index_inso = 1,  aer_opac_index_waso = 2,  &
      aer_opac_index_soot = 3,  aer_opac_index_ssam = 4,  &
      aer_opac_index_sscm = 5,  aer_opac_index_minm = 6,  &
      aer_opac_index_miam = 7,  aer_opac_index_micm = 8,  &
      aer_opac_index_mitr = 9,  aer_opac_index_suso = 10, &
      aer_opac_index_vola = 11, aer_opac_index_vapo = 12, &
      aer_opac_index_asdu = 13

  ! OPAC MMR to number density conversion factors [g.m^-3]/[particle.cm^-3]
  ! NB the values stored in the aertable files are the reciprocal of these
  REAL(jprv), PARAMETER ::  aer_opac_confac(naer_opac) = &
    (/ 2.37E-05_jprv, 1.34E-09_jprv, 5.99E-11_jprv, 8.02E-07_jprv, 2.24E-04_jprv,   2.78E-08_jprv,   &
       5.53E-06_jprv, 3.24E-04_jprv, 1.59E-05_jprv, 2.28E-08_jprv, 3.9258E-05_jprv, 1.3431E-05_jprv, &
      1.473E-06_jprv /)

  ! CAMS Aerosols
  CHARACTER(LEN=4), PARAMETER :: aer_cams_name(naer_cams) = &
    (/ 'bcar', 'dus1', 'dus2', 'dus3', 'sulp', 'ssa1', 'ssa2', 'ssa3', 'omat' /)

  INTEGER(jpim), PARAMETER :: &   ! Indices of CAMS aerosol types
      aer_cams_index_bcar = 1,  aer_cams_index_dus1 = 2,  &
      aer_cams_index_dus2 = 3,  aer_cams_index_dus3 = 4,  &
      aer_cams_index_sulp = 5,  aer_cams_index_ssa1 = 6,  &
      aer_cams_index_ssa2 = 7,  aer_cams_index_ssa3 = 8,  &
      aer_cams_index_omat = 9

  ! ICON-ART Aerosols
  CHARACTER(LEN=4), PARAMETER :: aer_icon_name(naer_icon) = &
    (/ 'soot', 'dusa', 'dusb', 'dusc', 'ssaa', 'ssab', 'ssac' /)

  INTEGER(jpim), PARAMETER :: &   ! Indices of ICON-ART aerosol types
      aer_icon_index_soot = 1,  aer_icon_index_dusa = 2,  &
      aer_icon_index_dusb = 3,  aer_icon_index_dusc = 4,  &
      aer_icon_index_ssaa = 5,  aer_icon_index_ssab = 6,  &
      aer_icon_index_ssac = 7

  ! -------------------------------------------------------
  ! Cloud/hydrometeor parameters
  ! -------------------------------------------------------

  ! Hydrometeor optical property file contents IDs
  INTEGER(jpim), PARAMETER :: hydrotable_id_mw_default    = 2 ! rain, snow, graupel, clw, ciw files
  INTEGER(jpim), PARAMETER :: hydrotable_id_visir_default = 1 ! OPAC CLW + Deff CLW + Baum ice files
  INTEGER(jpim), PARAMETER :: hydrotable_id_user          = 0 ! Custom user cloud/hydrometeor files

  ! Cloud overlap schemes
  INTEGER(jpim), PARAMETER :: max_cloud_overlap = 4 ! Max valid value for cloud_overlap_param
  INTEGER(jpim), PARAMETER :: cloud_overlap_auto_select    = 0
  INTEGER(jpim), PARAMETER :: cloud_overlap_max_random     = 1
  INTEGER(jpim), PARAMETER :: cloud_overlap_2col_max_frac  = 2
  INTEGER(jpim), PARAMETER :: cloud_overlap_2col_weighted  = 3
  INTEGER(jpim), PARAMETER :: cloud_overlap_2col_user_frac = 4

  ! Minimum layer cloud/hydro fraction considered for max-random overlap
  REAL(jprv),    PARAMETER :: min_hydro_frac = 1.E-6_jprv

  ! -----------
  ! MW
  ! -----------

  ! NWP SAF MW hydrometeor optical property file indices
  INTEGER(jpim), PARAMETER :: hydro_index_rain    = 1
  INTEGER(jpim), PARAMETER :: hydro_index_snow    = 2
  INTEGER(jpim), PARAMETER :: hydro_index_graupel = 3
  INTEGER(jpim), PARAMETER :: hydro_index_clw     = 4
  INTEGER(jpim), PARAMETER :: hydro_index_ciw     = 5

  ! Parameters for flux conversion

  ! Indicators for flux units specified in profile%flux_conversion
  INTEGER(jpim), PARAMETER :: max_flux_conv  = 2
  INTEGER(jpim), PARAMETER :: flux_conv_none = 0 ! Hydrometeor units determined by profile%mmr_hydro
  INTEGER(jpim), PARAMETER :: flux_conv_rain = 1 ! Hydrometeor units are rain flux
  INTEGER(jpim), PARAMETER :: flux_conv_snow = 2 ! Hydrometeor units are snow flux

  ! Rain density (g.cm-3)
  REAL(jprv), PARAMETER :: rho_rain = 1.0_jprv
  ! Snow density (g.cm-3)
  REAL(jprv), PARAMETER :: rho_snow = 0.1_jprv
  ! (Deprecated) Flux to density conversions using RR = a * LWC^b, [RR]=mm/h, [LWC]=g/m^3
  ! See Geer et al. (2007) ECMWF Tech. Memo. 535, appendix B, for more info
  ! The variables store 1/a and 1/b for rain and snow and converted to kg/m2/s from mm/h:
  REAL(jprv), PARAMETER :: conv_rain(2) = (/ 3600.0_jprv / 20.89_jprv , 1._jprv / 1.15_jprv /)
  REAL(jprv), PARAMETER :: conv_sp  (2) = (/ 3600.0_jprv / 29.51_jprv , 1._jprv / 1.10_jprv /)

  ! Polarisation modes for approximating the orientation of frozen hydrometeors.
  !
  ! MODE:           APPLICABILITY:                  METHOD:
  !
  ! no_scheme :     No polarization                 -
  ! old_scheme:     Conical scanners                Single scaling factor (v13.0)
  ! new_scheme:     Conical/across-track scanners   Based on LUT          (optional at v13.2)
  INTEGER(jpim), PARAMETER :: mw_pol_mode_no_pol     = 0
  INTEGER(jpim), PARAMETER :: mw_pol_mode_empirical  = 1
  INTEGER(jpim), PARAMETER :: mw_pol_mode_aro_scaled = 2
  INTEGER(jpim), PARAMETER :: max_mw_pol_mode     = 2
  CHARACTER(LEN=*), PARAMETER :: mw_pol_coef_default_file_name = 'ScalingFactorForBulkProperties.rssp'

  ! -----------
  ! UV/VIS/IR
  ! -----------

  ! NWP SAF UV/VIS/IR hydrometeor optical property file indices
  INTEGER(jpim), PARAMETER :: nopac_wcl = 5
  INTEGER(jpim), PARAMETER :: &   ! Indices of OPAC CLW types
          opac_stco_index = 1, &
          opac_stma_index = 2, &
          opac_cucc_index = 3, &
          opac_cucp_index = 4, &
          opac_cuma_index = 5
  INTEGER(jpim), PARAMETER :: clw_deff_index = nopac_wcl + 1       ! Index of CLW Deff type
  INTEGER(jpim), PARAMETER :: ice_baum_index = clw_deff_index + 1  ! Index of Baum ice type

  ! -------------------
  ! Liquid water clouds
  ! -------------------
  INTEGER(jpim), PARAMETER :: clw_scheme_opac = 1
  INTEGER(jpim), PARAMETER :: clw_scheme_deff = 2

  ! CLW Deff parameterisations
  INTEGER(jpim), PARAMETER :: nclwde_param = 1    ! Max valid value for clwde_param
  INTEGER(jpim), PARAMETER :: clwde_martin = 1    ! Identifier for Martin et al CLW Deff param

  ! OPAC liquid water clouds
  CHARACTER(LEN=4), PARAMETER :: wcl_opac_name(nopac_wcl) = &
          (/ 'stco', 'stma', 'cucc', 'cucp', 'cuma' /)

  ! OPAC effective diameters (microns)
  REAL(jprv), PARAMETER :: wcl_opac_deff(nopac_wcl) = &
          (/ 14.66_jprv, 22.58_jprv, 11.54_jprv, 8.00_jprv, 25.36_jprv /)

  ! CLW Deff parameterisation (Martin et al, 1994)
  ! This minimum is applied by DWD, it doesn't come from the Martin et al paper
  ! but this is only applied to the parameterised Deff
  REAL(jprv), PARAMETER :: martin_clwde_min = 10._jprv  ! microns
  ! k parameters for continental and maritime clouds [unitless]
  REAL(jprv), PARAMETER :: martin_k_land    = 0.67_jprv
  REAL(jprv), PARAMETER :: martin_k_sea     = 0.80_jprv
  ! Cloud particle number densities for continental and maritime clouds [m^-3]
  ! These values correspond approximately to the average ntot values in Fig 8c
  ! of Martin et al (300 and 100 cm^-3 respectively).
  REAL(jprv), PARAMETER :: martin_ntot_land = 3.0E8_jprv
  REAL(jprv), PARAMETER :: martin_ntot_sea  = 1.0E8_jprv

  ! -------------------
  ! Ice clouds
  ! -------------------
  INTEGER(jpim), PARAMETER :: max_baran_ice_version = 2 ! Number of Baran parameterisations
  INTEGER(jpim), PARAMETER :: baran2014 = 1 ! Identifier for Baran 2014 ice param
  INTEGER(jpim), PARAMETER :: baran2018 = 2 ! Identifier for Baran 2018 ice param
  INTEGER(jpim), PARAMETER :: baran_ngauss = 1000  ! Size of quadrature when computing Baran Leg. coefs

  ! Parameters for ice Deff parameterisations
  INTEGER(jpim), PARAMETER :: nicede_param     = 4 ! Max valid value for icede_param
  INTEGER(jpim), PARAMETER :: icede_ou_liou    = 1 ! Identifier for Ou and Liou ice Deff param
  INTEGER(jpim), PARAMETER :: icede_wyser      = 2 ! Identifier for Wyser ice Deff param
  INTEGER(jpim), PARAMETER :: icede_boudala    = 3 ! Identifier for Boudala ice Deff param
  INTEGER(jpim), PARAMETER :: icede_mcfarquhar = 4 ! Identifier for McFarquhar ice Deff param

  ! Ou and Liou, 1995, Atmos. Res., 35, 127-138.
  !   min/max valid temperature (deg C) for parameterisation
  REAL(jprv), PARAMETER :: ou_liou_tc_min = -60._jprv ! deg C - equivalent to Deff 22.00015420 um
  REAL(jprv), PARAMETER :: ou_liou_tc_max = -20._jprv ! deg C - equivalent to Deff 133.1007782 um

  ! Wyser et al. (see McFarquhar et al. (2003))
  REAL(jprv), PARAMETER :: wyser_nft = (SQRT(3._jprv) + 4._jprv) / (3._jprv * SQRT(3._jprv))

  ! McFarquhar et al. (2003)
  REAL(jprv), PARAMETER :: mcfarq_a = 1.78449_jprv
  REAL(jprv), PARAMETER :: mcfarq_b = 0.281301_jprv
  REAL(jprv), PARAMETER :: mcfarq_c = 0.0177166_jprv

  ! --------------------------
  ! Phase function angle grids
  ! --------------------------
  INTEGER(jpim), PARAMETER :: nphangle_lores = 208
  REAL(jprv), PARAMETER :: phangle_lores(nphangle_lores) = &
             (/   0.0_jprv,   0.1_jprv,   0.2_jprv,   0.3_jprv,   0.4_jprv,   0.5_jprv,   0.6_jprv, &
                  0.7_jprv,   0.8_jprv,   0.9_jprv,   1.0_jprv,   1.1_jprv,   1.2_jprv,   1.3_jprv, &
                  1.4_jprv,   1.5_jprv,   1.6_jprv,   1.7_jprv,   1.8_jprv,   1.9_jprv,   2.0_jprv, &
                  2.1_jprv,   2.2_jprv,   2.3_jprv,   2.4_jprv,   2.5_jprv,   2.6_jprv,   2.7_jprv, &
                  2.8_jprv,   2.9_jprv,   3.0_jprv,   4.0_jprv,   5.0_jprv,   6.0_jprv,   7.0_jprv, &
                  8.0_jprv,   9.0_jprv,  10.0_jprv,  11.0_jprv,  12.0_jprv,  13.0_jprv,  14.0_jprv, &
                 15.0_jprv,  16.0_jprv,  17.0_jprv,  18.0_jprv,  19.0_jprv,  20.0_jprv,  21.0_jprv, &
                 22.0_jprv,  23.0_jprv,  24.0_jprv,  25.0_jprv,  26.0_jprv,  27.0_jprv,  28.0_jprv, &
                 29.0_jprv,  30.0_jprv,  31.0_jprv,  32.0_jprv,  33.0_jprv,  34.0_jprv,  35.0_jprv, &
                 36.0_jprv,  37.0_jprv,  38.0_jprv,  39.0_jprv,  40.0_jprv,  41.0_jprv,  42.0_jprv, &
                 43.0_jprv,  44.0_jprv,  45.0_jprv,  46.0_jprv,  47.0_jprv,  48.0_jprv,  49.0_jprv, &
                 50.0_jprv,  51.0_jprv,  52.0_jprv,  53.0_jprv,  54.0_jprv,  55.0_jprv,  56.0_jprv, &
                 57.0_jprv,  58.0_jprv,  59.0_jprv,  60.0_jprv,  61.0_jprv,  62.0_jprv,  63.0_jprv, &
                 64.0_jprv,  65.0_jprv,  66.0_jprv,  67.0_jprv,  68.0_jprv,  69.0_jprv,  70.0_jprv, &
                 71.0_jprv,  72.0_jprv,  73.0_jprv,  74.0_jprv,  75.0_jprv,  76.0_jprv,  77.0_jprv, &
                 78.0_jprv,  79.0_jprv,  80.0_jprv,  81.0_jprv,  82.0_jprv,  83.0_jprv,  84.0_jprv, &
                 85.0_jprv,  86.0_jprv,  87.0_jprv,  88.0_jprv,  89.0_jprv,  90.0_jprv,  91.0_jprv, &
                 92.0_jprv,  93.0_jprv,  94.0_jprv,  95.0_jprv,  96.0_jprv,  97.0_jprv,  98.0_jprv, &
                 99.0_jprv, 100.0_jprv, 101.0_jprv, 102.0_jprv, 103.0_jprv, 104.0_jprv, 105.0_jprv, &
                106.0_jprv, 107.0_jprv, 108.0_jprv, 109.0_jprv, 110.0_jprv, 111.0_jprv, 112.0_jprv, &
                113.0_jprv, 114.0_jprv, 115.0_jprv, 116.0_jprv, 117.0_jprv, 118.0_jprv, 119.0_jprv, &
                120.0_jprv, 121.0_jprv, 122.0_jprv, 123.0_jprv, 124.0_jprv, 125.0_jprv, 126.0_jprv, &
                127.0_jprv, 128.0_jprv, 129.0_jprv, 130.0_jprv, 131.0_jprv, 132.0_jprv, 133.0_jprv, &
                134.0_jprv, 135.0_jprv, 136.0_jprv, 137.0_jprv, 138.0_jprv, 139.0_jprv, 140.0_jprv, &
                141.0_jprv, 142.0_jprv, 143.0_jprv, 144.0_jprv, 145.0_jprv, 146.0_jprv, 147.0_jprv, &
                148.0_jprv, 149.0_jprv, 150.0_jprv, 151.0_jprv, 152.0_jprv, 153.0_jprv, 154.0_jprv, &
                155.0_jprv, 156.0_jprv, 157.0_jprv, 158.0_jprv, 159.0_jprv, 160.0_jprv, 161.0_jprv, &
                162.0_jprv, 163.0_jprv, 164.0_jprv, 165.0_jprv, 166.0_jprv, 167.0_jprv, 168.0_jprv, &
                169.0_jprv, 170.0_jprv, 171.0_jprv, 172.0_jprv, 173.0_jprv, 174.0_jprv, 175.0_jprv, &
                176.0_jprv, 177.0_jprv, 178.0_jprv, 179.0_jprv, 180.0_jprv /)

  INTEGER(jpim), PARAMETER :: nphangle_hires = 498
  REAL(jprv), PARAMETER :: phangle_hires(nphangle_hires) = &
   (/ 0.00_jprv,   0.01_jprv,   0.02_jprv,   0.03_jprv,   0.04_jprv,   0.05_jprv,   0.06_jprv,   0.070_jprv, &
      0.08_jprv,   0.09_jprv,   0.10_jprv,   0.11_jprv,   0.12_jprv,   0.13_jprv,   0.14_jprv,   0.150_jprv, &
      0.16_jprv,   0.17_jprv,   0.18_jprv,   0.19_jprv,   0.20_jprv,   0.21_jprv,   0.22_jprv,   0.230_jprv, &
      0.24_jprv,   0.25_jprv,   0.26_jprv,   0.27_jprv,   0.28_jprv,   0.29_jprv,   0.30_jprv,   0.310_jprv, &
      0.32_jprv,   0.33_jprv,   0.34_jprv,   0.35_jprv,   0.36_jprv,   0.37_jprv,   0.38_jprv,   0.390_jprv, &
      0.40_jprv,   0.41_jprv,   0.42_jprv,   0.43_jprv,   0.44_jprv,   0.45_jprv,   0.46_jprv,   0.470_jprv, &
      0.48_jprv,   0.49_jprv,   0.50_jprv,   0.51_jprv,   0.52_jprv,   0.53_jprv,   0.54_jprv,   0.550_jprv, &
      0.56_jprv,   0.57_jprv,   0.58_jprv,   0.59_jprv,   0.60_jprv,   0.61_jprv,   0.62_jprv,   0.630_jprv, &
      0.64_jprv,   0.65_jprv,   0.66_jprv,   0.67_jprv,   0.68_jprv,   0.69_jprv,   0.70_jprv,   0.710_jprv, &
      0.72_jprv,   0.73_jprv,   0.74_jprv,   0.75_jprv,   0.76_jprv,   0.77_jprv,   0.78_jprv,   0.790_jprv, &
      0.80_jprv,   0.81_jprv,   0.82_jprv,   0.83_jprv,   0.84_jprv,   0.85_jprv,   0.86_jprv,   0.870_jprv, &
      0.88_jprv,   0.89_jprv,   0.90_jprv,   0.91_jprv,   0.92_jprv,   0.93_jprv,   0.94_jprv,   0.950_jprv, &
      0.96_jprv,   0.97_jprv,   0.98_jprv,   0.99_jprv,   1.00_jprv,   1.01_jprv,   1.02_jprv,   1.030_jprv, &
      1.04_jprv,   1.05_jprv,   1.06_jprv,   1.07_jprv,   1.08_jprv,   1.09_jprv,   1.10_jprv,   1.110_jprv, &
      1.12_jprv,   1.13_jprv,   1.14_jprv,   1.15_jprv,   1.16_jprv,   1.17_jprv,   1.18_jprv,   1.190_jprv, &
      1.20_jprv,   1.21_jprv,   1.22_jprv,   1.23_jprv,   1.24_jprv,   1.25_jprv,   1.26_jprv,   1.270_jprv, &
      1.28_jprv,   1.29_jprv,   1.30_jprv,   1.31_jprv,   1.32_jprv,   1.33_jprv,   1.34_jprv,   1.350_jprv, &
      1.36_jprv,   1.37_jprv,   1.38_jprv,   1.39_jprv,   1.40_jprv,   1.41_jprv,   1.42_jprv,   1.430_jprv, &
      1.44_jprv,   1.45_jprv,   1.46_jprv,   1.47_jprv,   1.48_jprv,   1.49_jprv,   1.50_jprv,   1.510_jprv, &
      1.52_jprv,   1.53_jprv,   1.54_jprv,   1.55_jprv,   1.56_jprv,   1.57_jprv,   1.58_jprv,   1.590_jprv, &
      1.60_jprv,   1.61_jprv,   1.62_jprv,   1.63_jprv,   1.64_jprv,   1.65_jprv,   1.66_jprv,   1.670_jprv, &
      1.68_jprv,   1.69_jprv,   1.70_jprv,   1.71_jprv,   1.72_jprv,   1.73_jprv,   1.74_jprv,   1.750_jprv, &
      1.76_jprv,   1.77_jprv,   1.78_jprv,   1.79_jprv,   1.80_jprv,   1.81_jprv,   1.82_jprv,   1.830_jprv, &
      1.84_jprv,   1.85_jprv,   1.86_jprv,   1.87_jprv,   1.88_jprv,   1.89_jprv,   1.90_jprv,   1.910_jprv, &
      1.92_jprv,   1.93_jprv,   1.94_jprv,   1.95_jprv,   1.96_jprv,   1.97_jprv,   1.98_jprv,   1.990_jprv, &
      2.00_jprv,   2.05_jprv,   2.10_jprv,   2.15_jprv,   2.20_jprv,   2.25_jprv,   2.30_jprv,   2.350_jprv, &
      2.40_jprv,   2.45_jprv,   2.50_jprv,   2.55_jprv,   2.60_jprv,   2.65_jprv,   2.70_jprv,   2.750_jprv, &
      2.80_jprv,   2.85_jprv,   2.90_jprv,   2.95_jprv,   3.00_jprv,   3.05_jprv,   3.10_jprv,   3.150_jprv, &
      3.20_jprv,   3.25_jprv,   3.30_jprv,   3.35_jprv,   3.40_jprv,   3.45_jprv,   3.50_jprv,   3.550_jprv, &
      3.60_jprv,   3.65_jprv,   3.70_jprv,   3.75_jprv,   3.80_jprv,   3.85_jprv,   3.90_jprv,   3.950_jprv, &
      4.00_jprv,   4.05_jprv,   4.10_jprv,   4.15_jprv,   4.20_jprv,   4.25_jprv,   4.30_jprv,   4.350_jprv, &
      4.40_jprv,   4.45_jprv,   4.50_jprv,   4.55_jprv,   4.60_jprv,   4.65_jprv,   4.70_jprv,   4.750_jprv, &
      4.80_jprv,   4.85_jprv,   4.90_jprv,   4.95_jprv,   5.00_jprv,   5.10_jprv,   5.20_jprv,   5.300_jprv, &
      5.40_jprv,   5.50_jprv,   5.60_jprv,   5.70_jprv,   5.80_jprv,   5.90_jprv,   6.00_jprv,   6.100_jprv, &
      6.20_jprv,   6.30_jprv,   6.40_jprv,   6.50_jprv,   6.60_jprv,   6.70_jprv,   6.80_jprv,   6.900_jprv, &
      7.00_jprv,   7.10_jprv,   7.20_jprv,   7.30_jprv,   7.40_jprv,   7.50_jprv,   7.60_jprv,   7.700_jprv, &
      7.80_jprv,   7.90_jprv,   8.00_jprv,   8.10_jprv,   8.20_jprv,   8.30_jprv,   8.40_jprv,   8.500_jprv, &
      8.60_jprv,   8.70_jprv,   8.80_jprv,   8.90_jprv,   9.00_jprv,   9.10_jprv,   9.20_jprv,   9.300_jprv, &
      9.40_jprv,   9.50_jprv,   9.60_jprv,   9.70_jprv,   9.80_jprv,   9.90_jprv,  10.00_jprv,  10.500_jprv, &
     11.00_jprv,  11.50_jprv,  12.00_jprv,  12.50_jprv,  13.00_jprv,  13.50_jprv,  14.00_jprv,  14.500_jprv, &
     15.00_jprv,  16.00_jprv,  17.00_jprv,  18.00_jprv,  19.00_jprv,  20.00_jprv,  21.00_jprv,  22.000_jprv, &
     23.00_jprv,  24.00_jprv,  25.00_jprv,  26.00_jprv,  27.00_jprv,  28.00_jprv,  29.00_jprv,  30.000_jprv, &
     31.00_jprv,  32.00_jprv,  33.00_jprv,  34.00_jprv,  35.00_jprv,  36.00_jprv,  37.00_jprv,  38.000_jprv, &
     39.00_jprv,  40.00_jprv,  41.00_jprv,  42.00_jprv,  43.00_jprv,  44.00_jprv,  45.00_jprv,  46.000_jprv, &
     47.00_jprv,  48.00_jprv,  49.00_jprv,  50.00_jprv,  51.00_jprv,  52.00_jprv,  53.00_jprv,  54.000_jprv, &
     55.00_jprv,  56.00_jprv,  57.00_jprv,  58.00_jprv,  59.00_jprv,  60.00_jprv,  61.00_jprv,  62.000_jprv, &
     63.00_jprv,  64.00_jprv,  65.00_jprv,  66.00_jprv,  67.00_jprv,  68.00_jprv,  69.00_jprv,  70.000_jprv, &
     71.00_jprv,  72.00_jprv,  73.00_jprv,  74.00_jprv,  75.00_jprv,  76.00_jprv,  77.00_jprv,  78.000_jprv, &
     79.00_jprv,  80.00_jprv,  81.00_jprv,  82.00_jprv,  83.00_jprv,  84.00_jprv,  85.00_jprv,  86.000_jprv, &
     87.00_jprv,  88.00_jprv,  89.00_jprv,  90.00_jprv,  91.00_jprv,  92.00_jprv,  93.00_jprv,  94.000_jprv, &
     95.00_jprv,  96.00_jprv,  97.00_jprv,  98.00_jprv,  99.00_jprv, 100.00_jprv, 101.00_jprv, 102.000_jprv, &
    103.00_jprv, 104.00_jprv, 105.00_jprv, 106.00_jprv, 107.00_jprv, 108.00_jprv, 109.00_jprv, 110.000_jprv, &
    111.00_jprv, 112.00_jprv, 113.00_jprv, 114.00_jprv, 115.00_jprv, 116.00_jprv, 117.00_jprv, 118.000_jprv, &
    119.00_jprv, 120.00_jprv, 121.00_jprv, 122.00_jprv, 123.00_jprv, 124.00_jprv, 125.00_jprv, 126.000_jprv, &
    127.00_jprv, 128.00_jprv, 129.00_jprv, 130.00_jprv, 131.00_jprv, 132.00_jprv, 133.00_jprv, 134.000_jprv, &
    135.00_jprv, 136.00_jprv, 137.00_jprv, 138.00_jprv, 139.00_jprv, 140.00_jprv, 141.00_jprv, 142.000_jprv, &
    143.00_jprv, 144.00_jprv, 145.00_jprv, 146.00_jprv, 147.00_jprv, 148.00_jprv, 149.00_jprv, 150.000_jprv, &
    151.00_jprv, 152.00_jprv, 153.00_jprv, 154.00_jprv, 155.00_jprv, 156.00_jprv, 157.00_jprv, 158.000_jprv, &
    159.00_jprv, 160.00_jprv, 161.00_jprv, 162.00_jprv, 163.00_jprv, 164.00_jprv, 165.00_jprv, 166.000_jprv, &
    167.00_jprv, 168.00_jprv, 169.00_jprv, 170.00_jprv, 171.00_jprv, 172.00_jprv, 173.00_jprv, 174.000_jprv, &
    175.00_jprv, 176.00_jprv, 176.25_jprv, 176.50_jprv, 176.75_jprv, 177.00_jprv, 177.25_jprv, 177.500_jprv, &
    177.75_jprv, 178.00_jprv, 178.25_jprv, 178.50_jprv, 178.75_jprv, 179.00_jprv, 179.25_jprv, 179.500_jprv, &
    179.75_jprv, 180.00_jprv /)

  ! -------------------------------------------------------
  ! Wavenumber intervals for RTTOV9 predictors
  ! -------------------------------------------------------
  REAL(jprv), PARAMETER :: rttov9_wv0690_50 =  690.50_jprv, &
                           rttov9_wv1050_00 = 1050.00_jprv, &
                           rttov9_wv1095_25 = 1095.25_jprv, &
                           rttov9_wv1100_25 = 1100.25_jprv, &
                           rttov9_wv1350_25 = 1350.25_jprv, &
                           rttov9_wv1750_25 = 1750.25_jprv, &
                           rttov9_wv1900_25 = 1900.25_jprv, &
                           rttov9_wv1995_00 = 1995.00_jprv, &
                           rttov9_wv2000_00 = 2000.00_jprv, &
                           rttov9_wv2250_00 = 2250.00_jprv, &
                           rttov9_wv2295_25 = 2295.25_jprv, &
                           rttov9_wv2360_00 = 2360.00_jprv, &
                           rttov9_wv2380_25 = 2380.25_jprv, &
                           rttov9_wv2660_25 = 2660.25_jprv, &
                           rttov9_wv2760_25 = 2760.25_jprv

END MODULE rttov_const
