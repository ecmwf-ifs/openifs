# (C) Copyright 1996-2019 ECMWF.

get_filename_component(IFS_EXECUTABLE_NAME ${IFS_EXECUTABLE} NAME)

if( TARGET ${IFS_EXECUTABLE_NAME} )
  list( APPEND TEST_DEPENDS ${IFS_EXECUTABLE_NAME} )
endif()

# Path to the t95 inidata directory on disk (fetched from ECPDS).
set( INIDATA_PATH "${DATA_CACHE_DIR}/t95/inidata")

# Path to the 4dvar data directory on disk (fetched from ECPDS).
set( 4DVAR_PATH "${DATA_CACHE_DIR}/t95/4dvardata")

# Path to the wam data directory on disk (fetched from ECPDS).
set( WAM_PATH "${DATA_CACHE_DIR}/t95/wam_data")

add_subdirectory( common )

#include( add_ifsbench_runner )
#add_ifsbench_runner(
#  FILEPATH  ifs_run.py
#  DO_CONFIGURE true
#)

string(TOLOWER ${PREC} prec_lower)

#################################################################
# Helper function
function( add_ifs_test TARGET )

    execute_process(COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_CURRENT_BINARY_DIR}/${TARGET} )

    execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
      ${IFSTEST_BINARY_DIR}/ifs-run ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ifs-run )

    execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
      ${IFSTEST_BINARY_DIR}/ifs-debug ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ifs-debug )

    execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
      ${IFSTEST_BINARY_DIR}/ifs-clean ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ifs-clean )

    execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
      ${IFSTEST_BINARY_DIR}/ifs-check-bitid ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ifs-check-bitid )

    execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
      ${IFSTEST_BINARY_DIR}/ifs-check-tracers ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ifs-check-tracers )

    execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
      ${PROJECT_SOURCE_DIR}/bin/ifs-grep-norms.pl ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ifs-grep-norms.pl )

  execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
      ${IFSTEST_BINARY_DIR}/ifs-run.py
      ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ifs-run.py
    )

  execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
      ${PROJECT_SOURCE_DIR}/bin/set_launcher.bash ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/set_launcher.bash )

    execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
      ${SHARE_BINARY_DIR}/ifs_env ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ifs_env )


    foreach(test_name IN ITEMS test_4dvar_oops_trajmin )
      if(${TARGET} MATCHES ${test_name} AND NOT ${TARGET} MATCHES 4dvar_ecv_bfas)
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${INIDATA_PATH}/ICMGGj2foINIT ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ICMGGj2foINIT )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
	  ${INIDATA_PATH}/ICMGGj2foINIT ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ICMGGj2foIMIN_0 )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${INIDATA_PATH}/ICMGGj2foINIUA ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ICMGGj2foINIUA )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${INIDATA_PATH}/ICMSHj2foINIT ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ICMSHj2foINIT )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${INIDATA_PATH}/ICMGGj2foBGHR ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ICMGGj2foBGHR )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${INIDATA_PATH}/ICMGGj2foBGHRUA ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ICMGGj2foBGHRUA )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${INIDATA_PATH}/ICMSHj2foBGHR ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ICMSHj2foBGHR )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
	  ${INIDATA_PATH}/ICMSHj2foIMIN_0 ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ICMSHj2foIMIN_0 )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${INIDATA_PATH}/spec_oro_95 ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/sporog )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${INIDATA_PATH}/rtablel_2095 ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/rtablel_2095 )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${INIDATA_PATH}/vtable_L137 ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/vtable_L137 )

        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${4DVAR_PATH}/wavelet_95.cv  ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/wavelet_95.cv )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${4DVAR_PATH}/spmoderrfg0001  ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/spmoderrfg0001 )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${4DVAR_PATH}/spmoderrfg0002  ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/spmoderrfg0002 )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${4DVAR_PATH}/spmoderrfg0003  ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/spmoderrfg0003 )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${4DVAR_PATH}/spmoderr_bg_01 ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/spmoderr_bg_01 )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${4DVAR_PATH}/stabal96.bal ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/stabal96.bal)
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${4DVAR_PATH}/stabal96.cv ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/stabal96.cv )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${4DVAR_PATH}/moderr.cov ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/moderr.cov )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${4DVAR_PATH}/VARBC.cycle.oops_in ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/VARBC.cycle.oops_in )
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${4DVAR_PATH}/VARBC.cycle.inner_0 ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/VARBC.cycle.inner_0 )


        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${WAM_PATH}/${file} ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/wam_data )

        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${4DVAR_PATH}/Blacklist ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/BLACKLIST.B )

        foreach(file ifs-check-cvg ifsobs_convert_ascii_CCMA.sh ifsobs_convert_ascii_CCMA_empty.sh
                     ifsobs_convert_ascii_ECMA.sh ifsobs_reformat_ascii.py mklinks make_blocklist blcomp)
          execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
            ${IFSTEST_BINARY_DIR}/${file} ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/${file} )
        endforeach()
        #
        foreach(file grib_filter create_ioassign convert_dbase bl95.x)
          execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
            ${CMAKE_BINARY_DIR}/bin/${file} ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/${file} )
        endforeach()
        #
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${DATA_CACHE_DIR}/sat_data/ ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/xdata )
        #
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${STATIC_DATA_PATH} ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ifs )
#          ${4DVAR_PATH}/ifs ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ifs )
        #

        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${CMAKE_BINARY_DIR}/ifs_${prec_lower}/CMakeFiles/black_objs.dir/blacklist/compiler/funcs.c.o
          ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/funcs.c.o )
        #

        foreach(pool RANGE 1 1)
          execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
            ${CMAKE_CURRENT_SOURCE_DIR}/${TARGET}/obs_pool_${pool}.txt ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/obs_pool_${pool}.txt )
        endforeach()

        foreach(err_name IN ITEMS btmp gh lnsp o3 q r t u ucdv ucln uctp v vo)
          execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
            ${4DVAR_PATH}/errgrib.${err_name} ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/errgrib.${err_name} )
        endforeach()

        foreach(pool RANGE 1 12)
          execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
            ${4DVAR_PATH}/errgrib_skt_${pool} ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/errgrib_skt_${pool} )
        endforeach()


        foreach(file IN ITEMS rmtberr_sentinel3_1_olci rmtberr_sentinel3_2_olci)
        execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
          ${DATA_CACHE_DIR}/sat_data/${file}.dat ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/${file}.dat )
        endforeach()

      endif()
    endforeach()


    execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
      ${STATIC_DATA_PATH} ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/ifsdata )

    if( EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${TARGET}/params" )
      execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
        ${CMAKE_CURRENT_SOURCE_DIR}/${TARGET}/params ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/params )
    endif()

    execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
      ${CMAKE_CURRENT_SOURCE_DIR}/${TARGET}/setup ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/setup )

    if( EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${TARGET}/postprocessing" )
      execute_process( COMMAND ${CMAKE_COMMAND} -E create_symlink
        ${CMAKE_CURRENT_SOURCE_DIR}/${TARGET}/postprocessing ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}/postprocessing )
    endif()

    ecbuild_add_test( TARGET ifs_t95_${TARGET}.${PREC}
              WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${TARGET}
              COMMAND "./ifs-run"
              ARGS    "--clean"
              DEPENDS ${TEST_DEPENDS}
            )

    set_property(TEST ifs_t95_${TARGET}.${PREC} APPEND PROPERTY LABELS t95)
    set_property(TEST ifs_t95_${TARGET}.${PREC} APPEND PROPERTY TIMEOUT ${IFS_TEST_TIMEOUT})

    # This could be a one-liner, but avoid using ${PREC} so the file can be parsed
    if( HAVE_SINGLE_PRECISION )
      set_property(TEST ifs_t95_${TARGET}.${PREC} APPEND PROPERTY LABELS SP)
    else()
      set_property(TEST ifs_t95_${TARGET}.${PREC} APPEND PROPERTY LABELS DP)
    endif()

endfunction()

#################################################################
# add tests

# Tests which will not succeed in OpenIFS-only builds.
if( NOT HAVE_OPENIFS_ONLY )

  # Tests which will not succeed in forecast-only builds:
  if( NOT HAVE_FORECAST_ONLY )
    # Tests which will only succeed at double precision:
    if( HAVE_OOPS AND NOT HAVE_SINGLE_PRECISION )
      add_ifs_test( test_4dvar_oops_trajmin)
    endif()
  endif()

endif()
