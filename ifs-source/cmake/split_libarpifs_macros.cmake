# (C) Copyright 1989- ECMWF.
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# 
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction

# Macros supporting the SPLIT_LIBARPIFS feature.
#
# Some arpifs source files require excessive memory to compile with GNU.
# These macros manage splitting the problem files out of libarpifs.${PREC}
# and build them as separate libraries with reduced parallelism, to
# keep peak memory usage within acceptable limits.
#
#   split_libarpifs_configure_sources() - split out the memory-hungry sources
#                                         and set arpifs.${PREC}_lib
#   split_libarpifs_configure_pools()   - set job pools, build ordering and
#                                         cross-precision dependencies
#   split_libarpifs_link()              - link the split libraries back together
#                                         into a single interface library

macro(split_libarpifs_configure_sources)
  # Separate those files requiring excessive memory into separate source lists
  # and define arpifs_core.${PREC}.

  # Gather the most memory-hungry files:
  list(APPEND arpifs_${PREC}_large_mem
    arpifs/adiab/cpg.F90
    arpifs/adiab/cpg_gp.F90
    arpifs/adiab/lacdyn.F90
    arpifs/adiab/lapinea.F90
    arpifs/adiab/lapineb.F90
    arpifs/adiab/lavabo.F90
    arpifs/phys_ec/callpar.F90
    arpifs/setup/su0yomb.F90
  )

  # Remove memory-hungry files from the arpifs.${PREC} source list:
  list(REMOVE_ITEM arpifs.${PREC}_src
    ${arpifs_${PREC}_large_mem} ${arpifs_${PREC}_largest_mem})

  set(arpifs.${PREC}_lib arpifs_core.${PREC})
endmacro()

macro(split_libarpifs_configure_pools)
  # Set job pools and inter-library and cross-precision dependencies.

  # Define job pools with limited parallelism.
  # Pools are shared across precisions so that a dual-precision build
  # cannot compile two versions of the affected libraries simultaneously.
  get_property(_job_pools GLOBAL PROPERTY JOB_POOLS)
  if(NOT _job_pools MATCHES "(^|;)arpifs_largest_mem_pool=")
    set_property(GLOBAL APPEND PROPERTY JOB_POOLS arpifs_largest_mem_pool=1)
    set_property(GLOBAL APPEND PROPERTY JOB_POOLS arpifs_large_mem_pool=1)
    set_property(GLOBAL APPEND PROPERTY JOB_POOLS arpifs_core_pool=20)
  endif()
  if(arpifs_${PREC}_largest_mem)
    set_target_properties(arpifs_largest_mem.${PREC}
      PROPERTIES JOB_POOL_COMPILE arpifs_largest_mem_pool)
  endif()
  set_target_properties(arpifs_large_mem.${PREC}
    PROPERTIES JOB_POOL_COMPILE arpifs_large_mem_pool)
  set_target_properties(${arpifs.${PREC}_lib}
    PROPERTIES JOB_POOL_COMPILE arpifs_core_pool)

  # Ninja allows just-in-time module compilation, so use stamp files to ensure
  # sources in each library cannot begin compiling until the preceding library
  # has completely finished. (The ordering of heavy and intense is arbitrary.)
  set(CORE_STAMP_FILE  "${CMAKE_BINARY_DIR}/arpifs_core_${PREC}_complete.stamp")
  set(HEAVY_STAMP_FILE "${CMAKE_BINARY_DIR}/arpifs_large_mem_${PREC}_complete.stamp")

  add_custom_command(TARGET ${arpifs.${PREC}_lib} POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E touch ${CORE_STAMP_FILE}
      BYPRODUCTS ${CORE_STAMP_FILE}
      COMMENT "Marking ${arpifs.${PREC}_lib} as complete"
  )

  add_custom_command(TARGET arpifs_large_mem.${PREC} POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E touch ${HEAVY_STAMP_FILE}
      BYPRODUCTS ${HEAVY_STAMP_FILE}
      COMMENT "Marking arpifs_large_mem.${PREC} as complete"
  )

  # arpifs_large_mem may only begin compiling once arpifs_core is complete.
  foreach(source ${arpifs_${PREC}_large_mem})
      set_source_files_properties(${source} PROPERTIES
          OBJECT_DEPENDS "${CORE_STAMP_FILE}"
      )
  endforeach()

  # arpifs_largest_mem may only begin compiling after arpifs_core and
  # arpifs_large_mem are complete.
  if(arpifs_${PREC}_largest_mem)
    foreach(source ${arpifs_${PREC}_largest_mem})
        set_source_files_properties(${source} PROPERTIES
            OBJECT_DEPENDS "${CORE_STAMP_FILE};${HEAVY_STAMP_FILE}"
        )
    endforeach()
  endif()

  # Source file properties are not visible to the other precision (if present),
  # so create targets that are:
  add_custom_target(arpifs_core_${PREC}_barrier  DEPENDS ${CORE_STAMP_FILE})
  add_custom_target(arpifs_large_mem_${PREC}_barrier DEPENDS ${HEAVY_STAMP_FILE})

  # In practice, in dual-precision builds the DP build is configured first,
  # so hang cross-precision logic on the SP build.
  if(PREC STREQUAL "SP")
    if(TARGET arpifs_core_DP_barrier)
      # Prevent arpifs_large_mem.DP from compiling alongside arpifs_core.SP,
      # and vice versa, to stay within the memory limit.
      add_dependencies(arpifs_large_mem.SP arpifs_core_DP_barrier)
      add_dependencies(arpifs_large_mem.DP arpifs_core_SP_barrier)

      # Similarly, prevent arpifs_largest_mem.DP from compiling alongside
      # arpifs_core.SP or arpifs_large_mem.SP, and vice versa.
      if(arpifs_${PREC}_largest_mem)
        add_dependencies(arpifs_largest_mem.DP arpifs_core_SP_barrier)
        add_dependencies(arpifs_largest_mem.SP arpifs_core_DP_barrier)
        add_dependencies(arpifs_largest_mem.DP arpifs_large_mem_SP_barrier)
        add_dependencies(arpifs_largest_mem.SP arpifs_large_mem_DP_barrier)
      endif()
    endif()
  endif()

endmacro()

macro(split_libarpifs_link)
  # Link the split libraries to a single arpifs.${PREC} interface library.

  # Circular dependency: arpifs_large_mem and arpifs_largest_mem have hard
  # dependencies on arpifs_core .mod files, but arpifs_core requires access to
  # subroutine references in arpifs_large_mem and arpifs_largest_mem for linking.
  # Use the LINK_LIBRARY generator expression to wrap them with
  # --no-as-needed/--as-needed to ensure symbols are available to arpifs_core.

  if( CMAKE_SYSTEM_NAME MATCHES "Darwin")
    # Darwin linker does not support --as-needed
    target_link_libraries(arpifs.${PREC} INTERFACE
        ${arpifs.${PREC}_lib}
        arpifs_large_mem.${PREC})
    if(TARGET arpifs_largest_mem.${PREC})
      target_link_libraries(arpifs.${PREC} INTERFACE arpifs_largest_mem.${PREC})
    endif()
  else()
    set(CMAKE_LINK_LIBRARY_USING_force_needed
        "LINKER:--no-as-needed"
        "<LINK_ITEM>"
        "LINKER:--as-needed")
    set(CMAKE_LINK_LIBRARY_USING_force_needed_SUPPORTED TRUE)
    target_link_libraries(arpifs.${PREC} INTERFACE
        ${arpifs.${PREC}_lib}
        "$<LINK_LIBRARY:force_needed,arpifs_large_mem.${PREC}>")
    if(TARGET arpifs_largest_mem.${PREC})
      target_link_libraries(arpifs.${PREC} INTERFACE
          "$<LINK_LIBRARY:force_needed,arpifs_largest_mem.${PREC}>")
    endif()
  endif()

endmacro()
