#!/bin/bash
# (C) Copyright 1989- ECMWF.
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# 
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction
# 
# (C) Copyright 1989- Meteo-France.
# 


set -ex

: "${NPOOLS:=$(grep NPROC params | cut -d '=' -f 2)}"
DBNAME=ECMA
BASENAME=obs_formated_pool

# Create an empty odb1 database
rm -rf ${DBNAME}.obs
mkdir ${DBNAME}.obs
cd ${DBNAME}.obs
bash ../create_ioassign -n ${NPOOLS} -l ${DBNAME}
cd ..


# Set up environment required by odb1
export ODB_CMA=ECMA
export IOASSIGN=${DBNAME}.obs/IOASSIGN
export ODB_SRCPATH_${DBNAME}=${DBNAME}.obs
export ODB_DATAPATH_${DBNAME}=${DBNAME}.obs
export ODB_IO_METHOD=4
export ODB_IO_GRPSIZE=$NPOOLS
export WDIR="."
export OMP_NUM_THREADS=$(grep NTHREAD params | cut -d '=' -f 2)

source ./set_launcher.bash

LAUNCH=""
if [[ -z "$LAUNCH" ]]; then
  if [[ -z "$LAUNCHER_NTHREAD_FLAG" ]]; then
    LAUNCH="$LAUNCHER $LAUNCHER_NPROC_FLAG 1 ${LAUNCHER_MEM_FLAG} ${LAUNCHER_OTHER_FLAGS}"
  else
    LAUNCH="$LAUNCHER $LAUNCHER_NPROC_FLAG 1 $LAUNCHER_NTHREAD_FLAG \
       $OMP_NUM_THREADS ${LAUNCHER_MEM_FLAG} ${LAUNCHER_OTHER_FLAGS}"
  fi
fi

# Convert ascii to odb1
if [[ ${NPOOLS} -eq 1 ]] ; then 
  $LAUNCH ./convert_dbase -i ${BASENAME}_1 -o ${DBNAME} -f1 ascii -f2 odb1
else
  $LAUNCH ./convert_dbase -i ${BASENAME}_{poolno} -o ${DBNAME} -f1 ascii -f2 odb1 -np ${NPOOLS}
fi  

# Cleaning 
for pool in {1..${NPOOLS}} ; do 
  rm -f ${BASENAME}_${pool}
done  
