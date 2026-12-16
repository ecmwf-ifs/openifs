#!/usr/bin/env bash

filename=ICMGGepc8IMIUA
filechem=ICMGGhmecINIUA

[[ -f ICMGGepc8INIUA ]] || (echo "ICMGGepc8INIUA" missing ; exit 1)
[[ -f ${filename} ]] || cp -f ICMGGepc8INIUA ${filename}

nbo3=$(grib_ls -w shortName=o3 ${filename} | tail -n 1 | cut -f 1 -d ' ')
if [[ ${nbo3} -eq 0 ]] ; then
  grib_copy -w shortName=o3 ${filechem} _o3
  cat _o3 >> ${filename} 
  rm -f _o3
fi


