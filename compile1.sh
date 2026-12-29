#!/bin/bash
set -e
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
#######################
path=`pwd`
start_time=$(date +%s)
#######################

#######################
cd ./SRC/Upd_3d/
make clean
make
mv Update ../Update
#######################

#######################
cd ../Inver
make clean
make
mv ./Inversion_tt_3d ../Inversion_tt_3d
mv ./Inversion_cs_3d ../Inversion_cs_3d
mv ./Inversion_ct_3d ../Inversion_ct_3d
mv ./Inversion_joint_3d ../Inversion_joint_3d
#######################

#######################
cd "$path"
ff1=Output
ff2=Output/Error
ff3=Output/Kernel
ff4=Output/Mesh
ff5=Output/Model
ff6=Output/Receivers_syn
ff7=Output/Result
ff8=Output/Snapshot_adj
ff9=Output/Snapshot_syn
ff10=Output/Source_adj

for i in $(seq 1 10)
do
    ff="ff$i"
    ff="${!ff}"
    if [ ! -d $ff ]; then
        mkdir $ff
    fi
done
#######################

#######################
ff1=Output/Model/Forward
ff2=Output/Model/Inversion
ff3=Output/Model/Profile2d

for i in $(seq 1 3)
do
  ff="ff$i"
  ff="${!ff}"
        
  if [ ! -d $ff ]; then
    mkdir $ff
  fi
done
#######################

#######################
end_time=$(date +%s)
cost_time=$[ $end_time-$start_time ]
echo $cost_time"s"
#######################
