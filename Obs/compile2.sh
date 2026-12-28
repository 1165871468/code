#!/bin/bash
#######################
num=40
#######################
path=`pwd`
start_time=$(date +%s)
#######################
cd $path"/SRC"

echo Calculating observed wavefiled ...
mpirun -np $num ./Update

cd ../
#######################
cd $path
cp -r ./Output/Receivers_obs ./
#######################
end_time=$(date +%s)
cost_time=$[ $end_time-$start_time ]
echo $cost_time"s"
#######################
