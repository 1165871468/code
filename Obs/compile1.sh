#!/bin/bash

#######################
path=`pwd`
start_time=$(date +%s)

#######################
cd SRC/Upd
# make clean
make

mv ./Update ../
cd ../../

#######################
cd $path

ff1=Output/
ff2=Output/Snapshot
ff3=Output/Receivers_obs


for i in $(seq 1 3)
do
    ff="ff$i"
    ff="${!ff}"
    if [ ! -d $ff ]; then
        mkdir $ff
    fi
done

#######################

end_time=$(date +%s)
cost_time=$[ $end_time-$start_time ]
echo $cost_time"s"
#######################
