#!/bin/bash
#
make 

mv ./Update ../Update

cd ../

./Update
# mpirun -np 35 ./Update
