#!/bin/bash

path1=../../Output/Model/model_2d3d/
path2=./

ns=1
nr=3

R1=0/100000/0/100000
J1=X2.5i/2.5i
rgb=./cpt/tong1.cpt
range=6000/8000

data1="$path1"profile_s"$ns"_r"$nr".txt
data2="$path2"vel_obs3d.txt

rr=profile_h

gmt gmtset MAP_FRAME_TYPE plain
gmt gmtset MAP_FRAME_PEN 0.5p,black
gmt gmtset MAP_TICK_PEN 0.3p,black
gmt gmtset MAP_TICK_LENGTH_PRIMARY 1p
gmt gmtset MAP_ANNOT_OFFSET_PRIMARY 2p
gmt gmtset FONT_ANNOT_PRIMARY 4p,Helvetica MAP_FRAME_WIDTH 0.01p

gmt begin $rr png
	gmt makecpt -C$rgb -T-0.01/0.01 -D
	gmt makecpt -C$rgb -T$range -D

	gmt basemap -R$R1 -J$J1 -Ba -BWSen -X1.0i -Y6.0i

	awk  ' $3 == 50000.000000 { print $1, $2, $4 }' $data2 | gmt surface -R$R1 -I200/200 -Ggrid2dvew.grd

	gmt grdimage grid2dvew.grd

	gmt plot << EOF
20000 20000  100
EOF

    gmt colorbar -Ba
gmt end

rm gmt.* *.grd
