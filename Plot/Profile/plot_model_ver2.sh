#!/bin/bash

#path=../Output/normal/
path1=../../Output/Model/profile2d/
path2=../../Output/Model/Forver/111/

ns=1
nr=2

R1=0/100000/-50/0
J1=X2.5i/1.2i
rgb=./cpt/tong1.cpt
range=6000/8000

data1="$path1"profile2d_s"$ns"_r"$nr".txt
data2="$path2"vel2d_s"$ns"_r"$nr".txt
# data=../Result/vel_per_in"$num".dat

rr=profile"$ns"_"$nr"

echo $rr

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

	awk  '{ print $1, -$2/1000, $3 }' $data1 | gmt surface -R$R1 -I100/0.1 -Ggrid2dvew.grd

	gmt grdimage grid2dvew.grd

    gmt colorbar -Ba
gmt end show

rm gmt.* *.grd
