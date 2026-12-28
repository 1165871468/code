#!/bin/bash

#path=../Output/normal/
path1=../../../Output/Model/Forver/
path2=../../../Output/Model/profile2d/

ns=1
nr=1

R1=0/100000/-50000/0
J1=X2.5i/1.2i
rgb=../cpt/tong1.cpt
range1=-0.1/0.1
range2=6000/8000

data1="$path1"vel2d_s"$ns"_r"$nr".txt
data2="$path2"profile2d_s"$ns"_r"$nr".txt
data3="$path2"vel_new3d.txt
data4="$path2"vel_per3d.txt
# data=../Result/vel_per_in"$num".dat

rr=profile_v

gmt gmtset MAP_FRAME_TYPE plain
gmt gmtset MAP_FRAME_PEN 0.5p,black
gmt gmtset MAP_TICK_PEN 0.3p,black
gmt gmtset MAP_TICK_LENGTH_PRIMARY 1p
gmt gmtset MAP_ANNOT_OFFSET_PRIMARY 2p
gmt gmtset FONT_ANNOT_PRIMARY 4p,Helvetica MAP_FRAME_WIDTH 0.01p

gmt begin $rr png
	# gmt makecpt -C$rgb -T$range1 -D
	gmt makecpt -C$rgb -T$range2 -D

	gmt basemap -R$R1 -J$J1 -Ba -BWSen -X1.0i -Y6.0i

	# awk  ' $2 == 52631.578947 { print $1, -$3, $4 }' $data4 | gmt surface -R$R1 -I200/200 -Ggrid2dvew.grd
	awk  '{ print $1, -$2, $3 }' $data1 | gmt surface -R$R1 -I1000/1000 -Ggrid2dvew.grd
	# awk  '{ print $1, -$2, $3 }' $data2 | gmt xyz2grd -R$R1 -I1000/2000 -r -Ggrid2dvew.grd

	gmt grdimage grid2dvew.grd

    gmt colorbar -Ba
gmt end

rm gmt.* *.grd
