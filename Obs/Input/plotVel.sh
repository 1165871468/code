#!/bin/bash

#path=../Output/normal/
path=./Model/
path=./

comp=Ux

R1=0/100000/-40000/1000
J1=X5i/2i
rgb=rgb_gji.cpt
rgb=cpt/PiYG_11.cpt
rgb=seis
rgb=tong1.cpt
data1="$path"vel_obs.dat
#data1="$path"vel_obs_resampled.dat
#data1="$path"vel_initial.txt
data2="$path"vel_per.txt

source="./Source.txt"
receiver="./Receiver.txt"

value_range1=6000.0/7500.0
value_range2=-0.02/0.02

rr=vel

gmt gmtset MAP_FRAME_TYPE plain
gmt gmtset MAP_FRAME_PEN 0.5p,black
gmt gmtset MAP_TICK_PEN 0.3p,black
gmt gmtset MAP_TICK_LENGTH_PRIMARY 1p
gmt gmtset MAP_ANNOT_OFFSET_PRIMARY 2p
gmt gmtset FONT_ANNOT_PRIMARY 4p,Helvetica MAP_FRAME_WIDTH 0.01p

#gmt makecpt -C$rgb -T-1.0/1.0/0.1 -D > test.cpt

gmt begin $rr png
	gmt makecpt -C$rgb -T$value_range1 -D
	# gmt makecpt -C$rgb -T$value_range2 -D

	gmt basemap -R$R1 -J$J1 -Ba -BWSen -X1.0i -Y6.0i

	awk '{ print $1, -$2, $3 }' $data1 | gmt surface -R$R1 -I100/100 -Ggrid2dvew.grd
	# awk '{ print $1, -$2, $3 }' $data2 | gmt surface -R$R1 -I100/100 -Ggrid2dvew.grd

	gmt grdimage grid2dvew.grd
	
	awk '{ print $1, -$2}' $source | gmt plot -Sa0.1i -Gred
	
	awk '{ print $1, -$2}' $receiver | gmt plot -St0.1i -Gblue

    gmt colorbar -DjBC+w5c/0.3c+o0c/-1.0c -Ba
gmt end

rm gmt.* *.grd
