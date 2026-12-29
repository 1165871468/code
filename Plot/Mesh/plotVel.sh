#!/bin/bash

path=../../Output/Model/Forver/

fname=vel.dat
#fname=vel_initial.dat

R1=0/222000/-40000/1000

J1=X10.0i/3i

cpt=seis

rang_v=4.5/8.5

data="$path""$fname"

topo="topo3.txt"

rr=vel


gmt gmtset MAP_FRAME_TYPE plain
gmt gmtset MAP_TICK_LENGTH_PRIMARY 2p
gmt gmtset MAP_ANNOT_OFFSET_PRIMARY 2p
gmt gmtset FONT_ANNOT_PRIMARY 8p,Helvetica MAP_FRAME_WIDTH 0.1p

gmt begin $rr png

	gmt makecpt -C$cpt -T"$rang_v"/0.001  -Z -D

	gmt basemap -R$R1 -J$J1 -Bya10000f5000 -Bxa20000f10000 -BWSen -X1.0i -Y6.0i

	awk '{ print $1,-$2,$3*1e-3 }' $data | gmt surface -R$R1 -I100/100 -Ggrid2dvew.grd

	gmt grdimage grid2dvew.grd
	
	# awk '{printf "%s %s\n", $1, $2}' $topo | gmt plot -Wblack

	gmt colorbar -DjCB+w5c/0.3c+o0/-1.2c+h -Bxa1f0.5 -Bwsen -G$rang_v

gmt end show

rm gmt.* *.grd 
