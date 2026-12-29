#!/bin/bash
#python3 topo_up.py

for i in {10..13}
do
	echo $i
	fnum=$i
	path=../Output/Snapshot/source5/

	comp=Uz

	R1=0/100000/-40000/0
	J1=X6.0i/2.0i

	data="$path""$comp"$fnum".dat"
	rr="$comp"$fnum

	gmt gmtset MAP_FRAME_TYPE plain
	gmt gmtset MAP_TICK_LENGTH_PRIMARY 1p
	gmt gmtset MAP_ANNOT_OFFSET_PRIMARY 2p
	gmt gmtset FONT_ANNOT_PRIMARY 4p,Helvetica MAP_FRAME_WIDTH 0.01p

	#gmt makecpt -Crainbow.cpt -T-0.04/0.04/0.0001 -I > rgb.cpt
	gmt begin $rr png
		gmt makecpt -Cpolar -T-1.0/1.0/0.001  -Z -D

		gmt basemap -R$R1 -J$J1 -Ba -BWSen -X1.0i -Y6.0i

		awk '{ print $1,$2,$3*5.0e+3.0 }' $data | gmt surface -R$R1 -I100/100 -Ggrid2dvew.grd

		gmt grdimage grid2dvew.grd
		
		gmt colorbar -Ba
	gmt end
	rm gmt.* *.grd
done
