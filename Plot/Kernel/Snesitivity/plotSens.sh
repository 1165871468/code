#!/bin/bash

Ns=1
Nr=1

path=../../../Output/Kernel/
path_smooth=../../../Output/Kernel_smooth/
path1=../../../Output/Model/Inver/

comp=Ux

R1=0/100000/-50000/0
J1=X3i/1i
data1="$path"Kernel_vel_s"$Ns"_r"$Nr".dat
data2="$path_smooth"Kernel_vel_smooth_s"$Ns"_r"$Nr".dat
data3="$path"Sensitivity_s"$Ns"_r"$Nr".dat
data4="$path1"Sensitivity_sum_tt.dat
cpt=tong2.cpt

rr=Kernel_lam_s"$Ns"_r"$Nr"

gmt gmtset MAP_FRAME_TYPE plain
gmt gmtset MAP_TICK_LENGTH_PRIMARY 1p
gmt gmtset MAP_ANNOT_OFFSET_PRIMARY 2p
gmt gmtset FONT_ANNOT_PRIMARY 4p,Helvetica MAP_FRAME_WIDTH 0.01p

gmt begin $rr png

	gmt makecpt -C$cpt -T-1.0/1.0 -D
	gmt basemap -R$R1 -J$J1 -Ba -BWSen -X1.0i -Y6.0i

	# awk '{ print $1,$2,-$3*1.0e+10.0 }' $data2 | gmt surface -R$R1 -I200/200 -Ggrid2dvew.grd # 2-25  1,3-26
	# awk '{ print $1,$2,$3*1.0e+19.0 }' $data2 | gmt surface -R$R1 -I200/200 -Ggrid2dvew.grd
	# awk '{ print $1, $2, $3*4.0e+1.0 }' $data3 | gmt surface -R$R1 -I200/200 -Ggrid2dvew.grd  # 2-7  1,3-8
	# awk '$1 == 7.5000e+04 { print $2, -$3, $4*3.0e-1.0 }' $data4 | gmt surface -R$R1 -I2000/2000 -Ggrid2dvew.grd  # 2-7  1,3-8
	awk '$2 == 7.5000e+04 { print $1, -$3, $4*3.0e-1.0 }' $data4 | gmt surface -R$R1 -I2000/2000 -Ggrid2dvew.grd  # 2-7  1,3-8
	gmt grdimage grid2dvew.grd

# 	gmt plot -W0.3p,black << EOF
# >
# 48000	-19000
# 48000	-16000
# >
# 48000	-16000
# 52000	-16000
# >
# 52000	-16000
# 52000	-19000
# >
# 52000	-19000
# 48000	-19000
# EOF

    # gmt colorbar -Ba
gmt end show

rm gmt.* *.grd
