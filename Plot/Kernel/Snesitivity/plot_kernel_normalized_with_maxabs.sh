#!/bin/bash

Ns=1
Nr=5

path=../../../Output/Kernel/
path_smooth=../../../Output/Kernel_smooth/
path1=../../../Output/Model/Inver/

comp=Ux

R1=-0/110000/-40000/0
J1=X3i/1i
data1="$path"Kernel_vel_s"$Ns"_r"$Nr".dat
data2="$path_smooth"Kernel_vel_smooth_s"$Ns"_r"$Nr".dat
data3="$path"Sensitivity_s"$Ns"_r"$Nr".dat
data4="$path1"Sensitivity.dat
cpt=tong2.cpt

rr=Kernel_lam_s"$Ns"_r"$Nr"

gmt set MAP_FRAME_TYPE plain
gmt set MAP_TICK_LENGTH_PRIMARY 1p
gmt set MAP_ANNOT_OFFSET_PRIMARY 2p
gmt set FONT_ANNOT_PRIMARY 4p,Helvetica MAP_FRAME_WIDTH 0.01p

gmt begin $rr png

	gmt makecpt -C$cpt -T-1.0/1.0 -D
	gmt basemap -R$R1 -J$J1 -Ba -BWSen -X1.0i -Y6.0i

	# awk '{ print $1,$2,-$3*1.0e+10.0 }' $data2 | gmt surface -R$R1 -I200/200 -Ggrid2dvew.grd # 2-25  1,3-26
	# awk '{ print $1,$2,$3*1.0e+19.0 }' $data2 | gmt surface -R$R1 -I200/200 -Ggrid2dvew.grd
	# awk '{ print $1, $2, $3*4.0e+1.0 }' $data3 | gmt surface -R$R1 -I200/200 -Ggrid2dvew.grd  # 2-7  1,3-8
	# 第三列按最大绝对值归一化到 [-1, 1]
	max_abs=$(awk '{
		v=$3
		if (v < 0) v=-v
		if (v > m) m=v
	}
	END {
		print m+0
	}' "$data4")

	echo "Maximum absolute amplitude = $max_abs"

	if awk -v m="$max_abs" 'BEGIN {exit !(m>0)}'; then
		awk -v m="$max_abs" '{
			print $1, -$2, $3/m
		}' "$data4" | \
			gmt surface -R$R1 -I200/200 -Ggrid2dvew.grd
	else
		awk '{
			print $1, -$2, 0.0
		}' "$data4" | \
			gmt surface -R$R1 -I200/200 -Ggrid2dvew.grd
	fi

	gmt grdimage grid2dvew.grd

	# 在图中右上角标示最大绝对振幅（原始值）
	echo "108000 -35000 MaxAbs=${max_abs}" | \
		gmt text -R$R1 -J$J1 \
		-F+f4p,Helvetica-Bold,black+jTR \
		-Gwhite -W0.1p,black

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
gmt end

rm gmt.* *.grd
