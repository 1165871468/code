#!/bin/bash
#python3 topo_up.py

#!/bin/bash
# 设定循环范围
Ns_list="5"  # 或者其他范围
Nr_list={1..5}       # 示例

path=../../Output/Kernel/
comp=Ux
rgb=tong2.cpt

R1=-0/100000/-40000/0
J1=X3i/1i

gmt gmtset MAP_FRAME_TYPE plain
gmt gmtset MAP_TICK_LENGTH_PRIMARY 1p
gmt gmtset MAP_ANNOT_OFFSET_PRIMARY 2p
gmt gmtset FONT_ANNOT_PRIMARY 4p,Helvetica MAP_FRAME_WIDTH 0.01p

for Ns in $Ns_list; do
    for Nr in {1..1}; do
		data1="$path"Kernel_vel_s"$Ns"_r"$Nr".dat
        #data1=./sum.dat
        data2="$path"Kernel_soomth_s"$Ns"_r"$Nr".dat
        data3="$path"Kernel_integral_s"$Ns"_r"$Nr".dat
        data4="$path"Sensitivity_s"$Ns"_r"$Nr".dat

        echo $data2
        # 检查文件是否存在
        if [ ! -f "$data3" ]; then
            echo "File not found: $data3"
            continue
        fi
        rr=Kernel_lam_s"$Ns"_r"$Nr"
        echo "Processing Ns=$Ns Nr=$Nr"

        gmt begin $rr png
            gmt makecpt -C$rgb -T-1.0/1.0
            gmt basemap -R$R1 -J$J1 -Ba -BWSen -X1.0i -Y6.0i
            # awk '{ print $1, $2, $3*0.5e+12.0 }' $data1 | gmt surface -R$R1 -I100/100 -Ggrid2dvew.grd
            awk '{ print $1, -$2, $3*5.0e+12.0 }' $data2 | gmt surface -R$R1 -I200/200 -Ggrid2dvew.grd
            # awk '{ print $1, -$2, $3*1.5e+2.0 }' $data3 | gmt surface -R$R1 -I200/200 -Ggrid2dvew.grd
            # awk '{ print $1, -$2, $3*5.0e+1.0 }' $data3 | gmt surface -R$R1 -I200/200 -Ggrid2dvew.grd
            gmt grdimage grid2dvew.grd
        gmt end
    done
done

rm gmt.* *.grd
