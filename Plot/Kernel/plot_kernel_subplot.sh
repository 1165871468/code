#!/bin/bash

# ===================== 参数设置 =====================
Ns_list=$(seq 1 3)
Nr_list=$(seq 1 3)

path=../../Output/Kernel/
rgb=tong2.cpt

R1=-0/100000/-50000/0
J1=X3i/1.5i

num_cols=3
num_nr=$(echo "$Nr_list" | wc -w)
num_rows=$(( (num_nr + num_cols - 1) / num_cols ))

gmt gmtset MAP_FRAME_TYPE plain
gmt gmtset MAP_TICK_LENGTH_PRIMARY 1p
gmt gmtset MAP_ANNOT_OFFSET_PRIMARY 2p
gmt gmtset FONT_ANNOT_PRIMARY 4p,Helvetica
gmt gmtset MAP_FRAME_WIDTH 0.01p

for Ns in $Ns_list; do
    output_name="Kernel_lam_s${Ns}_all"

    echo "Generating combined figure: ${output_name}.png"

    gmt begin "$output_name" png
        gmt makecpt -C"$rgb" -T-1.0/1.0

        gmt subplot begin ${num_rows}x${num_cols} \
            -Fs3i/1i \
            -M0.12i/0.18i \
            -A+jTL+o0.05i/0.05i+gwhite+p0.25p \
            -BWSen

        subplot_index=0

        for Nr in $Nr_list; do
            data1="${path}Kernel_vel_s${Ns}_r${Nr}.dat"
            data2="${path}Kernel_soomth_s${Ns}_r${Nr}.dat"
            data3="${path}Kernel_integral2d_s${Ns}_r${Nr}.dat"
            data=$data2

            row=$(( subplot_index / num_cols ))
            col=$(( subplot_index % num_cols ))

            gmt subplot set "$row","$col" -A"Nr=${Nr}"

            if [ ! -f "$data" ]; then
                echo "File not found, skip: $data"
                gmt basemap -R$R1 -J$J1 -Baf -BWSen
                echo "50000 -20000 Missing" | \
                    gmt text -R$R1 -J$J1 -F+f8p,Helvetica,gray+jCM
                subplot_index=$((subplot_index + 1))
                continue
            fi

            echo "Processing Ns=$Ns Nr=$Nr"

            grid_file="grid2dview_s${Ns}_r${Nr}.grd"

            awk '{print $1, $2, $3*1.0e+9}' "$data" | \
                gmt surface -R$R1 -I200/200 -G"$grid_file" ##data2: 1.0e+9 data3: 1.0e+3  

            gmt basemap -R$R1 -J$J1 -Baf -BWSen
            gmt grdimage "$grid_file" -R$R1 -J$J1 -C

            rm -f "$grid_file"

            subplot_index=$((subplot_index + 1))
        done

        while [ "$subplot_index" -lt $((num_rows * num_cols)) ]; do
            row=$(( subplot_index / num_cols ))
            col=$(( subplot_index % num_cols ))
            gmt subplot set "$row","$col"
            gmt basemap -R$R1 -J$J1 -B0
            subplot_index=$((subplot_index + 1))
        done

        gmt subplot end
    gmt end

    echo "Saved: ${output_name}.png"
done

rm -f gmt.*
