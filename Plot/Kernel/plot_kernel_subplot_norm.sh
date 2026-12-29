#!/bin/bash

# ===================== 参数设置 =====================
Ns_list=$(seq 1 5)
Nr_list=$(seq 1 5)

path=../../Output/Kernel/
rgb=tong2.cpt

R1=-0/100000/-40000/0
J1=X3i/1i

num_cols=3
num_nr=$(echo "$Nr_list" | wc -w)
num_rows=$(( (num_nr + num_cols - 1) / num_cols ))

gmt set MAP_FRAME_TYPE plain
gmt set MAP_TICK_LENGTH_PRIMARY 1p
gmt set MAP_ANNOT_OFFSET_PRIMARY 2p
gmt set FONT_ANNOT_PRIMARY 4p,Helvetica
gmt set MAP_FRAME_WIDTH 0.01p

for Ns in $Ns_list; do
    output_name="Kernel_lam_s${Ns}_all_norm"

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
            data2="${path}Kernel_integral_s${Ns}_r${Nr}.dat"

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

            # 自动归一化第三列振幅到 [-1, 1]
            max_abs=$(awk '{v=$3; if(v<0)v=-v; if(v>m)m=v} END{print m+0}' "$data")

            # 原始最大值（用于标记）
            max_value=$(awk 'NR==1{max=$3} $3>max{max=$3} END{print max+0}' "$data")

            if awk -v m="$max_abs" 'BEGIN{exit !(m>0)}'; then
                awk -v m="$max_abs" '{print $1, -$2, $3/m}' "$data" | \
                    gmt surface -R$R1 -I400/400 -G"$grid_file"
            else
                awk '{print $1, -$2, 0.0}' "$data" | \
                    gmt surface -R$R1 -I400/400 -G"$grid_file"
            fi

            gmt basemap -R$R1 -J$J1 -Baf -BWSen
            gmt grdimage "$grid_file" -R$R1 -J$J1 -C

            # 在每个子图右上角标记原始最大值
            echo "98000 -3000 Max=${max_value}" | \
                gmt text -R$R1 -J$J1 \
                -F+f6p,Helvetica,black+jTR \
                -Gwhite -W0.25p,black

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
