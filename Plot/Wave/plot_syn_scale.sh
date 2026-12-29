#!/bin/bash

Ns=1
Nr=2

# 波场振幅放缩系数
scale_factor=5.0e+15

for i in {1..6}; do
    echo "$i"

    fnum=$i
    path=../../Output/Snapshot_syn/
    comp=Uz

    R1=0/100000/-40000/0
    J1=X3.0i/1.0i

    data="${path}wavefiled_s${Ns}_r${Nr}_${comp}${fnum}.txt"
    rr="./syn/s${Ns}_r${Nr}_${comp}${fnum}"

    if [ ! -f "$data" ]; then
        echo "File not found, skip: $data"
        continue
    fi

    gmt gmtset MAP_FRAME_TYPE plain
    gmt gmtset MAP_TICK_LENGTH_PRIMARY 1p
    gmt gmtset MAP_ANNOT_OFFSET_PRIMARY 2p
    gmt gmtset FONT_ANNOT_PRIMARY 4p,Helvetica
    gmt gmtset MAP_FRAME_WIDTH 0.01p

    gmt begin "$rr" png
        gmt makecpt -Cpolar -T-1.0/1.0/0.001 -Z -D

        gmt basemap -R$R1 -J$J1 -Ba -BWSen -X1.0i -Y6.0i

        awk -v scale="$scale_factor" \
            '{print $1, $2, $3 * scale}' "$data" | \
            gmt surface -R$R1 -I100/100 -Ggrid2dview.grd

        gmt grdimage grid2dview.grd -R$R1 -J$J1

        echo "98000 -1500 Scale=${scale_factor}" | \
            gmt text -R$R1 -J$J1 \
            -F+f8p,Helvetica-Bold,black+jTR \
            -Gwhite -W0.25p,black
    gmt end

    rm -f gmt.* *.grd
done
