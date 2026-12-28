#!/bin/bash

path1="../../Output/Model/profile2d/"
path2="../../Input/"

data1=$path1"line.txt"

source=$path2"source_3d.txt"
receiver=$path2"receiver_3d.txt"

out1="lines_xy"



R=106.0/107.0/33.0/34.0
J=X2.5i/2.5i

gmt set MAP_FRAME_PEN 0.8p
gmt set MAP_TICK_LENGTH_PRIMARY 3p
gmt set MAP_TICK_PEN_PRIMARY 0.6p
gmt set FONT_ANNOT_PRIMARY 10p
gmt set FONT_LABEL 11p

gmt begin $out1 png

    # 坐标框
    gmt basemap -R$R -J$J -Ba -BWSen

    # 绘制震源和接收点
	awk '{ print $1, $2}' $source | gmt plot -Sa0.1i -Gblue
	awk '{ print $1, $2}' $receiver | gmt plot -St0.1i -Ggreen

    # 绘制每一条测线
    awk '{
        print ">"
        print $3, $4
        print $6, $7
    }' "$data1" | \
    gmt plot -R$R -J$J -W0.5p,red

    # 测线起点
    awk '{print $3, $4}' "$data1" | \
    gmt plot -Sc0.08i -Gblack -W0.4p,black

    # 测线终点
    awk '{print $6, $7}' "$data1" | \
    gmt plot -St0.10i -Gblack -W0.4p,black




gmt end show
