#!/usr/bin/env bash

num=9
data=../../Output/Error/Error"$num".txt
data1=../../Output/Error/Error_1.txt
data2=../../Rawdata/Rawr
#data=@mississippi.txt
R1=-0.2/0.2/0/1000
R1=-0.6/0.6/0/20
J1=X6c/4c
rr=his"$num"


gmt gmtset MAP_FRAME_TYPE plain
gmt gmtset MAP_FRAME_PEN 0.5p,black
gmt gmtset MAP_TICK_PEN 0.3p,black
gmt gmtset MAP_TICK_LENGTH_PRIMARY 1p
gmt gmtset MAP_ANNOT_OFFSET_PRIMARY 2p
gmt gmtset FONT_ANNOT_PRIMARY 4p,Helvetica MAP_FRAME_WIDTH 0.01p

gmt begin $rr png
  # awk ' { print $3}' $data | gmt histogram -R$R1 -J$J1  -T0.00005  -Glightblue  -W1p -Ba -Bx+l"rms=0.3899"
  awk ' { print $3}' $data | gmt histogram -R$R1 -J$J1  -T0.03  -Glightblue  -W1p -Ba
  #awk ' { print $3}' $data2 | gmt histogram -R$R1 -J$J1  -T1  -Glightred  -W1p -Ba
gmt end show

rm gmt.*
