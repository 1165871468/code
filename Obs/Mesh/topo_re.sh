#!/usr/bin/env bash
#
# 绘制地形起伏剖面图
tpdata=earth_relief_20m.grd

data=topo3.txt
#!/usr/bin/env bash
#
# 绘制地形起伏剖面图
tpdata=earth_relief_20m.grd

data1=topo_resple1.txt
data2=topo3.txt

R=-1000/21000/0/6000

J=X10c/3c


gmt set MAP_FRAME_TYPE fancy
gmt set FORMAT_GEO_MAP ddd:mm:ssF
gmt set MAP_GRID_CROSS_SIZE_PRIMARY 0.1i
gmt set FONT_ANNOT_PRIMARY +5p
gmt set MAP_TICK_PEN_PRIMARY 0.3p
gmt set MAP_FRAME_PEN 0.3p

gmt begin profile1 png

    # # 绘制地形图
    # gmt basemap -JM12c -R122/149/30/48 -Baf
    # gmt grdimage @earth_relief_04m -Cglobe -I+d
    # # 选取测线AB
    # echo 126 42 A > tmp1
    # echo 146 40 B >> tmp1
    # # 绘制测线AB
    # gmt plot tmp1 -W2p,red,-.-
    # # 标注AB
    # gmt text tmp1 -F+f15p -D0c/0.2c 
    
    # 沿测线AB绘制地形高度
    gmt basemap -R$R -J$J -Bya1000f500 -Bxa10000f5000+l"Distance (m)" -BWSrt -Y12c
    # 标注AB位置
    # echo 0  6500 A | gmt text -F+f5p+jBC -N
    # echo 100000  6500 B | gmt text -F+f5p+jBC -N


    gmt plot $data1 -i0,1 $stlo $stla -Sc0.005c -Gblue
    # gmt plot $data2 -i0,1 -Wred

#    awk '{printf "%s %s\n", $1, -$2+5000}' $data1 | gmt plot -Sc0.05c -Gblack
    awk '{printf "%s %s\n", $1, -$2+2000}' $data2 | gmt plot -Wred

    # # 将地形填充为灰色
    # gmt plot $data1 -i0,1 -Wred

    # 删除临时文件
    rm gmt*
gmt end show
