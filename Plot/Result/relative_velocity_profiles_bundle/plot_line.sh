#!/usr/bin/env bash
# 在 XY 平面绘制 line.txt 中的测线（输入坐标单位：m；绘图单位：km）。
set -euo pipefail


INPUT_FILE=".line.txt"
OUTPUT_PREFIX="./line"

if [[ ! -f "$INPUT_FILE" ]]; then
    echo "错误：找不到输入文件 $INPUT_FILE" >&2
    exit 1
fi

# 每行：ns nr xs ys zs xe ye ze length；只使用水平坐标 xs,ys,xe,ye。
# 从所有端点计算绘图范围，四周留 5% 空白。
if ! REGION=$(awk '
    NF && $1 !~ /^#/ {
        if (NF != 9) { printf "第 %d 行应有 9 列\n", NR > "/dev/stderr"; exit 1 }
        x1=$3/1000; y1=$4/1000; x2=$6/1000; y2=$7/1000
        if (!found++) { xmin=xmax=x1; ymin=ymax=y1 }
        if (x1<xmin) xmin=x1; if (x1>xmax) xmax=x1
        if (x2<xmin) xmin=x2; if (x2>xmax) xmax=x2
        if (y1<ymin) ymin=y1; if (y1>ymax) ymax=y1
        if (y2<ymin) ymin=y2; if (y2>ymax) ymax=y2
    }
    END {
        if (!found) { print "输入文件没有测线" > "/dev/stderr"; exit 1 }
        dx=xmax-xmin; dy=ymax-ymin
        if (dx==0) dx=1; if (dy==0) dy=1
        printf "%.9g/%.9g/%.9g/%.9g", xmin-.05*dx, xmax+.05*dx, ymin-.05*dy, ymax+.05*dy
    }
' "$INPUT_FILE"); then
    exit 1
fi

gmt begin "$OUTPUT_PREFIX" png
    gmt set MAP_FRAME_TYPE plain FONT_ANNOT_PRIMARY 10p FONT_LABEL 12p
    gmt basemap -R"$REGION" -JX14c -Bxa+l"X (km)" -Bya+l"Y (km)" -BWSen+t"Horizontal survey lines"

    awk 'NF==9 && $1 !~ /^#/ {
        print ">"; printf "%.10g %.10g\n%.10g %.10g\n", $3/1000,$4/1000,$6/1000,$7/1000
    }' "$INPUT_FILE" | gmt plot -W1p,steelblue

    awk 'NF==9 && $1 !~ /^#/ { printf "%.10g %.10g\n", $3/1000,$4/1000 }' "$INPUT_FILE" |
        gmt plot -St0.24c -Gred -W0.4p,black
    awk 'NF==9 && $1 !~ /^#/ { printf "%.10g %.10g\n", $6/1000,$7/1000 }' "$INPUT_FILE" |
        gmt plot -Sc0.21c -Groyalblue -W0.4p,black

    awk 'NF==9 && $1 !~ /^#/ {
        printf "%.10g %.10g s%d-r%d\n", ($3+$6)/2000,($4+$7)/2000,$1,$2
    }' "$INPUT_FILE" | gmt text -F+f8p,Helvetica-Bold,black+jCM -D0c/0.18c -N

    gmt legend -DjBR+w3.5c+o0.15c -F+p0.5p+gwhite <<'LEGEND'
S 0.2c t 0.24c red 0.4p,black 0.6c Start
S 0.2c c 0.21c royalblue 0.4p,black 0.6c End
LEGEND
gmt end
