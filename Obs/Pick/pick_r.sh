#!/bin/bash
export SAC_DISPLAY_COPYRIGHT=0
# 创建必要目录
[ ! -d "./phase_traveltime" ] && mkdir ./phase_traveltime
[ ! -d "./havePicked" ] && mkdir ./havePicked

# 获取当前目录名作为事件名（根据你的实际情况调整）
cd ./Data_Sac

# 临时存放拾取结果的文件
if [ -e traveltimes ];then
    rm traveltimes
fi

# touch traveltimes

ls -f *.sac > sac_list.txt
# 从 sac_list.txt 提取唯一的前缀（例如 S1_D1）
grep -oP '.*(?=\.BH[XZ]\.sac)' sac_list.txt | sort -u > prefixes.txt

while read prefix; do
    bhx="${prefix}.BHX.sac"
    bhz="${prefix}.BHZ.sac"
    
    # 确保两个文件都存在
    if [[ ! -f "$bhx" || ! -f "$bhz" ]]; then
        echo "Warning: Missing files for $prefix, skipping."
        continue
    fi

    echo "Processing: $bhz + $bhx"

    tmp1=0
    tmp2=30

    sac <<EOF
qdp off
echo off
* 同时读取垂直分量和水平分量
read $bhx $bhz
* 设置时间窗
xlim $tmp1 $tmp2
* 绘制选项
fileid location ul type list kstnm kcmpnm
color blue skeleton magenta
window x 0.05 0.95 y 0.25 0.75
xvport 0.01 0.99
yvport 0 1
title "Depth: &1,evdp  Dist: &1,dist  Mag: &1,mag  AZ: &1,AZ" LOCATION TOP
title on
ygrid dotted
* 将拾取结果追加到 traveltimes
oapf name traveltimes
* 手动拾取P波到时，允许三个按键（P, ZERO）
ppk p 2 ZERO

capf traveltimes
w over
quit
EOF

done < prefixes.txt

# 清理临时文件
rm prefixes.txt

mv traveltimes "../phase_traveltime/traveltimes.txt"

# mv *.sac "./havePicked/"
