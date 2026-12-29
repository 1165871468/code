#!/bin/bash
# 仅运行已有首轮矩阵的反演。全新算例请使用根目录下的 compile2.sh。
set -e
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
method=$(awk '{sub(/c:.*/, "")} NF && ++n == 16 {print $1; exit}' ../../Input/parameters_inversion3d.config)
case "$method" in
    1) file=Inversion_tt_3d ;;
    2) file=Inversion_cs_3d ;;
    3) file=Inversion_ct_3d ;;
    4) file=Inversion_joint_3d ;;
    *) echo "Unsupported 3D inversion method: $method" >&2; exit 1 ;;
esac
make "$file"
mv "$file" ../
cd ..
exec "./$file"
