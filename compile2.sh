#!/bin/bash
set -e
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"

# Match Read_config_rows in Inversion_3d.c (19 rows, or 18 for legacy inputs).
config=Input/parameters_inversion3d.config
read -r method PYTHON num_cpu < <(awk '
    { sub(/c:.*/, "") }
    NF { row[++n] = $1 }
    END { if (n == 18 || n == 19) print row[16], row[17], row[18] }
' "$config") || { echo "Invalid configuration: $config (expected 18 or 19 rows)" >&2; exit 1; }

if ! command -v "$PYTHON" >/dev/null || [[ ! "$num_cpu" =~ ^[1-9][0-9]*$ ]]; then
    echo "Invalid runtime settings in $config: PYTHON=$PYTHON, num_cpu=$num_cpu" >&2
    exit 1
fi
export PYTHON
case "${CG_SOLVER:-appendix}" in
    appendix|analytic) ;;
    *) echo "CG_SOLVER must be appendix or analytic" >&2; exit 1 ;;
esac
case "$method" in
    1) mode=tt ;;
    2) mode=cs ;;
    3) mode=ct ;;
    4) mode=joint ;;
    *) echo "Unsupported 3D inversion method: $method (1=TT, 2=CS-DD, 3=CT-DD, 4=Joint)" >&2; exit 1 ;;
esac
if [[ ! -x "SRC/Inversion_${mode}_3d" ]]; then
    echo "Missing Inversion_${mode}_3d. Run bash compile1.sh first." >&2
    exit 1
fi
if [[ "$mode" == joint ]]; then
    (cd SRC && ./Inversion_joint_3d --check-weights)
fi
#######################
exec > >(tee logfile.txt) 2>&1
start_time=$(date +%s)
#######################
#######################

#######################
#######################

### Initialize... ###
echo "Initialize... mode=$mode, PYTHON=$PYTHON, MPI processes=$num_cpu"
cd ./SRC/Model
"$PYTHON" ./Initial.py
"$PYTHON" ./extract_2d_line.py
###
cd ../Mesh
"$PYTHON" ./build_topo_mesh.py
#######################
#######################

### Generate 2D profile coordinates ###
cd ../Model
"$PYTHON" ./generate_2d_profile_coordinates.py
"$PYTHON" ./extract_2d_slices_from_3d.py
#######################
#######################

### Calculating forward wavefiled ... ###
cd ../
mpirun -np "$num_cpu" ./Update
#######################
#######################

### Sorting error ... ###
echo Sorting error ...
cd ./Source
"$PYTHON" "./time_diff_${mode}.py"
#######################
#######################

### Calculating sensitivity matrix ... ###
cd ../Sens
"$PYTHON" ./soomth_optimized.py
"$PYTHON" ./integral2d_to_inversion3d.py
"$PYTHON" "./kernel_${mode}.py"
#######################
#######################

### Inversing... ######
cd ../
./Inversion_${mode}_3d
#######################
#######################

### Ending... #########
cd ../
end_time=$(date +%s)
cost_time=$[ $end_time-$start_time ]
echo $cost_time"s"
#######################
#######################
