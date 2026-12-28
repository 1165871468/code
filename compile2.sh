#!/bin/bash
set -e
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"

# Match Read_config_rows in Inversion_tt_3d.c (18 non-empty rows).
config=Input/parameters_inversion3d.config
read -r PYTHON num_cpu < <(awk '
    { sub(/c:.*/, "") }
    NF { row[++n] = $1 }
    END { if (n == 18) print row[17], row[18] }
' "$config") || { echo "Invalid configuration: $config (expected 18 rows)" >&2; exit 1; }

if ! command -v "$PYTHON" >/dev/null || [[ ! "$num_cpu" =~ ^[1-9][0-9]*$ ]]; then
    echo "Invalid runtime settings in $config: PYTHON=$PYTHON, num_cpu=$num_cpu" >&2
    exit 1
fi
export PYTHON
#######################
exec > >(tee logfile.txt) 2>&1
start_time=$(date +%s)
#######################


#######################
#######################

### Initialize... ###
echo "Initialize... PYTHON=$PYTHON, MPI processes=$num_cpu"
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
"$PYTHON" ./time_diff_tt.py
#######################
#######################

### Calculating sensitivity matrix ... ###
cd ../Sens
"$PYTHON" ./soomth_optimized.py
"$PYTHON" ./integral2d_to_inversion3d.py
"$PYTHON" ./kernel_tt.py
#######################
#######################

### Inversing... ######
cd ../
./Inversion_tt_3d
#######################
#######################

### Ending... #########
cd ../
end_time=$(date +%s)
cost_time=$[ $end_time-$start_time ]
echo $cost_time"s"
#######################
#######################
