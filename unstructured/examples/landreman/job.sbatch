#!/bin/bash
#SBATCH --job-name=m3dc1-landreman1
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --hint=nomultithread
#SBATCH --array=0-2
#SBATCH --output=slurm_%A_%a.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
root=$PWD
deps=$HOME/m3dc1-build
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PETSC_DIR=$deps/petsc-3.22.5 PETSC_ARCH=arch-linux-c-opt
export LD_LIBRARY_PATH=$deps/hdf5-par/lib:$PETSC_DIR/$PETSC_ARCH/lib:$deps/pumi/lib:$HOME/code/external/netcdf-install/lib:${LD_LIBRARY_PATH:-}
names=(ratio1_source ratio1000_source ratio1_off)
name=${names[$SLURM_ARRAY_TASK_ID]}
run=$root/runs/$name
mkdir -p "$root/runs"
mkdir "$run"  # refuse to overwrite a previous attempt
cp "$root"/case/{C1input,circle-8580.smb,circle.txt,options_bjacobi.type_mumps,vmec_out.nc,profile_heatsource_3d} "$run/"
cd "$run"
if [[ "$name" == ratio1000_source ]]; then
    sed -i 's/    kappar = 0\./    kappar = .999/' C1input
elif [[ "$name" == ratio1_off ]]; then
    sed -i 's/    iread_heatsource = 2/    iread_heatsource = 0/' C1input
fi
mpirun -n 1 "$deps/pumi/bin/split_smb" circle-8580.smb part.smb 1 > mesh.log 2>&1
set +e
mpirun -n 16 "$root/bin/m3dc1_3d_st" -ipetsc \
    -options_file options_bjacobi.type_mumps > solver.log 2>&1
result=$?
set -e
if grep -Eiq 'diverged|JOB stopped|Segmentation fault|Fortran runtime error|PETSC ERROR' solver.log; then
    result=3
fi
if [[ $result == 0 ]]; then
    if ! awk 'END {exit !($1 == 300 && $2 == 1500)}' C1ke; then
        result=4
    fi
fi
printf '%s\n' "$result" > returncode.txt
if [[ $result != 0 ]]; then
    tail -20 solver.log
    exit "$result"
fi
"$deps/hdf5-par/bin/h5copy" -i C1.h5 -o signals.h5 -s /scalars -d /scalars
printf 'Completed 300 steps, t=1500; scalar export succeeded.\n' > completed.txt
printf '%s: complete; outputs in %s\n' "$name" "$run"
