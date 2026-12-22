#!/bin/bash
# usage: run_all.sh <cp2k.psmp> <output folder> <MPI ranks> <number of runs at the same time> [pattern]
# runs every inputs/<case>/run.inp in <output folder>/<case>
binary=$1; out=$2; ranks=$3; parallel=$4; pattern=${5:-*}
here=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
one() {
   mkdir -p "$out/$1" && cd "$out/$1" && cp "$here/inputs/$1/run.inp" . || exit 1
   nice -n 10 mpirun --bind-to none -n "$ranks" "$binary" -i run.inp -o run.out > run.err 2>&1
}
mkdir -p "$out"; out=$(cd "$out" && pwd)
export -f one; export binary out ranks here
cd "$here/inputs" && ls -d $pattern | xargs -P "$parallel" -I{} bash -c 'one {}'
