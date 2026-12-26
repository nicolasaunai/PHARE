#!/bin/bash
# t.sh mode ranks file [args]: one test file of PHARE in its own folder
S=${S:?the folder that holds build/ and study/}; R=${R:?the PHARE sources}; m=$1; n=$2; f=$3; shift 3
a=$(echo "$*" | tr -c 'a-zA-Z0-9_\n' _); d=$S/study/chk5/w/$m$n/$(basename $f .py)$a; rm -rf $d; mkdir -p $d; cd $d
export PYTHONPATH=$S/study/blibs:$S/study/blibs/pybindlibs:$R:$R/pyphare OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 OMP_NUM_THREADS=1 OMPI_MCA_btl_vader_single_copy_mechanism=none PYTHONDONTWRITEBYTECODE=1 PHARE_ION_SYNC=$m PHARE_ION_SYNC_BAND=4
[ $n = 1 ] && P="" || P="mpirun --oversubscribe -n $n"
s=$(date +%s); timeout ${TL:-1500} $P python3 -u $R/$f "$@" > out.log 2>&1; c=$?
echo "$m$n $(basename $f) $* exit $c $(($(date +%s)-s))s | $(grep -E '^(Ran|OK|FAILED)' out.log | tail -2 | tr '\n' ' ')" | tee $d/res; find $d -name '*.h5' -o -name '*.vtkhdf' | xargs -r rm -f; find $d -mindepth 1 -maxdepth 1 -type d | xargs -r rm -rf
