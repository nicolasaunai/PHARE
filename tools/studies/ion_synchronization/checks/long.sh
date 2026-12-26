. ./env.sh; export PYTHONPATH=$PWD/blibs:$PWD/blibs/pybindlibs:$PYTHONPATH PHARE_LOG=NULL OMP_NUM_THREADS=1
run(){ set -- $1; [ -f runs/$2/params.json ] || timeout 6000 python3 $@ > logs/$2.log 2>&1 || echo "FAILED $2"; echo "$2 $(date -u +%T)"; }; export -f run
xargs -d '\n' -P ${2:-3} -I{} bash -c 'run "{}"' < $1; echo done
