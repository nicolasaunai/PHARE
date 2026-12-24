# 2 runs of 2 ranks at a time; small patches so that ranks share the levels
. ./env.sh; export PHARE_LOG=NULL
run(){ set -- $1; case "$*" in *pmax*) X=;; *) X=pmax=20;; esac; [ -f runs/$1/params.json ] || timeout 600 mpirun --oversubscribe --bind-to none -n 2 python3 shock4.py $@ $X > logs/$1.log 2>&1 || echo "FAILED $1"; }
export -f run; xargs -d '\n' -P 2 -I{} bash -c 'run "{}"' < $1; echo "done $1"
