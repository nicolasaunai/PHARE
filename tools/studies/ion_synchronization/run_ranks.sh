# mpitest.sh prefix args : same case on 1, 2, 4 ranks
. ./env.sh; p=$1; shift
for n in 1 2 4; do mkdir -p mpi_$p$n; (cd mpi_$p$n; rm -f .log/*.out; ln -sfn ../runs runs; timeout 60 mpirun --oversubscribe -n $n python3 ../${SC:-shock4.py} ${p}_$n "$@" > run.log 2>&1; echo $n ranks: $(tail -1 run.log | cut -c1-120)); done
