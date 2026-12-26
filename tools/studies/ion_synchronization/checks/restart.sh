. ./env.sh; export PYTHONPATH=$PWD/blibs:$PWD/blibs/pybindlibs:$PYTHONPATH PHARE_LOG=NULL OMP_NUM_THREADS=1
A="band=4 level=tagging tag=0.9 buf=8 ppc=30 down=40.0 up=60.0 ramp=60.0 shift=2.0 every_out=0.5 parts=1.0 tend=6.0"
go(){ n=$1; x=$2; shift 2; [ $n = 1 ] && P= || P="mpirun --oversubscribe -n $n"; $P python3 shock2dr.py $x $A "$@" > logs/$x.log 2>&1 || echo "FAILED $x"; }
n=$1; go $n RS${n}_a mode=draw ck=RS${n}_ck save=3.0; go $n RS${n}_b mode=draw ck=RS${n}_ck load=3.0; python3 samebits.py RS${n}_a RS${n}_b
if [ $n = 1 ]; then go 1 RSo_a mode=none ck=RSo_ck save=3.0; go 1 RSo_b mode=draw ck=RSo_ck load=3.0; python3 samebits.py RSo_a RSo_b; go 1 RSo_c mode=none ck=RSo_ck load=3.0; python3 samebits.py RSo_a RSo_c; fi; echo done
