. ./env.sh; export PYTHONPATH=$PWD/blibs:$PWD/blibs/pybindlibs:$PYTHONPATH PHARE_LOG=NULL OMP_NUM_THREADS=1 OMPI_MCA_mpi_yield_when_idle=1
A2="mode=draw band=4 level=tagging tag=0.9 buf=8 ppc=30 down=40.0 up=60.0 ramp=60.0 shift=2.0 every_out=0.5 parts0=20 tend=8.0 regrid=always"
A3="mode=draw band=4 tend=0.3 every_out=0.1 parts0=20 down=30.0 up=35.0 ramp=35.0 behind=4.0 ahead=8.0"
for n in 1 4 8 16; do timeout 900 mpirun --oversubscribe --bind-to none -n $n python3 shock2dr.py NP_$n $A2 > logs/NP_$n.log 2>&1 || echo FAILED NP_$n; echo "2D $n ranks: $(tail -1 logs/NP_$n.log | cut -c1-120)"; done
for n in 1 8; do timeout 900 mpirun --oversubscribe --bind-to none -n $n python3 shock3d.py NQ_$n $A3 > logs/NQ_$n.log 2>&1 || echo FAILED NQ_$n; echo "3D $n ranks: $(tail -1 logs/NQ_$n.log | cut -c1-120)"; done
for t in 0.01 0.02 0.05 0.1 0.2; do for n in 4 8 16; do echo "2D 1 against $n"; python3 same_ions.py NP_1 NP_$n $t; done; echo "3D 1 against 8"; python3 sets.py NQ_1 NQ_8 $t; done
n=4; A="band=4 level=tagging tag=0.9 buf=8 ppc=30 down=40.0 up=60.0 ramp=60.0 shift=2.0 every_out=0.5 parts=0.5 tend=6.0 regrid=always d0=3.0"
for m in draw none; do mpirun --oversubscribe -n $n python3 shock2dr.py RM_${m}_a mode=$m $A ck=RM_${m}_ck save=3.0 > logs/RM_${m}_a.log 2>&1; mpirun --oversubscribe -n $n python3 shock2dr.py RM_${m}_b mode=$m $A ck=RM_${m}_ck load=3.0 > logs/RM_${m}_b.log 2>&1; echo "restart on 4 ranks"; python3 samebits.py RM_${m}_a RM_${m}_b | cut -c1-500; done
echo done
