#!/bin/bash
# queue.sh listfile : one "name key=value ..." per line, 4 at a time, skips what is done
. ./env.sh; mkdir -p logs
run(){ set -- $1; [ -f runs/$1/params.json ] || { timeout 900 python3 ${SCRIPT:-shock.py} $@ > logs/$1.log 2>&1 || echo "FAILED $1"; }; }
export -f run; grep -v '^#' $1 | xargs -d '\n' -P 4 -I{} bash -c 'run "{}"'; echo "done $1"
