#!/bin/bash
# usage: worker.sh "case:seed case:seed ..."
for job in $1; do
  c=${job%%:*}; s=${job##*:}
  python3 /home/claude/work/v2/run_v2.py $c $s /home/claude/work/v2/npz/${c}_${s}.npz 10 >> /home/claude/work/v2/logs/worker_$$.log 2>/dev/null
done
echo DONE >> /home/claude/work/v2/logs/worker_$$.log
