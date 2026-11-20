#!/bin/bash
cd ~
while true; do
  sleep 300
  f=$(ls -t gb_cr.txt gb_cr_restart.txt gbH_0_cr.txt gbH_0_cr_restart.txt 2>/dev/null | head -1)
  [ -z "$f" ] && continue
  age=$(( $(date +%s) - $(stat -c %Y "$f") ))
  echo "$(date +%T) newest=$f age=${age}s" >> watchdog_cr.log
  if [ $age -gt 900 ]; then
    echo "$(date +%T) STALE, restarting" >> watchdog_cr.log
    pkill -f run_cr2.sh; pkill -f "gpaw python"; pkill -f prterun
    sleep 10
    nohup ./run_cr2.sh > run_cr.log 2>&1 &
  fi
done
