#!/bin/bash
# Run a command holding one of $LFV0_NROOT ROOT slots (login-node limit). usage: rootslot.sh <command...>
# Slot k is the lock file $LFV0_LOCKDIR/root.lock (k=1) or root<k>.lock; waits until a slot is free.
D=${LFV0_LOCKDIR:?LFV0_LOCKDIR not set}; N=${LFV0_NROOT:-2}; mkdir -p $D
while true; do
  for k in $(seq 1 $N); do L=$D/root$([ $k -gt 1 ] && echo $k).lock; exec 9>>$L
    if flock -n 9; then "$@"; rc=$?; flock -u 9; exit $rc; fi; exec 9>&-; done
  sleep 5
done
