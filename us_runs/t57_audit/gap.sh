#!/bin/bash
# Run one SHORT command without going over 8 cores: wait for a pause of the audit chain, then run it.
#   bash t57_audit/gap.sh "<command>" [cap in seconds, default 20]
# A pause is (a) the moment an 8-rank run or the build of the chain ends: the chain then waits at least
# 30 s before it starts the next one (slot() in chain5.sh / struct_case.sh / queue chains), or (b) a
# phase in which the chain itself uses one core (analyse.sh, par_convergence.py). The command is cut
# off at the cap so that it cannot overlap the next run.
cd /home/shanahan/hermes-3-unstructured/us_runs
heavy() { ps -eo args | grep -q "[h]ermes-3 -d t57_audit\|^[m]ake -j8 hermes-3"; }
light() { ps -eo args | grep -q "^bash [t]57_audit/analyse.sh\|[n]umerics/par_convergence.py numerics"; }
while :; do
  if heavy; then
    while heavy; do sleep 1; done
    break
  fi
  light && break
  sleep 1
done
echo "$(date '+%F %T') gap: $1"
timeout ${2:-20} bash -c "$1"
echo "$(date '+%F %T') gap exit=$?"
