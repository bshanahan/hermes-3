#!/bin/bash
# 14 Dec. After chainF2b: unit tests of Hermes-3 with tonight's code changes (the build has them switched off),
# and the tests of the flat-cell grid tools. 8 cores for the compile, one core for the tests.
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainF3.pid
while kill -0 $(cat t57_audit/chainF2b.pid) 2>/dev/null; do sleep 20; done
busy() { ps -eo pcpu,args --no-headers | awk '$1 > 50 && $0 !~ /t57_audit/ {n++} END {print n + 0}'; }
slot() { while :; do if [ "$(busy)" -le 8 ]; then sleep 30; [ "$(busy)" -le 8 ] && break; fi; sleep 30; done; }
export QLOG=t57_audit/queue.log OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=/home/shanahan/hermes-3-unstructured/us_runs/t57_audit
PY=/home/shanahan/hermes-3/sparc-dt-fast/venv/bin/python
slot
echo "$(date '+%F %T') unit tests: configure and build start" >> $QLOG
( cd ../build && cmake -DHERMES_UNIT_TESTS=ON . > $D/unit_cmake.log 2>&1 && make -j8 hermes_unit_tests > $D/unit_build.log 2>&1 )
echo "$(date '+%F %T') unit tests: build exit=$?" >> $QLOG
slot
( cd ../build && [ -x hermes_unit_tests ] && timeout 1500 ./hermes_unit_tests > $D/unit_tests.log 2>&1 )
echo "$(date '+%F %T') unit tests: run exit=$? $(grep -a 'PASSED\|FAILED' $D/unit_tests.log | tr '\n' ' ' | cut -c1-200)" >> $QLOG
slot
( cd .. && timeout 900 $PY tests/unstructured/test_operators.py > $D/unit_operators.log 2>&1 )
echo "$(date '+%F %T') flat-cell tool tests: exit=$? $(tail -n 1 $D/unit_operators.log | cut -c1-120)" >> $QLOG
echo "$(date '+%F %T') chainF3 finished" >> $QLOG
