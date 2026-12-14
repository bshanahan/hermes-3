#!/bin/bash
# 14 Dec 03:20. Unit tests of Hermes-3 with tonight's code changes. chainF3 failed to build them: the target
# exists only with HERMES_TESTS=ON. 7 cores for the compile (one left for the page scripts), one for the tests.
# The configuration of the build directory is put back afterwards (HERMES_TESTS=OFF).
D=/home/shanahan/hermes-3-unstructured/us_runs/t57_audit
cd /home/shanahan/hermes-3-unstructured/build || exit 1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cmake -DHERMES_TESTS=ON -DHERMES_UNIT_TESTS=ON -DHERMES_DIVOPS_MMS_TESTS=OFF . > $D/unit_cmake.log 2>&1; c=$?
echo "$(date '+%F %T') unit tests: cmake exit $c" >> $D/queue.log
[ $c -eq 0 ] || exit 1
make -j7 hermes_unit_tests > $D/unit_build.log 2>&1; m=$?
echo "$(date '+%F %T') unit tests: build exit $m" >> $D/queue.log
if [ $m -eq 0 ]; then
  timeout 1500 ./hermes_unit_tests > $D/unit_tests.log 2>&1; t=$?
  echo "$(date '+%F %T') unit tests: run exit $t" >> $D/queue.log
fi
cmake -DHERMES_TESTS=OFF . > $D/unit_cmake_back.log 2>&1; b=$?
echo "$(date '+%F %T') unit tests: finished (configuration put back, exit $b)" >> $D/queue.log
