#!/bin/bash
# Which of the three flux limits stalls the solver? Three 70 s runs from the corrected forward state.
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/diag1.pid
export QLOG=t57_audit/queue.log
C="electron_share=0.5 neutral_limiter=1.5 nout=20 timestep=478940 drifts:second_order_exb=true"
F="n_core=9.42e18 field=1 $C d+:neutral_pump=false"
I=t57_audit/sheath.inp; S=t57_audit/sheath
bash queue.sh "t57_audit/dg_ke|$I|8|$F e:kappa_limit_alpha=0.2|bin/v25|$S|70"
sleep 20
bash queue.sh "t57_audit/dg_ki|$I|8|$F d+:kappa_limit_alpha=10|bin/v25|$S|70"
sleep 20
bash queue.sh "t57_audit/dg_eta|$I|8|$F braginskii_ion_viscosity:eta_limit_alpha=0.5|bin/v25|$S|70"
echo "$(date '+%F %T') diag1 finished" >> $QLOG
