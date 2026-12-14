#!/bin/bash
# 14 Dec 01:16: corrected forward case with Carli's three flux limits, limit applied on faces (bin/v27)
cd /home/shanahan/hermes-3-unstructured/us_runs
echo $$ > t57_audit/chainD.pid
export QLOG=t57_audit/queue.log
D=t57_audit
C="electron_share=0.5 neutral_limiter=1.5 nout=20 timestep=478940 drifts:second_order_exb=true"
F="n_core=9.42e18 field=1 $C d+:neutral_pump=false"
KL="e:kappa_limit_alpha=0.2 d+:kappa_limit_alpha=10"
EL="braginskii_ion_viscosity:eta_limit_alpha=0.5"
bash queue.sh "$D/lim_fwd|$D/sheath.inp|8|$F $KL $EL|bin/v27|$D/sheath|1800"
echo "$(date '+%F %T') chainD finished" >> $QLOG
