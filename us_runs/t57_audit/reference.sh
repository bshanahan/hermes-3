# The runs the figures of the audit show (sourced by analyse.sh). 14 Dec 02:25: the corrected cases WITH the
# three flux limits are steady in both field directions and are the reference; the turbulence-coefficient runs
# with the limits replace those without as soon as they exist.
CF=$D/lim_fwd; CR=$D/lim_rev
ok $D/turb_fwd_lim && TF=$D/turb_fwd_lim
ok $D/turb_rev_lim && TR=$D/turb_rev_lim
# 14 Dec 03:35: with the viscous flux through the target faces (as structured Hermes-3 has it; bin/v29,
# braginskii_ion_viscosity:wall_flux=true) once those runs exist
ok $D/limw_fwd && CF=$D/limw_fwd
ok $D/limw_rev && CR=$D/limw_rev
ok $D/turbw_fwd && TF=$D/turbw_fwd
ok $D/turbw_rev && TR=$D/turbw_rev
