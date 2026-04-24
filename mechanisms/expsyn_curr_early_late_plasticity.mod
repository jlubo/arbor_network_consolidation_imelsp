: Current-based synapse with exponential postsynatic potential; featuring
: early-phase plasticity (transient) based on the postsynaptic calcium amount, and
: late-phase plasticity (permanent/line attractor) with synaptic tagging and capture,
: where the synaptic tag is based on actin dynamics

NEURON {
	POINT_PROCESS expsyn_curr_early_late_plasticity
	RANGE c_w, tau_syn, k_decay, tau_PSD, V_tot_eff_0, k_growth, n_f_0, n_f_LTP, n_f_LTD, k_bind_0, k_unbind_0, k_bind_1, k_unbind_1
	RANGE Ca_pre, Ca_post, theta_p, theta_d, theta_nucl, R_mem, sigma_pl, h_init, c_0, c_late
	NONSPECIFIC_CURRENT I
	USEION pc_ READ pc_d : common pool of plasticity-related proteins
	USEION sps_ WRITE sps_d : signal triggering protein synthesis
}

PARAMETER {
	: RANGE parameters for calcium-dependent early phase
	tau_syn      = 5.0            : synaptic time constant (in ms)
	Ca_pre       = 1.0            : pre-synaptic calcium contribution
	Ca_post      = 0.2758         : post-synaptic calcium contribution
	theta_p      = 3.0            : calcium threshold for potentiation
	theta_d      = 1.2            : calcium threshold for depression and CaN activation
	theta_CaMKII = 5.0            : calcium threshold for CaMKII activation
	theta_nucl   = 0.840149       : nucleation threshold (in mV)
	R_mem        = 10.0           : membrane resistance (in MOhm)
	sigma_pl     = 2.90436        : standard deviation for plasticity fluctuations (in mV)

	: RANGE parameters for actin-dependent late phase
	V_tot_eff_0  = 1.0            : initial (effective) actin volume (in µm^3)
	tau_PSD      = 1.0            : time constant for changes in PSD size (in ms)
	k_decay      = 1.0            : decay constant for dynamic actin pool/tag (in ms^-1)
	k_growth     = 1.0            : growth rate of dynamic actin pool (in ms^-1)
	n_f_0        = 0.04           : average number of foci under basal conditions
	n_f_LTP      = 3.12           : average number of foci during LTP induction (tetanic stimulus)
	n_f_LTD      = 0              : average number of foci during LTD induction (low-frequency stimulus)
	k_bind_0     = 1.0            : crosslinker binding rate in default mode (in 1/ms)
	k_unbind_0   = 1.0            : crosslinker unbinding rate in default mode (in 1/ms)
	k_bind_1     = 1.0            : crosslinker binding rate during CaMKII activity (in 1/ms)
	k_unbind_1   = 1.0            : crosslinker unbinding rate during CaMKII activity (in 1/ms)
	c_0          = 0.725          : basal fraction of dynamic actin volume
	c_late       = 0.8            : constant determining the late-phase weight, given V_PSD

	: further RANGE parameters
	c_w          = 4.20075        : constant determining initial unscaled weight and weight dynamics (in mV)
	h_init       = 0              : parameter to set state variable h (in mV)
	area                          : CV area of effect (internal variable, in µm^2)

	: GLOBAL parameters
	tau_h       =  688400     (ms)    : early-phase time constant
	tau_z       =  3600000    (ms)    : late-phase time constant
	tau_Ca      =  48.8       (ms)    : calcium time constant
	tau_CaN      = 120000             : calcineurin time constant (in ms)
	tau_CaMKII   = 120000             : calmodulin-dependent kinase II time constant (in ms)
	gamma_p     =  1645.6             : potentiation rate
	gamma_d     =  313.1              : depression rate
	t_Ca_delay  =  18.8       (ms)    : delay of postsynaptic calcium increase after presynaptic spike
	f_int       =  0.1                : late-phase integration factor (in l/µmol)
	diam                              : CV diameter (internal variable, in µm)
	area                              : CV area of effect (internal variable in newer Arbor versions,  in µm^2)
}

STATE {
	psp          : instant value of postsynaptic potential (in mV)
	Ca           : calcium concentration
	CaN          : calcineurin activity
	CaMKII       : calmodulin kinase II activity
	h            : early-phase weight (in mV)
	V_d          : dynamic actin volume
	V_s          : static actin volume
	V_PSD        : size of postsynaptic density
}

ASSIGNED {
	V_tot           : total actin volume
	V_tot_eff       : total actin volume under baseline conditions
	z               : late-phase weight (equalsnormalized and scaled PSD volume)
	w               : total synaptic weight (in mV)
	h_abs_prev      : early-phase weight in the previous timestep (absolute value)
	pc              : common pool of plasticity-related proteins (in µmol/l or mmol/l or ...)
	spsV            : signal triggering protein synthesis (particle amount, in 1e-18 mol)
	k_bind          : crosslinker binding rate
	k_unbind        : crosslinker unbinding rate
	n_f             : average number of active actin nucleation foci
	V_PSD_0         : initial value of PSD volume
}

INITIAL {
	: For initialization of variables, constant values have to be used!
	LOCAL V_d_0 : initial value of dynamic actin volume
	LOCAL V_s_0 : initial value of static actin volume
	LOCAL z_0 : initial value of late-phase weight
	: TODO is k_eql replaced by c_0 altogether?
	:LOCAL k_eql
	:k_eql = k_unbind_0 / (k_unbind_0 + k_bind_0)
	:V_d_0 = k_eql * V_PSD_0 : initial value for dynamic actin pool
	:V_tot_eff_0 = V_PSD_0/2 * (1 + sqrt(1 + (4*(k_unbind_0+k_bind_0)*V_d_0*nu*n_f_0*tau_actin/(k_unbind_0*V_PSD_0*V_PSD_0))))
	:V_tot_eff_0 = nu*n_f_0*tau_actin + V_PSD_0
	:V_tot_eff_0 = V_PSD_0 + n_f_0*k_growth/k_decay * 1/(k_unbind_0/(k_bind_0 + k_unbind_0) - c_0)
	:V_d_0 = k_eql * V_tot_eff_0 : initial value for dynamic actin pool
	:V_s_0 = (1 - k_eql) * V_tot_eff_0 : initial value for static actin pool
	V_d_0 = c_0 * V_tot_eff_0 : initial value for dynamic actin volume
	V_s_0 = (1 - c_0) * V_tot_eff_0 : initial value for static actin volume
	V_PSD_0 = V_tot_eff_0 - n_f_0*k_growth/k_decay * 1/(k_unbind_0/(k_bind_0 + k_unbind_0) - c_0) : initial value for PSD volume
	z_0 = c_w
	
	: Initialize state variables
	psp  = 0
	Ca = 0
	CaN = 0
	CaMKII = 0
	h = h_init
	V_d = V_d_0
	V_s = V_s_0
	V_PSD = V_PSD_0

	: Initialize assigned variables; start with basal state (no plasticity dynamics)
	V_tot = V_d_0 + V_s_0
	V_tot_eff = V_tot_eff_0
	z = z_0
	w = h_init + z_0
	h_abs_prev = 0
	pc = 0
	spsV = 0
	n_f = n_f_0
	k_bind = k_bind_0 
	k_unbind = k_unbind_0
}

BREAKPOINT {
	SOLVE state METHOD stochastic
	LOCAL h_abs

	: Set postsynaptic current
	w = h + z
	I = -psp / R_mem

	: Update the signal triggering protein synthesis
	h_abs = fabs(h) : current early-phase weight (absolute value)
	sps_d = sps_d + (h_abs - h_abs_prev) * area / 1000 : note: not divided by volume, so that it represents the amount
	h_abs_prev = h_abs

	: Retrieve the protein concentration and the amount of the signal triggering protein synthesis
	pc = pc_d
	spsV = sps_d

	: Late phase
	V_tot = V_d + V_s
	:V_tot_eff = V_PSD/2 * (1 + sqrt(1 + (4*(k_unbind_0+k_bind_0)*V_d_0*nu*n_f_0*tau_actin/(k_unbind_0*V_PSD*V_PSD))))
	V_tot_eff = V_PSD + n_f_0*k_growth/k_decay * 1/(k_unbind_0/(k_bind_0 + k_unbind_0) - c_0)
	z = c_w + (V_PSD/V_PSD_0 - 1)*c_w*c_late : changes are scaled by `c_late`
}

WHITE_NOISE {
	zeta
}

DERIVATIVE state {
	LOCAL xi, ltp_switch, ltd_switch
	
	: Exponential decay of postsynaptic potential
	psp' = - psp / tau_syn

	: Relative early-phase weight and other helper variables
	ltp_switch = step_right(Ca - theta_p)
	ltd_switch = step_right(Ca - theta_d)
	xi = sqrt(tau_h * (ltp_switch + ltd_switch)) * sigma_pl * zeta
	
	: Early-phase dynamics
	h' = (- 0.1 * h + gamma_p * (10 - (h+c_w)) * ltp_switch - gamma_d * (h+c_w) * ltd_switch + xi) / tau_h

	: Late-phase dynamics - actin polymerization
	if (CaMKII > 0.5) { : CaMKII (crosslinker) is active
		: Increased number of foci
		n_f = n_f_LTP

		: Increased crosslinker activity
		k_bind = k_bind_1
		:k_unbind = k_unbind_1
	}
	else if (CaN > 0.5) { : CaN (activating cofilin) is active
		: Decreased number of foci
		n_f = n_f_LTD

		: Increased severing activity
		:k_bind = k_bind_1
		k_unbind = k_unbind_1
	}
	else {
		: Basal number of foci
		n_f = n_f_0

		: Basal crosslinker activity
		k_bind = k_bind_0
		k_unbind = k_unbind_0
	}

	: Late-phase dynamics - actin and PSD volume -- OLD
	:V_d' = nu*n_f + (V_PSD - V_d - V_s) / tau_actin * (V_d / V_d_0) + k_unbind * V_s - k_bind * V_d
	:V_s' = k_bind * V_d - k_unbind * V_s
	:V_PSD' = pc * f_int * (V_d + V_s - V_tot_eff) / tau_PSD

	: Late-phase dynamics - actin and PSD volume
	V_d' =  - k_bind * V_d + k_unbind * V_s + k_growth*n_f - k_decay * (V_d / (V_d + V_s) - c_0) * (V_d + V_s - V_PSD)
	V_s' = k_bind * V_d - k_unbind * V_s
	V_PSD' = pc * f_int * (V_d + V_s - V_tot_eff) / tau_PSD

	: Late-phase dynamics - activity of CaN and CaMKII
	CaMKII' = - CaMKII / tau_CaMKII
	CaN' = - CaN / tau_CaN
	if (Ca > theta_CaMKII) {
		: Activate CaMKII
		CaMKII = 1
	}
	else if (Ca > theta_d) {
		: Activate CaN
		CaN = 1
	}

	: Exponential decay of calcium concentration
	Ca' = - Ca / tau_Ca
}

NET_RECEIVE(weight) {
	if (weight >= 0) {
		: Start of postsynaptic potential
		psp = psp + w
	}
	else {
		: Increase of calcium amount by presynaptic spike
		Ca = Ca + Ca_pre
	}
}

POST_EVENT(time) {
	: Increase of calcium amount by postsynaptic spike
	Ca = Ca + Ca_post
}

