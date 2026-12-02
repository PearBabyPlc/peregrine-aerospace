// solvers for shocks, jet engine elements, combustors, etc
Station getAmbientStation(double altitude, double Mach) {
	Station amb;
	resetStation(&amb);
	getISA_PTrho(&amb, &altitude);
	amb.M = Mach;
	amb.gam = GAMI_AIR;
	amb.Pt = amb.P * Pt_P(&amb);
	amb.Tt = amb.T * Tt_T(&amb);
	amb.mol = MOL_AIR;
	amb.massOther = MASS_OTHER_AIR;
	amb.massO2 = MASS_O2_AIR;
	amb.Rs = RS_AIR;
	getCp(&amb);
	getSoS(&amb);
	getVel(&amb);
	return amb;
}

typedef struct {
	double eff;
	double CPR;
	double Power;
} Compressor;

typedef struct {
	double eff;
	double TPR;
	double Power;
} Turbine;

void subsonicDiffuser_M(Station *sta, double *Mout) {
}

void subsonicDiffuser_A(Station *sta, double *Aout) {
}

void subsonicConverger_M(Station *sta, double *Mout) {
}

void subsonicConverger_A(Station *sta, double *Aout) {
}
