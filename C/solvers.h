// solvers for shocks, jet engine elements, combustors, etc
Station getAmbientStation(double altitude, double Mach, double Area) {
	Station amb;
	resetStation(&amb);
	getISA_PTrho(&amb, altitude);
	amb.M = Mach;
	amb.gam = GAMI_AIR;
	amb.Pt = amb.P * Pt_P(&amb);
	amb.Tt = amb.T * Tt_T(&amb);
	amb.mol = MOL_AIR;
	amb.massFracs[OTHER_GASES] = MASS_OTHER_AIR;
	amb.massFracs[OXYGEN] = MASS_O2_AIR;
	amb.Rs = RS_AIR;
	getCp(&amb);
	getSoS(&amb);
	getVel(&amb);
	amb.A = Area;
	getMdot_fromA(&amb);
	return amb;
}

Station bypassAirflow(Station *sta, double bypassRatio) {
	Station byp;
	byp = *sta;
	sta->mdot /= bypassRatio + 1.0;
	byp.mdot -= sta->mdot;
	getA_fromMdot(sta);
	getA_fromMdot(&byp);
	return byp;
}

#define R_COEFF_MIX 24.94338
void mixAirflows(Station *sta, Station *byp) {
	double uB = sqrt((R_COEFF_MIX * sta->T) / sta->mol);
	double uC = sqrt((R_COEFF_MIX * byp->T) / byp->mol);
	double uOut = sqrt((((sta->mdot / sta->mol) * uB * uB) + ((byp->mdot / byp->mol) * uC * uC)) / ((sta->mdot / sta->mol) + (byp->mdot / byp->mol)));
	double Kout = (0.5 * sta->mdot * sta->V * sta->V) + (0.5 * byp->mdot * byp->V * byp->V);
	sta->mdot += byp->mdot;
	sta->V = sqrt((2.0 * Kout) / sta->mdot);
	sta->A += byp->A;
	sta->rho = sta->mdot / (sta->A * sta->V);
	sta->massFracs[OTHER_GASES] += byp->massFracs[OTHER_GASES];
	sta->massFracs[OXYGEN] += byp->massFracs[OXYGEN];
	sta->massFracs[WATER_VAPOUR] += byp->massFracs[WATER_VAPOUR];
	getMol(sta);
	sta->T = (uOut * uOut * sta->mol) / R_COEFF_MIX;
	getRs(sta);
	Pideal(sta);
	gam_T(sta);
	getCp(sta);
	getSoS(sta);
	getMach(sta);
	sta->Pt = sta->P * Pt_P(sta);
	sta->Tt = sta->T * Tt_T(sta);
	resetStation(byp);
}
#undef R_COEFF_MIX

typedef struct {
	double compEff;
	double CPR;
	double Power;
	double turbEff;
	double TPR;
} Compressor_Turbine;

void basicCompressor(Station *sta, Compressor_Turbine *com) {
	double compA = (sta->gam - 1.0) / sta->gam;
	com->Power = ((sta->Cp / com->compEff) * (pow(com->CPR, compA) - 1.0)) * sta->mdot;
	sta->Pt *= com->CPR;
	sta->Tt *= pow(com->CPR, compA);
	gam_T(sta);
	getCp(sta);
	sta->T = sta->Tt * T_Tt(sta);
	sta->P = sta->Pt * P_Pt(sta);
	rhoIdeal(sta);
	getSoS(sta);
	getVel(sta);
	getA_fromMdot(sta);
}

void basicTurbine(Station *sta, Compressor_Turbine *tur) {
	double turbA = (((tur->Power / sta->mdot) / (sta->Cp / tur->turbEff)));
	double turbB = (1.0 / ((sta->gam - 1.0) / sta->gam));
	tur->TPR = 1.0 / (pow(turbA, turbB) + 1.0);
	sta->Pt *= tur->TPR;
	turbB = (sta->gam - 1.0) / sta->gam;
	sta->Tt *= pow(tur->TPR, turbB);
	gam_T(sta);
	getCp(sta);
	sta->T = sta->Tt * T_Tt(sta);
	sta->P = sta->Pt * P_Pt(sta);
	rhoIdeal(sta);
	getSoS(sta);
	getVel(sta);
	getA_fromMdot(sta);
}

void printCompTurb(Compressor_Turbine *ct) {
	printf("\nCompressor efficiency: %.4f\nTurbine efficiency: %.4f\nCPR: %.2f\nTPR: %.6f\nPower: %.1f Watts", ct->compEff, ct->turbEff, ct->CPR, ct->TPR, ct->Power);
}

void subsonicDiffuser_M(Station *sta, double Mout) {
}

void subsonicDiffuser_A(Station *sta, double Aout) {
}

void subsonicConverger_M(Station *sta, double Mout) {
}

void subsonicConverger_A(Station *sta, double Aout) {
}
