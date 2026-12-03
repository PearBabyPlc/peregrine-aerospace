// gas dynamics header
typedef struct {
	double massFracs[3];
	double M;
	double P;
	double T;
	double rho;
	double gam;
	double Pt;
	double Tt;
	double mol;
	double Rs;
	double Cp;
	double SoS;
	double V;
	double mdot;
	double A;
} Station;

void resetStation(Station *sta) {
	sta->massFracs[OTHER_GASES] = 0.0;
	sta->massFracs[OXYGEN] = 0.0;
	sta->massFracs[WATER_VAPOUR] = 0.0;
	sta->M = 0.0;
	sta->P = 0.0;
	sta->T = 0.0;
	sta->rho = 0.0;
	sta->gam = 0.0;
	sta->Pt = 0.0;
	sta->Tt = 0.0;
	sta->mol = 0.0;
	sta->Rs = 0.0;
	sta->Cp = 0.0;
	sta->SoS = 0.0;
	sta->V = 0.0;
	sta->mdot = 0.0;
	sta->A = 0.0;
}

Station newStation() {
	Station new;
	resetStation(&new);
	return new;
}

void printStation(Station *sta) {
	printf("\nMach %.3f\nP: %.1f Pa\nT: %.1f K\nrho: %.6f kg/m3\ngam: %.3f\nPt: %.1f Pa\nTt: %.1f K\n%.6f other gases, %.6f O2, %.6f H2O\nmol: %.4f\nRs: %.1f\nCp: %.1f J/kg-K\nSoS: %.1f m/s\nV: %.1f m/s\nmdot: %.3f kg/s\nA: %.3f m2\n", sta->M, sta->P, sta->T, sta->rho, sta->gam, sta->Pt, sta->Tt, sta->massFracs[OTHER_GASES], sta->massFracs[OXYGEN], sta->massFracs[WATER_VAPOUR], sta->mol, sta->Rs, sta->Cp, sta->SoS, sta->V, sta->mdot, sta->A);
}

// isentropic relations
double Tt_T(Station *sta) {
	return 1.0 + ((sta->gam - 1.0) * 0.5) * (sta->M * sta->M);
}

double Pt_P(Station *sta) {
	double PtA = 1.0 + ((sta->gam - 1.0) * 0.5) * (sta->M * sta->M);
	double PtB = sta->gam / (sta->gam - 1.0);
	return pow(PtA, PtB);
}

double T_Tt(Station *sta) {
	return 1.0 / (1.0 + ((sta->gam - 1.0) * 0.5) + (sta->M * sta->M));
}

double P_Pt(Station *sta) {
	double PtA = 1.0 + ((sta->gam - 1.0) * 0.5) * (sta->M * sta->M);
	double PtB = sta->gam / (sta->gam - 1.0);
	return 1.0 / pow(PtA, PtB);
}

double q_rhoV(Station *sta) {
	return 0.5 * sta->rho * sta->V * sta->V;
}

// doing this prevents doubles being introduced into the scope of functions that don't need them
void getTt_fromT(Station *sta) {
	sta->Tt = sta->T * Tt_T(sta);
}

void getPt_fromP(Station *sta) {
	sta->Pt = sta->P * Pt_P(sta);
}

void getT_fromTt(Station *sta) {
	sta->T = sta->Tt * T_Tt(sta);
}

void getP_fromPt(Station *sta) {
	sta->P = sta->Pt * P_Pt(sta);
}

void getSoS(Station *sta) {
	sta->SoS = sqrt(sta->gam * sta->Rs * sta->T);
}

void getMach(Station *sta) {
	sta->M = sta->V / sta->SoS;
}

void getVel(Station *sta) {
	sta->V = sta->M * sta->SoS;
}

// molar comp and heat capacity (gam = 1.4 roughly)
void getMol(Station *sta) {
	double massTotal = sta->massFracs[OTHER_GASES] + sta->massFracs[OXYGEN] + sta->massFracs[WATER_VAPOUR];
	sta->mol = ((sta->massFracs[OTHER_GASES] * MOL_OTHER) + (sta->massFracs[OXYGEN] * MOL_O2) + (sta->massFracs[WATER_VAPOUR] * MOL_H2O)) / massTotal;
	sta->massFracs[OTHER_GASES] /= massTotal;
	sta->massFracs[OXYGEN] /= massTotal;
	sta->massFracs[WATER_VAPOUR] /= massTotal;
}

void getRs(Station *sta) {
	sta->Rs = R_UNIV / sta->mol;
}

void gam_T(Station *sta) {
	double TT = THETA / sta->T;
	double eTT = exp(TT);
	sta->gam = 1.0 + ((GAMI_AIR - 1.0) / (1.0 + (GAMI_AIR) * (TT * TT * (eTT / ((eTT - 1.0) * (eTT - 1.0))))));
}

void getCp(Station *sta) {
	sta->Cp = (sta->Rs / (sta->gam - 1.0)) + sta->Rs;
}

// ideal gas law and mdot-area stuff
void rhoIdeal(Station *sta) {
	sta->rho = sta->P / (sta->Rs * sta->T);
}

void Pideal(Station *sta) {
	sta->P = sta->rho * sta->Rs * sta->T;
}

void Tideal(Station *sta) {
	sta->T = sta->P / (sta->rho * sta->Rs);
}

void getMdot_fromA(Station *sta) {
	sta->mdot = sta->A * sta->V * sta->rho;
}

void getA_fromMdot(Station *sta) {
	sta->A = sta->mdot / (sta->V * sta->rho);
}

// some basic Rayleigh heating
double Tt_Ttstar(Station *sta) {
	return ((2.0 * (sta->gam +1.0) * (sta->M * sta->M)) / ((1.0 + sta->gam * (sta->M * sta->M)) * (1.0 + sta->gam * (sta->M * sta->M)))) * (1.0 + ((sta->gam - 1.0) * 0.5) * (sta->M * sta->M));
}

double Pt_Ptstar(Station *sta) {
	double PtsB = (2.0 / (sta->gam + 1.0)) * (1.0 + ((sta->gam - 1.0) * 0.5) * (sta->M * sta->M));
	double PtsC = sta->gam / (sta->gam - 1.0);
	return ((sta->gam + 1.0) / (1.0 + sta->gam * (sta->M * sta->M))) * pow(PtsB, PtsC);
}
