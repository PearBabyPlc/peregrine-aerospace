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
	sta->T = sta->Tt * T_Tt(sta);
	sta->P = sta->Pt * P_Pt(sta);
	rhoIdeal(sta);
	gam_T(sta);
	getCp(sta);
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
	sta->T = sta->Tt * T_Tt(sta);
	sta->P = sta->Pt * P_Pt(sta);
	rhoIdeal(sta);
	gam_T(sta);
	getCp(sta);
	getSoS(sta);
	getVel(sta);
	getA_fromMdot(sta);
}

void printCompTurb(Compressor_Turbine *ct) {
	printf("\nCompressor efficiency: %.4f\nTurbine efficiency: %.4f\nCPR: %.2f\nTPR: %.6f\nPower: %.1f Watts", ct->compEff, ct->turbEff, ct->CPR, ct->TPR, ct->Power);
}

// diffusers and convergers, subsonic
void diffuser_A(Station *sta, double Aout) {
	while (sta->A <= Aout) {
		sta->M -= SOLVER_MACH_STEP;

		sta->P = sta->Pt * P_Pt(sta);
		sta->T = sta->Tt * T_Tt(sta);
		gam_T(sta);
		getCp(sta);
		rhoIdeal(sta);
		sta->Pt = sta->P * Pt_P(sta);
		sta->Tt = sta->T * Tt_T(sta);
		getSoS(sta);
		sta->V = sta->SoS * sta->M;
		sta->A = sta->mdot / (sta->V * sta->rho);
		
		if (sta->A >= Aout) break;
		else continue;
	}
}

void converger_A(Station *sta, double Aout) {
	while (sta->A >= Aout) {
		sta->M += SOLVER_MACH_STEP;
		
		sta->P = sta->Pt * P_Pt(sta);
		sta->T = sta->Tt * T_Tt(sta);
		gam_T(sta);
		getCp(sta);
		rhoIdeal(sta);
		sta->Pt = sta->P * Pt_P(sta);
		sta->Tt = sta->T * Tt_T(sta);
		getSoS(sta);
		sta->V = sta->SoS * sta->M;
		sta->A = sta->mdot / (sta->V * sta->rho);

		if (sta->A <= Aout) break;
		else continue;
	}
}

void convergentThroat(Station *sta) {
	while (sta->M <= 1.0) {
		sta->M += SOLVER_MACH_STEP;

		sta->P = sta->Pt * P_Pt(sta);
		sta->T = sta->Tt * T_Tt(sta);
		gam_T(sta);
		getCp(sta);
		rhoIdeal(sta);
		sta->Pt = sta->P * Pt_P(sta);
		sta->Tt = sta->T * Tt_T(sta);
		getSoS(sta);
		sta->V = sta->SoS * sta->M;
		sta->A = sta->mdot / (sta->V * sta->rho);

		if (sta->M >= 1.0) break;
		else continue;
	}
}

// supersonic ejector
void ejector_AP(Station *sta, double Aout, double Pamb) {
	while (sta->A <= Aout) {
		sta->M += SOLVER_MACH_STEP;
		sta->T = sta->Tt * T_Tt(sta);
		sta->P = sta->Pt * P_Pt(sta);
		rhoIdeal(sta);
		sta->Pt = sta->P * Pt_P(sta);
		sta->Tt = sta->T * Tt_T(sta);
		getSoS(sta);
		sta->V = sta->SoS * sta->M;
		sta->A = sta->mdot / (sta->V * sta->rho);
		gam_T(sta);
		getCp(sta);
		if (sta->A >= Aout) break;
		else if (sta->P < (EJECTOR_BACKP_MARGIN * Pamb)) break;
		else continue;
	}
}

// supersonic inlet, prints shock info but does not save it
void supersonicInlet(Station *sta, double inletAngle) {
	Shock sho;
	printf("\nInlet ramp\n");
	while (sho.type != NORMAL) {
		sho = solveShock(sta, inletAngle);
		printf("beta=%.3fdeg, theta=%.1fdeg\n", sho.beta, sho.theta);
		if (sho.beta == 90.0) break;
		else continue;
	}
}

// combustor
double basicCombustor(Station *sta, double maxTemp) {
	double fuelBurn = 0.0;
	double stepFuelBurn = 0.0;
	double prevTt = 0.0;
	double Ttstar = 0.0;
	double Ptstar = 0.0;
	while (sta->massFracs[OXYGEN] >= MIN_O2_COMBUSTION) {
		prevTt = sta->Tt;
		Ttstar = prevTt / Tt_Ttstar(sta);
		Ptstar = sta->Pt / Pt_Ptstar(sta);
		sta->M += SOLVER_MACH_STEP;
		sta->Tt = Ttstar * Tt_Ttstar(sta);
		sta->Pt = Ptstar * Pt_Ptstar(sta);

		stepFuelBurn = ((sta->Tt - prevTt) * sta->mdot * sta->Cp) / LHV_H2;
		fuelBurn += stepFuelBurn;
		sta->massFracs[OTHER_GASES] *= sta->mdot;
		sta->massFracs[OXYGEN] *= sta->mdot;
		sta->massFracs[WATER_VAPOUR] *= sta->mdot;
		sta->massFracs[OXYGEN] -= stepFuelBurn * STOICH_O2_H2;
		sta->massFracs[WATER_VAPOUR] += stepFuelBurn * STOICH_H2O_H2;
		sta->mdot += stepFuelBurn;
		getMol(sta);
		sta->Rs = R_UNIV / sta->mol;

		sta->T = sta->Tt * T_Tt(sta);
		gam_T(sta);
		getCp(sta);
		sta->P = sta->Pt * P_Pt(sta);
		rhoIdeal(sta);
		sta->Pt = sta->P * Pt_P(sta);
		sta->Tt = sta->T * Tt_T(sta);
		getSoS(sta);
		sta->V = sta->SoS * sta->M;
		sta->A = sta->mdot / (sta->V * sta->rho);

		if (sta->T >= maxTemp) break;
		else continue;
	}
	return fuelBurn;
}
