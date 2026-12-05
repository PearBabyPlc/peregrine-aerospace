// this build isn't terribly well optimised. end goal: inlet+

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

// define the precision of the program
#define OBLIQUE_BETA_STEP 0.001
#define PM_MACH_STEP 0.0001
#define FORCE_NORMAL_MACH 1.05
#define SOLVER_MACH_STEP 0.001 // 0.0001 normally
#define EJECTOR_BACKP_MARGIN 0.45 // Summerfield criterion is zero point four

// NOTE TO SELF: PASS BY VALUE IF A FUNCTION'S INPUT PARAM IS A double OR SMALLER

// import all the subsections of the program in order
#include "constants.h"
#include "gasdynamics.h"
#include "isa.h"
#include "shockrelations.h"
#include "solvers.h"

void testFormulaegg() {
	Station sta = getAmbientStation(500.0, 0.8, 10.0);
	Compressor_Turbine curbo;
	curbo.compEff = 0.75;
	curbo.turbEff = 0.8;
	curbo.CPR = 32.0;
	printStation(&sta);
	basicCompressor(&sta, &curbo);
	printStation(&sta);
	basicTurbine(&sta, &curbo);
	printStation(&sta);
	printCompTurb(&curbo);
}

// set up your model's design in here i.e. supersonic inlet, diffuser, LP compressor, bypass split, HP compressor, combustor, HP turbine, LP turbine, bypass mixer, afterburner, throat and ejector
// you need to specify altitude and Mach, all geometry is already set below

static const double inletArea = 20.0;
static const double inletAngle = 10.0;
static const double diffuserArea = 12.0;
static const double LP_compR = 4.0;
static const double LP_compEff = 0.80;
static const double bypassRatio = 1.0;
static const double HP_compR = 6.0;
static const double HP_compEff = 0.75;
static const double maxTempMCC = 1800.0;
static const double HP_turbEff = 0.80;
static const double LP_turbEff = 0.85;
static const double maxTempAB = 3000.0;
static const double outletArea = 20.0;

void runModel(double altitude, double Mach) {
	// CURRENT IMPLEMENTATION
	// retrieve ambient conditions
	Station sta = getAmbientStation(altitude, Mach, inletArea);

	// todo: supersonic inlet
	
	
}

int main() {
	clock_t start = clock();

	// run model here
	double altitude = 20000.0;
	double Mach = 3.0;
	Station sta = getAmbientStation(altitude, Mach, inletArea);
	double Pamb = sta.P;
	double mdotIn = sta.mdot;
	double Vin = sta.V;
	printf("\nAmbient");
	printStation(&sta);

	supersonicInlet(&sta, inletAngle);
	printf("\nNormal shock");
	printStation(&sta);

	diffuser_A(&sta, diffuserArea);
	printf("\nPost-diffuser");
	printStation(&sta);

	Compressor_Turbine LPct = {LP_compEff, LP_compR, 0.0, LP_turbEff, 0.0};
	basicCompressor(&sta, &LPct);
	printf("\nLow pressure compressor");
	printStation(&sta);

	Station byp = bypassAirflow(&sta, bypassRatio);
	printf("\nCore A=%.3f mdot=%.1f V=%.1f\nBypass A=%.3f mdot=%.1f V=%.1f\n", sta.A, sta.mdot, sta.V, byp.A, byp.mdot, byp.V);

	Compressor_Turbine HPct = {HP_compEff, HP_compR, 0.0, HP_turbEff, 0.0};
	basicCompressor(&sta, &HPct);
	printf("\nHigh pressure compressor");
	printStation(&sta);

	double MCCfuelBurn = basicCombustor(&sta, maxTempMCC);
	printf("\nMain combustor, fuel burn = %.3f kg LH2 per second", MCCfuelBurn);
	printStation(&sta);

	basicTurbine(&sta, &HPct);
	printf("\nHigh pressure turbine, power = %.1f, TPR = %.6f", HPct.Power, HPct.TPR);
	printStation(&sta);

	basicTurbine(&sta, &LPct);
	printf("\nLow pressure turbine, power, %.1f, TPR = %.6f", LPct.Power, LPct.TPR);
	printStation(&sta);

	mixAirflows(&sta, &byp);
	printf("\nBypass mixed in");
	printStation(&sta);

	double ABfuelBurn = basicCombustor(&sta, maxTempAB);
	printf("\nAfterburner, fuel burn = %.3f kg LH2 per second", ABfuelBurn);
	printStation(&sta);

	convergentThroat(&sta);
	printf("\nEjector throat");
	printStation(&sta);

	ejector_AP(&sta, outletArea, Pamb);
	printf("\nEjector outlet");
	printStation(&sta);
	
	double Thrust = (sta.mdot * sta.V) - (mdotIn * Vin) + ((sta.P - Pamb) * sta.A);
	double totalFuelBurn = MCCfuelBurn + ABfuelBurn;
	double Isp = Thrust / totalFuelBurn;
	double IspSeppo = Isp / G_EARTH;
	double FkN = Thrust * 0.001;
	printf("\nThrust: %.3f kN\nVex: %.1f m/s\nIsp: %.1f seconds\nTotal fuel burn: %.3f kg/sec\n(MCC: %.3fkg/s)\n(AB: %.3fkg/s)", FkN, Isp, IspSeppo, totalFuelBurn, MCCfuelBurn, ABfuelBurn);
	
	double elapsed = ((double)(clock() - start) * 1000.0) / CLOCKS_PER_SEC;
	printf("\n\nProgram finished in %f ms", elapsed);
	return 0;
}
