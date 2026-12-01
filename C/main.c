#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

// define the precision of the program
#define OBLIQUE_BETA_STEP 0.001
#define PM_MACH_STEP 0.0001

// import all the subsections of the program in order
#include "constants.h"
#include "gasdynamics.h"
#include "isa.h"
#include "shockrelations.h"
#include "combustion.h"

// probably good to define all major functions here instead of in headers
// less confusion
Station getAmbient(double altitude, double Mach) {
	Station amb;
	resetStation(&amb);
	getISA_PTrho(&amb, &altitude);
	amb.M = Mach;
	amb.gam = GAMI_AIR;
	amb.Pt = amb.P * Pt_P(&amb);
	amb.Tt = amb.T * Tt_T(&amb);
	amb.mol = MOL_AIR;
	amb.Rs = RS_AIR;
	getCp(&amb);
	getSoS(&amb);
	getVel(&amb);
	return amb;
}

void testFormulaegg() {
	Station sta = getAmbient(1000.0, 5.0);
	

	printStation(&sta);
	double Thort = 6.0;
	PrandtlMeyerMout(&sta, &Thort);
	printStation(&sta);
}

int main() {
	clock_t start = clock();

	testFormulaegg();
	
	double elapsed = ((double)(clock() - start) * 1000.0) / CLOCKS_PER_SEC;
	printf("\n\nProgram finished in %f ms", elapsed);
	return 0;
}
