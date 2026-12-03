#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

// define the precision of the program
#define OBLIQUE_BETA_STEP 0.001
#define PM_MACH_STEP 0.0001
#define FORCE_NORMAL_MACH 1.05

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

int main() {
	clock_t start = clock();

	testFormulaegg();
	
	double elapsed = ((double)(clock() - start) * 1000.0) / CLOCKS_PER_SEC;
	printf("\n\nProgram finished in %f ms", elapsed);
	return 0;
}
