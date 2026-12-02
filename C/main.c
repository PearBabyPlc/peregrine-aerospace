#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

// define the precision of the program
#define OBLIQUE_BETA_STEP 0.001
#define PM_MACH_STEP 0.0001
#define FORCE_NORMAL_MACH 1.05

// import all the subsections of the program in order
#include "constants.h"
#include "gasdynamics.h"
#include "isa.h"
#include "shockrelations.h"
#include "solvers.h"

void testFormulaegg() {
	Station sta = getAmbientStation(16000.0, 5.0);	
	printStation(&sta);
	double Thort = 10.0;
	Shock cock = solveShock(&sta, &Thort);
	printShock(&cock);
	printStation(&sta);
}

int main() {
	clock_t start = clock();

	testFormulaegg();
	
	double elapsed = ((double)(clock() - start) * 1000.0) / CLOCKS_PER_SEC;
	printf("\n\nProgram finished in %f ms", elapsed);
	return 0;
}
