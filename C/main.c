#include <stdio.h>
#include <math.h>
#include <time.h>

// import all the subsections of the program in order
#include "constants.h"
#include "gasdynamics.h"
#include "isa.h"
#include "shockrelations.h"
#include "combustion.h"

void testFormulaegg() {
	Station sta = newStation();
	getISA_PTrho(&sta, 0.0);
	printStation(&sta);
}

int main() {
	clock_t start = clock();

	testFormulaegg();
	
	double elapsed = ((double)(clock() - start) * 1000.0) / CLOCKS_PER_SEC;
	printf("\n\nProgram finished in %f ms", elapsed);
	return 0;
}
