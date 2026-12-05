// shock relations header with a few solvers

// TODO remove shocktype bullshit, that's just inefficient as hell, just return shock angle and update conditions.
typedef enum {
	NORMAL = 0,
	STRONG = 1,
	WEAK = 2
} ShockType;

typedef struct {
	double theta;
	double beta;
	ShockType type;
} Shock;

void printShock(Shock *sho) {
	if (sho->type == NORMAL) {
		printf("\nNormal shock\ntheta: %.3f deg\nbeta: %.3f deg\n", sho->theta, sho->beta);
	} else if (sho->type == WEAK) {
		printf("\nWeak shock\ntheta: %.3f deg\nbeta: %3f deg\n", sho->theta, sho->beta);
	} else printf("\nChungus error\n");
}

// normal shock relations
double normalPr(Station *sta) {
	return (2.0 * sta->gam * (sta->M * sta->M) - (sta->gam - 1.0)) / (sta->gam + 1.0);
}

double normalTr(Station *sta) {
	return ((2.0 * sta->gam * (sta->M * sta->M) - (sta->gam - 1.0)) * ((sta->gam - 1.0) * (sta->M * sta->M) + 2.0)) / (((sta->gam + 1.0) * (sta->gam + 1.0)) * (sta->M * sta->M));
}

double normalRhor(Station *sta) {
	return ((sta->gam + 1.0) * (sta->M * sta->M)) / ((sta->gam - 1.0) * (sta->M * sta->M) + 2.0);
}

double normalMout(Station *sta) {
	return sqrt(((sta->gam - 1.0) * (sta->M * sta->M) + 2.0) / (2.0 * sta->gam * (sta->M * sta->M) - (sta->gam - 1.0)));
}

double normalPtr(Station *sta) {
	double nPtA = ((sta->gam + 1.0) * (sta->M * sta->M)) / ((sta->gam - 1.0) * (sta->M * sta->M) + 2.0);
	double nPtB = sta->gam / (sta->gam - 1.0);
	double nPtC = 1.0 / ((2.0 * sta->gam * (sta->M * sta->M) - (sta->gam - 1.0)) / (sta->gam + 1.0));
	double nPtD = 1.0 / (sta->gam - 1.0);
	return pow(nPtA, nPtB) * pow(nPtC, nPtD);
}

// oblique shock relations
double maxTheta(Station *sta) {
	double mTA = (sta->M * sta->M) - 1.0;
	return ((4.0 / (3.0 * SQRT_THREE * (sta->gam + 1.0))) * (pow(mTA, 1.5) / (sta->M * sta->M))) * RAD_DEG;
}

double MachAngle(Station *sta) {
	return asin(1.0 / sta->M) * RAD_DEG;
}

double obliqueTheta(Station *sta, double beta) {
	double tanBeta = tan(beta * DEG_RAD);
	double sinBeta = sin(beta * DEG_RAD);
	return atan(1.0 / (tanBeta * ((((sta->gam + 1.0) * (sta->M * sta->M)) / (2.0 * ((sta->M * sta->M) * (sinBeta * sinBeta) - 1.0))) - 1.0))) * RAD_DEG;
}

void obliqueMout(Station *sta, Shock *sho) {
	double sinBeta = sin(sho->beta * DEG_RAD);
	double sinBetaTheta = sin((sho->beta - sho->theta) * DEG_RAD);
	sta->M = sqrt(((sta->gam - 1.0) * (sta->M * sta->M) * (sinBeta * sinBeta) + 2.0) / (((2.0 * sta->gam * (sta->M * sta->M) * (sinBeta * sinBeta)) - (sta->gam - 1.0)) * (sinBetaTheta * sinBetaTheta)));
}

double obliquePr(Station *sta, Shock *sho) {
	double sinBeta = sin(sho->beta * DEG_RAD);
	return (2.0 * sta->gam * (sta->M * sta->M) * (sinBeta * sinBeta) - (sta->gam - 1.0)) / (sta->gam + 1.0);
}

double obliqueTr(Station *sta, Shock *sho) {
	double sinBeta = sin(sho->beta * DEG_RAD);
	return ((2.0 * sta->gam * (sta->M * sta->M) * (sinBeta * sinBeta) - (sta->gam - 1.0)) * ((sta->gam - 1.0) * (sta->M * sta->M) * (sinBeta * sinBeta) + 2.0)) / (((sta->gam + 1.0) * (sta->gam + 1.0)) * (sta->M * sta->M) * (sinBeta * sinBeta));
}

double obliqueRhor(Station *sta, Shock *sho) {
	double sinBeta = sin(sho->beta * DEG_RAD);
	return ((sta->gam + 1.0) * (sta->M * sta->M) * (sinBeta * sinBeta)) / ((sta->gam - 1.0) * (sta->M * sta->M) * (sinBeta * sinBeta) + 2.0);
}

double obliquePtr(Station *sta, Shock *sho) {
	double sinBeta = sin(sho->beta * DEG_RAD);
	double PtrA = ((sta->gam + 1.0) * (sta->M * sta->M) * (sinBeta * sinBeta)) / ((sta->gam - 1.0) * (sta->M * sta->M) * (sinBeta * sinBeta) + 2.0); // rho ratio
	double PtrB = sta->gam / (sta->gam - 1.0);
	double PtrC = 1.0 / ((2.0 * sta->gam * (sta->M * sta->M) * (sinBeta * sinBeta) - (sta->gam - 1.0)) / (sta->gam + 1.0));
	double PtrD = 1.0 / (sta->gam - 1.0);
	return pow(PtrA, PtrB) * pow(PtrC, PtrD);
}

// a better idea would be to use some sort of search algorithm, instead of this lazy linear search. but idc
static const double OBLIQUE_BETA_ITERS = 100.0 / OBLIQUE_BETA_STEP;

void obliqueBeta_linearSearch(Station *sta, Shock *sho) {
	int i;
	double candidateBeta = MachAngle(sta);
	double candidateTheta;
	for (i = 0; i < OBLIQUE_BETA_ITERS; i++) {
		candidateBeta += OBLIQUE_BETA_STEP;
		candidateTheta = obliqueTheta(sta, candidateBeta);
		if (fabs(candidateTheta - sho->theta) <= OBLIQUE_BETA_STEP) break;
		//else if ((candidateTheta - sho->theta) >= 0.0) break;
		//i don't think this is needed, since theta step is smaller than beta step
		else continue;
	}
	sho->beta = candidateBeta;
}

void obliqueBeta_cubicSolution(char *ptr) {
	*ptr = 1;
}

void obliqueBeta(Station *sta, Shock *sho) {
	obliqueBeta_linearSearch(sta, sho);
}

// solve shock - returns a shock, determines whether it's normal or oblique (strong shocks coded in for future developments), updatse conditions
void solveNormalShock(Station *sta, Shock *sho) {
	sta->P *= normalPr(sta);
	sta->T *= normalTr(sta);
	sta->rho *= normalRhor(sta);
	sta->Pt *= normalPtr(sta);
	// Tt remains constant
	sta->M = normalMout(sta);
	gam_T(sta);
	getCp(sta);
	sta->Tt = sta->T * Tt_T(sta);
	getSoS(sta);
	getVel(sta);
	sho->type = NORMAL;
	sho->theta = 0.0;
	sho->beta = 90.0;
}

void solveObliqueShock(Station *sta, Shock *sho) {
	obliqueBeta(sta, sho);
	sta->P *= obliquePr(sta, sho);
	sta->T *= obliqueTr(sta, sho);
	sta->rho *= obliqueRhor(sta, sho);
	sta->Pt *= obliquePtr(sta, sho);
	// Tt constant
	obliqueMout(sta, sho);
	gam_T(sta);
	getCp(sta);
	sta->Tt = sta->T * Tt_T(sta);
	getSoS(sta);
	getVel(sta);
	sho->type = WEAK;
}

Shock solveShock(Station *sta, double theta) {
	Shock sho;
	sho.theta = theta;
	double maxDeflection = maxTheta(sta);
	if (sho.theta < maxDeflection) {
		if (sta->M > 1.05) solveObliqueShock(sta, &sho);
		else solveNormalShock(sta, &sho);
	} else solveNormalShock(sta, &sho);
	getA_fromMdot(sta);
	return sho;
}

// Prandtl-Meyer expansion fans
double PrandtlMeyerAngle(Station *sta) {
	return (sqrt((sta->gam + 1.0) / (sta->gam - 1.0)) * atan(sqrt(((sta->gam - 1.0) / (sta->gam + 1.0)) * ((sta->M * sta->M) - 1.0))) - atan(sqrt((sta->M * sta->M) - 1.0))) * RAD_DEG;
}

double maxPMangle(Station *sta) {
	return (HALF_PI * (sqrt((sta->gam + 1.0) / (sta->gam)) - 1.0)) * RAD_DEG;
}

static const double PM_MACH_ITERS = 40.0 / PM_MACH_STEP;
static const double PM_ANGLE_STEP = 10.0 * PM_MACH_STEP;

void PrandtlMeyerMout(Station *sta, double theta) {
	int i;
	double PMin = PrandtlMeyerAngle(sta);
	double candidatePM;
	for (i = 0; i < PM_MACH_ITERS; i++) {
		candidatePM = PrandtlMeyerAngle(sta);
		if (fabs((candidatePM - PMin) - theta) <= PM_ANGLE_STEP) break;
		else sta->M += PM_MACH_STEP;
	}
}

void solveExpansionFan(Station *sta, double theta) {
	PrandtlMeyerMout(sta, theta);
	sta->P = sta->Pt * P_Pt(sta);
	sta->T = sta->Tt * T_Tt(sta);
	rhoIdeal(sta);
	gam_T(sta);
	getCp(sta);
	getSoS(sta);
	getVel(sta);
	getA_fromMdot(sta);
}
