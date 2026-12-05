// physics+maths constants
#define R_EARTH 6356766.0
#define G_EARTH 9.80665
#define SQRT_THREE 1.73205080757
static const double RAD_DEG = 180.0 / M_PI;
static const double DEG_RAD = M_PI / 180.0;
static const double HALF_PI = M_PI * 0.5;

// chemistry constants
#define MOL_O2 31.998
#define MOL_H2 2.016
#define MOL_H2O 18.015
#define MOL_AIR 28.9644
#define LHV_H2 119600000.0
#define MIN_O2_COMBUSTION 0.05
static const double STOICH_O2_H2 = MOL_O2 / (2.0 * MOL_H2);
static const double STOICH_H2O_H2 = MOL_H2O / MOL_H2;

// gas dynamics constants
#define R_UNIV 8314.46
#define GAMI_AIR 1.4
#define MASS_O2_AIR 0.2314
#define R_COEFF_MIX 24.94338 // this is just R_UNIV divided by a thousand then times three
static const double THETA = 3055.0 + (5.0 / 9.0);
static const double RS_AIR = R_UNIV / MOL_AIR;
static const double G_MOL = G_EARTH * MOL_AIR;
static const double MASS_OTHER_AIR = 1.0 - MASS_O2_AIR;
static const double MOL_OTHER = (MOL_AIR - (MASS_O2_AIR * MOL_O2)) / MASS_OTHER_AIR;

// these might be updated in future (loops and stuff) for additional gases
typedef enum {
	OTHER_GASES = 0,
	OXYGEN = 1,
	WATER_VAPOUR = 2
} MassFracs;

static const double MolarMasses[] = {
	MOL_OTHER,
	MOL_O2,
	MOL_H2O
};
