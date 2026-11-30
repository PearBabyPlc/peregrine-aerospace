// international standard atmosphere
double geopotentialHeight(double *geom) {
	return (R_EARTH * (*geom)) / (R_EARTH + (*geom));
}

static const double ISA_Tref[] = {
	288.15,
	216.65,
	216.65,
	228.65,
	270.65,
	270.65,
	214.65,
	186.95,
	186.95
};

static const double ISA_Pref[] = {
	101325.0,
	22632.6352091,
	5475.15769257,
	868.088257003,
	110.919037481,
	66.9471267903,
	3.95709671594,
	0.373462257454,
	0.145778536657
};

static const double ISA_lapse[] = {
	-0.0065,
	0.0,
	0.001,
	0.0028,
	0.0,
	-0.0028,
	-0.002,
	0.0,
	0.004
};

static const double ISA_Href[] = {
	0.0,
	11000.0,
	20000.0,
	32000.0,
	47000.0,
	51000.0,
	71000.0,
	84852.0,
	90000.0
};

int getISAlayer(double *geop) {
	int i;
	for (i = 1; i < 9; i++) {
		if (*geop < ISA_Href[i]) {
			i -= 1;
			break;
		} else if (*geop >= 90000.0) {
			i = 8;
			break;
		} else continue;
	}
	return i;
}

void getISA_PTrho(Station *sta, double altitude) {
	double geop = geopotentialHeight(&altitude);
	int layer = getISAlayer(&geop);
	if (ISA_lapse[layer] != 0.0) {
		sta->T = ISA_Tref[layer] + (ISA_lapse[layer] * (geop - ISA_Href[layer]));
		double aP = ISA_Tref[layer] / sta->T;
		double bP = G_MOL / (R_UNIV * ISA_lapse[layer]);
		sta->P = ISA_Pref[layer] * pow(aP, bP);
	} else {
		sta->T = ISA_Tref[layer];
		sta->P = ISA_Pref[layer] * exp((-G_MOL * (geop - ISA_Href[layer])) / (R_UNIV * ISA_Tref[layer]));
	}
	sta->rho = sta->P / (sta->T * RS_AIR);
}
