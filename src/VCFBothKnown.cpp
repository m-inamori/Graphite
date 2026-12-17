#include <cmath>
#include "../include/VCFBothKnown.h"
#include "../include/common.h"

using namespace std;

VCFBothKnown::~VCFBothKnown() {
	Common::delete_all(records);
}

void VCFBothKnown::impute() {
	mat_imputer.impute();
	pat_imputer.impute();
	for(size_t j = 0; j < num_samples() - 2; ++j) {
		prog_imputer.impute(j);
	}
}
