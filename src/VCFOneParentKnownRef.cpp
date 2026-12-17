#include <cmath>
#include "../include/VCFOneParentKnownRef.h"
#include "../include/ParentImputer.h"
#include "../include/ProgenyImputer.h"
#include "../include/common.h"

using namespace std;

VCFOneParentKnownRef::~VCFOneParentKnownRef() {
	Common::delete_all(records);
}

void VCFOneParentKnownRef::impute() {
	const auto	hs = imputer.impute();
	fill({ hs });
}

STRVEC VCFOneParentKnownRef::imputed_samples() const {
	const size_t	index = phased_index();
	return { samples[index] };
}

void VCFOneParentKnownRef::fill_each(size_t i, size_t k,
											const Table& h_table) {
	imputer.update_genotypes_each_marker(h_table[0][k], i);
}
