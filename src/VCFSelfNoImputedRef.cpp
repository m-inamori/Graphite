#include <cmath>
#include "../include/VCFSelfNoImputedRef.h"
#include "../include/common.h"

using namespace std;


//////////////////// VCFSelfNoImputedRef ////////////////////

VCFSelfNoImputedRef::~VCFSelfNoImputedRef() {
	Common::delete_all(records);
}

void VCFSelfNoImputedRef::impute() {
	const auto	hs = imputer.impute();
	fill({ hs });
}

void VCFSelfNoImputedRef::fill_each(size_t i, size_t k, const Table& h_table) {
	imputer.update_genotypes_each_marker(h_table[0][k], i);
}
