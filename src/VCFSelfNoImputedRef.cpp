#include <cmath>
#include "../include/VCFSelfNoImputedRef.h"
#include "../include/common.h"

using namespace std;


//////////////////// VCFSelfNoImputedRef ////////////////////

VCFSelfNoImputedRef::VCFSelfNoImputedRef(const STRVEC& s,
											const vector<GenoRecord *>& rs,
											const vector<vector<int>>& ref_hs,
											const Map& map_,
											const vector<size_t>& deep_ids,
											double w, const VCFSmall *vcf) :
								VCFRefSelfFillable(s, deep_ids, vcf),
								records(rs),
								imputer(records, ref_hs, map_, deep_ids, w) { }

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
