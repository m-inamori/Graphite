#include "../include/VCFSelfNoImputedRoughRef.h"
#include "../include/common.h"

using namespace std;

VCFSelfNoImputedRoughRef::VCFSelfNoImputedRoughRef(
											const STRVEC& s,
											const vector<GenoRecord *>& rs,
											const vector<vector<int>>& ref_hs,
											const Map& map_,
											const vector<size_t>& deep_ids,
											double w, const VCFSmall *vcf) :
							VCFRefSelfFillable(s, deep_ids, vcf),
							records(rs),
							parent_imputer(records, ref_hs, map_, deep_ids, w),
							prog_imputer(records, map_, deep_ids, w)
							{ }

VCFSelfNoImputedRoughRef::~VCFSelfNoImputedRoughRef() {
	Common::delete_all(records);
}

void VCFSelfNoImputedRoughRef::impute() {
	parent_imputer.impute();
	for(size_t iprog = 0; iprog != num_progenies(); ++iprog) {
		prog_imputer.impute(iprog);
	}
}

void VCFSelfNoImputedRoughRef::fill_each(size_t i, size_t k,
													const Table& h_table) {
	parent_imputer.update_genotypes_each_marker(h_table[0][k], i);
	for(size_t iprog = 0; iprog < num_progenies(); ++iprog) {
		const int	h = h_table[iprog+1][k];
		prog_imputer.update_genotypes_each_marker(h, i, iprog);
	}
}
