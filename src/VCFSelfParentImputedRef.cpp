#include "../include/VCFSelfParentImputedRef.h"
#include "../include/common.h"

using namespace std;

VCFSelfParentImputedRef::VCFSelfParentImputedRef(const STRVEC& samples,
											const vector<VCFSelfRecord *>& rs,
											const Map& map_,
											const vector<size_t>& deep_ids,
											double w,
											const VCFSmall *orig_vcf) :
									VCFSelfBase(samples, orig_vcf),
									VCFImputable(),
									VCFRefFillable(deep_ids),
									records(rs),
									imputer(records, map_, deep_ids, w) { }

VCFSelfParentImputedRef::~VCFSelfParentImputedRef() {
	Common::delete_all(records);
}

void VCFSelfParentImputedRef::impute() {
	vector<vector<int>>	h_table(num_progenies());
	for(size_t iprog = 0; iprog != num_progenies(); ++iprog) {
		h_table[iprog] = imputer.impute(iprog);
	}
	fill(h_table);
}

void VCFSelfParentImputedRef::fill_each(size_t i, size_t k,
												const Table& h_table) {
	for(size_t j = 0; j < num_progenies(); ++j) {
		imputer.update_genotypes_each_marker(h_table[0][k], i, j);
	}
}
