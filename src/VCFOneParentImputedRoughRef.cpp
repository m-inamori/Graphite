#include <cmath>
#include "../include/VCFOneParentImputedRoughRef.h"
#include "../include/common.h"

using namespace std;

VCFOneParentImputedRoughRef::VCFOneParentImputedRoughRef(
									const STRVEC& samples,
									const std::vector<VCFFamilyRecord *>& rs,
									const std::vector<std::vector<int>>& ref_hs,
									bool should_impute_mat_, const Map& map_,
									const vector<size_t>& deep_ids,
									double w, const VCFSmall *orig_vcf) :
					VCFFamilyBase(samples, orig_vcf),
					VCFImputable(),
					VCFRefFillable(deep_ids),
					records(rs),
					should_impute_mat(should_impute_mat_),
					parent_imputer(records, map_, should_impute_mat,
													ref_hs, deep_ids, w),
					prog_imputer(records, map_, deep_ids, w) { }

VCFOneParentImputedRoughRef::~VCFOneParentImputedRoughRef() {
	Common::delete_all(records);
}

size_t VCFOneParentImputedRoughRef::amount() const {
	const size_t	N = num_progenies();
	const size_t	M = records.size();
	const size_t	NH = parent_imputer.NH();
	const size_t	R = (NH*NH << (N*2)) * (2*NH + 2*N - 1);
	return R * M;
}

STRVEC VCFOneParentImputedRoughRef::imputed_samples() const {
	STRVEC	ss = samples;
	const size_t	index = should_impute_mat ? 1 : 0;
	ss.erase(ss.begin() + index);
	return ss;
}

void VCFOneParentImputedRoughRef::impute() {
	vector<vector<int>>	h_table(num_samples() - 1);
	h_table[0] = parent_imputer.impute();
	for(size_t ic = 0; ic < num_samples() - 2; ++ic) {
		h_table[ic+1] = prog_imputer.impute(ic);
	}
	fill(h_table);
}

void VCFOneParentImputedRoughRef::fill_each(size_t i, size_t k,
											const Table& h_table) {
	parent_imputer.update_genotypes_each_marker(h_table[0][k], i);
	for(size_t j = 0; j < num_progenies(); ++j)
		prog_imputer.update_genotypes_each_marker(h_table[j+1][k], i, j);
}
