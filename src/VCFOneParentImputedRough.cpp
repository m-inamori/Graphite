#include <cmath>
#include "../include/VCFOneParentImputedRough.h"
#include "../include/common.h"

using namespace std;

VCFOneParentImputedRough::VCFOneParentImputedRough(
									const STRVEC& samples,
									const std::vector<VCFFamilyRecord *>& rs,
									const std::vector<std::vector<int>>& ref_hs,
									bool should_impute_mat_,
									const Map& map_,
									double w,
									const VCFSmall *orig_vcf) :
					VCFFamilyBase(samples, orig_vcf),
					VCFImputable(),
					records(rs),
					should_impute_mat(should_impute_mat_),
					parent_imputer(records, should_impute_mat, ref_hs, map_, w),
					prog_imputer(records, map_, w) { }

VCFOneParentImputedRough::~VCFOneParentImputedRough() {
	Common::delete_all(records);
}

size_t VCFOneParentImputedRough::amount() const {
	const size_t	N = num_progenies();
	const size_t	M = records.size();
	const size_t	NH = parent_imputer.num_ref_haps();
	const size_t	R = (NH*NH << (N*2)) * (2*NH + 2*N - 1);
	return R * M;
}

STRVEC VCFOneParentImputedRough::imputed_samples() const {
	STRVEC	ss = samples;
	const size_t	index = should_impute_mat ? 1 : 0;
	ss.erase(ss.begin() + index);
	return ss;
}

void VCFOneParentImputedRough::impute() {
	parent_imputer.impute();
	for(size_t ic = 0; ic < num_samples() - 2; ++ic) {
		prog_imputer.impute(ic);
	}
}
