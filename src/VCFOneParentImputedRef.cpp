#include <cmath>
#include "../include/VCFOneParentImputedRef.h"
#include "../include/common.h"

using namespace std;


//////////////////// VCFOneParentImputedRef ////////////////////

VCFOneParentImputedRef::VCFOneParentImputedRef(const STRVEC& samples,
									const std::vector<VCFFamilyRecord *>& rs,
									const std::vector<std::vector<int>>& ref_hs,
									bool should_impute_mat_,
									const Map& map_,
									double w, const vector<size_t>& deep_ids,
									const VCFSmall *orig_vcf) :
				VCFFamilyBase(samples, orig_vcf),
				VCFImputable(),
				VCFRefFillable(deep_ids),
				records(rs),
				ref_haps(ref_hs),
				imputer(records, should_impute_mat_, ref_hs, map_, deep_ids, w),
				should_impute_mat(should_impute_mat_) { }

VCFOneParentImputedRef::~VCFOneParentImputedRef() {
	Common::delete_all(records);
}

size_t VCFOneParentImputedRef::amount() const {
	const size_t	NH = ref_haps.size();
	const size_t	N = samples.size() - 2;
	return NH*NH * (NH+2*N-1) << (2*N);
}

STRVEC VCFOneParentImputedRef::imputed_samples() const {
	STRVEC	ss(samples.size()-1);
	const size_t	index = should_impute_mat ? 0 : 1;
	ss[0] = samples[index];
	std::copy(samples.begin() + 2, samples.end(), ss.begin() + 1);
	return ss;
}

void VCFOneParentImputedRef::impute() {
	const auto	hs = imputer.impute();
	fill({ hs });
}

void VCFOneParentImputedRef::fill_each(size_t i, size_t k, const Table& h_table) {
	imputer.update_genotypes_each_marker(h_table[0][k], i);
}
