#include <cmath>
#include "../include/VCFOneParentProgenyImputedRef.h"
#include "../include/common.h"

using namespace std;


//////////////////// VCFOneParentProgenyImputedRef ////////////////////

VCFOneParentProgenyImputedRef::VCFOneParentProgenyImputedRef(
									const STRVEC& s,
									const vector<VCFFamilyRecord *>& rs,
									const vector<std::vector<int>>& ref_hs,
									bool should_impute_mat_, const Map& map_,
									const vector<size_t>& di,
									double w, const VCFSmall *orig_vcf) :
					VCFFamilyBase(s, orig_vcf),
					VCFImputable(),
					VCFRefFillable(di),
					records(rs),
					ref_haps(ref_hs),
					imputer(records, ref_hs, should_impute_mat_, map_, di, w),
					should_impute_mat(should_impute_mat_),
					set_deep_ids(di.begin(), di.end()) { }

VCFOneParentProgenyImputedRef::~VCFOneParentProgenyImputedRef() {
	Common::delete_all(records);
}

size_t VCFOneParentProgenyImputedRef::amount() const {
	const size_t	NH = ref_haps.size();
	const size_t	P = samples.size() - 2;
	return NH * (NH+P*2+1) << (P*2+1);
}

STRVEC VCFOneParentProgenyImputedRef::imputed_samples() const {
	const size_t	index = should_impute_mat ? 0 : 1;
	STRVEC	imp_samples(num_samples() - 2);
	imp_samples[0] = samples[index];
	std::copy(samples.begin()+3, samples.end(), imp_samples.begin()+1);
	return imp_samples;
}

void VCFOneParentProgenyImputedRef::impute() {
	const auto	hs = imputer.impute();
	this->fill({ hs });
}

void VCFOneParentProgenyImputedRef::fill_each(size_t i, size_t k,
												const Table& h_table) {
	imputer.update_genotypes_each_marker(h_table[0][k], i);
}
