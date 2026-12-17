#include <cmath>
#include "../include/VCFImputedAndUnknownRef.h"
#include "../include/common.h"

using namespace std;


//////////////////// VCFImputedAndUnknownRef ////////////////////

VCFImputedAndUnknownRef::VCFImputedAndUnknownRef(
										const STRVEC& samples,
										const vector<VCFFamilyRecord *>& rs,
										const vector<vector<int>>& ref_hs,
										bool is_mat,
										const Map& map_,
										double w,
										const vector<size_t>& deep_ids,
										const VCFSmall *orig_vcf) :
				VCFFamilyBase(samples, orig_vcf),
				VCFImputable(),
				VCFRefFillable(deep_ids),
				records(rs),
				is_mat_imputed(is_mat),
				ref_haps(ref_hs),
				imputer(records, ref_hs, is_mat_imputed, map_, deep_ids, w) { }

VCFImputedAndUnknownRef::~VCFImputedAndUnknownRef() {
	Common::delete_all(records);
}

size_t VCFImputedAndUnknownRef::amount() const {
	const size_t	M = ref_haps[0].size();
	const size_t	NH = ref_haps.size();
	const size_t	R = NH*NH*20;
	return R * M;
}

void VCFImputedAndUnknownRef::impute() {
	const auto	hs = imputer.impute(0);
	fill({ hs });
}

void VCFImputedAndUnknownRef::fill_each(size_t i, size_t k,
											const Table& h_table) {
	imputer.update_genotypes_each_marker(h_table[0][k], i, 0);
}
