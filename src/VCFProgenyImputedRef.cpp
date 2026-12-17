#include <cmath>
#include "../include/VCFProgenyImputedRef.h"
#include "../include/common.h"

using namespace std;


//////////////////// VCFProgenyImputedRef ////////////////////

VCFProgenyImputedRef::VCFProgenyImputedRef(const STRVEC& samples,
							const vector<VCFFamilyRecord *>& rs,
							const vector<vector<int>>& ref_haps,
							bool should_impute_mat_,
							const Map& map_,
							const vector<size_t>& deep_ids,
							double w,
							const VCFSmall *orig_vcf) :
			VCFFamilyBase(samples, orig_vcf),
			VCFImputable(),
			VCFRefFillable(deep_ids),
			records(rs),
			should_impute_mat(should_impute_mat_),
			imputer(records, ref_haps, should_impute_mat, map_, deep_ids, w) { }

VCFProgenyImputedRef::~VCFProgenyImputedRef() {
	Common::delete_all(records);
}

void VCFProgenyImputedRef::impute() {
	const auto	hs = imputer.impute();
	fill({ hs });
}

void VCFProgenyImputedRef::fill_each(size_t i, size_t k,
											const Table& h_table) {
	imputer.update_genotypes_each_marker(h_table[0][k], i);
}
