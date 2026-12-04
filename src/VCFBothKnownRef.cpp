#include <cmath>
#include "../include/VCFBothKnownRef.h"
#include "../include/common.h"

using namespace std;

VCFBothKnownRef::VCFBothKnownRef(const STRVEC& s,
						   const vector<VCFFamilyRecord *>& rs,
						   const vector<vector<int>>& ref_haps1,
						   const vector<vector<int>>& ref_haps2,
						   const Map& map_, const vector<size_t>& deep_ids,
						   double w, const VCFSmall *vcf) :
					VCFRefFillable(s, deep_ids, vcf),
					records(rs),
					mat_imputer(records, map_, true, ref_haps1, deep_ids, w),
					pat_imputer(records, map_, false, ref_haps2, deep_ids, w),
					prog_imputer(records, map_, deep_ids, w) { }

VCFBothKnownRef::~VCFBothKnownRef() {
	Common::delete_all(records);
}

void VCFBothKnownRef::impute() {
	mat_imputer.impute();
	pat_imputer.impute();
	for(size_t j = 0; j < num_samples() - 2; ++j) {
		prog_imputer.impute(j);
	}
}

void VCFBothKnownRef::fill_each(size_t i, size_t k, const Table& h_table) {
	mat_imputer.update_genotypes_each_marker(h_table[0][k], i);
	pat_imputer.update_genotypes_each_marker(h_table[1][k], i);
	for(size_t j = 0; j < num_progenies(); ++j) {
		const int	h = h_table[j+2][k];
		prog_imputer.update_genotypes_each_marker(h, i, j);
	}
}
