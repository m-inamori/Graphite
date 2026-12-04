#include <cmath>
#include "../include/VCFOneParentKnownRef.h"
#include "../include/ParentImputer.h"
#include "../include/ProgenyImputer.h"
#include "../include/common.h"

using namespace std;

VCFOneParentKnownRef::VCFOneParentKnownRef(
							const STRVEC& s,
							const std::vector<VCFFamilyRecord *>& rs,
							const vector<vector<int>>& ref_haps,
							bool mat_known, const Map& map_,
							const std::vector<std::size_t>& deep_ids,
							double w, const VCFSmall *vcf) :
				VCFRefFillable(s, deep_ids, vcf),
				records(rs),
				is_mat_known(mat_known),
				imputer(records, is_mat_known, ref_haps, map_, deep_ids, w) { }

VCFOneParentKnownRef::~VCFOneParentKnownRef() {
	Common::delete_all(records);
}

void VCFOneParentKnownRef::impute() {
	const auto	hs = imputer.impute();
	fill({ hs });
}

STRVEC VCFOneParentKnownRef::imputed_samples() const {
	const size_t	index = phased_index();
	return { samples[index] };
}

void VCFOneParentKnownRef::fill_each(size_t i, size_t k,
											const Table& h_table) {
	imputer.update_genotypes_each_marker(h_table[0][k], i);
}
