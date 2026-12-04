#include <cmath>
#include "../include/VCFParentsKnownProgenyImputedRef.h"
#include "../include/ParentImputer.h"
#include "../include/ProgenyImputer.h"
#include "../include/common.h"

using namespace std;


//////////////////// VCFParentsKnownProgenyImputedRef ////////////////////

VCFParentsKnownProgenyImputedRef::VCFParentsKnownProgenyImputedRef(
									const STRVEC& s,
									const vector<VCFFamilyRecord *>& rs,
									const vector<vector<int>>& ref_haps_mat,
									const vector<vector<int>>& ref_haps_pat,
									const Map& map_, double w,
									const vector<size_t>& deep_ids,
									const VCFSmall *vcf) :
				VCFRefFillable(s, deep_ids, vcf),
				records(rs),
				NH(ref_haps_mat.size()),
				imputer(records, ref_haps_mat, ref_haps_pat,
											map_, deep_ids, w) { }

VCFParentsKnownProgenyImputedRef::~VCFParentsKnownProgenyImputedRef() {
	Common::delete_all(records);
}

void VCFParentsKnownProgenyImputedRef::impute() {
	const auto	hs = imputer.impute();
	fill({ hs });
}

size_t VCFParentsKnownProgenyImputedRef::amount() const {
	return NH * NH * (8 * NH + 4);
}

void VCFParentsKnownProgenyImputedRef::fill_each(size_t i, size_t k,
											const Table& h_table) {
	imputer.update_genotypes_each_marker(h_table[0][k], i);
}
