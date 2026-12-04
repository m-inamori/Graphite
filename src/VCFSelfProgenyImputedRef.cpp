#include "../include/VCFSelfProgenyImputedRef.h"
#include "../include/common.h"

using namespace std;

VCFSelfProgenyImputedRef::VCFSelfProgenyImputedRef(const STRVEC& s,
											 const vector<GenoRecord *>& rs,
											 const vector<vector<int>>& ref_hs,
											 size_t ic_, const Map& map_,
											 const vector<size_t>& deep_ids,
											 double w, const VCFSmall *vcf) :
						VCFRefSelfFillable(s, deep_ids, vcf),
						records(rs),
						ic(ic_),
						parent_imputer(records, ref_hs, ic, map_, deep_ids, w),
						prog_imputer(records, map_, deep_ids, w)
						{ }

VCFSelfProgenyImputedRef::~VCFSelfProgenyImputedRef() {
	Common::delete_all(records);
}

void VCFSelfProgenyImputedRef::impute() {
	parent_imputer.impute();
	for(size_t iprog = 0; iprog != num_progenies(); ++iprog) {
		if(iprog != ic)
			prog_imputer.impute(iprog);
	}
}

void VCFSelfProgenyImputedRef::fill_each(size_t i, size_t k,
										const Table& h_table) {
	parent_imputer.update_genotypes_each_marker(h_table[0][k], i);
	for(size_t iprog = 0; iprog < num_progenies(); ++iprog) {
		if(iprog != ic) {
			const size_t	j = iprog < ic ? iprog + 1 : iprog;
			const int	h = h_table[j][k];
			prog_imputer.update_genotypes_each_marker(h, i, iprog);
		}
	}
}
