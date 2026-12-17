#include "../include/VCFSelfProgenyImputedRef.h"
#include "../include/common.h"

using namespace std;

VCFSelfProgenyImputedRef::VCFSelfProgenyImputedRef(const STRVEC& samples,
											 const vector<VCFSelfRecord *>& rs,
											 const vector<vector<int>>& ref_hs,
											 size_t ic_, const Map& map_,
											 const vector<size_t>& deep_ids,
											 double w,
											 const VCFSmall *orig_vcf) :
						VCFSelfBase(samples, orig_vcf),
						VCFImputable(),
						VCFRefFillable(deep_ids),
						records(rs),
						ic(ic_),
						parent_imputer(records, ref_hs, ic, map_, deep_ids, w),
						prog_imputer(records, map_, deep_ids, w)
						{ }

VCFSelfProgenyImputedRef::~VCFSelfProgenyImputedRef() {
	Common::delete_all(records);
}

STRVEC VCFSelfProgenyImputedRef::imputed_samples() const {
	STRVEC	imp_samples;
	for(size_t i = 0; i < samples.size(); ++i) {
		if(i + 1 != ic)
			imp_samples.push_back(samples[i]);
	}
	return imp_samples;
}

void VCFSelfProgenyImputedRef::impute() {
	vector<vector<int>>	h_table;
	const auto	hs_parent = parent_imputer.impute();
	h_table.push_back(hs_parent);
	for(size_t iprog = 0; iprog != num_progenies(); ++iprog) {
		if(iprog != ic) {
			const auto	hs_prog = prog_imputer.impute(iprog);
			h_table.push_back(hs_prog);
		}
	}
	fill(h_table);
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
