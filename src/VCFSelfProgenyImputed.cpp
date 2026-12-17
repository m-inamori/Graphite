#include "../include/VCFSelfProgenyImputed.h"
#include "../include/common.h"

using namespace std;

VCFSelfProgenyImputed::VCFSelfProgenyImputed(const STRVEC& samples,
											 const vector<VCFSelfRecord *>& rs,
											 const vector<vector<int>>& ref_hs,
											 size_t ic_, const Map& map_,
											 double w,
											 const VCFSmall *orig_vcf) :
								VCFSelfBase(samples, orig_vcf),
								VCFImputable(),
								records(rs),
								ic(ic_),
								parent_imputer(records, ref_hs, ic, map_, w),
								prog_imputer(records, map_, w)
								{ }

VCFSelfProgenyImputed::~VCFSelfProgenyImputed() {
	Common::delete_all(records);
}

STRVEC VCFSelfProgenyImputed::imputed_samples() const {
	STRVEC	ss(samples.size()-1);
	std::copy(samples.begin(), samples.begin()+ic+1, ss.begin());
	std::copy(samples.begin()+ic+2, samples.end(), ss.begin()+ic+1);
	return ss;
}

void VCFSelfProgenyImputed::impute() {
	parent_imputer.impute();
	for(size_t iprog = 0; iprog != num_progenies(); ++iprog) {
		if(iprog != ic)
			prog_imputer.impute(iprog);
	}
}
