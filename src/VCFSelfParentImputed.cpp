#include "../include/VCFSelfParentImputed.h"
#include "../include/common.h"

using namespace std;


//////////////////// VCFSelfParentImputed ////////////////////

VCFSelfParentImputed::VCFSelfParentImputed(const STRVEC& samples,
											const vector<VCFSelfRecord *>& rs,
											const Map& map_, double w,
											const VCFSmall *orig_vcf) :
									VCFSelfBase(samples, orig_vcf),
									VCFImputable(),
									records(rs),
									prog_imputer(records, map_, w)
									{ }

VCFSelfParentImputed::~VCFSelfParentImputed() {
	Common::delete_all(records);
}

void VCFSelfParentImputed::impute() {
	for(size_t iprog = 0; iprog != num_progenies(); ++iprog) {
		prog_imputer.impute(iprog);
	}
}
