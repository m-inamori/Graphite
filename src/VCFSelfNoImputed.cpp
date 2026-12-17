#include <cmath>
#include "../include/VCFSelfNoImputed.h"
#include "../include/common.h"

using namespace std;


//////////////////// VCFSelfNoImputed ////////////////////

VCFSelfNoImputed::VCFSelfNoImputed(const STRVEC& samples,
									const std::vector<VCFSelfRecord *>& rs,
									const std::vector<std::vector<int>>& ref_hs,
									const Map& map_,
									double w,
									const VCFSmall *orig_vcf) :
										VCFSelfBase(samples, orig_vcf),
										VCFImputable(),
										records(rs),
										imputer(records, ref_hs, map_, w) { }

VCFSelfNoImputed::~VCFSelfNoImputed() {
	Common::delete_all(records);
}

void VCFSelfNoImputed::impute() {
	imputer.impute();
}
