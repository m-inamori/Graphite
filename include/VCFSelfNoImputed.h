#ifndef __VCFSELFNOIMPUTED
#define __VCFSELFNOIMPUTED

#include <vector>
#include "VCFSelf.h"
#include "VCFImputable.h"
#include "SelfImputer.h"

class Map;


//////////////////// VCFSelfNoImputed ////////////////////

class VCFSelfNoImputed : public VCFSelfBase, public VCFImputable {
	const std::vector<VCFSelfRecord *>	records;
	SelfImputer	imputer;
	
public:
	VCFSelfNoImputed(const STRVEC& samples,
						const std::vector<VCFSelfRecord *>& records,
						const std::vector<std::vector<int>>& ref_hs,
						const Map& map_,
						double w,
						const VCFSmall *orig_vcf);
	VCFSelfNoImputed(const VCFSelfNoImputed&) = delete;
	VCFSelfNoImputed& operator=(const VCFSelfNoImputed&) = delete;
	~VCFSelfNoImputed();
	
	///// virtual methods for VCFGenoBase /////
	std::size_t size() const override { return records.size(); }
	GenoRecord *get_record(std::size_t i) const override {
		return records[i];
	}
	
	///// virtual methods for VCFSelfBase /////
	VCFSelfRecord *get_self_record(std::size_t i) const override {
		return records[i];
	}
	
	///// virtual methods for VCFImputable /////
	STRVEC imputed_samples() const override { return samples; }
	std::size_t amount() const override { return 1; }
	void impute() override;
};
#endif
