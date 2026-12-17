#ifndef __VCFSELFPROGENYIMPUTED
#define __VCFSELFPROGENYIMPUTED

#include <vector>
#include "VCF.h"
#include "VCFSelf.h"
#include "VCFImputable.h"
#include "SelfParentImputer.h"
#include "SelfProgenyImputer.h"

class Map;


//////////////////// VCFSelfProgenyImputed ////////////////////

class VCFSelfProgenyImputed : public VCFSelfBase, public VCFImputable {
	const std::vector<VCFSelfRecord *>	records;
	std::size_t	ic;
	SelfParentImputer	parent_imputer;
	SelfProgenyImputer	prog_imputer;
	
public:
	VCFSelfProgenyImputed(const STRVEC& samples,
							const std::vector<VCFSelfRecord *>& records,
							const std::vector<std::vector<int>>& ref_hs,
							std::size_t ic_, const Map& map_, double w,
							const VCFSmall *orig_vcf);
	VCFSelfProgenyImputed(const VCFSelfProgenyImputed&) = delete;
	VCFSelfProgenyImputed& operator=(const VCFSelfProgenyImputed&) = delete;
	~VCFSelfProgenyImputed();
	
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
	std::size_t amount() const override { return 1; }
	STRVEC imputed_samples() const override;
	void impute() override;
};
#endif
