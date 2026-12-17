#ifndef __VCFSELFPARENTIMPUTED
#define __VCFSELFPARENTIMPUTED

#include <vector>
#include "VCFSelf.h"
#include "VCFImputable.h"
#include "SelfProgenyImputer.h"

class Map;


//////////////////// VCFSelfParentImputed ////////////////////

class VCFSelfParentImputed : public VCFSelfBase, public VCFImputable {
	const std::vector<VCFSelfRecord *>	records;
	SelfProgenyImputer	prog_imputer;
	
public:
	VCFSelfParentImputed(const STRVEC& samples,
							const std::vector<VCFSelfRecord *>& records,
							const Map& map_,
							double w,
							const VCFSmall *orig_vcf);
	VCFSelfParentImputed(const VCFSelfParentImputed&) = delete;
	VCFSelfParentImputed& operator=(const VCFSelfParentImputed&) = delete;
	~VCFSelfParentImputed();
	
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
	STRVEC imputed_samples() const override { return get_progeny(); }
	void impute() override;
};
#endif
