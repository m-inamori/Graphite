#ifndef __VCFSELFNOIMPUTEDROUGHREF
#define __VCFSELFNOIMPUTEDROUGHREF

#include <vector>
#include "VCFSelf.h"
#include "VCFImputable.h"
#include "VCFRefFillable.h"
#include "SelfParentRefImputerLessImputed.h"
#include "SelfProgenyRefImputer.h"

class VCFSmall;
class Map;


//////////////////// VCFSelfNoImputedRoughRef ////////////////////

class VCFSelfNoImputedRoughRef : public VCFSelfBase,
									public VCFImputable, public VCFRefFillable {
	const std::vector<VCFSelfRecord *>	records;
	SelfParentRefImputerLessImputed	parent_imputer;
	SelfProgenyRefImputer			prog_imputer;
	
public:
	VCFSelfNoImputedRoughRef(const STRVEC& samples,
								const std::vector<VCFSelfRecord *>& records,
								const std::vector<std::vector<int>>& ref_hs,
								const Map& map_,
								const std::vector<std::size_t>& deep_ids,
								double w, const VCFSmall *orig_vcf);
	VCFSelfNoImputedRoughRef(const VCFSelfNoImputedRoughRef&) = delete;
	VCFSelfNoImputedRoughRef& operator=(const VCFSelfNoImputedRoughRef&) = delete;
	~VCFSelfNoImputedRoughRef();
	
	///// virtual methods for VCFGenoBase /////
	std::size_t size() const override { return records.size(); }
	GenoRecord *get_record(std::size_t i) const override {
		return records[i];
	}
	
	///// virtual methods for VCFSelfBase /////
	VCFSelfRecord *get_self_record(std::size_t i) const override {
		return records[i];
	}
	
	///// virtual methods for VCFSelfImputable /////
	std::size_t amount() const override { return 1; }
	STRVEC imputed_samples() const { return samples; }
	void impute() override;
	
	///// virtual methods for VCFRefSelfFillable /////
	void fill_each(std::size_t i, std::size_t k, const Table& h_table) override;
};
#endif
