#ifndef __VCFONEPARENTIMPUTED
#define __VCFONEPARENTIMPUTED

#include "VCFFamily.h"
#include "VCFImputable.h"
#include "ParentImputer.h"
#include "ProgenyImputer.h"


//////////////////// VCFOneParentKnown ////////////////////

class VCFOneParentKnown :  public VCFFamilyBase, public VCFImputable {
	const std::vector<VCFFamilyRecord *>	records;
	const bool is_mat_known;
	ParentImputer	imputer;
	
public:
	VCFOneParentKnown(const STRVEC& samples,
						const std::vector<VCFFamilyRecord *>& records,
						const std::vector<std::vector<int>>& ref_haps,
						bool is_mat_known,
						const Map& map_,
						double w,
						const VCFSmall *orig_vcf);
	VCFOneParentKnown(const VCFOneParentKnown&) = delete;
	VCFOneParentKnown& operator=(const VCFOneParentKnown&) = delete;
	~VCFOneParentKnown();
	
	///// virtual methods for VCFSmallBase /////
	std::size_t size() const override { return records.size(); }
	GenoRecord *get_record(std::size_t i) const override {
		return records[i];
	}
	
	///// virtual methods for VCFFamilyBase /////
	VCFFamilyRecord *get_family_record(std::size_t i) const override {
		return records[i];
	}
	
	///// virtual methods for VCFImputable /////
	void impute() override;
	STRVEC imputed_samples() const override;
	std::size_t amount() const override { return 1; }
	
	///// non-virtual methods /////
	std::size_t phased_index() const { return imputer.phased_index(); }
};
#endif
