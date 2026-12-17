#ifndef __VCFONEPARENTIMPUTEDREF
#define __VCFONEPARENTIMPUTEDREF

#include "VCFFamily.h"
#include "VCFImputable.h"
#include "VCFRefFillable.h"
#include "ParentProgenyRefImputer.h"
#include "Map.h"


//////////////////// VCFOneParentImputedRef ////////////////////

class VCFOneParentImputedRef : public VCFFamilyBase,
								public VCFImputable, public VCFRefFillable {
	const std::vector<VCFFamilyRecord *>	records;
	const std::vector<std::vector<int>>&	ref_haps;
	ParentProgenyRefImputer	imputer;
	const bool	should_impute_mat;
	
public:
	VCFOneParentImputedRef(const STRVEC& samples,
							const std::vector<VCFFamilyRecord *>& records,
							const std::vector<std::vector<int>>& ref_haps,
							bool should_impute_mat_,
							const Map& map_,
							double w,
							const std::vector<std::size_t>& deep_ids,
							const VCFSmall *orig_vcf);
	VCFOneParentImputedRef(const VCFOneParentImputedRef&) = delete;
	VCFOneParentImputedRef& operator=(const VCFOneParentImputedRef&) = delete;
	~VCFOneParentImputedRef();
	
	///// virtual methods for VCFGenoBase /////
	std::size_t size() const override { return records.size(); }
	GenoRecord *get_record(std::size_t i) const override {
		return records[i];
	}
	
	///// virtual methods for VCFFamilyBase /////
	VCFFamilyRecord *get_family_record(std::size_t i) const override {
		return records[i];
	}
	
	///// virtual methods for VCFImputable /////
	std::size_t amount() const override;
	STRVEC imputed_samples() const override;
	void impute() override;
	
	///// virtual methods for VCFRefFillable /////
	void fill_each(std::size_t i, std::size_t k, const Table& h_table);
};
#endif
