#ifndef __VCFONEPARENTIMPUTEDROUGHREF
#define __VCFONEPARENTIMPUTEDROUGHREF

#include "VCFFamily.h"
#include "VCFImputable.h"
#include "VCFRefFillable.h"
#include "ParentRefImputer.h"
#include "ProgenyRefImputer.h"

class Map;


//////////////////// VCFOneParentImputedRoughRef ////////////////////

class VCFOneParentImputedRoughRef : public VCFFamilyBase,
									public VCFImputable, public VCFRefFillable {
	const std::vector<VCFFamilyRecord *>	records;
	const bool	should_impute_mat;
	ParentRefImputer	parent_imputer;
	ProgenyRefImputer	prog_imputer;
	
public:
	VCFOneParentImputedRoughRef(const STRVEC& samples,
								const std::vector<VCFFamilyRecord *>& records,
								const std::vector<std::vector<int>>& ref_haps,
								bool is_mat, const Map& map_,
								const std::vector<std::size_t>& deep_ids,
								double w, const VCFSmall *orig_vcf);
	VCFOneParentImputedRoughRef(const VCFOneParentImputedRoughRef&) = delete;
	VCFOneParentImputedRoughRef&
						operator=(const VCFOneParentImputedRoughRef&) = delete;
	~VCFOneParentImputedRoughRef();
	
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
