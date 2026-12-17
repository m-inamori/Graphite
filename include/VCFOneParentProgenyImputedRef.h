#ifndef __VCFONEPARENTIMPUTEDREF
#define __VCFONEPARENTIMPUTEDREF

#include "VCFFamily.h"
#include "VCFImputable.h"
#include "VCFRefFillable.h"
#include "RefImputerByParentProgeny.h"
#include "Map.h"


//////////////////// VCFOneParentProgenyImputedRef ////////////////////

class VCFOneParentProgenyImputedRef : public VCFFamilyBase,
										public VCFImputable,
										public VCFRefFillable {
	const std::vector<VCFFamilyRecord *>	records;
	const std::vector<std::vector<int>>&	ref_haps;
	RefImputerByParentProgeny	imputer;
	const bool	should_impute_mat;
	const std::set<std::size_t>	set_deep_ids;
	
public:
	VCFOneParentProgenyImputedRef(const STRVEC& s,
								const std::vector<VCFFamilyRecord *>& records,
								const std::vector<std::vector<int>>& ref_haps,
								bool should_impute_mat_, const Map& map_,
								const std::vector<std::size_t>& deep_ids,
								double w, const VCFSmall *orig_vcf);
	VCFOneParentProgenyImputedRef(const VCFOneParentProgenyImputedRef&) = delete;
	VCFOneParentProgenyImputedRef&
				operator=(const VCFOneParentProgenyImputedRef&) = delete;
	~VCFOneParentProgenyImputedRef();
	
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
	// Fill the region from first to last
	// using the haplotype of the k-th deep record.
	void fill_each(std::size_t i, std::size_t k, const Table& h_table) override;
};
#endif
