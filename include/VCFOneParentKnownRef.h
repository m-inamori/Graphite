#ifndef __VCFONEPARENTIMPUTEDREF
#define __VCFONEPARENTIMPUTEDREF

#include "VCFRefFillable.h"
#include "KnownParentRefImputer.h"
#include "Map.h"


//////////////////// VCFOneParentKnownRef ////////////////////

class VCFOneParentKnownRef :  public VCFRefFillable {
	const std::vector<VCFFamilyRecord *>	records;
	const bool is_mat_known;
	KnownParentRefImputer	imputer;
	
public:
	VCFOneParentKnownRef(const STRVEC& s,
						const std::vector<VCFFamilyRecord *>& records,
						const std::vector<std::vector<int>>& ref_haps,
						bool is_mat_known, const Map& map_,
						const std::vector<std::size_t>& deep_ids,
						double w, const VCFSmall *vcf);
	VCFOneParentKnownRef(const VCFOneParentKnownRef&) = delete;
	VCFOneParentKnownRef& operator=(const VCFOneParentKnownRef&) = delete;
	~VCFOneParentKnownRef();
	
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
	std::size_t phased_index() const { return is_mat_known ? 0 : 1; }
	
	///// virtual methods for VCFRefFillable /////
	void fill_each(std::size_t i, std::size_t k, const Table& h_table);
};
#endif
