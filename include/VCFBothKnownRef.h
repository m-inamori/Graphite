#ifndef __VCFNOPARENTIMPUTEDREF
#define __VCFNOPARENTIMPUTEDREF

#include "VCFRefFillable.h"
#include "ParentRefImputer.h"
#include "ProgenyRefImputer.h"

class Map;


//////////////////// VCFBothKnownRef ////////////////////

class VCFBothKnownRef : public VCFRefFillable {
private:
	std::vector<VCFFamilyRecord *>	records;
	ParentRefImputer	mat_imputer;
	ParentRefImputer	pat_imputer;
	ProgenyRefImputer	prog_imputer;
	
public:
	VCFBothKnownRef(const STRVEC& s,
					const std::vector<VCFFamilyRecord *>& records,
					const std::vector<std::vector<int>>& ref_haps1,
					const std::vector<std::vector<int>>& ref_haps2,
					const Map& map_,
					const std::vector<std::size_t>& deep_ids,
					double w, const VCFSmall *vcf);
	VCFBothKnownRef(const VCFBothKnownRef&) = delete;
	VCFBothKnownRef& operator=(const VCFBothKnownRef&) = delete;
	~VCFBothKnownRef();
	
	///// virtual methods for VCFGenoBase /////
	std::size_t size() const override { return records.size(); }
	GenoRecord *get_record(std::size_t i) const override {
		return records[i];
	}
	
	///// virtual methods for VCFFamilyBase /////
	VCFFamilyRecord *get_family_record(std::size_t i) const override {
		return records[i];
	}
	
	///// virtual methods for VCFFamilyBase /////
	void impute() override;
	STRVEC imputed_samples() const override { return samples; }
	std::size_t amount() const override { return 1; }
	
	///// virtual methods for VCFRefFillable /////
	void fill_each(std::size_t i, std::size_t k, const Table& h_table);
	
	///// non-virtual methods /////
	void clear_records() { records.clear(); }
};
#endif
