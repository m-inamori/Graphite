#ifndef __VCFNOPARENTIMPUTEDREF
#define __VCFNOPARENTIMPUTEDREF

#include "VCFFamily.h"
#include "VCFImputable.h"
#include "VCFRefFillable.h"
#include "KnownParentRefImputer.h"
#include "ParentRefImputer.h"
#include "ProgenyRefImputer.h"

class Map;


//////////////////// VCFBothKnownRef ////////////////////

class VCFBothKnownRef : public VCFFamilyBase,
						public VCFImputable, public VCFRefFillable {
private:
	std::vector<VCFFamilyRecord *>	records;
	KnownParentRefImputer	mat_imputer;
	ParentRefImputer	pat_imputer;
	ProgenyRefImputer	prog_imputer;
	
public:
	VCFBothKnownRef(const STRVEC& samples,
					const std::vector<VCFFamilyRecord *>& rs,
					const std::vector<std::vector<int>>& ref_haps1,
					const std::vector<std::vector<int>>& ref_haps2,
					const Map& map_,
					const std::vector<std::size_t>& deep_ids,
					double w, const VCFSmall *orig_vcf) :
				VCFFamilyBase(samples, orig_vcf),
				VCFImputable(),
				VCFRefFillable(deep_ids),
				records(rs),
				mat_imputer(records, true, ref_haps1, map_, deep_ids, w),
				pat_imputer(records, map_, false, ref_haps2, deep_ids, w),
				prog_imputer(records, map_, deep_ids, w) { }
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
