#ifndef __VCFNOPARENTIMPUTED
#define __VCFNOPARENTIMPUTED

#include "VCFFamily.h"
#include "VCFImputable.h"
#include "ParentImputer.h"
#include "ProgenyImputer.h"

class Map;


//////////////////// VCFBothKnown ////////////////////

class VCFBothKnown : public VCFFamilyBase, public VCFImputable {
private:
	std::vector<VCFFamilyRecord *>	records;
	ParentImputer	mat_imputer;
	ParentImputer	pat_imputer;
	ProgenyImputer	prog_imputer;
	
public:
	VCFBothKnown(const STRVEC& samples,
					const std::vector<VCFFamilyRecord *>& rs,
					const std::vector<std::vector<int>>& ref_haps1,
					const std::vector<std::vector<int>>& ref_haps2,
					const Map& map_,
					double w,
					const VCFSmall *orig_vcf) :
							VCFFamilyBase(samples, orig_vcf),
							VCFImputable(),
							records(rs),
							mat_imputer(rs, true, ref_haps1, map_, w),
							pat_imputer(rs, false, ref_haps2, map_, w),
							prog_imputer(rs, map_, w) { }
	VCFBothKnown(const VCFBothKnown&) = delete;
	VCFBothKnown& operator=(const VCFBothKnown&) = delete;
	~VCFBothKnown();
	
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
	void impute() override;
	STRVEC imputed_samples() const override { return samples; }
	std::size_t amount() const override { return 1; }
	
	///// non-virtual methods /////
	void clear_records() { records.clear(); }
};
#endif
