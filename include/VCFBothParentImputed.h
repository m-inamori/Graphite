#ifndef __VCFBOTHPARENTIMPUTED
#define __VCFBOTHPARENTIMPUTED

#include "VCFImputable.h"
#include "ProgenyImputer.h"

class Map;


//////////////////// VCFBothParentImputed ////////////////////

class VCFBothParentImputed : public VCFFamilyBase, public VCFImputable {
	const std::vector<VCFFamilyRecord *>	records;
	ProgenyImputer	prog_imputer;
	
public:
	VCFBothParentImputed(const STRVEC& samples,
							const std::vector<VCFFamilyRecord *>& rs,
							const Map& map_,
							double w,
							const VCFSmall *orig_vcf) :
										VCFFamilyBase(samples, orig_vcf),
										VCFImputable(),
										records(rs),
										prog_imputer(records, map_, w) { }
	VCFBothParentImputed(const VCFBothParentImputed&) = delete;
	VCFBothParentImputed& operator=(const VCFBothParentImputed&) = delete;
	~VCFBothParentImputed();
	
	///// virtual methods for VCFGenoBase /////
	GenoRecord *get_record(std::size_t i) const override {
		return records[i];
	}
	std::size_t size() const override { return records.size(); }
	
	///// virtual methods for VCFFamilyBase /////
	VCFFamilyRecord *get_family_record(std::size_t i) const override {
		return records[i];
	}
	
	///// virtual methods for VCFImputable /////
	std::size_t amount() const override { return 1; }
	STRVEC imputed_samples() const override;
	void impute() override;
};
#endif
