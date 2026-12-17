#ifndef __VCFIMPUTEDANDUNKNOWNREF
#define __VCFIMPUTEDANDUNKNOWNREF

#include "VCFFamily.h"
#include "VCFImputable.h"
#include "VCFRefFillable.h"
#include "ProgenyRefImputerByOneParent.h"

class Map;


//////////////////// VCFImputedAndUnknownRef ////////////////////

class VCFImputedAndUnknownRef : public VCFFamilyBase,
								public VCFImputable, public VCFRefFillable {
private:
	std::vector<VCFFamilyRecord *>	records;
	const bool	is_mat_imputed;
	const std::vector<std::vector<int>>&	ref_haps;
	ProgenyRefImputerByOneParent	imputer;
	
public:
	VCFImputedAndUnknownRef(const STRVEC& samples,
							const std::vector<VCFFamilyRecord *>& records,
							const std::vector<std::vector<int>>& ref_haps,
							bool is_mat,
							const Map& map_,
							double w,
							const std::vector<std::size_t>& deep_ids,
							const VCFSmall *orig_vcf);
	VCFImputedAndUnknownRef(const VCFImputedAndUnknownRef&) = delete;
	VCFImputedAndUnknownRef& operator=(const VCFImputedAndUnknownRef&) = delete;
	~VCFImputedAndUnknownRef();
	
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
	STRVEC imputed_samples() const override { return { samples[2] }; }
	void impute() override;
	
	///// virtual methods for VCFRefFillable /////
	void fill_each(std::size_t i, std::size_t k, const Table& h_table);
	
	///// non-virtual methods /////
	void clear_records() { records.clear(); }
};
#endif
