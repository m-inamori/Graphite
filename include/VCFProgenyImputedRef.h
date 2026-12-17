#ifndef __VCFPROGENYIMPUTEDREF
#define __VCFPROGENYIMPUTEDREF

#include "VCFFamily.h"
#include "VCFImputable.h"
#include "VCFRefFillable.h"
#include "ParentRefImputerByProgeny.h"

class VCFSmall;


//////////////////// VCFProgenyImputedRef ////////////////////

class VCFProgenyImputedRef : public VCFFamilyBase,
								public VCFImputable, public VCFRefFillable {
	const std::vector<VCFFamilyRecord *>	records;
	const bool	should_impute_mat;
	ParentRefImputerByProgeny	imputer;
	
public:
	VCFProgenyImputedRef(const STRVEC& samples,
							const std::vector<VCFFamilyRecord *>& records,
							const std::vector<std::vector<int>>& ref_haps,
							bool should_impute_mat,
							const Map& map_,
							const std::vector<std::size_t>& deep_ids,
							double w,
							const VCFSmall *orig_vcf);
	VCFProgenyImputedRef(const VCFProgenyImputedRef&) = delete;
	VCFProgenyImputedRef& operator=(const VCFProgenyImputedRef&) = delete;
	~VCFProgenyImputedRef();
	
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
	std::size_t amount() const override { return 1; }
	STRVEC imputed_samples() const override {
		return STRVEC(1, samples[should_impute_index()]);
	}
	void impute() override;
	
	///// virtual methods for VCFRefFillable /////
	void fill_each(std::size_t i, std::size_t k, const Table& h_table);
	
	///// non-virtual methods /////
	std::size_t should_impute_index() const {
		return should_impute_mat ? 0 : 1;
	}
};
#endif
