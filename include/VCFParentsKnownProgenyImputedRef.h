#ifndef __VCFPARENTSKNOWNPROGENYIMPUTEDREF
#define __VCFPARENTSKNOWNPROGENYIMPUTEDREF

#include "VCFRefFillable.h"
#include "ParentsRefImputerByProgeny.h"


//////////////////// VCFParentsKnownProgenyImputedRef ////////////////////

class VCFParentsKnownProgenyImputedRef : public VCFRefFillable {
	const std::vector<VCFFamilyRecord *>	records;
	const std::size_t	NH;
	ParentsRefImputerByProgeny	imputer;
	
public:
	VCFParentsKnownProgenyImputedRef(const STRVEC& s,
						const std::vector<VCFFamilyRecord *>& records,
						const std::vector<std::vector<int>>& ref_haps_mat,
						const std::vector<std::vector<int>>& ref_haps_pat,
						const Map& map_, double w,
						const std::vector<std::size_t>& deep_ids,
						const VCFSmall *vcf);
	VCFParentsKnownProgenyImputedRef(
					const VCFParentsKnownProgenyImputedRef&) = delete;
	VCFParentsKnownProgenyImputedRef&
					operator=(const VCFParentsKnownProgenyImputedRef&) = delete;
	~VCFParentsKnownProgenyImputedRef();
	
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
	STRVEC imputed_samples() const override {
		return { samples[0], samples[1] };
	}
	std::size_t amount() const override;
	
	///// virtual methods for VCFRefFillable /////
	void fill_each(std::size_t i, std::size_t k, const Table& h_table);
};
#endif
