#ifndef __VCFLARGEBOTHREF
#define __VCFLARGEBOTHREF

#include "VCFFamily.h"
#include "VCFImputable.h"
#include "VCFRefFillable.h"
#include "ProgenyRefImputer.h"

class Map;


//////////////////// VCFLargeBothRef ////////////////////

class VCFLargeBothRef : public VCFFamilyBase,
						public VCFImputable, public VCFRefFillable {
	const std::vector<VCFFamilyRecord *>	records;
	ProgenyRefImputer	imputer;
	
public:
	VCFLargeBothRef(const STRVEC& samples,
					const std::vector<VCFFamilyRecord *>& rs,
					const Map& map_,
					const std::vector<std::size_t>& deep_ids,
					double w, const VCFSmall *orig_vcf):
										VCFFamilyBase(samples, orig_vcf),
										VCFImputable(),
										VCFRefFillable(deep_ids),
										records(rs),
										imputer(records, map_, deep_ids, w) { }
	~VCFLargeBothRef();
	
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
	std::size_t amount() const override { return 1; }
	STRVEC imputed_samples() const override;
	void impute() override;
	
	///// virtual methods for VCFRefFillable /////
	// Fill the region from first to last
	// using the haplotype of the k-th deep record.
	void fill_each(std::size_t i, std::size_t k, const Table& h_table);
};

#endif
