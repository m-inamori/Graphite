#ifndef __VCFLARGENOREF
#define __VCFLARGENOREF

#include "VCF.h"
#include "VCFFamily.h"
#include "VCFImputable.h"
#include "VCFRefFillable.h"
#include "ParentNoRefImputer.h"
#include "ParentRefImputer.h"
#include "ProgenyRefImputer.h"

class Map;


//////////////////// VCFLargeNoRef ////////////////////

class VCFLargeNoRef : public VCFFamilyBase,
						public VCFImputable, public VCFRefFillable {
	std::vector<VCFFamilyRecord *>	records;
	ParentNoRefImputer	mat_imputer;
	ParentRefImputer	pat_imputer;
	ProgenyRefImputer	prog_imputer;
	
public:
	VCFLargeNoRef(const STRVEC& samples,
					const std::vector<VCFFamilyRecord *>& rs, const Map& map_,
					const std::vector<std::vector<int>>& ref_haps,
					const std::vector<std::size_t>& deep_ids, double w,
					const VCFSmall *orig_vcf):
				VCFFamilyBase(samples, orig_vcf),
				VCFImputable(),
				VCFRefFillable(deep_ids),
				records(rs),
				mat_imputer(records, map_, true, ref_haps, deep_ids, w),
				pat_imputer(records, map_, false, ref_haps, deep_ids, w),
				prog_imputer(records, map_, deep_ids, w) { }
	VCFLargeNoRef(const VCFLargeNoRef&) = delete;
	VCFLargeNoRef& operator=(const VCFLargeNoRef&) = delete;
	~VCFLargeNoRef();
	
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
	STRVEC imputed_samples() const override { return samples; }
	void impute() override;
	
	///// virtual methods for VCFRefFillable /////
	void fill_each(std::size_t i, std::size_t k, const Table& h_table);
	
	///// non-virtual methods /////
	int ref_allele(int h, std::size_t i) const {
		return mat_imputer.ref_allele(h, i);
	}
	
	int gt_from_ref(std::size_t i, int h1, int h2) const {
		return Genotype::from_alleles(ref_allele(h1, i), ref_allele(h2, i));
	}
};

#endif
