#ifndef __VCFONEPARENTIMPUTEDREF
#define __VCFONEPARENTIMPUTEDREF

#include "VCFFamily.h"
#include "VCFImputable.h"
#include "VCFRefFillable.h"
#include "KnownParentRefImputer.h"
#include "Map.h"


//////////////////// VCFOneParentKnownRef ////////////////////

class VCFOneParentKnownRef :  public VCFFamilyBase,
								public VCFImputable, public VCFRefFillable {
	const std::vector<VCFFamilyRecord *>	records;
	const bool is_mat_known;
	KnownParentRefImputer	imputer;
	
public:
	VCFOneParentKnownRef(const STRVEC& samples,
						const std::vector<VCFFamilyRecord *>& rs,
						const std::vector<std::vector<int>>& ref_haps,
						bool is_mat_known_,
						const Map& map_,
						const std::vector<std::size_t>& deep_ids,
						double w,
						const VCFSmall *orig_vcf) :
				VCFFamilyBase(samples, orig_vcf),
				VCFImputable(),
				VCFRefFillable(deep_ids),
				records(rs),
				is_mat_known(is_mat_known_),
				imputer(records, is_mat_known, ref_haps, map_, deep_ids, w) { }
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
	void fill_each(std::size_t i, std::size_t k, const Table& h_table) override;
};
#endif
