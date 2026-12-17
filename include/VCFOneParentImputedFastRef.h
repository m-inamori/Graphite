#ifndef __VCFONEPARENTIMPUTEDFASTREF
#define __VCFONEPARENTIMPUTEDFASTREF

#include "VCFImputable.h"
#include "ParentProgenyImputer.h"
#include "Map.h"

class VCFFillableRecord;
class VCFFillable;


//////////////////// VCFOneParentImputedFastRef ////////////////////

class VCFOneParentImputedFastRef : public VCFFamilyBase, public VCFImputable {
	const std::vector<VCFFamilyRecord *>	records;
	const bool	should_impute_mat;
	const Map& gmap;
	
public:
	VCFOneParentImputedFastRef(const STRVEC& samples,
								const std::vector<VCFFamilyRecord *>& rs,
								bool should_impute_mat_,
								const Map& map_,
								const VCFSmall *orig_vcf) :
										VCFFamilyBase(samples, orig_vcf).
										VCFImputable(),
										records(rs),
										should_impute_mat(should_impute_mat_),
										gmap(map_) { }
	
	VCFOneParentImputedFastRef(const VCFOneParentImputedFastRef&) = delete;
	VCFOneParentImputedFastRef&
					operator=(const VCFOneParentImputedFastRef&) = delete;
	~VCFOneParentImputedFastRef();
	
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
	STRVEC imputed_samples() const override;
	void impute() override;
	
private:
	std::array<std::vector<VCFFillableRecord *>, 4> classify_records();
	VCFImputable *create(const std::vector<VCFFillableRecord *>& rs,
													bool is_mat_hetero) const;
	VCFFillable *merge_vcf(
			const std::array<std::vector<VCFFillableRecord *>, 4>& rss) const;
	
private:
	static bool compare_record(const GenoRecord *a, const GenoRecord *b);
};
#endif
