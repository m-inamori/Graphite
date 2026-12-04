#ifndef __VCFSELFPARENTIMPUTEDREF
#define __VCFSELFPARENTIMPUTEDREF

#include <vector>
#include "VCFRefSelfFillable.h"
#include "SelfProgenyRefImputer.h"

class Map;


//////////////////// VCFSelfParentImputedRef ////////////////////

class VCFSelfParentImputedRef : public VCFRefSelfFillable {
	const std::vector<GenoRecord *>	records;
	SelfProgenyRefImputer	imputer;
	
public:
	VCFSelfParentImputedRef(const STRVEC& s,
							const std::vector<GenoRecord *>& records,
							const Map& map_,
							const std::vector<std::size_t>& deep_ids,
							double w, const VCFSmall *vcf);
	VCFSelfParentImputedRef(const VCFSelfParentImputedRef&) = delete;
	VCFSelfParentImputedRef& operator=(const VCFSelfParentImputedRef&) = delete;
	~VCFSelfParentImputedRef();
	
	///// virtual methods for VCFGenoBase /////
	std::size_t size() const override { return records.size(); }
	GenoRecord *get_record(std::size_t i) const override {
		return records[i];
	}
	
	///// virtual methods for VCFSelfImputable /////
	std::size_t amount() const override { return 1; }
	void impute() override;
	
	///// virtual methods for VCFRefSelfFillable /////
	void fill_each(std::size_t i, std::size_t k, const Table& h_table) override;
	
private:
	std::size_t num_progenies() const { return get_samples().size() - 1; }
};
#endif
