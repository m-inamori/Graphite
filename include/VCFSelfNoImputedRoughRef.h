#ifndef __VCFSELFNOIMPUTEDROUGHREF
#define __VCFSELFNOIMPUTEDROUGHREF

#include <vector>
#include "VCFGeno.h"
#include "VCFRefSelfFillable.h"
#include "SelfParentRefImputerLessImputed.h"
#include "SelfProgenyRefImputer.h"

class VCFSmall;
class GenoRecord;
class Map;


//////////////////// VCFSelfNoImputedRoughRef ////////////////////

class VCFSelfNoImputedRoughRef : public VCFRefSelfFillable {
	const std::vector<GenoRecord *>	records;
	SelfParentRefImputerLessImputed	parent_imputer;
	SelfProgenyRefImputer			prog_imputer;
	
public:
	VCFSelfNoImputedRoughRef(const STRVEC& s,
							const std::vector<GenoRecord *>& records,
							const std::vector<std::vector<int>>& ref_hs,
							const Map& map_,
							const std::vector<std::size_t>& deep_ids,
							double w, const VCFSmall *vcf);
	VCFSelfNoImputedRoughRef(const VCFSelfNoImputedRoughRef&) = delete;
	VCFSelfNoImputedRoughRef& operator=(const VCFSelfNoImputedRoughRef&) = delete;
	~VCFSelfNoImputedRoughRef();
	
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
