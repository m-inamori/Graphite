#ifndef __VCFSELFPROGENYIMPUTEDREF
#define __VCFSELFPROGENYIMPUTEDREF

#include <vector>
#include "VCF.h"
#include "VCFRefSelfFillable.h"
#include "SelfParentRefImputer.h"
#include "SelfProgenyRefImputer.h"

class Map;


//////////////////// VCFSelfProgenyImputedRef ////////////////////

class VCFSelfProgenyImputedRef : public VCFRefSelfFillable {
	const std::vector<GenoRecord *>	records;
	std::size_t	ic;
	SelfParentRefImputer	parent_imputer;
	SelfProgenyRefImputer	prog_imputer;
	
public:
	VCFSelfProgenyImputedRef(const STRVEC& s,
							const std::vector<GenoRecord *>& records,
							const std::vector<std::vector<int>>& ref_hs,
							std::size_t ic_, const Map& map_,
							const std::vector<std::size_t>& deep_ids,
							double w, const VCFSmall *vcf);
	VCFSelfProgenyImputedRef(const VCFSelfProgenyImputedRef&) = delete;
	VCFSelfProgenyImputedRef&
				operator=(const VCFSelfProgenyImputedRef&) = delete;
	~VCFSelfProgenyImputedRef();
	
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
