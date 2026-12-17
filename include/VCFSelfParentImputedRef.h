#ifndef __VCFSELFPARENTIMPUTEDREF
#define __VCFSELFPARENTIMPUTEDREF

#include <vector>
#include "VCFSelf.h"
#include "VCFImputable.h"
#include "VCFRefFillable.h"
#include "SelfProgenyRefImputer.h"

class Map;


//////////////////// VCFSelfParentImputedRef ////////////////////

class VCFSelfParentImputedRef : public VCFSelfBase,
								public VCFImputable, public VCFRefFillable {
	const std::vector<VCFSelfRecord *>	records;
	SelfProgenyRefImputer	imputer;
	
public:
	VCFSelfParentImputedRef(const STRVEC& samples,
							const std::vector<VCFSelfRecord *>& records,
							const Map& map_,
							const std::vector<std::size_t>& deep_ids,
							double w, const VCFSmall *orig_vcf);
	VCFSelfParentImputedRef(const VCFSelfParentImputedRef&) = delete;
	VCFSelfParentImputedRef& operator=(const VCFSelfParentImputedRef&) = delete;
	~VCFSelfParentImputedRef();
	
	///// virtual methods for VCFGenoBase /////
	std::size_t size() const override { return records.size(); }
	GenoRecord *get_record(std::size_t i) const override {
		return records[i];
	}
	
	///// virtual methods for VCFSelfBase /////
	VCFSelfRecord *get_self_record(std::size_t i) const override {
		return records[i];
	}
	
	///// virtual methods for VCFImputable /////
	std::size_t amount() const override { return 1; }
	STRVEC imputed_samples() const override { return get_progeny(); }
	void impute() override;
	
	///// virtual methods for VCFRefFillable /////
	void fill_each(std::size_t i, std::size_t k, const Table& h_table) override;
	
private:
	std::size_t num_progenies() const { return get_samples().size() - 1; }
};
#endif
