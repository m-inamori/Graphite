#ifndef __VCFSELFNOIMPUTEDREF
#define __VCFSELFNOIMPUTEDREF

#include <vector>
#include "GenoRecord.h"
#include "VCFRefSelfFillable.h"
#include "SelfRefImputer.h"
#include "VCFGeno.h"
#include "Map.h"

class Map;


//////////////////// VCFSelfNoImputedRef ////////////////////

class VCFSelfNoImputedRef : public VCFRefSelfFillable {
	const std::vector<GenoRecord *>	records;
	SelfRefImputer	imputer;
	
public:
	VCFSelfNoImputedRef(const STRVEC& s, const std::vector<GenoRecord *>& records,
								const std::vector<std::vector<int>>& ref_hs,
								const Map& map_,
								const std::vector<std::size_t>& deep_ids,
								double w, const VCFSmall *vcf);
	VCFSelfNoImputedRef(const VCFSelfNoImputedRef&) = delete;
	VCFSelfNoImputedRef& operator=(const VCFSelfNoImputedRef&) = delete;
	~VCFSelfNoImputedRef();
	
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
};
#endif
