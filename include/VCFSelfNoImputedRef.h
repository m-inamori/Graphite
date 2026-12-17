#ifndef __VCFSELFNOIMPUTEDREF
#define __VCFSELFNOIMPUTEDREF

#include <vector>
#include "GenoRecord.h"
#include "VCFSelf.h"
#include "VCFImputable.h"
#include "VCFRefFillable.h"
#include "SelfRefImputer.h"
#include "VCFGeno.h"
#include "Map.h"

class Map;


//////////////////// VCFSelfNoImputedRef ////////////////////

class VCFSelfNoImputedRef : public VCFSelfBase,
							public VCFImputable, public VCFRefFillable {
	const std::vector<VCFSelfRecord *>	records;
	SelfRefImputer	imputer;
	
public:
	VCFSelfNoImputedRef(const STRVEC& samples,
						const std::vector<VCFSelfRecord *>& rs,
						const std::vector<std::vector<int>>& ref_hs,
						const Map& map_,
						const std::vector<std::size_t>& deep_ids,
						double w,
						const VCFSmall *orig_vcf) :
								VCFSelfBase(samples, orig_vcf),
								VCFImputable(),
								VCFRefFillable(deep_ids),
								records(rs),
								imputer(records, ref_hs, map_, deep_ids, w) { }
	VCFSelfNoImputedRef(const VCFSelfNoImputedRef&) = delete;
	VCFSelfNoImputedRef& operator=(const VCFSelfNoImputedRef&) = delete;
	~VCFSelfNoImputedRef();
	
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
	STRVEC imputed_samples() const { return samples; }
	void impute() override;
	
	///// virtual methods for VCFRefFillable /////
	void fill_each(std::size_t i, std::size_t k, const Table& h_table) override;
};
#endif
