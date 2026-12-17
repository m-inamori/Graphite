#ifndef __VCFSELFREF
#define __VCFSELFREF

#include "VCFSelf.h"
#include "VCFImputable.h"
#include "VCFRefFillable.h"
#include "ProgenySelfRefImputer.h"
#include "Map.h"

class Map;


//////////////////// VCFSelfRef ////////////////////

class VCFSelfRef : public VCFSelfBase,
					public VCFImputable, public VCFRefFillable {
protected:
	std::vector<VCFSelfRecord *>	records;
	ProgenySelfRefImputer	imputer;
	
public:
	VCFSelfRef(const STRVEC& samples,
					const std::vector<VCFSelfRecord *>& rs,
					const std::vector<std::size_t>& deep_ids,
					const Map& map_, double w, const VCFSmall *orig_vcf) :
										VCFSelfBase(samples, orig_vcf),
										VCFImputable(),
										VCFRefFillable(deep_ids),
										records(rs),
										imputer(records, map_, w) { }
	VCFSelfRef(const VCFSelfRef&) = delete;
	VCFSelfRef& operator=(const VCFSelfRef&) = delete;
	~VCFSelfRef();
	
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
	void impute() override;
};
#endif
