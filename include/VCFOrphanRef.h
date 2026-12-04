#ifndef __VCFORPHANREF
#define __VCFORPHANREF

#include "VCFRefSelfFillable.h"
#include "OrphanRefImputer.h"

class VCFSmall;
class Map;


//////////////////// VCFOrphanRef ////////////////////

// Eventually, stop inheriting from VCFRefSelfFillable.
class VCFOrphanRef : public VCFRefSelfFillable {
public:
	struct ConfigThread {
		std::size_t	first;
		std::size_t	num_threads;
		std::vector<std::vector<int>>&	hs_table;
		VCFOrphanRef	*vcf;
		
		ConfigThread(std::size_t i, std::size_t n,
						std::vector<std::vector<int>>& hs_table_,
						VCFOrphanRef *vcf_) :
					 first(i), num_threads(n),
					 hs_table(hs_table_),
					 vcf(vcf_)
					 { }
	};
	
private:
	std::vector<GenoRecord *>	records;
	OrphanRefImputer	imputer;
	
public:
	VCFOrphanRef(const STRVEC& s, const std::vector<GenoRecord *>& records,
				const std::vector<std::vector<int>>& ref_haps,
				const Map& map_, const std::vector<std::size_t>& deep_ids,
				double w, const VCFSmall *vcf);
	VCFOrphanRef(const VCFOrphanRef&) = delete;
	VCFOrphanRef& operator=(const VCFOrphanRef&) = delete;
	~VCFOrphanRef();
	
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
	
	///// non-virtual methods /////
	std::size_t DM() const { return imputer.DM(); }
	std::vector<int> impute_each(std::size_t i);
	void impute(int T);
	
public:
	static void impute_in_thread(void *config);
};
#endif
