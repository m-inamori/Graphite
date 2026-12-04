#ifndef __VCFORPHANROUGHREF
#define __VCFORPHANROUGHREF

#include "VCFRefSelfFillable.h"
#include "OrphanRefImputer.h"

class VCFSmall;
class Map;


//////////////////// VCFOrphanRoughRef ////////////////////

class VCFOrphanRoughRef : public VCFRefSelfFillable {
public:
	struct ConfigThread {
		std::size_t	first;
		std::size_t	num_threads;
		std::vector<std::vector<int>>&	hs_table;
		VCFOrphanRoughRef	*vcf;
		
		ConfigThread(std::size_t i, std::size_t n,
					 std::vector<std::vector<int>>& hs_table_,
					 VCFOrphanRoughRef *vcf_) :
					 first(i), num_threads(n),
					 hs_table(hs_table_),
					 vcf(vcf_)
					 { }
	};
	
private:
	std::vector<GenoRecord *>	records;
	std::vector<OrphanRefImputer *>	imputers;
	
public:
	VCFOrphanRoughRef(const STRVEC& s, const std::vector<GenoRecord *>& records,
			const std::vector<std::vector<std::vector<int>>>& ref_haps_table,
			const Map& map_, const std::vector<std::size_t>& deep_ids,
			double w, const VCFSmall *vcf);
	VCFOrphanRoughRef(const VCFOrphanRoughRef&) = delete;
	VCFOrphanRoughRef& operator=(const VCFOrphanRoughRef&) = delete;
	~VCFOrphanRoughRef();
	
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
	std::size_t DM() const { return imputers[0]->DM(); }
	std::vector<int> impute_each(std::size_t i);
	void impute(int num_threads);
	
private:
	std::vector<OrphanRefImputer *> create_imputers(
			const std::vector<std::vector<std::vector<int>>>& ref_haps_table,
			const Map& map_,
			const std::vector<std::size_t>& deep_ids, double w);
	
public:
	static void *impute_small_in_thread(void *config);
};
#endif
