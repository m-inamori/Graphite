#ifndef __VCFSELF
#define __VCFSELF

#include <vector>
#include "GenoRecord.h"
#include "VCFGeno.h"


//////////////////// VCFSelfRecord ////////////////////

class VCFSelfRecord : public GenoRecord {
public:
	VCFSelfRecord(ll pos, const std::vector<int>& geno) :
										GenoRecord(pos, geno) { }
	VCFSelfRecord(const VCFSelfRecord&) = delete;
	VCFSelfRecord& operator=(const VCFSelfRecord&) = delete;
	~VCFSelfRecord() { }
	
	int parent_gt() const { return geno[0]; }
	int unphased_parent() const { return unphased(0); }
	bool is_parent_ref_homo() const { return is_ref_homo(0); }
	bool is_parent_alt_homo() const { return is_alt_homo(0); }
	bool is_parent_hetero() const { return is_hetero(0); }
	bool is_parent_NA() const { return is_NA(0); }
	int get_parent_allele(std::size_t j) const { return get_allele(0, j); }
	std::vector<int> progeny_gts() const;
	std::size_t num_progenies() const { return geno.size() - 1; }
	
public:
	static std::vector<int> extract_sample_genotypes(
								std::size_t c,
								const std::vector<VCFSelfRecord *>& records);
};


//////////////////// VCFSelfBase ////////////////////

class VCFSelfBase : public VCFGenoBase {
public:
	VCFSelfBase(const STRVEC& samples, const VCFSmall *orig_vcf) :
									VCFGenoBase(samples, orig_vcf) { }
	VCFSelfBase(const VCFSelfBase&) = delete;
	VCFSelfBase& operator=(const VCFSelfBase&) = delete;
	virtual ~VCFSelfBase() { }
	
	virtual VCFSelfRecord *get_self_record(std::size_t i) const = 0;
	
	std::size_t num_progenies() const { return num_samples() - 1; }
	STRVEC get_progeny() const;
};


//////////////////// VCFSelf ////////////////////

class VCFSelf : public VCFSelfBase {
	std::vector<VCFSelfRecord *>	records;
	
public:
	VCFSelf(const STRVEC& samples, const std::vector<VCFSelfRecord *>& rs,
													const VCFSmall *orig_vcf) :
									VCFSelfBase(samples, orig_vcf),
									records(rs) { }
	VCFSelf(const VCFSelf&) = delete;
	VCFSelf& operator=(const VCFSelf&) = delete;
	~VCFSelf() { }
	
	///// virtual methods for VCFGenoBase /////
	std::size_t size() const override { return records.size(); }
	GenoRecord *get_record(std::size_t i) const override {
		return records[i];
	}
	
	///// virtual methods for VCFSelfBase /////
	VCFSelfRecord *get_self_record(std::size_t i) const override {
		return records[i];
	}
	
	///// non-virtual methods /////
	void clear_records() {
		records.clear();
	}
	
	const std::vector<VCFSelfRecord *>& get_records() const {
		return records;
	}
	
public:
	static VCFSelf *create_by_two_vcfs(const VCFGenoBase *vcf1,
											const VCFSmall *vcf2,
											const STRVEC& samples);
};
#endif
