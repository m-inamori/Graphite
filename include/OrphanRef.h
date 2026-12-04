#ifndef __ORPHANREF
#define __ORPHANREF

#include "VCF.h"

class GenoRecord;
class VCFGenoBase;
class VCFGeno;
class OptionSmall;


//////////////////// OrphanRef ////////////////////

namespace OrphanRef {
	bool is_deep(const GenoRecord *record);
	std::vector<std::size_t> collect_deep_ids(
								const std::vector<GenoRecord *>& records);
	// Is the computational cost sufficiently small even when using ref in HMM?
	bool is_small(std::size_t NH, size_t DM, const OptionSmall& op);
	// upper NH which passes is_small
	std::size_t compute_upper_NH(std::size_t DM, const OptionSmall& op);
	VCFGenoBase *impute_samples(const STRVEC& samples,
								const std::vector<GenoRecord *>& records,
								const std::vector<std::vector<int>>& ref_haps,
								const VCFSmall *vcf,
								const OptionSmall& op);
	VCFGenoBase *impute(const std::vector<std::string>& samples,
							const VCFSmall *orig_vcf,
							const std::vector<std::vector<int>>& ref_haps,
							const VCFGeno *phased_vcf,
							const OptionSmall& op);
};
#endif
