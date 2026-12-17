#ifndef __BOTHKNOWNFAMILYREF
#define __BOTHKNOWNFAMILYREF

#include <vector>
#include "VCF.h"

class VCFFamily;
class VCFBothKnownRef;
class KnownFamily;
class OptionSmall;


//////////////////// BothKnownFamilyRef ////////////////////

namespace BothKnownFamilyRef {
	bool is_deep(VCFFamilyRecord *record);
	std::vector<std::size_t> collect_deep_ids(
								const std::vector<VCFFamilyRecord *>& records);
	// Is the computational cost sufficiently small even when using ref in HMM?
	bool is_small(std::size_t NH, std::size_t M,
									std::size_t L, const OptionSmall& op);
	std::size_t compute_upper_NH(std::size_t M, std::size_t L,
												const OptionSmall& op);
	VCFBothKnownRef *create_family_vcf(
								const STRVEC& samples,
								const std::vector<VCFFamilyRecord *>& records,
								std::size_t num_families,
								const std::vector<std::vector<int>>& ref_haps,
								const VCFSmall *vcf,
								const OptionSmall& op);
	VCFGeno *impute(const VCFSmall *orig_vcf,
					const VCFGeno *phased_vcf,
					const std::vector<std::vector<int>>& ref_haps,
					const std::vector<const KnownFamily *>& families,
					const OptionSmall& op);
};
#endif
