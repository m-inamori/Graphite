#ifndef __ONEKNOWNFAMILYREF
#define __ONEKNOWNFAMILYREF

#include <vector>

class VCFSmall;
class VCFGenoBase;
class VCFGeno;
class VCFOneParentKnownRef;
class VCFFamilyRecord;
class Family;
class KnownFamily;
class OptionSmall;


//////////////////// OneKnownFamilyRef ////////////////////

namespace OneKnownFamilyRef {
	bool is_deep(VCFFamilyRecord *record, bool should_impute_mat);
	std::vector<std::size_t> collect_deep_ids(
								const std::vector<VCFFamilyRecord *>& records,
								bool should_impute_mat);
	// Is the computational cost sufficiently small even when using ref in HMM?
	bool is_small(const std::vector<std::vector<int>>& ref_haps,
												int L, const OptionSmall& op);
	// upper NH which passes is_small
	std::size_t compute_upper_NH(std::size_t M, std::size_t L,
												const OptionSmall& op);
	VCFOneParentKnownRef *create_family_vcf(
								const KnownFamily *family,
								const std::vector<VCFFamilyRecord *>& records,
								std::size_t num_families,
								const std::vector<std::vector<int>>& ref_haps,
								const VCFSmall *orig_vcf,
								const OptionSmall& op);
	const std::size_t	lower_NH = 10;
	VCFGeno *impute(const VCFSmall *orig_vcf, const VCFGeno *phased_vcf,
						const std::vector<std::vector<int>>& ref_haps,
						const std::vector<const KnownFamily *>& families,
						const OptionSmall& op);
};
#endif
