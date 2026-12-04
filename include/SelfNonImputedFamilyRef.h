#ifndef __SELFNONIMPUTEDFAMILYREF
#define __SELFNONIMPUTEDFAMILYREF

#include <vector>

class GenoRecord;
class VCFSmall;
class VCFGeno;
class VCFSelfImputable;
class Family;
class KnownFamily;
class Map;
class OptionSmall;


//////////////////// SelfNonImputedFamilyRef ////////////////////

namespace SelfNonImputedFamilyRef {
	bool is_deep(const GenoRecord *record);
	std::vector<std::size_t> collect_deep_ids(
									const std::vector<GenoRecord *>& records);
	// Is the computational cost sufficiently small even when using ref in HMM?
	bool is_small(const STRVEC& samples, std::size_t NH, std::size_t DM,
										std::size_t L, const OptionSmall& op);
	bool is_small_ref(std::size_t NH, std::size_t DM,
										std::size_t L, const OptionSmall& op);
	// upper NH which passes is_small_ref
	std::size_t compute_upper_NH(std::size_t DM, std::size_t L,
													const OptionSmall& op);
	VCFSelfImputable *create_family_vcf(
								const STRVEC& samples,
								const std::vector<GenoRecord *>& records,
								std::size_t num_families,
								const std::vector<std::vector<int>>& ref_haps,
								const VCFSmall *vcf,
								const OptionSmall& op);
	VCFGeno *impute(const VCFSmall *orig_vcf,
					const VCFGeno *imputed_vcf,
					const std::vector<std::vector<int>>& ref_haps,
					const std::vector<const KnownFamily *>& families,
					const OptionSmall& op);
}
#endif
