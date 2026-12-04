#ifndef __ONEPHASEDFAMILYREF
#define __ONEPHASEDFAMILYREF

#include <array>
#include "VCFImpFamilyRecord.h"
#include "VCFFillableRecord.h"

class VCFOneParentImputed;
class VCFSmallFillable;
class VCFImputable;
class Family;
class KnownFamily;
class Map;
class OptionSmall;


//////////////////// ImputedAndKnownFamilyRef ////////////////////

namespace ImputedAndKnownFamilyRef {
	bool is_deep(VCFFamilyRecord *record, bool should_impute_mat);
	std::vector<std::size_t> collect_deep_ids(
								const std::vector<VCFFamilyRecord *>& records,
								bool should_impute_mat);
	// Is the computational cost sufficiently small even when using ref in HMM?
	bool is_small(const Family *family, std::size_t M,
								const std::vector<std::vector<int>>& ref_haps,
								int L, const OptionSmall& op);
	bool is_small_ref(std::size_t M,
						const std::vector<std::vector<int>>& ref_haps,
						int L, const OptionSmall& op);
	std::size_t compute_upper_NH(const Family *family,
										std::size_t M, std::size_t L,
										const OptionSmall& op);
	VCFImputable *create_family_vcf(
								const Family *family,
								const std::vector<VCFFamilyRecord *>& records,
								bool should_impute_mat,
								int num_families,
								const std::vector<std::vector<int>>& ref_haps,
								const VCFSmall *orig_vcf,
								const OptionSmall& op);
	
	VCFGeno *impute(const VCFSmall *orig_vcf,
						const VCFGeno *phased_vcf,
						const std::vector<std::vector<int>>& ref_haps,
						const std::vector<const KnownFamily *>& families,
						const STRVEC& non_imputed_parents,
						const OptionSmall& op);
};
#endif
