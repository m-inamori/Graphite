#ifndef __IMPUTEDANDKNOWNFAMILY
#define __IMPUTEDANDKNOWNFAMILY

#include <array>
#include "VCFImputable.h"
#include "VCFImpFamilyRecord.h"
#include "VCFFillableRecord.h"
#include "TypeDeterminer.h"

class VCFOneParentImputed;
class VCFSmallFillable;
class Family;
class KnownFamily;
class Map;
class OptionSmall;


//////////////////// ImputedAndKnownFamily ////////////////////

namespace ImputedAndKnownFamily {
	// Is the computational cost sufficiently small even when using ref in HMM?
	bool is_small(std::size_t NH, std::size_t M, std::size_t P,
							std::size_t L, const OptionSmall& op);
	bool is_small_ref(std::size_t NH, std::size_t M,
							std::size_t L, const OptionSmall& op);
	std::size_t compute_upper_NH(std::size_t M,
									std::size_t L, const OptionSmall& op);
	VCFPair create_family_vcf(const Family *family,
								const std::vector<VCFFamilyRecord *>& records,
								bool should_impute_mat,
								int num_families,
								const std::vector<std::vector<int>>& ref_haps,
								const VCFSmall *vcf,
								const OptionSmall& op);
	VCFGenoBase *impute_by_parent(
							const VCFSmall *orig_vcf,
							const VCFGeno *imputed_vcf,
							const std::vector<std::vector<int>>& ref_haps,
							const std::vector<const KnownFamily *>& families,
							const STRVEC& non_imputed_parents,
							const OptionSmall& op);
	inline bool compare_record(const GenoRecord *a, const GenoRecord *b) {
		return a->get_pos() < b->get_pos();
	}
};
#endif
