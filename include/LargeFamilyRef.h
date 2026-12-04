#ifndef __LARGEFAMILYREF
#define __LARGEFAMILYREF

#include <vector>

class VCFSmall;
class VCFGeno;
class VCFFamilyBase;
class VCFImputable;
class VCFFamilyRecord;
class KnownFamily;
class Map;
class Option;


//////////////////// LargeFamilyRef ////////////////////

namespace LargeFamilyRef {
	bool is_deep(const VCFFamilyRecord *record,
									bool is_mat_ref, bool is_pat_ref);
	std::vector<std::size_t> collect_deep_ids(
								const std::vector<VCFFamilyRecord *>& records,
								bool is_mat_ref, bool is_pat_ref);
	VCFImputable *create_family_vcf(const VCFFamilyBase *vcf_family,
									const VCFGeno *ref_vcf,
									const VCFSmall *orig_vcf, const Map& gmap);
	VCFGeno *impute(const std::vector<const KnownFamily *>& families,
					const VCFSmall *orig_vcf,
					const VCFGeno *ref_vcf,
					const Map& gmap, const Option& option);
}
#endif
