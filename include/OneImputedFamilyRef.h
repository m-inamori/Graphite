#ifndef __ONEIMPUTEDFAMILYREF
#define __ONEIMPUTEDFAMILYREF

#include <vector>

class VCFSmall;
class VCFGeno;
class VCFFamilyRecord;
class KnownFamily;
class OptionSmall;


//////////////////// OneImputedFamilyRef ////////////////////

namespace OneImputedFamilyRef {
	bool is_deep(VCFFamilyRecord *record);
	std::vector<std::size_t> collect_deep_ids(
								const std::vector<VCFFamilyRecord *>& records);
	VCFGeno *impute(const VCFSmall *orig_vcf, const VCFGeno *imputed_vcf,
							const std::vector<std::vector<int>>& ref_haps,
							const std::vector<const KnownFamily *>& families,
							const OptionSmall& op);
};
#endif
