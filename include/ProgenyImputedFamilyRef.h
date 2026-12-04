#ifndef __PROJECTIMPUTEDFAMILYREF
#define __PROJECTIMPUTEDFAMILYREF

#include <vector>
#include <string>

class VCFSmall;
class VCFGenoBase;
class VCFGeno;
class VCFFamilyRecord;
class KnownFamily;
class Map;
class OptionSmall;


//////////////////// ProgenyImputedFamilyRef ////////////////////

namespace ProgenyImputedFamilyRef {
	bool is_deep(VCFFamilyRecord *record, bool should_impute_mat);
	std::vector<std::size_t> collect_deep_ids(
								const std::vector<VCFFamilyRecord *>& records,
								bool should_impute_mat);
	VCFGeno *impute(const VCFSmall *orig_vcf, const VCFGenoBase *imputed_vcf,
				const std::vector<const KnownFamily *>& families,
				const std::vector<std::vector<std::string>>& imputed_progenies,
				const std::vector<std::vector<int>>& ref_haps,
				const OptionSmall& op);
};
#endif
