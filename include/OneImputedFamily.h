#ifndef __ONEIMPUTEDFAMILY
#define __ONEIMPUTEDFAMILY

#include <vector>

class VCFSmallBase;
class VCFSmall;
class VCFGeno;
class VCFImputedAndUnknown;
class VCFFamilyRecord;
class Family;
class KnownFamily;
class Map;
class OptionSmall;


//////////////////// OneImputedFamily ////////////////////

namespace OneImputedFamily {
	VCFImputedAndUnknown *create_family_vcf(
								const KnownFamily *family,
								bool is_mat_imputed,
								const std::vector<VCFFamilyRecord *>& records,
								const std::vector<std::vector<int>>& ref_haps,
								const VCFSmall *vcf,
								const OptionSmall& op);
	VCFGenoBase *impute(const VCFSmall *orig_vcf, const VCFGeno *imputed_vcf,
							const std::vector<std::vector<int>>& ref_haps,
							const std::vector<const KnownFamily *>& families,
							const OptionSmall& op);
};
#endif
