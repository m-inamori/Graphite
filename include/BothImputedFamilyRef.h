#ifndef __BOTHIMPUTEDFAMILYREF
#define __BOTHIMPUTEDFAMILYREF

#include <vector>
#include "VCF.h"

class VCFFamilyRecord;
class KnownFamily;
class OptionSmall;


//////////////////// BothImputedFamilyRef ////////////////////

namespace BothImputedFamilyRef {
	bool is_deep(const VCFFamilyRecord *record);
	std::vector<std::size_t> collect_deep_ids(
								const std::vector<VCFFamilyRecord *>& records);
	// Is the computational cost sufficiently small even when using ref in HMM?
	VCFGeno *impute(const VCFSmall *orig_vcf,
					const VCFGenoBase *phased_vcf,
					const std::vector<const KnownFamily *>& families,
					const OptionSmall& op);
};
#endif
