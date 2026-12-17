#ifndef __PARENTPROGENYIMPUTEDFAMILYREF
#define __PARENTPROGENYIMPUTEDFAMILYREF

#include <vector>
#include <string>

class VCFSmall;
class VCFGenoBase;
class VCFGeno;
class VCFOneParentProgenyImputedRef;
class VCFFamilyRecord;
class KnownFamily;
class Map;
class OptionSmall;


//////////////////// ParentProgenyImputedFamilyRef ////////////////////

namespace ParentProgenyImputedFamilyRef {
	bool is_small(std::size_t NH, std::size_t M,
					std::size_t L, std::size_t P, const OptionSmall& op);
	std::size_t compute_upper_num_progenies(std::size_t NH, std::size_t M,
						std::size_t L, std::size_t P, const OptionSmall& op);
	std::vector<std::string> reduce_progenies(
								const std::vector<std::size_t>& imputed_indices,
								std::size_t num_families,
								const std::vector<std::vector<int>>& ref_haps,
								const KnownFamily *f, const OptionSmall& op);
	bool is_deep(VCFFamilyRecord *record,
						const std::vector<std::size_t>& imputed_indices);
	std::vector<std::size_t> collect_deep_ids(
							const std::vector<VCFFamilyRecord *>& records,
							const std::vector<std::size_t>& imputed_indices);
	VCFOneParentProgenyImputedRef *create_family_vcf(
							const KnownFamily *family,
							const std::vector<VCFFamilyRecord *>& records,
							std::size_t num_families,
							const std::vector<std::vector<int>>& ref_haps,
							const std::vector<std::size_t>& imputed_indices,
							const VCFSmall *orig_vcf,
							const OptionSmall& op);
	VCFGeno *impute(const VCFSmall *orig_vcf,
					const VCFGenoBase *phased_vcf,
					const std::vector<std::vector<int>>& ref_haps,
					const std::vector<const KnownFamily *>& families,
					const std::vector<std::vector<std::size_t>>& imputed_inds,
					const OptionSmall& op);
};
#endif
