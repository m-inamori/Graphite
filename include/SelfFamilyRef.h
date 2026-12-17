#ifndef __SELFFAMILYREF
#define __SELFFAMILYREF

#include <vector>
#include <string>
#include <set>
#include "VCFImputable.h"

class VCFSelfRecord;
class VCFSmall;
class VCFGeno;
class Family;
class KnownFamily;
class OptionSmall;


//////////////////// SelfFamilyRef ////////////////////

namespace SelfFamilyRef {
	std::vector<std::size_t> collect_progeny_indices(
								const Family *family,
								const std::set<std::string>& imputed_samples);
	std::vector<std::size_t> select_indices(
								const KnownFamily *family,
								const std::set<std::string>& imputed_samples);
	STRVEC collect_samples(const KnownFamily *family,
							const std::vector<std::size_t>& indices);
	bool is_deep(const VCFSelfRecord *record,
						const std::vector<std::size_t>& indices,
						bool parent_imputed);
	std::vector<std::size_t> collect_deep_ids(
								const std::vector<VCFSelfRecord *>& records,
								const std::vector<std::size_t>& indices,
								bool parent_imputed);
	VCFSelfRecord *create_record(const VCFSelfRecord *record,
									const std::vector<std::size_t>& indices);
	std::vector<VCFSelfRecord *> create_records(
									const std::vector<VCFSelfRecord *>& records,
									const std::vector<std::size_t>& indices);
	VCFPair create_family_vcf(const VCFSmall *orig_vcf,
								const std::vector<VCFSelfRecord *>& records,
								const std::vector<std::vector<int>>& ref_haps,
								const KnownFamily *family,
								const std::set<std::string>& imputed_samples,
								const OptionSmall& op);
	VCFGeno *impute(const VCFSmall *orig_vcf,
						 const VCFGeno *imputed_vcf,
						 const std::vector<std::vector<int>>& ref_haps,
						 const std::vector<const KnownFamily *>& families,
						 const std::vector<std::string>& imputed_samples,
						 const OptionSmall& op);
};
#endif
