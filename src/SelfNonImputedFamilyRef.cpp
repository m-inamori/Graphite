#include <algorithm>
#include <cassert>
#include "../include/VCFGeno.h"
#include "../include/SelfNonImputedFamilyRef.h"
#include "../include/VCFSelfNoImputedRef.h"
#include "../include/VCFSelfNoImputedRoughRef.h"
#include "../include/Pedigree.h"
#include "../include/KnownFamily.h"
#include "../include/Genotype.h"
#include "../include/ReferenceHaplotype.h"
#include "../include/OptionSmall.h"
#include "../include/common.h"
#include "../include/RefCommon.h"

using namespace std;


//////////////////// SelfNonImputedFamilyRef ////////////////////

bool SelfNonImputedFamilyRef::is_deep(const GenoRecord *record) {
	for(size_t i = 0; i < record->num_samples(); ++i) {
		if(!record->is_NA(i))
			return true;
	}
	return false;
}

vector<size_t> SelfNonImputedFamilyRef::collect_deep_ids(
									const vector<GenoRecord *>& records) {
	vector<size_t>	deep_ids;
	for(size_t i = 0; i < records.size(); ++i) {
		if(is_deep(records[i]))
			deep_ids.push_back(i);
	}
	return deep_ids;
}

// Is the computational cost sufficiently small even when using ref in HMM?
bool SelfNonImputedFamilyRef::is_small(const STRVEC& samples,
										size_t NH, size_t DM,
										size_t L, const OptionSmall& op) {
	const size_t	N = samples.size() - 1;
	const size_t	R1 = Common::left_shift(NH * NH * (2*NH+2*N-1), N*2);
	if(R1 == std::string::npos)
		return false;
	
	const double	R = R1 / op.precision_ratio;
	return R * DM < 1e8 && R < 1e5 && L * R * DM < 1e9;
}

bool SelfNonImputedFamilyRef::is_small_ref(size_t NH, size_t DM,
											size_t L, const OptionSmall& op) {
	if(NH >= 1000)
		return false;
	
	const double	R = (NH * NH * (2*NH - 1)) / op.precision_ratio;
	return R * DM < 1e8 && R < 1e5 && L * R * DM < 1e9;
}

// upper NH which passes is_small_ref
size_t SelfNonImputedFamilyRef::compute_upper_NH(size_t DM, size_t L,
													const OptionSmall& op) {
	for(size_t NH = 2; ; ++NH) {
		if(!is_small_ref(NH, DM, L, op))
			return NH - 1;
	}
	return 0;	// dummy
}

VCFSelfImputable *SelfNonImputedFamilyRef::create_family_vcf(
											const STRVEC& samples,
											const vector<GenoRecord *>& records,
											size_t num_families,
											const vector<vector<int>>& ref_haps,
											const VCFSmall *vcf,
											const OptionSmall& op) {
	const size_t	lower_NH = 10;
	const size_t	upper_NH = 20;
	const vector<size_t>	deep_ids = collect_deep_ids(records);
	const size_t	DM = deep_ids.size();
	const size_t	NH = compute_upper_NH(DM, num_families, op);
	if(is_small(samples, ref_haps.size(), DM, num_families, op)) {
		return new VCFSelfNoImputedRef(samples, records, ref_haps,
												op.map, deep_ids, 0.01, vcf);
	}
	else if(is_small_ref(ref_haps.size(), DM, num_families, op)) {
		return new VCFSelfNoImputedRoughRef(samples, records, ref_haps,
												op.map, deep_ids, 0.01, vcf);
	}
	else if(NH >= lower_NH) {
		const size_t	NH3 = min(upper_NH, NH);
		const auto	gts = GenoRecord::extract_sample_genotypes(0, records);
		const auto	filtered_ref_haps =
				ReferenceHaplotype::filter_haplotypes(ref_haps, gts, NH3);
		return new VCFSelfNoImputedRoughRef(samples, records,
												filtered_ref_haps,
												op.map, deep_ids, 0.01, vcf);
	}
	else {
		return NULL;
	}
}

VCFGeno *SelfNonImputedFamilyRef::impute(
									const VCFSmall *orig_vcf,
									const VCFGeno *imputed_vcf,
									const vector<vector<int>>& ref_haps,
									const vector<const KnownFamily *>& families,
									const OptionSmall& op) {
	const size_t	N = families.size();
	vector<VCFSelfImputable *>	vcfs;
	for(size_t i = 0; i < N; ++i) {
		const KnownFamily	*family = families[i];
		vector<string>	samples = family->get_samples();
		samples.erase(samples.begin() + 1);		// Remove one of the two parents
		auto	*vcf = VCFGeno::extract_samples(samples, orig_vcf);
		const auto	records = RefCommon::merge_records(imputed_vcf,
															vcf, samples);
		delete vcf;
		auto	*vcf1 = create_family_vcf(samples, records, families.size(),
														ref_haps, orig_vcf, op);
		if(vcf1 != NULL) {
			vcfs.push_back(vcf1);
		}
	}
	
	if(vcfs.empty())
		return NULL;
	
	VCFSelfImputable::impute_VCFs(vcfs, op.num_threads);
	cout << vcfs.size() << " self families have been imputed." << endl;
	vector<const VCFGenoBase *>	vcfs1(vcfs.begin(), vcfs.end());
	auto	*new_vcf = VCFGeno::join(vcfs1, orig_vcf->get_samples());
	Common::delete_all(vcfs);
	return new_vcf;
}
