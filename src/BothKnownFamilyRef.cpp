#include <algorithm>
#include <cassert>
#include "../include/VCFFamily.h"
#include "../include/BothKnownFamilyRef.h"
#include "../include/VCFBothKnownRef.h"
#include "../include/Pedigree.h"
#include "../include/KnownFamily.h"
#include "../include/ReferenceHaplotype.h"
#include "../include/OptionSmall.h"
#include "../include/RefCommon.h"
#include "../include/common.h"

using namespace std;


//////////////////// BothKnownFamilyRef ////////////////////

bool BothKnownFamilyRef::is_deep(VCFFamilyRecord *record) {
	for(size_t j = 0; j < record->num_samples(); ++j) {
		if(!record->is_NA(j))
			return true;
	}
	
	return false;
}

vector<size_t> BothKnownFamilyRef::collect_deep_ids(
									const vector<VCFFamilyRecord *>& records) {
	vector<size_t>	deep_ids;
	for(size_t i = 0; i < records.size(); ++i) {
		if(is_deep(records[i]))
			deep_ids.push_back(i);
	}
	return deep_ids;
}

// Is the computational cost sufficiently small even when using ref in HMM?
bool BothKnownFamilyRef::is_small(size_t NH, size_t M,
											size_t L, const OptionSmall& op) {
	if(NH >= 10000)
		return false;
	
	const double	R = (NH * NH * (2*NH - 1)) / op.precision_ratio;
	return R * M < 1e8 && R < 1e5 && L * R * M < 1e9;
}

// upper NH which passes is_small
size_t BothKnownFamilyRef::compute_upper_NH(size_t M, size_t L,
												const OptionSmall& op) {
	for(size_t NH = 2; ; ++NH) {
		if(!is_small(NH, M, L, op))
			return NH - 1;
	}
	return 0;	// dummy
}

VCFBothKnownRef *BothKnownFamilyRef::create_family_vcf(
								const STRVEC& samples,
								const vector<VCFFamilyRecord *>& records,
								size_t num_families,
								const vector<vector<int>>& ref_haps,
								const VCFSmall *orig_vcf,
								const OptionSmall &op) {
	const size_t	lower_NH = 10;
	const size_t	upper_NH = 20;
	const size_t	M = records.size();
	const size_t	NH = compute_upper_NH(M, num_families, op);
	const auto	deep_ids = collect_deep_ids(records);
	if(is_small(ref_haps.size(), M, num_families, op)) {
		return new VCFBothKnownRef(samples, records,
											 ref_haps, ref_haps,
											 op.map, deep_ids, 0.01, orig_vcf);
	}
	else if(NH >= lower_NH) {
		const size_t	NH2 = min(upper_NH, min(ref_haps.size(), NH));
		const auto	gts_mat = VCFFamilyRecord::extract_sample_genotypes(
																	0, records);
		const auto	gts_pat = VCFFamilyRecord::extract_sample_genotypes(
																	1, records);
		const auto	ref_haps_mat =
			ReferenceHaplotype::filter_haplotypes(ref_haps, gts_mat, NH2);
		const auto	ref_haps_pat =
			ReferenceHaplotype::filter_haplotypes(ref_haps, gts_pat, NH2);
		return new VCFBothKnownRef(samples, records,
										 ref_haps_mat, ref_haps_pat,
										 op.map, deep_ids, 0.01, orig_vcf);
	}
	else {
		return NULL;
	}
}

VCFGeno *BothKnownFamilyRef::impute(const VCFSmall *orig_vcf,
									const VCFGeno *phased_vcf,
									const vector<vector<int>>& ref_haps,
									const vector<const KnownFamily *>& families,
									const OptionSmall& op) {
	vector<VCFImputable *>	vcfs_imp;
	vector<VCFGenoBase *>	vcfs_base;
	for(auto p = families.begin(); p != families.end(); ++p) {
		const KnownFamily	*family = *p;
		const auto&	samples = family->get_samples();
		const VCFGeno	*vcf = VCFGeno::extract_samples(samples, orig_vcf);
		auto	records = RefCommon::merge_family_records(
													phased_vcf, vcf, samples);
		auto	*vcf1 = create_family_vcf(samples, records, families.size(),
														ref_haps, orig_vcf, op);
		if(vcf1 != NULL) {
			vcfs_imp.push_back(vcf1);
			vcfs_base.push_back(vcf1);
		}
		else {
			Common::delete_all(records);
		}
		delete vcf;
	}
	
	if(vcfs_imp.empty())
		return NULL;
	
	// Small VCFs are heavy to process, so it will be parallelized.
	VCFImputable::impute_VCFs(vcfs_imp, op.num_threads);
	cout << vcfs_imp.size()
			<< " both parent known families have been imputed." << endl;
	const auto	ss = VCFImputable::collect_imputed_samples(vcfs_imp);
	auto	*new_vcf = VCFGeno::join(vcfs_base, ss, orig_vcf->get_samples());
	Common::delete_all(vcfs_imp);
	return new_vcf;
}
