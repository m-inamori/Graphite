#include "../include/OneKnownFamilyRef.h"
#include "../include/VCFOneParentKnownRef.h"
#include "../include/VCF.h"
#include "../include/VCFImputable.h"
#include "../include/KnownFamily.h"
#include "../include/ReferenceHaplotype.h"
#include "../include/OptionSmall.h"
#include "../include/RefCommon.h"
#include "../include/common.h"

using namespace std;


//////////////////// OneKnownFamilyRef ////////////////////

bool OneKnownFamilyRef::is_deep(VCFFamilyRecord *record,
										bool should_impute_mat) {
	const size_t	index = should_impute_mat ? 0 : 1;
	if(!record->is_NA(index))
		return true;
	
	for(size_t j = 2; j < record->num_samples(); ++j) {
		if(!record->is_NA(j))
			return true;
	}
	
	return false;
}

vector<size_t> OneKnownFamilyRef::collect_deep_ids(
									const vector<VCFFamilyRecord *>& records,
									bool should_impute_mat) {
	vector<size_t>	deep_ids;
	for(size_t i = 0; i < records.size(); ++i) {
		if(is_deep(records[i], should_impute_mat))
			deep_ids.push_back(i);
	}
	return deep_ids;
}

// Is the computational cost sufficiently small even when using ref in HMM?
bool OneKnownFamilyRef::is_small(size_t NH, size_t M,
											size_t L, const OptionSmall& op) {
	if(NH >= 100)
		return false;
	
	const double	R = (NH * NH * (2*NH - 1)) / op.precision_ratio;
	return R * M < 1e8 && R < 1e5 && L * R * M < 1e9;
}

// upper NH which passes is_small
size_t OneKnownFamilyRef::compute_upper_NH(size_t M, size_t L,
												const OptionSmall& op) {
	for(size_t NH = 2; ; ++NH) {
		if(!is_small(NH, M, L, op))
			return NH - 1;
	}
	return 0;	// dummy
}

VCFOneParentKnownRef *OneKnownFamilyRef::create_family_vcf(
									const KnownFamily *family,
									const vector<VCFFamilyRecord *>& records,
									size_t num_families,
									const vector<vector<int>>& ref_haps,
									const VCFSmall *orig_vcf,
									const OptionSmall& op) {
	const size_t	lower_NH = 10;
	const size_t	upper_NH = 20;
	const bool	is_mat_known = family->is_mat_known();
	const size_t	M = ref_haps[0].size();
	const size_t	NH = compute_upper_NH(M, num_families, op);
	const auto	deep_ids = collect_deep_ids(records, is_mat_known);
	if(is_small(ref_haps.size(), ref_haps[0].size(), num_families, op)) {
		return new VCFOneParentKnownRef(family->get_samples(),
										records, ref_haps, is_mat_known,
										op.map, deep_ids, 0.01, orig_vcf);
	}
	else if(NH >= lower_NH) {
		const size_t	NH2 = min(upper_NH, min(ref_haps.size(), NH));
		const size_t	known_index = is_mat_known ? 0 : 1;
		const auto	gts = VCFFamilyRecord::extract_sample_genotypes(
														known_index, records);
		const auto	ref_haps1 =
				ReferenceHaplotype::filter_haplotypes(ref_haps, gts, NH2);
		return new VCFOneParentKnownRef(family->get_samples(), records,
										ref_haps1, is_mat_known,
										op.map, deep_ids, 0.01, orig_vcf);
	}
	else {
		return NULL;
	}
}

VCFGeno *OneKnownFamilyRef::impute(const VCFSmall *orig_vcf,
									const VCFGeno *phased_vcf,
									const vector<vector<int>>& ref_haps,
									const vector<const KnownFamily *>& families,
									const OptionSmall& op) {
	const size_t	N = families.size();
	vector<VCFImputable *>	vcfs;
	vector<VCFGenoBase *>	vcfs_base;
	for(size_t i = 0; i < N; ++i) {
		const KnownFamily	*family = families[i];
		const STRVEC&	samples = family->get_samples();
		auto	*vcf = VCFGeno::extract_samples(samples, orig_vcf);
		const auto	records = RefCommon::merge_family_records(phased_vcf,
																vcf, samples);
		delete vcf;
		auto	*vcf1 = create_family_vcf(family, records,
												N, ref_haps, orig_vcf, op);
		if(vcf1 != NULL) {
			vcfs.push_back(vcf1);
			vcfs_base.push_back(vcf1);
		}
	}
	
	if(vcfs.empty()) {
		return NULL;
	}
	
	// Small VCFs are heavy to process, so it will be parallelized.
	VCFImputable::impute_VCFs(vcfs, op.num_threads);
	
	cout << vcfs.size() << " families whose one parent is known and"
				<< " the other parent is unknown have been imputed." << endl;
	
	// Return the imputed samples.
	const auto	ss = VCFImputable::collect_imputed_samples(vcfs);
	auto	*new_vcf = VCFGeno::join(vcfs_base, ss, orig_vcf->get_samples());
	Common::delete_all(vcfs);
	return new_vcf;
}
