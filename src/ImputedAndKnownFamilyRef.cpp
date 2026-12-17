#include <algorithm>

#include "../include/ImputedAndKnownFamilyRef.h"
#include "../include/ImputedAndKnownFamily.h"
#include "../include/VCFImputable.h"
#include "../include/VCFOneParentImputedRef.h"
#include "../include/VCFOneParentImputedRoughRef.h"
#include "../include/VCFOneParentImputedFast.h"
#include "../include/Pedigree.h"
#include "../include/KnownFamily.h"
#include "../include/ReferenceHaplotype.h"
#include "../include/OptionSmall.h"
#include "../include/RefCommon.h"
#include "../include/common.h"

using namespace std;


//////////////////// ImputedAndKnownFamilyRef ////////////////////

bool ImputedAndKnownFamilyRef::is_deep(VCFFamilyRecord *record,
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

vector<size_t> ImputedAndKnownFamilyRef::collect_deep_ids(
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
bool ImputedAndKnownFamilyRef::is_small(const Family *family, size_t M,
										const vector<vector<int>>& ref_haps,
										int L, const OptionSmall& op) {
	const size_t	N = family->num_progenies();
	if(N > 2)
		return false;
	
	const size_t	NH = ref_haps.size();
	if(NH >= 100)
		return false;
	
	const double	R = (NH * NH * (2*NH+2*N-1) << (N*2)) / op.precision_ratio;
	return R * M < 1e8 && R < 1e5 && L * R * M < 1e9;
}

bool ImputedAndKnownFamilyRef::is_small_ref(size_t M,
											const vector<vector<int>>& ref_haps,
											int L, const OptionSmall& op) {
	const size_t	NH = ref_haps.size();
	if(NH >= 40)
		return false;
	
	const double	R = (NH * NH * (2*NH - 1)) / op.precision_ratio;
	return R * M < 1e8 && R < 1e5 && L * R * M < 1e9;
}

size_t ImputedAndKnownFamilyRef::compute_upper_NH(const Family *family,
													size_t M, size_t L,
													const OptionSmall& op) {
	size_t	NH;
	for(NH = 2; ; ++NH) {
		const double	R = (NH * NH * (2*NH - 1)) / op.precision_ratio;
		if(!(R * M < 1e8 && R < 1e5 && L * R * M < 1e9))
			break;
	}
	return NH - 1;
}

VCFPair ImputedAndKnownFamilyRef::create_family_vcf(
									const Family *family,
									const vector<VCFFamilyRecord *>& records,
									bool should_impute_mat,
									int num_families,
									const vector<vector<int>>& ref_haps,
									const VCFSmall *orig_vcf,
									const OptionSmall& op) {
	const auto	deep_ids = collect_deep_ids(records, should_impute_mat);
	const size_t	DM = deep_ids.size();
	const size_t	lower_NH = 10;
	const size_t	upper_NH = 20;
	const size_t	NH = compute_upper_NH(family, DM, num_families, op);
	if(is_small(family, DM, ref_haps, num_families, op)) {
		auto	vcf = new VCFOneParentImputedRef(family->get_samples(),
													records, ref_haps,
													should_impute_mat, op.map,
													0.01, deep_ids, orig_vcf);
		return { vcf, vcf };
	}
	else if(is_small_ref(DM, ref_haps, num_families, op)) {
		auto	vcf = new VCFOneParentImputedRoughRef(family->get_samples(),
														records, ref_haps,
														should_impute_mat,
														op.map, deep_ids,
														0.01, orig_vcf);
		return { vcf, vcf };
	}
	else if(NH >= lower_NH) {
		const size_t	NH3 = min(upper_NH, min(ref_haps.size(), NH));
		size_t	known_index = should_impute_mat ? 0 : 1;
		const auto	gts = VCFFamilyRecord::extract_sample_genotypes(
														known_index, records);
		// If ref_haps doesn't exist, create it. If it does, reuse it.
		const auto	filtered_ref_haps =
					ReferenceHaplotype::filter_haplotypes(ref_haps, gts, NH3);
		auto	vcf = new VCFOneParentImputedRoughRef(family->get_samples(),
														records,
														filtered_ref_haps,
														should_impute_mat,
														op.map, deep_ids,
														0.01, orig_vcf);
		return { vcf, vcf };
	}
	else {
		auto	vcf = new VCFOneParentImputedFast(family->get_samples(),
															records,
															should_impute_mat,
															op.map, orig_vcf);
		return { vcf, vcf };
	}
}

VCFGeno *ImputedAndKnownFamilyRef::impute(
									const VCFSmall *orig_vcf,
									const VCFGeno *phased_vcf,
									const vector<vector<int>>& ref_haps,
									const vector<const KnownFamily *>& families,
									const STRVEC& non_imputed_parents,
									const OptionSmall& op) {
	const size_t	N = families.size();
	if(N == 0)
		return NULL;
	
	vector<VCFImputable *>	vcfs(N);
	vector<VCFGenoBase *>	vcfs_base(N);
	for(size_t i = 0; i < N; ++i) {
		const KnownFamily	*family = families[i];
		const auto&	samples = family->get_samples();
		auto	*vcf = VCFGeno::extract_samples(samples, orig_vcf);
		auto	records = RefCommon::merge_family_records(phased_vcf,
															vcf, samples);
		const bool	is_mat_imputed = std::find(non_imputed_parents.begin(),
											   non_imputed_parents.end(),
											   family->get_pat())
										== non_imputed_parents.end();
		const auto	pair = create_family_vcf(family, records, is_mat_imputed,
													N, ref_haps, orig_vcf, op);
		vcfs[i] = pair.imp;
		vcfs_base[i] = pair.base;
		delete vcf;
	}
	
	// Small VCFs are heavy to process, so it will be parallelized.
	VCFImputable::impute_VCFs(vcfs, op.num_threads);
	cout << N << " families whose one parent is imputed and the other parent"
									<< " is known have been imputed." << endl;
	const auto	ss = VCFImputable::collect_imputed_samples(vcfs);
	auto	*new_vcf = VCFGeno::join(vcfs_base, ss, orig_vcf->get_samples());
	Common::delete_all(vcfs);
	return new_vcf;
}
