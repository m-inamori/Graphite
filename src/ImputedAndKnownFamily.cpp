#include <algorithm>
#include <cassert>
#include "../include/ImputedAndKnownFamily.h"
#include "../include/VCFOneParentImputed.h"
#include "../include/VCFOneParentImputedRough.h"
#include "../include/VCFOneParentImputedFast.h"
#include "../include/ReferenceHaplotype.h"
#include "../include/Pedigree.h"
#include "../include/KnownFamily.h"
#include "../include/OptionSmall.h"
#include "../include/common.h"

using namespace std;


//////////////////// ImputedAndKnownFamily ////////////////////

// Is the computational cost sufficiently small even when using ref in HMM?
bool ImputedAndKnownFamily::is_small(size_t NH, size_t M, size_t P,
											size_t L, const OptionSmall& op) {
	if(P > 2)
		return false;
	
	if(NH >= 10000)
		return false;
	
	const double	R = (NH * NH * (2*NH+2*P-1) << (P*2)) / op.precision_ratio;
	return R * M < 1e8 && R < 1e5 && L * R * M < 1e9;
}

bool ImputedAndKnownFamily::is_small_ref(size_t NH, size_t M,
											size_t L, const OptionSmall& op) {
	if(NH >= 100000)
		return false;
	
	const double	R = (NH * NH * (2*NH - 1)) / op.precision_ratio;
	return R * M < 1e8 && R < 1e5 && L * R * M < 1e9;
}

size_t ImputedAndKnownFamily::compute_upper_NH(size_t M,
											size_t L, const OptionSmall& op) {
	for(size_t NH = 2; ; ++NH) {
		const double	R = (NH * NH * (2*NH - 1)) / op.precision_ratio;
		if(!(R * M < 1e8 && R < 1e5 && L * R * M < 1e9))
			break;
	}
	return 0;	// dummy
}

VCFPair ImputedAndKnownFamily::create_family_vcf(
									const Family *family,
									const vector<VCFFamilyRecord *>& records,
									bool should_impute_mat,
									int num_families,
									const vector<vector<int>>& ref_haps,
									const VCFSmall *orig_vcf,
									const OptionSmall& op) {
	const size_t	M = ref_haps[0].size();
	const size_t	lower_NH = 10;
	const size_t	upper_NH = min(static_cast<size_t>(20), ref_haps.size());
	const size_t	num_progs = family->num_progenies();
	const size_t	NH = compute_upper_NH(M, num_families, op);
	if(is_small(ref_haps.size(), M, num_progs, num_families, op)) {
		auto	*vcf = new VCFOneParentImputed(family->get_samples(), records,
												ref_haps, should_impute_mat,
												op.map, 0.01, orig_vcf);
		return { vcf, vcf };
	}
	else if(is_small_ref(ref_haps.size(), M, num_families, op)) {
		auto	*vcf = new VCFOneParentImputedRough(family->get_samples(),
													records, ref_haps,
													should_impute_mat,
													op.map, 0.01, orig_vcf);
		return { vcf, vcf };
	}
	else if(NH >= lower_NH && upper_NH >= lower_NH) {
		const size_t	NH3 = min(upper_NH, NH);
		vector<int>	gts(M);
		size_t	col = should_impute_mat ? 0 : 1;
		for(size_t j = 0; j < M; ++j) {
			gts[j] = records[j]->get_geno(col);
		}
		// If ref_haps doesn't exist, create it. If it does, reuse it.
		const auto	filtered_ref_haps =
					ReferenceHaplotype::filter_haplotypes(ref_haps, gts, NH3);
		auto	*vcf = new VCFOneParentImputedRough(family->get_samples(),
													records,
													filtered_ref_haps,
													should_impute_mat,
													op.map, 0.01, orig_vcf);
		return { vcf, vcf };
	}
	else {
		auto	*vcf = new VCFOneParentImputedFast(family->get_samples(),
													records, should_impute_mat,
													op.map, orig_vcf);
		return { vcf, vcf };
	}
}

VCFGenoBase *ImputedAndKnownFamily::impute_by_parent(
									const VCFSmall *orig_vcf,
									const VCFGeno *imputed_vcf,
									const vector<vector<int>>& ref_haps,
									const vector<const KnownFamily *>& families,
									const STRVEC& non_imputed_parents,
									const OptionSmall& op) {
	const size_t	N = families.size();
	if(N == 0)
		return NULL;
	
	vector<VCFImputable *>	vcfs_imp(N);
	vector<VCFGenoBase *>	vcfs_base(N);
	for(size_t i = 0; i < N; ++i) {
		const KnownFamily	*family = families[i];
		auto	*vcf = VCFFamily::create_by_two_vcfs(imputed_vcf,
											orig_vcf, family->get_samples());
		const bool	should_impute_mat = std::find(non_imputed_parents.begin(),
												   non_imputed_parents.end(),
												   family->get_mat())
										!= non_imputed_parents.end();
		// vcfs_imp[i] reuses the record objects from vcf.
		// Clear the records before deleting vcf;
		// otherwise deleting vcf would also delete the records used by
		// vcfs_imp[i].
		auto	pair = create_family_vcf(family, vcf->get_family_records(),
														should_impute_mat, N,
														ref_haps, orig_vcf, op);
		vcfs_imp[i] = pair.imp;
		vcfs_base[i] = pair.base;
		vcf->clear_records();
		delete vcf;
	}
	
	// Small VCFs are heavy to process, so it will be parallelized.
	VCFImputable::impute_VCFs(vcfs_imp, op.num_threads);
	cout << N << " families whose one parent is imputed and the other parent"
									<< " is known have been imputed." << endl;
	const auto	ss = VCFImputable::collect_imputed_samples(vcfs_imp);
	auto	*new_vcf = VCFGeno::join(vcfs_base, ss, orig_vcf->get_samples());
	Common::delete_all(vcfs_imp);
	return new_vcf;
}
