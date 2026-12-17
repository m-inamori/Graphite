#include <algorithm>
#include <cassert>
#include "../include/ParentsKnownProgenyImputedFamily.h"
#include "../include/VCFGeno.h"
#include "../include/VCFParentsKnownProgenyImputed.h"
#include "../include/VCFProgenyImputed.h"
#include "../include/KnownFamily.h"
#include "../include/ReferenceHaplotype.h"
#include "../include/OptionSmall.h"
#include "../include/common.h"

using namespace std;


//////////////////// ParentsKnownProgenyImputedFamily ////////////////////

// Is the computational cost sufficiently small even when using ref in HMM?
bool ParentsKnownProgenyImputedFamily::is_small(size_t NH, size_t M, size_t L,
														const OptionSmall& op) {
	if(NH >= 100000)
		return false;
	
	// Allow at most one of the four hidden states to change at each transition.
	const double	R = (NH*NH * (8*NH+4)) / op.precision_ratio;
	return R*M < 1e8 && R < 1e5 && L*R*M < 1e9;
}

size_t ParentsKnownProgenyImputedFamily::compute_upper_NH(size_t M, size_t L,
														const OptionSmall& op) {
	for(size_t NH = 2; ; ++NH) {
		if(!is_small(NH, M, L, op))
			return NH - 1;
	}
	return 0;	// dummy
}

VCFPair ParentsKnownProgenyImputedFamily::create_family_vcf(
									const STRVEC& samples,
									const vector<VCFFamilyRecord *>& records,
									size_t num_families,
									const vector<vector<int>>& ref_haps,
									const VCFSmall *orig_vcf,
									const OptionSmall& op) {
	const size_t	lower_NH = 10;
	const size_t	upper_NH = min(static_cast<size_t>(20), ref_haps.size());
	const size_t	M = records.size();
	const auto	NH = compute_upper_NH(M, num_families, op);
	if(is_small(ref_haps.size(), M, num_families, op)) {
		auto	*vcf = new VCFParentsKnownProgenyImputed(samples, records,
															ref_haps, ref_haps,
															op.map, 0.01,
															orig_vcf);
		return { vcf, vcf };
	}
	else if(NH >= lower_NH) {
		const int	NH2 = min(upper_NH, min(ref_haps.size(), NH));
		const auto	gts_mat = VCFFamilyRecord::extract_sample_genotypes(
																	0, records);
		const auto	gts_pat = VCFFamilyRecord::extract_sample_genotypes(
																	1, records);
		const auto	ref_haps_mat =
			ReferenceHaplotype::filter_haplotypes(ref_haps, gts_mat, NH2);
		const auto	ref_haps_pat =
			ReferenceHaplotype::filter_haplotypes(ref_haps, gts_pat, NH2);
		auto	*vcf = new VCFParentsKnownProgenyImputed(samples, records,
															ref_haps_mat,
															ref_haps_pat,
															op.map, 0.01,
															orig_vcf);
		return { vcf, vcf };
	}
	else {
		// If the amount of calculation is so large, impute only a parent
		auto	*vcf = new VCFProgenyImputed(samples, records, ref_haps,
												true, op.map, 0.01, orig_vcf);
		return { vcf, vcf };
	}
}

VCFGenoBase *ParentsKnownProgenyImputedFamily::impute(
									const VCFSmall *orig_vcf,
									const VCFGenoBase *imputed_vcf,
									const vector<const KnownFamily *>& families,
									const vector<STRVEC>& imputed_progenies,
									const vector<vector<int>>& ref_haps,
									const OptionSmall& op) {
	const size_t	N = families.size();
	if(N == 0)
		return NULL;
	
	vector<VCFImputable *>	vcfs_imp(N);
	vector<VCFGenoBase *>	vcfs_base(N);
	vector<VCFFamily *>	vcf_garbage(N);
	for(size_t i = 0; i < N; ++i) {
		const KnownFamily	*family = families[i];
		const STRVEC	samples { family->get_mat(),
								  family->get_pat(),
								  imputed_progenies[i][0] };
		auto	*vcf = VCFFamily::create_by_two_vcfs(imputed_vcf, 
														orig_vcf, samples);
		auto	pair = create_family_vcf(samples, vcf->get_family_records(),
													N, ref_haps, orig_vcf, op);
		vcfs_imp[i] = pair.imp;
		vcfs_base[i] = pair.base;
		vcf->clear_records();
		vcf_garbage[i] = vcf;
	}
	
	// Small VCFs are heavy to process, so it will be parallelized.
	VCFImputable::impute_VCFs(vcfs_imp, op.num_threads);
	cout << N
			<< " families whose progeny is imputed have been imputed." << endl;
	const auto	ss = VCFImputable::collect_imputed_samples(vcfs_imp);
	auto	*new_vcf = VCFGeno::join(vcfs_base, ss, orig_vcf->get_samples());
	Common::delete_all(vcf_garbage);
	Common::delete_all(vcfs_imp);
	return new_vcf;
}
