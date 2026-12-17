#include <algorithm>
#include <cassert>
#include "../include/SelfNonImputedFamily.h"
#include "../include/VCFSelf.h"
#include "../include/VCFSelfNoImputed.h"
#include "../include/VCFSelfNoImputedRough.h"
#include "../include/Pedigree.h"
#include "../include/KnownFamily.h"
#include "../include/ReferenceHaplotype.h"
#include "../include/OptionSmall.h"
#include "../include/common.h"

using namespace std;


//////////////////// SelfNonImputedFamily ////////////////////

// Is the computational cost sufficiently small even when using ref in HMM?
bool SelfNonImputedFamily::is_small(size_t NH, size_t P, size_t M,
										size_t L, const OptionSmall& op) {
	if(NH >= 100000)
		return false;
	
	const size_t	R1 = Common::left_shift(NH * NH * (2*NH+2*P-1), P*2);
	if(R1 == std::string::npos)
		return false;
	
	const double	R = R1 / op.precision_ratio;
	return R * M < 1e8 && R < 1e5 && L * R * M < 1e9;
}

bool SelfNonImputedFamily::is_small_ref(size_t NH, size_t M,
											size_t L, const OptionSmall& op) {
	if(NH >= 10000)
		return false;
	
	const double	R = (NH * NH * (2*NH - 1)) / op.precision_ratio;
	return R * M < 1e8 && R < 1e5 && L * R * M < 1e9;
}

// upper NH which passes is_small_ref
size_t SelfNonImputedFamily::compute_upper_NH(size_t M, size_t L,
												const OptionSmall& op) {
	for(size_t NH = 2; ; ++NH) {
		if(!is_small_ref(NH, M, L, op))
			return NH - 1;
	}
	return 0;	// dummy
}

VCFPair SelfNonImputedFamily::create_family_vcf(
										const Family *family,
										const vector<VCFSelfRecord *>& records,
										size_t num_families,
										const vector<vector<int>>& ref_haps,
										const VCFSmall *orig_vcf,
										const OptionSmall& op) {
	const size_t	lower_NH = 10;
	const size_t	upper_NH = 20;
	vector<string>	samples = family->get_samples();
	samples.erase(samples.begin() + 1);		// Remove one of the two parents
	const size_t	P = family->num_progenies();
	const size_t	M = ref_haps[0].size();
	const size_t	NH = compute_upper_NH(M, num_families, op);
	if(is_small(ref_haps.size(), P, M, num_families, op)) {
		auto	*vcf = new VCFSelfNoImputed(samples, records, ref_haps,
													op.map, 0.01, orig_vcf);
		return { vcf, vcf };
	}
	else if(is_small_ref(ref_haps.size(), M, num_families, op)) {
		auto	*vcf = new VCFSelfNoImputedRough(samples, records, ref_haps,
														op.map, 0.01, orig_vcf);
		return { vcf, vcf };
	}
	else {
		const size_t	NH3 = max(lower_NH, min(upper_NH, NH));
		const auto	gts = VCFSelfRecord::extract_sample_genotypes(0, records);
		const auto	filtered_ref_haps =
				ReferenceHaplotype::filter_haplotypes(ref_haps, gts, NH3);
		auto	*vcf = new VCFSelfNoImputedRough(samples, records,
													filtered_ref_haps,
													op.map, 0.01, orig_vcf);
		return { vcf, vcf };
	}
}

VCFGeno *SelfNonImputedFamily::impute(
									const VCFSmall *orig_vcf,
									const VCFGeno *imputed_vcf,
									const vector<vector<int>>& ref_haps,
									const vector<const KnownFamily *>& families,
									const OptionSmall& op) {
	const size_t	N = families.size();
	if(N == 0)
		return NULL;
	
	vector<VCFImputable *>	vcfs_imp(N);
	vector<VCFGenoBase *>	vcfs_base(N);
	vector<VCFSelf *>		vcf_garbage(N);
	for(size_t i = 0; i < N; ++i) {
		const KnownFamily	*family = families[i];
		vector<string>	samples = family->get_samples();
		samples.erase(samples.begin() + 1);		// Remove one of the two parents
		auto	*vcf = VCFSelf::create_by_two_vcfs(imputed_vcf,
														orig_vcf, samples);
		auto	pair = create_family_vcf(family, vcf->get_records(), N,
													ref_haps, orig_vcf, op);
		vcfs_imp[i] = pair.imp;
		vcfs_base[i] = pair.base;
		vcf_garbage[i] = vcf;
		vcf->clear_records();
	}
	
	VCFImputable::impute_VCFs(vcfs_imp, op.num_threads);
	cout << N << " self families have been imputed." << endl;
	const auto	ss = VCFImputable::collect_imputed_samples(vcfs_imp);
	auto	*new_vcf = VCFGeno::join(vcfs_base, ss, orig_vcf->get_samples());
	Common::delete_all(vcf_garbage);
	Common::delete_all(vcfs_imp);
	return new_vcf;
}
