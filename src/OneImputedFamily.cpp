#include <algorithm>
#include <cassert>
#include "../include/VCFGeno.h"
#include "../include/OneImputedFamily.h"
#include "../include/VCFOneParentImputed.h"
#include "../include/VCFOneParentImputedRough.h"
#include "../include/VCFImputedAndUnknown.h"
#include "../include/KnownFamily.h"
#include "../include/OptionSmall.h"
#include "../include/common.h"

using namespace std;


//////////////////// OneImputedFamily ////////////////////

VCFImputedAndUnknown *OneImputedFamily::create_family_vcf(
									const KnownFamily *family,
									bool is_mat_imputed,
									const vector<VCFFamilyRecord *>& records,
									const vector<vector<int>>& ref_haps,
									const VCFSmall *vcf,
									const OptionSmall& op) {
	const STRVEC&	samples = family->get_samples();
	return new VCFImputedAndUnknown(samples, records, ref_haps,
											is_mat_imputed, op.map, 0.01, vcf);
}

VCFGenoBase *OneImputedFamily::impute(const VCFSmall *orig_vcf,
									const VCFGeno *imputed_vcf,
									const vector<vector<int>>& ref_haps,
									const vector<const KnownFamily *>& families,
									const OptionSmall& op) {
	const size_t	N = families.size();
	if(N == 0)
		return NULL;
	
	vector<VCFImputable *>	vcfs_imp(N);
	vector<VCFGenoBase *>	vcfs_base(N);
	vector<VCFFamily *>	vcf_garbage(N);
	const vector<string>&	imputed_samples = imputed_vcf->get_samples();
	const set<string>	set_imputed_samples(imputed_samples.begin(),
											imputed_samples.end());
	for(size_t i = 0; i < N; ++i) {
		const KnownFamily	*family = families[i];
		const STRVEC&	samples = family->get_samples();
		const bool	is_mat_imputed =
							set_imputed_samples.find(family->get_mat())
											!= set_imputed_samples.end();
		auto	*vcf = VCFFamily::create_by_two_vcfs(imputed_vcf, 
														orig_vcf, samples);
		auto	*vcf1 = create_family_vcf(family, is_mat_imputed,
											vcf->get_family_records(),
											ref_haps, orig_vcf, op);
		vcfs_imp[i] = vcf1;
		vcfs_base[i] = vcf1;
		vcf->clear_records();
		vcf_garbage[i] = vcf;
	}
	
	// Small VCFs are heavy to process, so it will be parallelized.
	VCFImputable::impute_VCFs(vcfs_imp, op.num_threads);
	cout << N << " families whose one parent is imputed and"
				<< " the other parent is unknown have been imputed." << endl;
	const auto	ss = VCFImputable::collect_imputed_samples(vcfs_imp);
	auto	*new_vcf = VCFGeno::join(vcfs_base, ss, orig_vcf->get_samples());
	Common::delete_all(vcf_garbage);
	Common::delete_all(vcfs_imp);
	return new_vcf;
}
