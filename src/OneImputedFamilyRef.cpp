#include "../include/OneImputedFamilyRef.h"
#include "../include/VCFFamily.h"
#include "../include/VCFImputedAndUnknownRef.h"
#include "../include/KnownFamily.h"
#include "../include/OptionSmall.h"
#include "../include/common.h"
#include "../include/RefCommon.h"

using namespace std;


//////////////////// OneImputedeFamilyRef ////////////////////

bool OneImputedFamilyRef::is_deep(VCFFamilyRecord *record) {
	for(size_t j = 2; j < record->num_samples(); ++j) {
		if(!record->is_NA(j))
			return true;
	}
	
	return false;
}

vector<size_t> OneImputedFamilyRef::collect_deep_ids(
									const vector<VCFFamilyRecord *>& records) {
	vector<size_t>	deep_ids;
	for(size_t i = 0; i < records.size(); ++i) {
		if(is_deep(records[i]))
			deep_ids.push_back(i);
	}
	return deep_ids;
}

VCFGeno *OneImputedFamilyRef::impute(const VCFSmall *orig_vcf,
									const VCFGeno *imputed_vcf,
									const vector<vector<int>>& ref_haps,
									const vector<const KnownFamily *>& families,
									const OptionSmall& op) {
	const size_t	N = families.size();
	if(N == 0)
		return NULL;
	
	vector<VCFImputable *>	vcfs_imp(N);
	vector<VCFGenoBase *>	vcfs_base(N);
	vector<VCFGeno *>	vcf_garbage(N);
	const vector<string>&	imputed_samples = imputed_vcf->get_samples();
	const set<string>	set_imputed_samples(imputed_samples.begin(),
											imputed_samples.end());
	for(size_t i = 0; i < N; ++i) {
		const KnownFamily	*family = families[i];
		const STRVEC&	samples = family->get_samples();
		const bool	is_mat_imputed =
							set_imputed_samples.find(family->get_mat())
											!= set_imputed_samples.end();
		auto	*vcf = VCFGeno::extract_samples(samples, orig_vcf);
		auto	records = RefCommon::merge_family_records(imputed_vcf,
															vcf, samples);
		const auto	deep_ids = collect_deep_ids(records);
		auto	*vcf1 = new VCFImputedAndUnknownRef(samples, records, ref_haps,
													is_mat_imputed, op.map,
													0.01, deep_ids, orig_vcf);
		vcfs_imp[i] = vcf1;
		vcfs_base[i] = vcf1;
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
