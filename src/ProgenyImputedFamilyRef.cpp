#include <algorithm>
#include <cassert>
#include "../include/ProgenyImputedFamilyRef.h"
#include "../include/VCFFamily.h"
#include "../include/VCFProgenyImputedRef.h"
#include "../include/KnownFamily.h"
#include "../include/OptionSmall.h"
#include "../include/common.h"
#include "../include/RefCommon.h"

using namespace std;


//////////////////// ProgenyImputedFamilyRef ////////////////////

bool ProgenyImputedFamilyRef::is_deep(VCFFamilyRecord *record,
										bool should_impute_mat) {
	const size_t	index = should_impute_mat ? 0 : 1;
	return !record->is_NA(index);
}

vector<size_t> ProgenyImputedFamilyRef::collect_deep_ids(
									const vector<VCFFamilyRecord *>& records,
									bool should_impute_mat) {
	vector<size_t>	deep_ids;
	for(size_t i = 0; i < records.size(); ++i) {
		if(is_deep(records[i], should_impute_mat))
			deep_ids.push_back(i);
	}
	return deep_ids;
}

VCFGeno *ProgenyImputedFamilyRef::impute(const VCFSmall *orig_vcf,
								const VCFGenoBase *imputed_vcf,
								const vector<const KnownFamily *>& families,
								const vector<vector<string>>& imputed_progenies,
								const vector<vector<int>>& ref_haps,
								const OptionSmall& op) {
	const size_t	N = families.size();
	if(N == 0)
		return NULL;
	
	vector<VCFImputable *>	vcfs_imp(N);
	vector<VCFGenoBase *>	vcfs_base(N);
	vector<VCFGeno *>		vcf_garbage(N);
	for(size_t i = 0; i < N; ++i) {
		const KnownFamily	*family = families[i];
		const string&	progeny = imputed_progenies[i][0];
		STRVEC	samples = { family->get_mat(), family->get_pat(), progeny };
		auto	*vcf = VCFGeno::extract_samples(samples, orig_vcf);
		const auto	records = RefCommon::merge_family_records(imputed_vcf,
																vcf, samples);
		const bool	should_impute_mat = family->is_mat_known();
		const auto	deep_ids = collect_deep_ids(records, should_impute_mat);
		auto	*vcf1 = new VCFProgenyImputedRef(samples, records,
											  ref_haps, should_impute_mat,
											  op.map, deep_ids, 0.01, orig_vcf);
		vcfs_imp[i] = vcf1;
		vcfs_base[i] = vcf1;
		vcf_garbage[i] = vcf;
	}
	
	// Small VCFs are heavy to process, so it will be parallelized.
	VCFImputable::impute_VCFs(vcfs_imp, op.num_threads);
	cout << vcfs_imp.size()
			<< " families whose progeny is imputed have been imputed." << endl;
	const auto	ss = VCFImputable::collect_imputed_samples(vcfs_imp);
	auto	*new_vcf = VCFGeno::join(vcfs_base, ss, orig_vcf->get_samples());
	Common::delete_all(vcf_garbage);
	Common::delete_all(vcfs_imp);
	return new_vcf;
}
