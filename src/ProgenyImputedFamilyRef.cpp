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
	
	vector<VCFImputable *>	vcfs;
	vector<VCFGeno *>	vcf_garbage;
	const size_t	L = families.size();
	for(size_t i = 0; i < L; ++i) {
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
		vcfs.push_back(vcf1);
		vcf_garbage.push_back(vcf);
	}
	
	if(vcfs.empty()) {
		Common::delete_all(vcf_garbage);
		return NULL;
	}
	
	// Small VCFs are heavy to process, so it will be parallelized.
	VCFImputable::impute_VCFs(vcfs, op.num_threads);
	cout << vcfs.size()
			<< " families whose progeny is imputed have been imputed." << endl;
	
	auto	*new_vcf = VCFImputable::join(vcfs, orig_vcf->get_samples());
	Common::delete_all(vcf_garbage);
	Common::delete_all(vcfs);
	return new_vcf;
}
