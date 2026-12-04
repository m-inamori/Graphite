#include "../include/OneImputedFamilyRef.h"
#include "../include/VCFFamily.h"
#include "../include/VCFImputable.h"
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
	vector<VCFImputable *>	vcfs;
	vector<VCFGeno *>	vcf_garbage;
	const vector<string>&	imputed_samples = imputed_vcf->get_samples();
	const set<string>	set_imputed_samples(imputed_samples.begin(),
											imputed_samples.end());
	for(auto p = families.begin(); p != families.end(); ++p) {
		const KnownFamily	*family = *p;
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
		vcfs.push_back(vcf1);
		vcf_garbage.push_back(vcf);
	}
	
	if(vcfs.empty())
		return NULL;
	
	// Small VCFs are heavy to process, so it will be parallelized.
	VCFImputable::impute_VCFs(vcfs, op.num_threads);
	cout << vcfs.size() << " families whose one parent is imputed and"
				<< " the other parent is unknown have been imputed." << endl;
	auto	*new_vcf = VCFImputable::join(vcfs, orig_vcf->get_samples());
	Common::delete_all(vcf_garbage);
	Common::delete_all(vcfs);
	return new_vcf;
}
