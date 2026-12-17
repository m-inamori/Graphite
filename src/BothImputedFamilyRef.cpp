#include "../include/VCFGeno.h"
#include "../include/BothImputedFamilyRef.h"
#include "../include/VCFLargeBothRef.h"
#include "../include/KnownFamily.h"
#include "../include/OptionSmall.h"
#include "../include/RefCommon.h"
#include "../include/common.h"

using namespace std;


//////////////////// BothImputedFamilyRef ////////////////////

bool BothImputedFamilyRef::is_deep(const VCFFamilyRecord *record) {
	for(size_t i = 2; i < record->num_samples(); ++i) {
		if(!record->is_NA(i))
			return true;
	}
	return false;
}

vector<size_t> BothImputedFamilyRef::collect_deep_ids(
									const vector<VCFFamilyRecord *>& records) {
	vector<size_t>	deep_ids;
	for(size_t i = 0; i < records.size(); ++i) {
		if(is_deep(records[i]))
			deep_ids.push_back(i);
	}
	return deep_ids;
}

VCFGeno *BothImputedFamilyRef::impute(const VCFSmall *orig_vcf,
									const VCFGenoBase *phased_vcf,
									const vector<const KnownFamily *>& families,
									const OptionSmall& op) {
	const size_t	N = families.size();
	if(N == 0)
		return NULL;
	
	vector<VCFImputable *>	vcfs_imp(N);
	vector<VCFGenoBase *>	vcfs_base(N);
	for(size_t i = 0; i < N; ++i) {
		const KnownFamily	*family = families[i];
		const auto&	samples = family->get_samples();
		VCFGeno	*vcf = VCFGeno::extract_samples(samples, orig_vcf);
		const auto	records = RefCommon::merge_family_records(phased_vcf,
																vcf, samples);
		const auto	deep_ids = collect_deep_ids(records);
		auto	*vcf1 = new VCFLargeBothRef(samples, records, op.map,
												deep_ids, 0.01, orig_vcf);
		vcfs_imp[i] = vcf1;
		vcfs_base[i] = vcf1;
		delete vcf;
	}
	
	// Small VCFs are heavy to process, so it will be parallelized.
	VCFImputable::impute_VCFs(vcfs_imp, op.num_threads);
	cout << N << " both parent imputed families have been imputed." << endl;
	const auto	ss = VCFImputable::collect_imputed_samples(vcfs_imp);
	auto	*new_vcf = VCFGeno::join(vcfs_base, ss, orig_vcf->get_samples());
	Common::delete_all(vcfs_imp);
	return new_vcf;
}
