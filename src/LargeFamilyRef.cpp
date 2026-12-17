#include <algorithm>
#include "../include/LargeFamilyRef.h"
#include "../include/LargeFamily.h"
#include "../include/VCF.h"
#include "../include/VCFFillable.h"
#include "../include/VCFLargeBothRef.h"
#include "../include/VCFLargeNoRef.h"
#include "../include/VCFLargeOneRef.h"
#include "../include/KnownFamily.h"
#include "../include/Map.h"
#include "../include/option.h"
#include "../include/common.h"
#include "../include/RefCommon.h"

using namespace std;


//////////////////// LargeFamilyRef ////////////////////

bool LargeFamilyRef::is_deep(const VCFFamilyRecord *record,
									bool is_mat_ref, bool is_pat_ref) {
	if(!is_mat_ref && !record->is_mat_NA())
		return true;
	else if(!is_pat_ref && !record->is_pat_NA())
		return true;
	
	for(size_t i = 2; i < record->num_samples(); ++i) {
		if(!record->is_NA(i))
			return true;
	}
	return false;
}

vector<size_t> LargeFamilyRef::collect_deep_ids(
									const vector<VCFFamilyRecord *>& records,
									bool is_mat_ref, bool is_pat_ref) {
	vector<size_t>	deep_ids;
	for(size_t i = 0; i < records.size(); ++i) {
		if(is_deep(records[i], is_mat_ref, is_pat_ref))
			deep_ids.push_back(i);
	}
	return deep_ids;
}

VCFPair LargeFamilyRef::create_family_vcf(const VCFFamilyBase *vcf_family,
													const VCFGeno *ref_vcf,
													const VCFSmall *orig_vcf,
													const Map& gmap) {
	const auto&	samples = vcf_family->get_samples();
	const auto&	ref_samples = ref_vcf->get_samples();
	auto	records = RefCommon::merge_family_records(ref_vcf,
														vcf_family, samples);
	const bool	is_mat_ref = std::find(ref_samples.begin(), ref_samples.end(),
										vcf_family->mat()) != ref_samples.end();
	const bool	is_pat_ref = std::find(ref_samples.begin(), ref_samples.end(),
										vcf_family->pat()) != ref_samples.end();
	const auto	ref_haps = ref_vcf->create_ref_haps();
	const auto	deep_ids = collect_deep_ids(records, is_mat_ref, is_pat_ref);
	if(is_mat_ref && is_pat_ref) {
		auto	*vcf = new VCFLargeBothRef(samples, records, gmap,
											deep_ids, 0.01, orig_vcf);
		return { vcf, vcf };
	}
	else if(!is_mat_ref && !is_pat_ref) {
		auto	*vcf = new VCFLargeNoRef(samples, records, gmap,
											ref_haps, deep_ids, 0.01, orig_vcf);
		return { vcf, vcf };
	}
	else {
		auto	*vcf = new VCFLargeOneRef(samples, records, gmap, is_mat_ref,
											ref_haps, deep_ids, 0.01, orig_vcf);
		return { vcf, vcf };
	}
}

VCFGeno *LargeFamilyRef::impute(const vector<const KnownFamily *>& families,
								const VCFSmall *orig_vcf,
								const VCFGeno *ref_vcf,
								const Map& gmap, const Option& op) {
	const size_t	N = families.size();
	if(N == 0)
		return NULL;
	
	auto	vcfs_family = LargeFamily::impute_all_families(orig_vcf, families,
																	gmap, op);
	
	vector<VCFImputable *>	vcfs_imp(N);
	vector<VCFGenoBase *>	vcfs_base(N);
	for(size_t i = 0; i < N; ++i) {
		auto	pair = create_family_vcf(vcfs_family[i], ref_vcf,
														orig_vcf, gmap);
		vcfs_imp[i] = pair.imp;
		vcfs_base[i] = pair.base;
		delete vcfs_family[i];
	}
	
	VCFImputable::impute_VCFs(vcfs_imp, op.num_threads);
	cout << N << " large families have been imputed." << endl;
	const auto	ss = VCFImputable::collect_imputed_samples(vcfs_imp);
	auto	*new_vcf = VCFGeno::join(vcfs_base, ss, orig_vcf->get_samples());
	Common::delete_all(vcfs_imp);
	return new_vcf;
}
