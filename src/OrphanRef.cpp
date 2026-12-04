#include "../include/OrphanRef.h"
#include "../include/VCFOrphanRef.h"
#include "../include/VCFOrphanRoughRef.h"
#include "../include/RefCommon.h"
#include "../include/ReferenceHaplotype.h"
#include "../include/OptionSmall.h"

using namespace std;


//////////////////// OrphanRef ////////////////////

bool OrphanRef::is_deep(const GenoRecord *record) {
	for(size_t i = 0; i < record->num_samples(); ++i) {
		if(!record->is_NA(i))
			return true;
	}
	return false;
}

vector<size_t> OrphanRef::collect_deep_ids(
									const vector<GenoRecord *>& records) {
	vector<size_t>	deep_ids;
	for(size_t i = 0; i < records.size(); ++i) {
		if(is_deep(records[i]))
			deep_ids.push_back(i);
	}
	return deep_ids;
}

// Is the computational cost sufficiently small even when using ref in HMM?
bool OrphanRef::is_small(size_t NH, size_t DM, const OptionSmall& op) {
	if(NH >= 1000)
		return false;
	
	const double	R = (NH * NH * (2*NH - 1)) / op.precision_ratio;
	return R * DM < 100000000 && R < 100000;		// 10^8 & 10^5
}

// upper NH which passes is_small
size_t OrphanRef::compute_upper_NH(size_t DM, const OptionSmall& op) {
	for(size_t NH = 2; ; ++NH) {
		if(!is_small(NH, DM, op))
			return NH - 1;
	}
	return 0;	// dummy
}

VCFGenoBase *OrphanRef::impute_samples(const STRVEC& samples,
									const vector<GenoRecord *>& records,
									const vector<vector<int>>& ref_haps,
									const VCFSmall *vcf,
									const OptionSmall& op) {
	const size_t	lower_NH = 10;
	const size_t	upper_NH = 20;
	const size_t	N = samples.size();
	const vector<size_t>	deep_ids = collect_deep_ids(records);
	const size_t	DM = deep_ids.size();
	const size_t	NH = compute_upper_NH(vcf->size(), op);
	if(is_small(ref_haps.size(), DM, op)) {
		auto	*vcf1 = new VCFOrphanRef(samples, records, ref_haps,
												op.map, deep_ids, 0.01, vcf);
		vcf1->impute(op.num_threads);
		return vcf1;
	}
	else if(NH >= lower_NH) {
		const size_t	NH2 = min(upper_NH, NH);
		// filter the reference haplotypes
		// to those similar to the sample genotypes
		vector<vector<vector<int>>>	ref_haps_table(N);
		for(size_t i = 0; i < N; ++i) {
			const auto	gts = GenoRecord::extract_sample_genotypes(i, records);
			ref_haps_table[i] =
					ReferenceHaplotype::filter_haplotypes(ref_haps, gts, NH2);
		}
		auto	*vcf2 = new VCFOrphanRoughRef(samples, records, ref_haps_table,
												op.map, deep_ids, 0.01, vcf);
		vcf2->impute(op.num_threads);
		return vcf2;
	}
	else {
		return NULL;
	}
}

VCFGenoBase *OrphanRef::impute(const std::vector<std::string>& samples,
								const VCFSmall *orig_vcf,
								const std::vector<std::vector<int>>& ref_haps,
								const VCFGeno *phased_vcf,
								const OptionSmall& op) {
	if(samples.empty())
		return NULL;
	
	auto	*vcf = VCFGeno::extract_samples(samples, orig_vcf);
	const auto	records = RefCommon::expand_records(vcf, phased_vcf);
	auto	*vcf1 = impute_samples(samples, records, ref_haps, orig_vcf, op);
	if(vcf1 != NULL)
		cerr << samples.size() << " orphan samples have been imputed." << endl;
	delete vcf;
	return vcf1;
}
