#include <algorithm>
#include <cassert>
#include "../include/ParentProgenyImputedFamilyRef.h"
#include "../include/ParentProgenyImputedFamily.h"
#include "../include/VCFFamily.h"
#include "../include/VCFOneParentProgenyImputedRef.h"
#include "../include/KnownFamily.h"
#include "../include/OptionSmall.h"
#include "../include/RefCommon.h"
#include "../include/common.h"

using namespace std;


//////////////////// ParentProgenyImputedFamilyRef ////////////////////

bool ParentProgenyImputedFamilyRef::is_small(size_t NH, size_t M, size_t L,
											 size_t P, const OptionSmall& op) {
	if(NH >= 100000)
		return false;
	
	const size_t	R1 = Common::left_shift(NH*(NH+2*P+1), P*2+1);
	if(R1 == std::string::npos)
		return false;
	
	const double	R = R1 / op.precision_ratio;
	return R * M < 1e8 && R < 1e5 && L * R * M < 1e9;
}

size_t ParentProgenyImputedFamilyRef::compute_upper_num_progenies(
											size_t NH, size_t M, size_t L,
											size_t P, const OptionSmall& op) {
	for(size_t p = 1; p <= P; ++p) {
		if(!is_small(NH, M, L, p, op))
			return p - 1;
	}
	return P;
}

STRVEC ParentProgenyImputedFamilyRef::reduce_progenies(
										const vector<size_t>& imputed_indices,
										size_t num_families,
										const vector<vector<int>>& ref_haps,
										const KnownFamily *f,
										const OptionSmall& op) {
	// [mat, pat, imputed prog, prog, ...]
	const size_t	N = f->get_samples().size();
	const size_t	num_progs = N - 1 - imputed_indices.size();
	const size_t	NH = ref_haps.size();
	const size_t	M = ref_haps[0].size();
	// Reduce the number of progenies to impute
	// according to the computational cost.
	const size_t	p = compute_upper_num_progenies(NH, M, num_families,
																num_progs, op);
	vector<string>	samples(3);
	samples[0] = f->get_samples()[0];
	samples[1] = f->get_samples()[1];
	samples[2] = f->get_samples()[imputed_indices[1]];
	for(size_t i = 2; i < N; ++i) {
		if(samples.size() == p + 3)
			break;
		if(std::find(imputed_indices.begin(), imputed_indices.end(), i)
												== imputed_indices.end())
			samples.push_back(f->get_samples()[i]);
	}
	return samples;
}

bool ParentProgenyImputedFamilyRef::is_deep(VCFFamilyRecord *record,
										const vector<size_t>& imputed_indices) {
	for(size_t i = 0; i < record->num_samples(); ++i) {
		if(std::find(imputed_indices.begin(), imputed_indices.end(), i)
												== imputed_indices.end()) {
			if(!record->is_NA(i))
				return true;
		}
	}
	return false;
}

vector<size_t> ParentProgenyImputedFamilyRef::collect_deep_ids(
									const vector<VCFFamilyRecord *>& records,
									const vector<size_t>& imputed_indices) {
	vector<size_t>	deep_ids;
	for(size_t i = 0; i < records.size(); ++i) {
		if(is_deep(records[i], imputed_indices))
			deep_ids.push_back(i);
	}
	return deep_ids;
}

VCFOneParentProgenyImputedRef *ParentProgenyImputedFamilyRef::create_family_vcf(
							const KnownFamily *family,
							const vector<VCFFamilyRecord *>& records,
							size_t num_families,
							const vector<vector<int>>& ref_haps,
							const vector<size_t>& imputed_indices,
							const VCFSmall *orig_vcf, const OptionSmall& op) {
	auto	*vcf = new VCFFamily(family->get_samples(), records, orig_vcf);
	const bool	should_impute_mat = imputed_indices[0] == 1;
	const auto	deep_ids = collect_deep_ids(records, imputed_indices);
	const auto	samples = reduce_progenies(imputed_indices, num_families,
														ref_haps, family, op);
	auto	*vcf1 = vcf->extract(samples);
	auto	*new_vcf = new VCFOneParentProgenyImputedRef(
											samples, vcf1->get_family_records(),
											ref_haps, should_impute_mat,
											op.map, deep_ids, 0.01, orig_vcf);
	delete vcf;
	vcf1->clear_records();
	delete vcf1;
	return new_vcf;
}

VCFGeno *ParentProgenyImputedFamilyRef::impute(
								const VCFSmall *orig_vcf,
								const VCFGenoBase *phased_vcf,
								const vector<vector<int>>& ref_haps,
								const vector<const KnownFamily *>& families,
								const vector<vector<size_t>>& imputed_indices,
								const OptionSmall& op) {
	const size_t	N = families.size();
	if(N == 0)
		return NULL;
	
	vector<VCFImputable *>	vcfs_imp(N);
	vector<VCFGenoBase *>	vcfs_base(N);
	vector<VCFGeno *>		vcf_garbage(N);
	for(size_t i = 0; i < N; ++i) {
		const KnownFamily	*family = families[i];
		const auto&	samples = family->get_samples();
		auto	*vcf = VCFGeno::extract_samples(samples, orig_vcf);
		const auto	records = RefCommon::merge_family_records(phased_vcf,
																vcf, samples);
		auto	*vcf1 = create_family_vcf(family, records,
											families.size(),
											ref_haps, imputed_indices[i],
											orig_vcf, op);
		vcfs_imp[i] = vcf1;
		vcfs_base[i] = vcf1;
		vcf_garbage[i] = vcf;
	}
	
	// Small VCFs are heavy to process, so it will be parallelized.
	VCFImputable::impute_VCFs(vcfs_imp, op.num_threads);
	cout << N << " families whose one parent and"
			<< " one progeny is imputed have been imputed." << endl;
	const auto	ss = VCFImputable::collect_imputed_samples(vcfs_imp);
	auto	*new_vcf = VCFGeno::join(vcfs_base, ss, orig_vcf->get_samples());
	Common::delete_all(vcf_garbage);
	Common::delete_all(vcfs_imp);
	return new_vcf;
}
