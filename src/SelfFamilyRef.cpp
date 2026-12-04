#include <algorithm>
#include <cassert>
#include "../include/VCFGeno.h"
#include "../include/SelfFamilyRef.h"
#include "../include/SelfFamily.h"
#include "../include/VCFSelfImputable.h"
#include "../include/VCFSelfParentImputedRef.h"
#include "../include/VCFSelfProgenyImputedRef.h"
#include "../include/Pedigree.h"
#include "../include/KnownFamily.h"
#include "../include/OptionSmall.h"
#include "../include/common.h"
#include "../include/RefCommon.h"

using namespace std;


//////////////////// SelfFamilyRef ////////////////////

vector<size_t> SelfFamilyRef::collect_progeny_indices(const Family *family,
										const set<string>& imputed_samples) {
	vector<size_t>	prog_indices;
	const auto&	progs = family->get_progenies();
	for(size_t j = 0; j < progs.size(); ++j) {
		const string&	prog = progs[j]->get_name();
		if(imputed_samples.find(prog) != imputed_samples.end())
			prog_indices.push_back(j);
	}
	return prog_indices;
}

vector<size_t> SelfFamilyRef::select_indices(const KnownFamily *family,
										const set<string>& imputed_samples) {
	const auto	prog_indices = collect_progeny_indices(family, imputed_samples);
	const auto&	mat = family->get_mat();
	const auto&	progs = family->get_progenies();
	vector<size_t>	indices;
	if(imputed_samples.find(mat) != imputed_samples.end()) {
		// If the parent is imputed, exclude imputed progenies from the VCF
		indices.push_back(0);
		for(size_t i = 0; i < progs.size(); ++i) {
			const auto&	s = progs[i]->get_name();
			if(imputed_samples.find(s) == imputed_samples.end()) {
				indices.push_back(i + 2);
			}
		}
	}
	else if(!prog_indices.empty()) {
		indices.push_back(0);
		indices.push_back(prog_indices[0] + 1);
		for(size_t i = 0; i < progs.size(); ++i) {
			const auto&	s = progs[i]->get_name();
			if(imputed_samples.find(s) == imputed_samples.end()) {
				indices.push_back(i + 1);
			}
		}
	}
	return indices;
}

STRVEC SelfFamilyRef::collect_samples(const KnownFamily *family,
										const vector<size_t>& indices) {
	const STRVEC&	ss = family->get_samples();
	STRVEC	samples(indices.size());
	for(size_t i = 0; i < indices.size(); ++i)
		samples[i] = ss[indices[i]];
	return samples;
}

bool SelfFamilyRef::is_deep(const GenoRecord *record,
								const vector<size_t>& indices,
								bool parent_imputed) {
	const size_t	avoid_index = parent_imputed ? 0 : indices[1];
	for(auto p = indices.begin(); p != indices.end(); ++p) {
		const size_t	i = *p;
		if(i != avoid_index && !record->is_NA(i))
			return true;
	}
	return false;
}

vector<size_t> SelfFamilyRef::collect_deep_ids(
									const vector<GenoRecord *>& records,
									const vector<size_t>& indices,
									bool parent_imputed) {
	vector<size_t>	deep_ids;
	for(size_t i = 0; i < records.size(); ++i) {
		if(is_deep(records[i], indices, parent_imputed))
			deep_ids.push_back(i);
	}
	return deep_ids;
}

GenoRecord *SelfFamilyRef::create_record(const GenoRecord *record,
											const vector<size_t>& indices) {
	const int	pos = record->get_pos();
	vector<int>	geno(indices.size());
	for(size_t i = 0; i < indices.size(); ++i) {
		geno[i] = record->get_geno(indices[i]);
	}
	return new GenoRecord(pos, geno);
}

vector<GenoRecord *> SelfFamilyRef::create_records(
										const vector<GenoRecord *>& records,
										const vector<size_t>& indices) {
	vector<GenoRecord *>	new_records;
	for(auto p = records.begin(); p != records.end(); ++p) {
		new_records.push_back(create_record(*p, indices));
	}
	return new_records;
}

VCFSelfImputable *SelfFamilyRef::create_vcf(const VCFSmall *orig_vcf,
											const vector<GenoRecord *>& records,
											const vector<vector<int>>& ref_haps,
											const KnownFamily *family,
											const set<string>& imputed_samples,
											const OptionSmall& op) {
	const auto	indices = select_indices(family, imputed_samples);
	if(indices.empty()) {
		return NULL;
	}
	
	const auto	samples = collect_samples(family, indices);
	const bool	parent_imputed =
					imputed_samples.find(samples[0]) != imputed_samples.end();
	const auto	deep_ids = collect_deep_ids(records, indices, parent_imputed);
	const auto	new_records = create_records(records, indices);
	if(parent_imputed) {
		return new VCFSelfParentImputedRef(samples, new_records,
											op.map, deep_ids, 0.01, orig_vcf);
	}
	else {
		return new VCFSelfProgenyImputedRef(samples, new_records, ref_haps, 0,
											op.map, deep_ids, 0.01, orig_vcf);
	}
}

VCFGeno *SelfFamilyRef::impute(const VCFSmall *orig_vcf,
								const VCFGeno *imputed_vcf,
								const vector<vector<int>>& ref_haps,
								const vector<const KnownFamily *>& families,
								const vector<string>& imputed_samples,
								const OptionSmall& op) {
	const size_t	N = families.size();
	if(N == 0)
		return NULL;
	
	vector<VCFSelfImputable *>	vcfs;
	const set<string>	set_imputed_samples(imputed_samples.begin(),
											imputed_samples.end());
	for(size_t i = 0; i < N; ++i) {
		const KnownFamily	*family = families[i];
		const STRVEC&	samples = family->get_samples();
		auto	*vcf = VCFGeno::extract_samples(samples, orig_vcf);
		const auto	records = RefCommon::merge_records(imputed_vcf,
															vcf, samples);
		delete vcf;
		auto	*vcf1 = create_vcf(orig_vcf, records, ref_haps, family,
													set_imputed_samples, op);
		Common::delete_all(records);
		if(vcf1 != NULL) {
			vcfs.push_back(vcf1);
		}
	}
	
	if(vcfs.empty()) {
		return NULL;
	}
	
	VCFSelfImputable::impute_VCFs(vcfs, op.num_threads);
	
	cout << vcfs.size() << " self families have been imputed." << endl;
	vector<const VCFGenoBase *>	vcfs1(vcfs.begin(), vcfs.end());
	auto	*new_vcf = VCFGeno::join(vcfs1, orig_vcf->get_samples());
	Common::delete_all(vcfs);
	return new_vcf;
}
