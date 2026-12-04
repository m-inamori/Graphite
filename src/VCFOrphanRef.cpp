#include <cmath>
#include "../include/VCFOrphanRef.h"
#include "../include/OrphanImputer.h"
#include "../include/common.h"

using namespace std;

VCFOrphanRef::VCFOrphanRef(const STRVEC& s, const vector<GenoRecord *>& rs,
						const vector<vector<int>>& ref_hs,
						const Map& map_,
						const vector<size_t>& deep_ids,
						double w, const VCFSmall *vcf) :
				VCFRefSelfFillable(s, deep_ids, vcf),
				records(rs),
				imputer(records, ref_hs, map_, deep_ids, w) { }

VCFOrphanRef::~VCFOrphanRef() {
	Common::delete_all(records);
}

vector<int> VCFOrphanRef::impute_each(size_t i) {
	return imputer.impute(i);
}

void VCFOrphanRef::impute_in_thread(void *config) {
	auto	*c = static_cast<ConfigThread *>(config);
	auto	*vcf = c->vcf;
	const size_t	n = vcf->num_samples();
	for(size_t i = c->first; i < n; i += c->num_threads) {
		const auto	hs = vcf->impute_each(i);
		std::copy(hs.begin(), hs.end(), c->hs_table[i].begin());
	}
}

void VCFOrphanRef::impute(int T) {
	vector<vector<int>>	hs_table(num_samples(), vector<int>(DM()));
	vector<ConfigThread *>	configs(T);
	for(int i = 0; i < T; ++i)
		configs[i] = new ConfigThread(i, T, hs_table, this);
	
#ifndef DEBUG
	vector<pthread_t>	threads_t(T);
	for(int i = 0; i < T; ++i)
		pthread_create(&threads_t[i], NULL,
			(void *(*)(void *))&impute_in_thread, (void *)configs[i]);
	
	for(int i = 0; i < T; ++i)
		pthread_join(threads_t[i], NULL);
#else
	for(int i = 0; i < T; ++i)
		impute_in_thread(configs[i]);
#endif
	
	fill(hs_table);
	
	Common::delete_all(configs);
}

void VCFOrphanRef::fill_each(size_t i, size_t k, const Table& h_table) {
	for(size_t j = 0; j < num_samples(); ++j) {
		const int	h = h_table[j][k];
		imputer.update_genotypes_each_marker(h, i, j);
	}
}

// dummy
void VCFOrphanRef::impute() {
	impute(1);
}
