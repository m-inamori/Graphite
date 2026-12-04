#include <cmath>
#include "../include/VCFOrphanRoughRef.h"
#include "../include/OrphanRefImputer.h"
#include "../include/common.h"

using namespace std;

VCFOrphanRoughRef::VCFOrphanRoughRef(
				const STRVEC& s, const std::vector<GenoRecord *>& rs,
				const vector<vector<vector<int>>>& ref_hs_table,
				const Map& map_, const vector<size_t>& deep_ids,
				double w, const VCFSmall *vcf) :
					VCFRefSelfFillable(s, deep_ids, vcf),
					records(rs),
					imputers(create_imputers(ref_hs_table, map_, deep_ids, w))
					{ }

VCFOrphanRoughRef::~VCFOrphanRoughRef() {
	Common::delete_all(records);
	Common::delete_all(imputers);
}

vector<OrphanRefImputer *> VCFOrphanRoughRef::create_imputers(
							const vector<vector<vector<int>>>& ref_haps_table,
							const Map& map_,
							const vector<size_t>& deep_ids, double w) {
	vector<OrphanRefImputer *>	imputers;
	for(auto p = ref_haps_table.begin(); p != ref_haps_table.end(); ++p) {
		imputers.push_back(new OrphanRefImputer(records, *p,
													map_, deep_ids, w));
	}
	return imputers;
}

vector<int> VCFOrphanRoughRef::impute_each(size_t i) {
	return imputers[i]->impute(i);
}

void *VCFOrphanRoughRef::impute_small_in_thread(void *config) {
	auto	*c = static_cast<ConfigThread *>(config);
	auto	*vcf = c->vcf;
	const size_t	n = vcf->num_samples();
	for(size_t i = c->first; i < n; i += c->num_threads) {
		const auto	hs = vcf->impute_each(i);
		std::copy(hs.begin(), hs.end(), c->hs_table[i].begin());
	}
	
	return NULL;
}

void VCFOrphanRoughRef::impute(int T) {
	vector<vector<int>>	hs_table(num_samples(), vector<int>(DM()));
	vector<ConfigThread *>	configs(T);
	for(int i = 0; i < T; ++i)
		configs[i] = new ConfigThread(i, T, hs_table, this);
	
#ifndef DEBUG
	vector<pthread_t>	threads_t(T);
	for(int i = 0; i < T; ++i)
		pthread_create(&threads_t[i], NULL,
						&impute_small_in_thread, (void *)configs[i]);
	
	for(int i = 0; i < T; ++i)
		pthread_join(threads_t[i], NULL);
#else
	for(int i = 0; i < T; ++i)
		impute_small_in_thread(configs[i]);
#endif
	
	fill(hs_table);
	
	Common::delete_all(configs);
}

void VCFOrphanRoughRef::fill_each(size_t i, size_t k, const Table& h_table) {
	for(size_t j = 0; j < num_samples(); ++j) {
		const int	h = h_table[j][k];
		imputers[j]->update_genotypes_each_marker(h, i, j);
	}
}

// dummy
void VCFOrphanRoughRef::impute() {
	impute(1);
}
