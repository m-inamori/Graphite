#include <cmath>
#include "../include/ProgenyRefImputerByOneParent.h"
#include "../include/common.h"

using namespace std;

ProgenyRefImputerByOneParent::ProgenyRefImputerByOneParent(
									const vector<VCFFamilyRecord *>& rs,
									const vector<vector<int>>& ref_hs,
									bool is_mat, const Map& map_,
									const vector<size_t>& deep_ids, double w) :
										VCFHMMRef(map_, deep_ids, w), records(rs),
										ref_haps(ref_hs),
										is_mat_imputed(is_mat),
										DCc(calc_DCc(rs)),
										DCp(calc_DCp(rs, 5.0)) { }

double ProgenyRefImputerByOneParent::emission_probability(size_t i, size_t j,
														int h,
														int parent_gt) const {
	const int	oc = records[i]->unphased(j+2);
	const auto	alleles = parent_alleles(h, i);
	const int	mat_a = alleles.first;
	const int	pat_a = alleles.second;
	const int	phased_gt = Genotype::from_alleles(mat_a, pat_a) & 3;
	return E[phased_gt][oc];
}

vector<ProgenyRefImputerByOneParent::DP>
ProgenyRefImputerByOneParent::initialize_dp(size_t j) const {
	const size_t	L = NH() * 2;
	vector<DP>	dp(DM(), DP(L, pair<double, int>(MIN_PROB, 0)));
	const size_t	id = deep_ids[0];
	const VCFFamilyRecord	*record = records[id];
	const int	parent_gt = is_mat_imputed ? record->mat_gt() :
												record->pat_gt();
	for(int h = 0; h < (int)L; ++h) {	// hidden state
		const double	E_all = emission_probability(id, j, h, parent_gt);
		dp[0][h] = make_pair(E_all, h);
	}
	return dp;
}

void ProgenyRefImputerByOneParent::update_dp(size_t i, size_t j,
												vector<DP>& dp) const {
	const size_t	L = NH() * 2;
	const size_t	id = deep_ids[i];
	const VCFFamilyRecord	*record = records[id];
	const int	parent_gt = is_mat_imputed ? record->mat_gt() :
												record->pat_gt();
	
	for(int h = 0; h < (int)L; ++h) {
		const double	E = emission_probability(id, j, h, parent_gt);
		for(int prev_h = 0; prev_h < (int)L; ++prev_h) {
			const double	T = transition_probability(i, prev_h, h);
			const double	prob = dp[i-1][prev_h].first + (T + E);
			dp[i][h] = max(dp[i][h], make_pair(prob, prev_h));
		}
	}
}

void ProgenyRefImputerByOneParent::update_genotypes_each_marker(int h,
																size_t id,
																size_t j) {
	VCFFamilyRecord	*record = records[id];
	const auto	alleles = parent_alleles(h, id);
	const int	mat_a = alleles.first;
	const int	pat_a = alleles.second;
	const int	phased_gt = Genotype::from_alleles(mat_a, pat_a);
	record->set_geno(j+2, phased_gt);
}

void ProgenyRefImputerByOneParent::update_genotypes(size_t j,
													const vector<int>& hs) {
	for(size_t i = 0; i < this->DM(); ++i) {
		const size_t	id = deep_ids[i];
		update_genotypes_each_marker(hs[i], id, j);
	}
}

vector<int> ProgenyRefImputerByOneParent::impute(size_t j) {
	// DP
	vector<DP>	dp = initialize_dp(j);
	for(int i = 1; i < (int)this->DM(); ++i) {
		update_dp(i, j, dp);
	}
	
	const vector<int>	hs = trace_back(dp);
	update_genotypes(j, hs);
	return hs;
}
