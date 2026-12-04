#include <cmath>
#include "../include/OrphanRefImputer.h"
#include "../include/common.h"

using namespace std;

OrphanRefImputer::OrphanRefImputer(const vector<GenoRecord *>& rs,
									const vector<vector<int>>& ref_hs,
									const Map& map_,
									const vector<size_t>& deep_ids, double w) :
				VCFHMMRef(map_, deep_ids, w),
				records(rs),
				ref_haps(ref_hs),
				prev_h_table(collect_possible_previous_hidden_states()),
				DCp(calc_DCp(rs, 5.0)) { }

double OrphanRefImputer::emission_probability(size_t i, int h,
												int orphan_gt) const {
	const int	phased_gt = compute_phased_gt_by_refhaps(h, i);
	return E[phased_gt][orphan_gt];
}

vector<OrphanRefImputer::DP> OrphanRefImputer::initialize_dp(size_t io) const {
	const size_t	L = NH() * NH();
	vector<DP>	dp(DM(), DP(L, make_pair(MIN_PROB, 0)));
	const size_t	id = deep_ids[0];
	const auto	*record = records[id];
	const int	orphan_gt = record->unphased(io);
	for(int h = 0; h < (int)L; ++h) {	// hidden state
		const double	E_all = emission_probability(id, h, orphan_gt);
		dp[0][h] = make_pair(E_all, h);
	}
	return dp;
}

// Collect possible previous hidden states for the hidden state.
vector<vector<int>>
OrphanRefImputer::collect_possible_previous_hidden_states() const {
	const size_t	L = NH() * NH();
	vector<vector<int>>	prev_h_table(L, vector<int>());
	for(int h = 0; h < (int)L; ++h) {	// hidden state
		const int	hp1 = h % NH();
		const int	hp2 = h / NH();
		// Neither side will crossover
		for(int h1 = 0; h1 < (int)NH(); ++h1) {
			const int	prev_h1 = h1 + hp2 * NH();
			prev_h_table[h].push_back(prev_h1);
		}
		for(int h2 = 0; h2 < (int)NH(); ++h2) {
			if(h2 == hp2)	// for duplication
				continue;
			const int	prev_h1 = hp1 + h2 * NH();
			prev_h_table[h].push_back(prev_h1);
		}
	}
	
	return prev_h_table;
}

void OrphanRefImputer::update_dp(size_t i, size_t io, vector<DP>& dp) const {
	const size_t	L = NH() * NH();
	const size_t	id = deep_ids[i];
	const GenoRecord	*record = records[id];
	
	// observed
	const int	orphan_gt = record->unphased(io);
	
	for(int h = 0; h < (int)L; ++h) {
		const double	E_all = emission_probability(id, h, orphan_gt);
		
		const auto&	prev_hs = prev_h_table[h];
		for(auto p = prev_hs.begin(); p != prev_hs.end(); ++p) {
			const int	prev_h = *p;
			const double	To = transition_probability(i, prev_h, h);
			const double	prob = dp[i-1][prev_h].first + (To + E_all);
			dp[i][h] = max(dp[i][h], make_pair(prob, prev_h));
		}
	}
}

void OrphanRefImputer::update_genotypes_each_marker(
									int h, size_t id, size_t io) {
	const int	phased_gt = compute_phased_gt_by_refhaps(h, id);
	records[id]->set_geno(io, phased_gt | 4);
}

void OrphanRefImputer::update_genotypes(const vector<int>& hs, size_t io) {
	for(size_t i = 0; i < this->DM(); ++i) {
		const size_t	id = deep_ids[i];
		update_genotypes_each_marker(hs[i], id, io);
	}
}

vector<int> OrphanRefImputer::impute(size_t io) {
	// DP
	vector<DP>	dp = initialize_dp(io);
	for(int i = 1; i < (int)this->DM(); ++i) {
		update_dp(i, io, dp);
	}
	
	const vector<int>	hs = trace_back(dp);
	update_genotypes(hs, io);
	return hs;
}
