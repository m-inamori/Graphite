#include <cmath>
#include "../include/KnownParentRefImputer.h"
#include "../include/common.h"

using namespace std;

KnownParentRefImputer::KnownParentRefImputer(
									const vector<VCFFamilyRecord *>& rs,
									bool is_mat_known_,
									const vector<vector<int>>& ref_hs,
									const Map& map_,
									const vector<size_t>& di, double w) :
				VCFHMMRef(map_, di, w),
				records(rs),
				is_mat_known(is_mat_known_),
				ref_haps(ref_hs),
				deep_ids(di),
				prev_h_table(collect_possible_previous_hidden_states()),
				Epc{{{{log(0.5-3*w/4), log(0.5-3*w/4), log(w/2), log(w)}},
				    {{log((1-w)/3),  log((1-w)/3), log((1-w)/3), log(w)}},
				    {{log((1-w)/3),  log((1-w)/3), log((1-w)/3), log(w)}},
				    {{log(w/2), log(0.5-3*w/4), log(0.5-3*w/4),  log(w)}}}},
				DCp(calc_DCp(rs, 5.0)) { }

double KnownParentRefImputer::progs_emission_probability(
											size_t id, int parent_gt) const {
	VCFFamilyRecord	*record = records[id];
	double	Ec = 0.0;
	for(size_t j = 0; j <num_progenies(); ++j) {
		const int	gt = record->get_geno(j+2);
		const int	oc = Genotype::unphased(gt);
		Ec += Epc[parent_gt][oc];
	}
	return Ec;
}

double KnownParentRefImputer::emission_probability(size_t id, int h) const {
	const size_t	index = should_impute_index();
	const int	parent_gt = records[id]->unphased(index);
	const int	phased_gt = compute_phased_gt_by_refhaps(h, id);
	return E[phased_gt][parent_gt] + progs_emission_probability(id, phased_gt);
}

double KnownParentRefImputer::transition_probability(size_t i,
													int prev_hp, int hp) const {
	const double	cp = DCp[i-1];
	const int	hp1 = hp % NH();
	const int	hp2 = hp / NH();
	const int	prev_hp1 = prev_hp % NH();
	const int	prev_hp2 = prev_hp / NH();
	return log(prev_hp1 != hp1 ? cp : 1.0 - cp) +
		   log(prev_hp2 != hp2 ? cp : 1.0 - cp);
}

vector<VCFHMMRef<VCFFamilyRecord>::DP>
					KnownParentRefImputer::initialize_dp() const {
	const size_t	L = num_states();
	vector<DP>	dp(DM(), DP(L, pair<double, int>(MIN_PROB, 0)));
	const size_t	id = deep_ids[0];
	for(int h = 0; h < (int)L; ++h) {
		const double	E_all = emission_probability(id, h);
		dp[0][h] = make_pair(E_all, h);
	}
	return dp;
}

// Collect possible previous hidden states for the hidden state.
vector<vector<int>>
KnownParentRefImputer::collect_possible_previous_hidden_states() const {
	const size_t	L = num_states();
	vector<vector<int>>	prev_h_table(L, vector<int>());
	for(int h = 0; h < (int)L; ++h) {	// hidden state
		const int	hp1 = h % NH();
		const int	hp2 = h / NH();
		// Neither side will crossover
		for(int h1 = 0; h1 < (int)NH(); ++h1) {
			const int	prev_h = h1 + hp2 * NH();
			prev_h_table[h].push_back(prev_h);
		}
		for(int h2 = 0; h2 < (int)NH(); ++h2) {
			if(h2 == hp2)
				continue;
			const int	prev_h = hp1 + h2 * NH();
			prev_h_table[h].push_back(prev_h);
		}
	}
	
	return prev_h_table;
}

void KnownParentRefImputer::update_dp(size_t i, vector<DP>& dp) const {
	const size_t	id = deep_ids[i];
	for(int h = 0; h < (int)num_states(); ++h) {
		const double	E_all = emission_probability(id, h);
		for(auto p = prev_h_table[h].begin(); p != prev_h_table[h].end(); ++p) {
			const int	prev_h = *p;
			const double	Tp = transition_probability(i, prev_h, h);
			const double	prob = dp[i-1][prev_h].first + (Tp + E_all);
			dp[i][h] = max(dp[i][h], make_pair(prob, prev_h));
		}
	}
}

void KnownParentRefImputer::update_genotypes_each_marker(int h, size_t id) {
	VCFFamilyRecord	*record = records[id];
	const size_t	index = should_impute_index();
	const int	phased_gt = compute_phased_gt_by_refhaps(h, id) | 4;
	record->set_geno(index, phased_gt);
}

void KnownParentRefImputer::update_genotypes(const vector<int>& hs) {
	for(size_t i = 0; i < this->DM(); ++i) {
		const size_t	id = deep_ids[i];
		update_genotypes_each_marker(hs[i], id);
	}
}

vector<int> KnownParentRefImputer::impute() {
	// DP
	vector<DP>	dp = initialize_dp();
	for(int i = 1; i < (int)this->DM(); ++i) {
		update_dp(i, dp);
	}
	
	const vector<int>	hs = trace_back(dp);
	update_genotypes(hs);
	return hs;
}
