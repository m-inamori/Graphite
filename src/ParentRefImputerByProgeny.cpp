#include <cmath>
#include "../include/ParentRefImputerByProgeny.h"
#include "../include/common.h"

using namespace std;

ParentRefImputerByProgeny::ParentRefImputerByProgeny(
									const vector<VCFFamilyRecord *>& rs,
									const vector<vector<int>>& ref_hs,
									bool should_impute_mat_,
									const Map& map_,
									const vector<size_t>& deep_ids, double w) :
					VCFHMMRef(map_, deep_ids, w), records(rs), ref_haps(ref_hs),
					prev_h_table(collect_possible_previous_hidden_states()),
					should_impute_mat(should_impute_mat_),
					DCc(calc_DCc(rs)), DCp(calc_DCp(rs, 5.0)) { }

int ParentRefImputerByProgeny::compute_parent_gt(size_t i, int h) const {
	const int	hw = h & 1;			// Which of the two haplotypes was passed
									// from the parent to the progeny
	const int	hc = (h >> 1) & 1;	// Which parent passed it to the progeny
	const int	hp = h >> 2;		// Those who have not passed to the progeny
	const int	prog_allele = records[i]->get_allele(1, hw);
	if(hc == 0)
		return prog_allele | (ref_haps[hp][i] << 1);
	else
		return ref_haps[hp][i] | (prog_allele << 1);
}

double ParentRefImputerByProgeny::emission_probability(size_t i, int h) const {
	const int	parent_phased_gt = compute_parent_gt(i, h);
	const size_t	index = should_imputed_index();
	const int	parent_gt = records[i]->unphased(index);
	return E[parent_phased_gt][parent_gt];
}

double ParentRefImputerByProgeny::transition_probability(size_t i,
													int prev_h, int h) const {
	const double	cc = DCc[i-1];
	const double	cp = DCp[i-1];
	const int	hc = (h >> 1) & 1;
	const int	hp = h >> 2;
	const int	prev_hc = (prev_h >> 1) & 1;
	const int	prev_hp = prev_h >> 2;
	return log(prev_hc != hc ? cc : 1.0 - cc) +
		   log(prev_hp != hp ? cp : 1.0 - cp);
}

vector<VCFHMMRef<VCFFamilyRecord>::DP>
						ParentRefImputerByProgeny::initialize_dp() const {
	const size_t	L = NH() << 2;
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
ParentRefImputerByProgeny::collect_possible_previous_hidden_states() const {
	const size_t	L = NH() << 2;
	vector<vector<int>>	prev_h_table(L, vector<int>());
	for(int h = 0; h < (int)L; ++h) {	// hidden state
		const int	hw = h & 1;		// invariant
		const int	hc = (h >> 1) & 1;
		const int	hp = h >> 2;
		// Neither side will crossover
		for(int prev_h = hw; prev_h < (int)L; prev_h += 2) {
			const int	prev_hc = (prev_h >> 1) & 1;
			const int	prev_hp = prev_h >> 2;
			if(prev_hp == hp || prev_hc == hc)
				prev_h_table[h].push_back(prev_h);
		}
	}
	
	return prev_h_table;
}

void ParentRefImputerByProgeny::update_dp(size_t i, vector<DP>& dp) const {
	const size_t	id = deep_ids[i];
	const size_t	L = NH() << 2;
	for(int h = 0; h < (int)L; ++h) {
		const double	E_all = emission_probability(id, h);
		for(auto p = prev_h_table[h].begin(); p != prev_h_table[h].end(); ++p) {
			const int	prev_h = *p;
			const double	Tp = transition_probability(i, prev_h, h);
			const double	prob = dp[i-1][prev_h].first + (Tp + E_all);
			dp[i][h] = max(dp[i][h], make_pair(prob, prev_h));
		}
	}
}

void ParentRefImputerByProgeny::update_genotypes_each_marker(int h, size_t id) {
	VCFFamilyRecord	*record = records[id];
	// The genotype may be swapped depending on which progeny inherited the haplotype.
	const bool	is_swapped = should_impute_mat ^ ((h & 1) == 0);
	const size_t	index = should_imputed_index();
	const int	parent_gt = compute_parent_gt(id, h) | 4;
	record->set_geno(index, parent_gt);
	if(is_swapped) {
		record->set_geno(index, Genotype::inverse(parent_gt));
	}
}

void ParentRefImputerByProgeny::update_genotypes(const vector<int>& hs) {
	for(size_t i = 0; i < this->DM(); ++i) {
		const size_t	id = deep_ids[i];
		update_genotypes_each_marker(hs[i], id);
	}
}

vector<int> ParentRefImputerByProgeny::impute() {
	// DP
	vector<DP>	dp = initialize_dp();
	for(int i = 1; i < (int)this->DM(); ++i) {
		update_dp(i, dp);
	}
	
	const vector<int>	hs = trace_back(dp);
	update_genotypes(hs);
	return hs;
}
