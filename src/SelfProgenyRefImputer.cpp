#include <cmath>
#include "../include/SelfProgenyRefImputer.h"
#include "../include/ParentImputer.h"
#include "../include/ProgenyImputer.h"
#include "../include/common.h"

using namespace std;


//////////////////// SelfProgenyRefImputer ////////////////////

SelfProgenyRefImputer::SelfProgenyRefImputer(
							const std::vector<VCFSelfRecord *>& rs,
							const Map& map_,
							const std::vector<std::size_t>& deep_ids,
							double w) :
											VCFHMMRef(map_, deep_ids, w),
											records(rs),
											DCc(calc_DCc(rs)) { }

double SelfProgenyRefImputer::emission_probability(int h, int parent_gt,
																int oc) const {
	const int	gt_prog = progeny_genotype(h, parent_gt);
	return E[gt_prog][oc&3];
}

double SelfProgenyRefImputer::transition_probability(int h, int prev_h,
															double cc) const {
	const int	h1 = h & 1;
	const int	h2 = h >> 1;
	const int	prev_h1 = prev_h & 1;
	const int	prev_h2 = prev_h >> 1;
	return (log(h1 != prev_h1 ? cc : 1.0 - cc) +
			log(h2 != prev_h2 ? cc : 1.0 - cc));
}

std::vector<VCFHMMRef<VCFSelfRecord>::DP>
				SelfProgenyRefImputer::initialize_dp(std::size_t iprog) const {
	vector<DP>	dp(DM(), DP(4, pair<double, int>(MIN_PROB, 0)));
	const size_t	id = deep_ids[0];
	const VCFSelfRecord	*record = records[id];
	const int	parent_gt = record->get_geno(0);
	const int	oc = record->unphased(iprog + 1);
	for(int h = 0; h < 4; ++h) {	// hidden state
		const double	E_all = emission_probability(h, parent_gt, oc);
		dp[0][h] = make_pair(E_all, h);
	}
	return dp;
}

void SelfProgenyRefImputer::update_dp(size_t i, size_t iprog,
												vector<DP>& dp) const {
	const size_t	id = deep_ids[i];
	const VCFSelfRecord	*record = records[id];
	const double	cc = DCc[i-1];
	const int	parent_gt = record->get_geno(0);
	const int	oc = record->unphased(iprog + 1);	// observed progeny's geno
	
	for(int h = 0; h < 4; ++h) {
		const double	E_all = emission_probability(h, parent_gt, oc);
		
		for(int prev_h = 0; prev_h < 4; ++prev_h) {
			const double	T_all = transition_probability(h, prev_h, cc);
			const double	prob = dp[i-1][prev_h].first + (T_all + E_all);
			dp[i][h] = max(dp[i][h], make_pair(prob, prev_h));
		}
	}
}

void SelfProgenyRefImputer::update_genotypes_each_marker(int h, size_t id,
																size_t iprog) {
	VCFSelfRecord	*record = records[id];
	const int	parent_gt = record->get_geno(0);
	const int	prog_gt = progeny_genotype(h, parent_gt);
	record->set_geno(iprog+1, prog_gt | 4);
}

void SelfProgenyRefImputer::update_genotypes(const vector<int>& hs,
															size_t iprog) {
	for(size_t i = 0; i < this->DM(); ++i) {
		const size_t	id = deep_ids[i];
		update_genotypes_each_marker(hs[i], id, iprog);
	}
}

vector<int> SelfProgenyRefImputer::impute(size_t iprog) {
	// DP
	vector<DP>	dp = initialize_dp(iprog);
	for(int i = 1; i < (int)this->DM(); ++i) {
		update_dp(i, iprog, dp);
	}
	
	const vector<int>	hs = trace_back(dp);
	update_genotypes(hs, iprog);
	return hs;
}
