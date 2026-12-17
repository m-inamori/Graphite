#ifndef __SELFREFIMPUTER
#define __SELFREFIMPUTER

#include <array>
#include "VCFHMMRef.h"
#include "VCFSelf.h"
#include "Map.h"


//////////////////// SelfRefImputer ////////////////////

class SelfRefImputer : public VCFHMMRef<VCFSelfRecord> {
public:
	const double	MIN_PROB = -1e300;
	
private:
	const std::vector<VCFSelfRecord *>&	records;
	const std::vector<std::vector<int>>&	ref_haps;
	const std::vector<std::vector<int>>	prev_h_table;
	const std::vector<double>	DCc;
	const std::vector<double>	DCp;
	
public:
	SelfRefImputer(const std::vector<VCFSelfRecord *>& rs,
						const std::vector<std::vector<int>>& ref_hs,
						const Map& map_,
						const std::vector<std::size_t>& deep_ids, double w);
	~SelfRefImputer() { }
	
	void update_genotypes_each_marker(int h, std::size_t id);
	std::vector<int> impute();
	
private:
	std::size_t NH() const { return ref_haps.size(); }
	std::size_t M() const { return records.size(); }
	std::size_t num_states() const { return NH()*NH() << (num_progenies()*2); }
	std::size_t num_progenies() const {
		return records[0]->num_samples() - 1;
	}
	std::array<int, 3> decode_state(int h) const;
	
	bool is_only_one_or_zero_crossover(int hp1, int hp2, int hc,
														int prev_h) const;
	std::vector<std::vector<int>>
	collect_possible_previous_hidden_states() const;
	
	int parent_genotype(int hp1, int hp2, int i) const {
		return ref_haps[hp1][i] | (ref_haps[hp2][i] << 1);
	}
	
	std::vector<int> compute_progeny_phased_gts(int hc, int parent_gt) const;
	double progs_emission_probability(int hc, const std::vector<int>& ocs,
														int parent_gt) const;
	double emission_probability(int i, int h, int op,
								const std::vector<int>& ocs) const;
	
	double parent_transition_probability(int i, int prev_hp1, int prev_hp2,
														int hp1, int hp2) const;
	double progeny_transition_probability(int i, int prev_hc, int hc) const;
	double transition_probability(std::size_t i, int prev_h, int h) const;
	
	std::vector<DP> initialize_dp() const;
	
	void update_dp(std::size_t i, std::vector<DP>& dp) const;
	void update_genotypes(const std::vector<int>& hs);
};
#endif
