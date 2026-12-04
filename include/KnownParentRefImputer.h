#ifndef __KNOWNPARENTREFIMPUTER
#define __KNOWNPARENTREFIMPUTER

#include <array>

#include "VCFFamily.h"
#include "VCFHMMRef.h"
#include "Map.h"


//////////////////// KnownParentRefImputer ////////////////////

class KnownParentRefImputer : public VCFHMMRef<VCFFamilyRecord> {
public:
	// (log of probability, previous hidden state)
	using DP = std::vector<std::pair<double, int>>;
	const double	MIN_PROB = -1e300;
	
private:
	const std::vector<VCFFamilyRecord *>&	records;
	const bool	is_mat_known;
	const std::vector<std::vector<int>>	ref_haps;
	const std::vector<std::size_t>	deep_ids;
	const std::vector<std::vector<int>>	prev_h_table;
	const std::array<std::array<double, 4>, 4>	Epc;
	const std::vector<double>	DCp;
	
public:
	KnownParentRefImputer(const std::vector<VCFFamilyRecord *>& rs,
							bool is_mat_known_,
							const std::vector<std::vector<int>>& ref_haps_,
							const Map& map_,
							const std::vector<std::size_t>& di,
							double w);
	
	~KnownParentRefImputer() { }
	
	std::size_t should_impute_index() const { return is_mat_known ? 0 : 1; }
	std::vector<int> impute();
	void update_genotypes_each_marker(int h, std::size_t id);
	std::size_t NH() const { return ref_haps.size(); }
	std::size_t DM() const { return deep_ids.size(); }
	
private:
	std::size_t num_progenies() const { return records[0]->num_samples()-2; }
	std::size_t num_states() const { return NH() * NH(); }
	
	int compute_phased_gt_by_refhaps(int hp, std::size_t i) const {
		const int	hp1 = hp % NH();
		const int	hp2 = hp / NH();
		return ref_haps[hp1][i] | (ref_haps[hp2][i] << 1);
	}
	
	double progs_emission_probability(std::size_t i, int parent_gt) const;
	double emission_probability(std::size_t i, int h) const;
	double transition_probability(std::size_t i, int prev_hp, int hp) const;
	
	std::vector<DP> initialize_dp() const;
	
	std::vector<std::vector<int>>
				collect_possible_previous_hidden_states() const;
	
	void update_dp(std::size_t i, std::vector<DP>& dp) const;
	void update_genotypes(const std::vector<int>& hs);
	
	static std::array<std::array<double, 4>, 4> calc_Ep(double w);
	static std::array<std::array<std::array<double, 5>, 4>, 4>
	calc_Epc(double w);
};
#endif
