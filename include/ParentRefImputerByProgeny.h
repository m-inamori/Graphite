#ifndef __PARENTREFIMPUTERBYPROGENY
#define __PARENTREFIMPUTERBYPROGENY

#include "VCFFamily.h"
#include "VCFHMMRef.h"
#include "Map.h"


//////////////////// ParentRefImputerByProgeny ////////////////////

class ParentRefImputerByProgeny : public VCFHMMRef<VCFFamilyRecord> {
public:
	// (log of probability, previous hidden state)
	using DP = std::vector<std::pair<double, int>>;
	const double	MIN_PROB = -1e300;
	
private:
	const std::vector<VCFFamilyRecord *>&	records;
	const std::vector<std::vector<int>>&	ref_haps;
	const std::vector<std::vector<int>>	prev_h_table;
	const bool should_impute_mat;
	const std::vector<double>	DCc;
	const std::vector<double>	DCp;
	
public:
	ParentRefImputerByProgeny(const std::vector<VCFFamilyRecord *>& rs,
							const std::vector<std::vector<int>>& ref_haps,
							bool should_impute_mat_, const Map& map_,
							const std::vector<std::size_t>& deep_ids, double w);
	~ParentRefImputerByProgeny() { }
	
	std::vector<int> impute();
	void update_genotypes_each_marker(int h, std::size_t id);
	
private:
	std::size_t NH() const { return ref_haps.size(); }
	std::size_t should_imputed_index() const {
		return static_cast<std::size_t>(!should_impute_mat);
	}
	
	int compute_parent_gt(std::size_t i, int h) const;
	
	double emission_probability(std::size_t id, int h) const;
	double transition_probability(std::size_t i, int prev_h, int h) const;
	
	std::vector<DP> initialize_dp() const;
	
	std::vector<std::vector<int>>
				collect_possible_previous_hidden_states() const;
	
	void update_dp(std::size_t i, std::vector<DP>& dp) const;
	void update_genotypes(const std::vector<int>& hs);
};
#endif
