#ifndef __PARENTREFIMPUTER
#define __PARENTREFIMPUTER

#include <array>

#include "VCFFamily.h"
#include "VCFHMMRef.h"
#include "Map.h"


//////////////////// ParentRefImputer ////////////////////

class ParentRefImputer : public VCFHMMRef<VCFFamilyRecord> {
public:
	// (log of probability, previous hidden state)
	using DP = std::vector<std::pair<double, int>>;
	const double	MIN_PROB = -1e300;
	
private:
	const std::vector<VCFFamilyRecord *>&	records;
	const bool	should_impute_mat;
	const std::vector<std::vector<int>>	ref_haps;
	const std::vector<std::vector<int>>	prev_h_table;
	const std::array<std::array<std::array<double, 4>, 4>, 4>	Epc;
	const std::vector<double>	DCp;
	
public:
	ParentRefImputer(const std::vector<VCFFamilyRecord *>& rs,
						const Map& map_, bool should_impute_mat_,
						const std::vector<std::vector<int>>& ref_haps_,
						const std::vector<std::size_t>& deep_ids, double w) :
					VCFHMMRef(map_, deep_ids, w),
					records(rs),
					should_impute_mat(should_impute_mat_),
					ref_haps(ref_haps_),
					prev_h_table(collect_possible_previous_hidden_states()),
					Epc(calc_Epc(w)),
					DCp(calc_DCp(rs, 5.0)) { }
						
	~ParentRefImputer() { }
	
	std::vector<int> impute();
	void update_genotypes_each_marker(int h, std::size_t id);
	std::size_t NH() const { return ref_haps.size(); }
	
private:
	std::size_t phased_index() const { return should_impute_mat ? 0 : 1; }
	std::size_t num_progenies() const { return records[0]->num_samples()-2; }
	
	int compute_phased_gt_by_refhaps(int hp, std::size_t i) const {
		const int	hp1 = hp % NH();
		const int	hp2 = hp / NH();
		return ref_haps[hp1][i] | (ref_haps[hp2][i] << 1);
	}
	
	double progs_emission_probability(std::size_t i,
										int mat_gt, int pat_gt) const;
	double mat_emission_probability(std::size_t i, int h,
										int mat_gt, int pat_gt) const;
	double pat_emission_probability(std::size_t i, int h,
										int mat_gt, int pat_gt) const;
	double emission_probability(std::size_t i, int h,
										int mat_gt, int pat_gt) const;
	double transition_probability(std::size_t i, int prev_h, int h) const;
	
	std::vector<DP> initialize_dp() const;
	
	std::vector<std::vector<int>>
				collect_possible_previous_hidden_states() const;
	
	void update_dp(std::size_t i, std::vector<DP>& dp) const;
	void update_genotypes(const std::vector<int>& hs);
	
	static std::array<std::array<std::array<double, 4>, 4>, 4>
	calc_Epc(double w);
};
#endif
