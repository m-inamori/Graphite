#ifndef __PARENTNOREFIMPUTER
#define __PARENTNOREFIMPUTER

#include "VCFFamily.h"
#include "VCFHMMRef.h"
#include "Map.h"


//////////////////// ParentNoRefImputer ////////////////////

class ParentNoRefImputer : public VCFHMMRef<VCFFamilyRecord> {
public:
	// (log of probability, previous hidden state)
	using DP = std::vector<std::pair<double, int>>;
	const double	MIN_PROB = -1e300;
	using EpcArray = std::array<std::array<std::array<double, 5>, 5>, 5>;
	
private:
	const std::vector<VCFFamilyRecord *>&	records;
	const bool	is_mat;
	const std::vector<std::vector<int>>	ref_haps;
	const std::vector<std::vector<int>>	prev_h_table;
	const EpcArray	Epc;
	const std::vector<double>	DCp;
	
public:
	ParentNoRefImputer(const std::vector<VCFFamilyRecord *>& rs,
						const Map& map_, bool is_mat_,
						const std::vector<std::vector<int>>& ref_haps_,
						const std::vector<std::size_t>& deep_ids, double w) :
					VCFHMMRef(map_, deep_ids, w),
					records(rs),
					is_mat(is_mat_),
					ref_haps(ref_haps_),
					prev_h_table(collect_possible_previous_hidden_states()),
					Epc(calc_Epc(w)),
					DCp(calc_DCp(rs, 5.0)) { }
	~ParentNoRefImputer() { }
	
	std::vector<int> impute();
	int ref_allele(int h, std::size_t i) const { return ref_haps[h][i]; }
	void update_genotypes_each_marker(int h, std::size_t id);
	
private:
	std::size_t NH() const { return ref_haps.size(); }
	std::size_t M() const { return ref_haps[0].size(); }
	std::size_t L() const { return NH()*NH(); }		// num of DP states
	std::size_t num_progenies() const { return records[0]->num_progenies(); }
	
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
	
private:
	static EpcArray calc_Epc(double w);
	
};
#endif
