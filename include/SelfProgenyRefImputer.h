#ifndef __SELFPROGENYREFIMPUTER
#define __SELFPROGENYREFIMPUTER

#include <array>

#include "VCFSelf.h"
#include "VCFHMMRef.h"
#include "Map.h"


//////////////////// SelfProgenyRefImputer ////////////////////

class SelfProgenyRefImputer : public VCFHMMRef<VCFSelfRecord> {
public:
	const double	MIN_PROB = -1e300;
	
private:
	const std::vector<VCFSelfRecord *>&	records;
	const std::vector<std::vector<int>>	prev_h_table;
	const std::vector<double>	DCc;
	
public:
	SelfProgenyRefImputer(const std::vector<VCFSelfRecord *>& rs,
							const Map& map_,
							const std::vector<std::size_t>& di,
							double w);
	
	~SelfProgenyRefImputer() { }
	
	std::vector<int> impute(std::size_t iprog);
	void update_genotypes_each_marker(int h, std::size_t id, std::size_t iprog);
	
private:
	std::size_t num_progenies() const { return records[0]->num_samples()-1; }
	
	int progeny_genotype(int h, int parent_gt) const {
		const int	hc1 = h & 1;
		const int	hc2 = h >> 1;
		return ((parent_gt >> hc1) & 1) | (((parent_gt >> hc2) & 1) << 1);
	}
	
	double emission_probability(int h, int parent_gt, int oc) const;
	double transition_probability(int h, int prev_h, double cc) const;
	
	std::vector<DP> initialize_dp(std::size_t iprog) const;
	
	std::vector<std::vector<int>>
				collect_possible_previous_hidden_states() const;
	
	void update_dp(std::size_t i, std::size_t iprog, std::vector<DP>& dp) const;
	void update_genotypes(const std::vector<int>& hs, std::size_t iprog);
};
#endif
