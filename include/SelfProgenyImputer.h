#ifndef __SELFPROGENYIMPUTER
#define __SELFPROGENYIMPUTER

#include "VCFSelf.h"
#include "VCFHMM.h"
#include "Map.h"


//////////////////// SelfProgenyImputer ////////////////////

class SelfProgenyImputer : public VCFHMM<VCFSelfRecord> {
public:
	// (log of probability, previous hidden state)
	using DP = std::vector<std::pair<double, int>>;
	const double	MIN_PROB = -1e300;
	
private:
	const std::vector<VCFSelfRecord *>	records;
	const std::vector<double>	Cc;
	
public:
	SelfProgenyImputer(const std::vector<VCFSelfRecord *>& rs,
										const Map& map_, double w);
	~SelfProgenyImputer() { }
	
	void impute(std::size_t iprog);
	
private:
	std::vector<double> calc_Cc(const std::vector<VCFSelfRecord *>& rs) const;
	std::size_t M() const { return records.size(); }
	
	int progeny_genotype(int h, int parent_gt) const {
		const int	hc1 = h & 1;
		const int	hc2 = h >> 1;
		return ((parent_gt >> hc1) & 1) | (((parent_gt >> hc2) & 1) << 1);
	}
	
	double emission_probability(int h, int parent_gt, int oc) const;
	
	double transition_probability(std::size_t i, int prev_h, int h) const;
	
	std::vector<DP> initialize_dp(std::size_t iprog) const;
	
	void update_dp(std::size_t i, std::size_t iprog, std::vector<DP>& dp) const;
	void update_genotypes(const std::vector<int>& hs, std::size_t iprog);
};
#endif
