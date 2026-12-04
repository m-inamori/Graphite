#ifndef __VCFHMMREF
#define __VCFHMMREF

#include <array>

#include "GenoRecord.h"
#include "Map.h"

class VCFFamilyRecord;


//////////////////// VCFHMMRef ////////////////////

template<typename R>
class VCFHMMRef : public VCFMeasurable {
public:
	// (log of probability, previous hidden state)
	using DP = std::vector<std::pair<double, int>>;
	
protected:
	const std::vector<std::size_t>	deep_ids;
	const std::array<std::array<double, 8>, 4>	E;	// exhaust probabilities
	
public:
	VCFHMMRef(const Map& map_,
				const std::vector<std::size_t>& deep_ids,
				double w);
	~VCFHMMRef() { }
	
	std::size_t DM() const { return deep_ids.size(); }
	
protected:
	std::vector<double> calc_DCc(
						const std::vector<R *>& records) const;
	std::vector<double> calc_DCp(const std::vector<R *>& records,
															double K) const;
	std::vector<int> trace_back(const std::vector<DP>& dps) const;
	
	// genetic distance between two records
	double dist(const GenoRecord *r1, const GenoRecord *r2) const {
		const double	d = (cM(r2->get_pos()) - cM(r1->get_pos())) / 100;
		if(d != 0.0)
			return d;
		else	// probably outside map
			return (r2->get_pos() - r1->get_pos()) * 1e-6;
	}
};
#endif
