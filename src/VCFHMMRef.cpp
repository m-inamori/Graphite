#include <cmath>

#include "../include/VCFHMMRef.h"
#include "../include/VCFFamily.h"
#include "../include/VCFSelf.h"

using namespace std;


//////////////////// VCFHMMRef ////////////////////

template<typename R>
VCFHMMRef<R>::VCFHMMRef(const Map& map_, const vector<size_t>& di, double w) :
	VCFMeasurable(map_),
	deep_ids(di),
	E{{
	{{log(1.0-w*2), log(w/2), log(w/2), log(w), log(1.0-w*2), log(w/3),      log(w/3),       log(w/3)}},
	{{log(w/2), log(1.0-w*2), log(w/2), log(w), log(w/3),  log(0.9-5.3/3*w), log(0.1+0.1*w), log(w/3)}},
	{{log(w/2), log(1.0-w*2), log(w/2), log(w), log(w/3),  log(0.1+0.1*w), log(0.9-5.3/3*w), log(w/3)}},
	{{log(w/2), log(w/2), log(1.0-w*2), log(w), log(w/3),  log(w/3),         log(w/3),   log(1.0-w*2)}}
    }}
	{ }

template<typename R>
vector<double> VCFHMMRef<R>::calc_DCc(const vector<R *>& records) const {
	vector<double>	Cc(DM()-1);
	for(size_t i = 0; i < DM() - 1; ++i) {
		Cc[i] = Map::Kosambi(dist(records[deep_ids[i]],
								  records[deep_ids[i+1]]));
	}
	return Cc;
}

template<typename R>
vector<double> VCFHMMRef<R>::calc_DCp(const vector<R *>& records,
															double K) const {
	vector<double>	Cp(DM()-1);
	for(size_t i = 0; i < DM() - 1; ++i) {
		Cp[i] = Map::Kosambi(dist(records[deep_ids[i]],
								  records[deep_ids[i+1]]) * K);
	}
	return Cp;
}

template<typename R>
vector<int> VCFHMMRef<R>::trace_back(const vector<DP>& dps) const {
	const size_t	M = dps.size();
	vector<int>	hs(M, 0);
	
	pair<double, int>	max_pair(-1e300, 0);
	int	max_h = 0;
	const size_t	L = dps[0].size();
	for(int h = 0; h < (int)L; ++h) {
		if(dps.back()[h] > max_pair) {
			max_pair = dps.back()[h];
			max_h = h;
		}
	}
	hs[M-1] = max_h;
	int	prev_h = dps.back()[max_h].second;
	if(M >= 2) {
		hs[M-2] = prev_h;
		for(int i = (int)M - 2; i > 0; --i) {
			prev_h = dps[i][prev_h].second;
			hs[i-1] = prev_h;
		}
	}
	return hs;
}

template class VCFHMMRef<GenoRecord>;
template class VCFHMMRef<VCFFamilyRecord>;
template class VCFHMMRef<VCFSelfRecord>;
