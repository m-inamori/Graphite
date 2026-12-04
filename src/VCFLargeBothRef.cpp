#include <cstddef>

#include "../include/VCFLargeBothRef.h"

using namespace std;


//////////////////// VCFLargeBothRef ////////////////////

VCFLargeBothRef::~VCFLargeBothRef() {
	for(auto p = records.begin(); p != records.end(); ++p)
		delete *p;
}

STRVEC VCFLargeBothRef::imputed_samples() const {
	STRVEC	ss = samples;
	ss.erase(ss.begin(), ss.begin() + 2);
	return ss;
}

void VCFLargeBothRef::impute() {
	vector<vector<int>>	h_table(num_progenies());
	for(size_t i = 0; i < num_progenies(); ++i) {
		h_table[i] = imputer.impute(i);
	}
	fill(h_table);
}

void VCFLargeBothRef::fill_each(size_t i, size_t k, const Table& h_table) {
	for(size_t j = 0; j < num_progenies(); ++j)
		imputer.update_genotypes_each_marker(h_table[j][k], i, j);
}
