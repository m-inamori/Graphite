#include <cstddef>

#include "../include/VCFLargeOneRef.h"

using namespace std;


//////////////////// VCFLargeOneRef ////////////////////

VCFLargeOneRef::~VCFLargeOneRef() {
	for(auto p = records.begin(); p != records.end(); ++p)
		delete *p;
}

STRVEC VCFLargeOneRef::imputed_samples() const {
	STRVEC	ss = samples;
	const size_t	index = is_mat_ref ? 0 : 1;
	ss.erase(ss.begin() + index);
	return ss;
}

void VCFLargeOneRef::impute() {
	vector<vector<int>>	h_table(num_samples()-1);
	h_table[0] = parent_imputer.impute();
	for(size_t i = 0; i < num_progenies(); ++i)
		h_table[i+1] = prog_imputer.impute(i);
	fill(h_table);
}

void VCFLargeOneRef::fill_each(size_t i, size_t k, const Table& h_table) {
	parent_imputer.update_genotypes_each_marker(h_table[0][k], i);
	for(size_t j = 0; j < num_progenies(); ++j)
		prog_imputer.update_genotypes_each_marker(h_table[j+1][k], i, j);
}
