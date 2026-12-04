#include <cstddef>

#include "../include/VCFLargeNoRef.h"

using namespace std;


//////////////////// VCFLargeNoRef ////////////////////

VCFLargeNoRef::~VCFLargeNoRef() {
	for(auto p = records.begin(); p != records.end(); ++p)
		delete *p;
}

void VCFLargeNoRef::impute() {
	vector<vector<int>>	h_table(num_samples());
	h_table[0] = mat_imputer.impute();
	h_table[1] = pat_imputer.impute();
	for(size_t i = 0; i < num_progenies(); ++i) {
		h_table[i+2] = prog_imputer.impute(i);
	}
	fill(h_table);
}

void VCFLargeNoRef::fill_each(size_t i, size_t k, const Table& h_table) {
	mat_imputer.update_genotypes_each_marker(h_table[0][k], i);
	pat_imputer.update_genotypes_each_marker(h_table[1][k], i);
	for(size_t j = 0; j < num_progenies(); ++j)
		prog_imputer.update_genotypes_each_marker(h_table[j+2][k], i, j);
}
