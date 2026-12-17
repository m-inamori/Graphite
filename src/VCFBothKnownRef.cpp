#include <cmath>
#include "../include/VCFBothKnownRef.h"
#include "../include/common.h"

using namespace std;

VCFBothKnownRef::~VCFBothKnownRef() {
	Common::delete_all(records);
}

void VCFBothKnownRef::impute() {
	vector<vector<int>>	h_table(num_samples());
	h_table[0] = mat_imputer.impute();
	h_table[1] = pat_imputer.impute();
	for(size_t i = 2; i < num_samples(); ++i) {
		h_table[i] = prog_imputer.impute(i-2);
	}
	fill(h_table);
}

void VCFBothKnownRef::fill_each(size_t i, size_t k, const Table& h_table) {
	mat_imputer.update_genotypes_each_marker(h_table[0][k], i);
	pat_imputer.update_genotypes_each_marker(h_table[1][k], i);
	for(size_t j = 0; j < num_progenies(); ++j) {
		const int	h = h_table[j+2][k];
		prog_imputer.update_genotypes_each_marker(h, i, j);
	}
}
