#include <cmath>
#include "../include/VCFSelfRef.h"
#include "../include/common.h"

using namespace std;


//////////////////// VCFSelfRef ////////////////////

VCFSelfRef::~VCFSelfRef() {
	Common::delete_all(records);
}

void VCFSelfRef::impute() {
	vector<vector<int>>	h_table(num_progenies());
	for(size_t i = 0; i < num_progenies(); ++i) {
		h_table[i] = imputer.impute(i);
	}
	fill(h_table);
}
