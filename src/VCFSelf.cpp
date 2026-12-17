#include "../include/VCFSelf.h"

using namespace std;


//////////////////// VCFSelfRecord ////////////////////

vector<int> VCFSelfRecord::progeny_gts() const {
	vector<int>	prog_geno(geno.size() - 1);
	std::copy(geno.begin()+1, geno.end(), prog_geno.begin());
	return prog_geno;
}

vector<int> VCFSelfRecord::extract_sample_genotypes(size_t c,
									const vector<VCFSelfRecord *>& records) {
	vector<int>	gts(records.size());
	for(size_t i = 0; i < records.size(); ++i) {
		gts[i] = records[i]->get_geno(c);
	}
	return gts;
}


//////////////////// VCFSelfBase ////////////////////

STRVEC VCFSelfBase::get_progeny() const {
	STRVEC	progeny(samples.size() - 1);
	std::copy(samples.begin()+1, samples.end(), progeny.begin());
	return progeny;
}


//////////////////// VCFSelf ////////////////////

VCFSelf *VCFSelf::create_by_two_vcfs(const VCFGenoBase *vcf1,
											const VCFSmall *vcf2,
											const STRVEC& samples) {
	// assume that samples are [mat, pat, prog1, prog2, ...]
	const vector<size_t>	columns1 = vcf1->extract_columns(samples);
	const vector<size_t>	columns2 = vcf2->extract_columns(samples);
	vector<VCFSelfRecord *>	new_records;
	for(size_t i = 0; i < vcf1->size(); ++i) {
		const auto	*record1 = vcf1->get_record(i);
		const auto	*record2 = vcf2->get_record(i);
		vector<int>	geno;
		for(size_t j = 0; j < samples.size(); ++j) {
			if(columns1[j] != string::npos)
				geno.push_back(record1->get_geno(columns1[j]));
			else if(columns2[j] != string::npos)
				geno.push_back(
					Genotype::all_gt_to_int(record2->get_gt(columns2[j]-9)));
			else
				geno.push_back(Genotype::NA);
		}
		auto	*new_record = new VCFSelfRecord(record1->get_pos(), geno);
		new_records.push_back(new_record);
	}
	return new VCFSelf(samples, new_records, vcf2);
}
