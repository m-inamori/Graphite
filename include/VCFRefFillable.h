#ifndef __VCFREFFILLABLE
#define __VCFREFFILLABLE

#include <set>

#include "VCFImputable.h"


//////////////////// VCFRefFillable ////////////////////

class VCFRefFillable : public VCFImputable {
public:
	using Table = std::vector<std::vector<int>>;
	
private:
	std::vector<std::size_t>	deep_ids;
	std::set<std::size_t>		set_deep_ids;
	
public:
	VCFRefFillable(const STRVEC& s, const std::vector<std::size_t>& di,
													const VCFSmall *vcf) :
										VCFImputable(s, vcf),
										deep_ids(di),
										set_deep_ids(di.begin(), di.end()) { }
	virtual ~VCFRefFillable() { }
	
	virtual void fill_each(std::size_t i, std::size_t k,
									const Table& h_table) = 0;
	
public:
	bool is_deep(std::size_t i) const {
		return set_deep_ids.find(i) != set_deep_ids.end();
	}
	
	int gt_from_parents(std::size_t i, int h1, int h2) const {
		const GenoRecord	*record = get_record(i);
		const int	a1 = record->get_allele(0, h1);
		const int	a2 = record->get_allele(1, h2);
		return Genotype::from_alleles(a1, a2);
	}
	
	// Fill in with the first haplotype
	void fill_top(std::size_t id, const Table& h_table) {
		fill_range(0, id, 0, h_table);
	}
	
	// Fill in with the last haplotype
	void fill_bottom(std::size_t id, const Table& h_table) {
		fill_range(id+1, size(), h_table[0].size() - 1, h_table);
	}
	
	std::size_t mid_point(std::size_t id1, std::size_t id2) const {
		const ll	s = get_record(id1)->get_pos() + get_record(id2)->get_pos();
		for(size_t i = id1 + 1; i < id2; ++i) {
			if(get_record(i)->get_pos() * 2 >= s)
				return i;
		}
		return id2;
	}
	
	void fill_mid(std::size_t i, std::size_t id1, std::size_t id2,
												const Table& h_table) {
		const std::size_t	mid = mid_point(id1, id2);
		fill_range(id1 + 1, mid, i, h_table);
		fill_range(mid, id2, i + 1, h_table);
	}
	
	// Fill the region from first to last
	// using the haplotype of the k-th deep record.
	void fill_range(std::size_t first, std::size_t last, std::size_t k,
													const Table& h_table) {
		for(size_t i = first; i < last; ++i)
			fill_each(i, k, h_table);
	}
	
	void fill(const Table& h_table) {
		fill_top(deep_ids[0], h_table);
		for(std::size_t i = 0; i < deep_ids.size() - 1; ++i)
			fill_mid(i, deep_ids[i], deep_ids[i+1], h_table);
		fill_bottom(deep_ids.back(), h_table);
	}
};
#endif
