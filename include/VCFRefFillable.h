#ifndef __VCFREFFILLABLE
#define __VCFREFFILLABLE

#include <cstddef>
#include <set>

#include "GenoRecord.h"


//////////////////// VCFRefFillable ////////////////////

class VCFRefFillable {
public:
	using Table = std::vector<std::vector<int>>;
	
private:
	std::vector<std::size_t>	deep_ids;
	std::set<std::size_t>		set_deep_ids;
	
public:
	VCFRefFillable(const std::vector<std::size_t>& di) :
										deep_ids(di),
										set_deep_ids(di.begin(), di.end()) { }
	virtual ~VCFRefFillable() { }
	
	virtual std::size_t size() const = 0;
	virtual void fill_each(std::size_t i, std::size_t k,
									const Table& h_table) = 0;
	virtual GenoRecord *get_record(std::size_t i) const = 0;
	
public:
	bool is_deep(std::size_t i) const {
		return set_deep_ids.find(i) != set_deep_ids.end();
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
