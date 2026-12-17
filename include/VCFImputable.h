#ifndef __VCFIMPUTABLE
#define __VCFIMPUTABLE

#include "VCFFamily.h"


//////////////////// VCFImputable ////////////////////

class VCFImputable {
public:
	struct ConfigThread {
		std::size_t	first;
		std::size_t	num_threads;
		const std::vector<VCFImputable *>&	vcfs;
		
		ConfigThread(std::size_t i, std::size_t n,
						const std::vector<VCFImputable *>& vcfs_) :
									first(i), num_threads(n), vcfs(vcfs_) { }
	};
	
public:
	VCFImputable() { }
	virtual ~VCFImputable() { }
	
	// amount of computation
	virtual std::size_t amount() const = 0;
	virtual STRVEC imputed_samples() const = 0;
	virtual void impute() = 0;
	
public:
	static void impute_in_thread(void *config);
	static void impute_VCFs(std::vector<VCFImputable *>& vcfs, int T);
	static std::vector<std::vector<std::string>>
			collect_imputed_samples(const std::vector<VCFImputable *>& vcfs);
};

struct VCFPair {
	VCFImputable	*imp;
	VCFGenoBase		*base;
};
#endif
