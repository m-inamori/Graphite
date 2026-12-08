from __future__ import annotations

# coding: utf-8
# VCFSelfProgenyImputed.py
# 自殖で後代の一部がimputeされている

from VCF import VCFSmall
from VCFGeno import VCFGenoBase
from GenoRecord import GenoRecord
from VCFSelf import VCFSelfBase, VCFSelfRecord
from VCFImputable import VCFImputable
from SelfParentImputer import SelfParentImputer
from SelfProgenyImputer import SelfProgenyImputer
from Map import Map


#################### VCFSelfProgenyImputed ####################

class VCFSelfProgenyImputed(VCFSelfBase, VCFImputable):
	def __init__(self, samples: list[str],
						records: list[VCFSelfRecord],
						ref_haps: list[list[int]],
						ic: int, map_: Map, orig_vcf: VCFSmall):
		VCFSelfBase.__init__(self, samples, orig_vcf)
		VCFImputable.__init__(self)
		self.records: list[VCFSelfRecord] = records
		self.ic: int = ic	# index of imputed progeny
		self.parent_imputer = SelfParentImputer(records, ref_haps,
															ic, map_, 0.01)
		self.prog_imputer = SelfProgenyImputer(records, map_, 0.01)
	
	##### virtual methods for VCFGenoBase #####
	def __len__(self) -> int:
		return len(self.records)
	
	def get_record(self, i: int) -> GenoRecord:
		return self.records[i]
	
	def get_records(self) -> list[GenoRecord]:
		return [ r for r in self.records ]
	
	##### virtual methods for VCFSelfBase #####
	def get_self_record(self, i: int) -> VCFSelfRecord:
		return self.records[i]
	
	##### virtual methods for VCFImputable #####
	def impute(self) -> None:
		self.parent_imputer.impute()
		for iprog in range(self.num_progenies()):
			if iprog != self.ic:
				self.prog_imputer.impute(iprog)
