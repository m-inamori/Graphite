from __future__ import annotations

# coding: utf-8
# VCFSelfProgenyImputedRef.py
# 自殖で後代の一部がimputeされている

from VCF import VCFSmall
from VCFGeno import VCFGenoBase
from GenoRecord import GenoRecord
from VCFSelfImputable import VCFSelfImputable
from SelfParentRefImputer import SelfParentRefImputer
from SelfProgenyRefImputer import SelfProgenyRefImputer
from VCFRefSelfFillable import VCFRefSelfFillable
from Map import Map


#################### VCFSelfProgenyImputedRef ####################

class VCFSelfProgenyImputedRef(VCFRefSelfFillable):
	def __init__(self, samples: list[str],
						records: list[GenoRecord], ref_haps: list[list[int]],
						ic: int, map_: Map, deep_ids: list[int], vcf: VCFSmall):
		VCFRefSelfFillable.__init__(self, samples, vcf)
		self.records: list[GenoRecord] = records
		self.ic: int = ic	# index of imputed progeny
		self.parent_imputer = SelfParentRefImputer(records, ref_haps,
													ic, map_, deep_ids, 0.01)
		self.prog_imputer = SelfProgenyRefImputer(records, map_, deep_ids, 0.01)
		self.set_deep_ids = set(deep_ids)
	
	##### virtual methods for VCFGenoBase #####
	def __len__(self) -> int:
		return len(self.records)
	
	def get_record(self, i: int) -> GenoRecord:
		return self.records[i]
	
	def get_records(self) -> list[GenoRecord]:
		return self.records
	
	##### non-virtual methods #####
	def get_samples(self) -> list[str]:
		return self.samples
	
	def num_progenies(self) -> int:
		return len(self.get_samples()) - 1
	
	##### virtual methods for VCFImputable #####
	def impute(self) -> None:
		h_table = []
		hs = self.parent_imputer.impute()
		h_table.append(hs)
		for iprog in range(self.num_progenies()):
			if iprog != self.ic:
				self.prog_imputer.impute(iprog)
				h_table.append(hs)
		self.fill(h_table)
	
	##### virtual methods for VCFRefFillable #####
	def is_deep(self, i: int) -> bool:
		return i in self.set_deep_ids
	
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		self.parent_imputer.update_genotypes_each_marker(h_table[0][k], i)
		for iprog in range(self.num_progenies()):
			if iprog != self.ic:
				j = iprog + 1 if iprog < self.ic else iprog
				h = h_table[j][k]
				self.prog_imputer.update_genotypes_each_marker(h, i, iprog)
