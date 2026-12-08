from __future__ import annotations

# coding: utf-8
# VCFSelfProgenyImputedRef.py
# 自殖で後代の一部がimputeされている

from VCF import VCFSmall
from VCFSelf import VCFSelfBase, VCFSelfRecord
from GenoRecord import GenoRecord
from VCFImputable import VCFImputable
from VCFRefFillable import VCFRefFillable
from SelfParentRefImputer import SelfParentRefImputer
from SelfProgenyRefImputer import SelfProgenyRefImputer
from Map import Map


#################### VCFSelfProgenyImputedRef ####################

class VCFSelfProgenyImputedRef(VCFSelfBase, VCFImputable, VCFRefFillable):
	def __init__(self, samples: list[str], records: list[VCFSelfRecord],
					ref_haps: list[list[int]], ic: int,
					map_: Map, deep_ids: list[int], orig_vcf: VCFSmall):
		VCFSelfBase.__init__(self, samples, orig_vcf)
		VCFImputable.__init__(self)
		VCFRefFillable.__init__(self, deep_ids)
		self.records: list[VCFSelfRecord] = records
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
		return [ r for r in self.records ]
	
	##### virtual methods for VCFSelfBase #####
	def get_self_record(self, i: int) -> VCFSelfRecord:
		return self.records[i]
	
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
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		self.parent_imputer.update_genotypes_each_marker(h_table[0][k], i)
		for iprog in range(self.num_progenies()):
			if iprog != self.ic:
				j = iprog + 1 if iprog < self.ic else iprog
				h = h_table[j][k]
				self.prog_imputer.update_genotypes_each_marker(h, i, iprog)
