from __future__ import annotations

# coding: utf-8
# VCFSelfParentImputedRef.py
# 自殖で親がimputeされている

from GenoRecord import GenoRecord
from VCF import VCFSmall
from VCFSelf import VCFSelfBase, VCFSelfRecord
from VCFImputable import VCFImputable
from VCFRefFillable import VCFRefFillable
from SelfProgenyRefImputer import SelfProgenyRefImputer
from Map import Map


#################### VCFSelfParentImputedRef ####################

class VCFSelfParentImputedRef(VCFSelfBase, VCFImputable, VCFRefFillable):
	def __init__(self, samples: list[str], records: list[VCFSelfRecord],
							map_: Map, deep_ids: list[int], orig_vcf: VCFSmall):
		VCFSelfBase.__init__(self, samples, orig_vcf)
		VCFImputable.__init__(self)
		VCFRefFillable.__init__(self, deep_ids)
		self.records = records
		self.imputer = SelfProgenyRefImputer(records, map_, deep_ids, 0.01)
	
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
		for iprog in range(self.num_progenies()):
			hs = self.imputer.impute(iprog)
			h_table.append(hs)
		self.fill(h_table)
	
	##### virtual methods for VCFRefFillable #####
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		for j in range(self.num_progenies()):
			self.imputer.update_genotypes_each_marker(h_table[0][k], i, j)
