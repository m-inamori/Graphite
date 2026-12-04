from __future__ import annotations

# coding: utf-8
# VCFSelfParentImputedRef.py
# 自殖で親がimputeされている

from VCF import VCFSmall
from VCFGeno import VCFGenoBase
from GenoRecord import GenoRecord
from VCFRefSelfFillable import VCFRefSelfFillable
from SelfProgenyRefImputer import SelfProgenyRefImputer
from Map import *


#################### VCFSelfParentImputedRef ####################

class VCFSelfParentImputedRef(VCFRefSelfFillable):
	def __init__(self, samples: list[str], records: list[GenoRecord],
								map_: Map, deep_ids: list[int], vcf: VCFSmall):
		VCFRefSelfFillable.__init__(self, samples, vcf)
		self.records = records
		self.imputer = SelfProgenyRefImputer(records, map_, deep_ids, 0.01)
		self.set_deep_ids = set(deep_ids)
	
	##### virtual methods for VCFGenoBase #####
	def __len__(self) -> int:
		return len(self.records)
	
	def get_record(self, i: int) -> GenoRecord:
		return self.records[i]
	
	def get_records(self) -> list[GenoRecord]:
		return [ r for r in self.records ]
	
	##### virtual methods for VCFImputable #####
	def impute(self) -> None:
		h_table = []
		for iprog in range(self.num_progenies()):
			hs = self.imputer.impute(iprog)
			h_table.append(hs)
		self.fill(h_table)
	
	##### virtual methods for VCFRefFillable #####
	def is_deep(self, i: int) -> bool:
		return i in self.set_deep_ids
	
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		for j in range(self.num_progenies()):
			self.imputer.update_genotypes_each_marker(h_table[0][k], i, j)
	
	##### non-virtual methods #####
	def num_progenies(self) -> int:
		return len(self.samples) - 1
