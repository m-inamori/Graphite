from __future__ import annotations

# coding: utf-8
# VCFOrphanRef.py
# 孤立したサンプルを集めたVCF

from GenoRecord import GenoRecord
from VCF import VCFSmall
from VCFGeno import VCFGenoBase
from VCFRefFillable import VCFRefFillable
from OrphanRefImputer import OrphanRefImputer
from Map import Map


#################### VCFOrphanRef ####################

class VCFOrphanRef(VCFGenoBase, VCFRefFillable):
	def __init__(self, samples: list[str], records: list[GenoRecord],
								ref_haps: list[list[int]], map_: Map,
								deep_ids: list[int], orig_vcf: VCFSmall):
		VCFGenoBase.__init__(self, samples, orig_vcf)
		VCFRefFillable.__init__(self, deep_ids)
		self.records: list[GenoRecord] = records
		self.imputer = OrphanRefImputer(records, ref_haps, map_, deep_ids, 0.01)
	
	##### virtual methods for VCFGenoBase #####
	def __len__(self) -> int:
		return len(self.records)
	
	def get_record(self, i: int) -> GenoRecord:
		return self.records[i]
	
	def get_records(self) -> list[GenoRecord]:
		return self.records
	
	##### non-virtual methods #####
	def impute(self) -> None:
		h_table = []
		for i in range(self.num_samples()):
			hs = self.imputer.impute(i)
			h_table.append(hs)
		self.fill(h_table)
	
	##### virtual methods for VCFRefFillable #####
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		for j in range(len(self.samples)):
			h = h_table[j][k]
			self.imputer.update_genotypes_each_marker(h, i, j)
