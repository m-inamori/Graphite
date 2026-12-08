from __future__ import annotations

# coding: utf-8
# VCFOrphanRoughRef.py
# 孤立したサンプルを集めたVCF
# サンプルごとにリファレンスハプロタイプを切り替える

from VCF import VCFSmall
from GenoRecord import GenoRecord
from VCFGeno import VCFGenoBase
from VCFRefFillable import VCFRefFillable
from OrphanRefImputer import OrphanRefImputer
from Map import Map


#################### VCFOrphanRoughRef ####################

class VCFOrphanRoughRef(VCFGenoBase, VCFRefFillable):
	def __init__(self, samples: list[str], records: list[GenoRecord],
						ref_haps_table: list[list[list[int]]],
						map_: Map, deep_ids: list[int], orig_vcf: VCFSmall):
		VCFGenoBase.__init__(self, samples, orig_vcf)
		VCFRefFillable.__init__(self, deep_ids)
		self.imputers = [ OrphanRefImputer(records, ref_haps, map_,
														deep_ids, 0.01)
												for ref_haps in ref_haps_table ]
		self.records: list[GenoRecord] = records
		self.set_deep_ids = set(deep_ids)
	
	##### virtual methods for VCFGenoBase #####
	def __len__(self) -> int:
		return len(self.records)
	
	def get_record(self, i: int) -> GenoRecord:
		return self.records[i]
	
	def get_records(self) -> list[GenoRecord]:
		return self.records
	
	##### virtual methods for VCFRefFillable #####
	def is_deep(self, i: int) -> bool:
		return i in self.set_deep_ids
	
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		for j in range(len(self.samples)):
			self.imputers[j].update_genotypes_each_marker(h_table[j][k], i, j)
	
	##### non-virtual methods #####
	def impute(self) -> None:
		h_table = []
		for i in range(self.num_samples()):
			hs = self.imputers[i].impute(i)
			h_table.append(hs)
		self.fill(h_table)
