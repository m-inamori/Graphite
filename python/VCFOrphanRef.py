from __future__ import annotations

# coding: utf-8
# VCFOrphanRef.py
# 孤立したサンプルを集めたVCF

from typing import List, Tuple

from VCF import VCFSmall
from VCFGeno import VCFGenoBase
from GenoRecord import GenoRecord
from VCFFamily import *
from OrphanRefImputer import OrphanRefImputer
from VCFRefSelfFillable import VCFRefSelfFillable
from Map import Map


#################### VCFOrphanRef ####################

DP = List[Tuple[float, int]]	# (log of probability, prev h)
MIN_PROB = -1e300

class VCFOrphanRef(VCFRefSelfFillable):
	def __init__(self, samples: list[str], records: list[GenoRecord],
								ref_haps: list[list[int]], map_: Map,
								deep_ids: list[int], vcf: VCFSmall):
		VCFRefSelfFillable.__init__(self, samples, vcf)
		self.records: list[GenoRecord] = records
		self.imputer = OrphanRefImputer(records, ref_haps, map_, deep_ids, 0.01)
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
	
	def impute(self) -> None:
		h_table = []
		for i in range(self.num_samples()):
			hs = self.imputer.impute(i)
			h_table.append(hs)
		self.fill(h_table)
	
	##### virtual methods for VCFRefFillable #####
	def is_deep(self, i: int) -> bool:
		return i in self.set_deep_ids
	
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		for j in range(len(self.samples)):
			h = h_table[j][k]
			self.imputer.update_genotypes_each_marker(h, i, j)
