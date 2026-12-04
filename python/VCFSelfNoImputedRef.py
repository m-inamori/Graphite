from __future__ import annotations

# coding: utf-8
# VCFSelfNoImputedRef.py
# 自殖でimputedなサンプルが一つもない

from VCF import VCFSmall
from VCFSelfImputable import VCFSelfImputable
from VCFRefSelfFillable import VCFRefSelfFillable
from GenoRecord import GenoRecord
from SelfRefImputer import SelfRefImputer
from Map import *


#################### VCFSelfNoImputedRef ####################

class VCFSelfNoImputedRef(VCFRefSelfFillable):
	def __init__(self, samples: list[str],
						records: list[GenoRecord],
						ref_haps: list[list[int]],
						map_: Map, deep_ids: list[int], vcf: VCFSmall):
		VCFRefSelfFillable.__init__(self, samples, vcf)
		self.records: list[GenoRecord] = records
		self.imputer = SelfRefImputer(records, ref_haps, map_, deep_ids, 0.01)
		self.set_deep_ids = set(deep_ids)
	
	##### virtual methods for VCFGenoBase #####
	def __len__(self) -> int:
		return len(self.records)
	
	def get_record(self, i: int) -> GenoRecord:
		return self.records[i]
	
	def get_records(self) -> list[GenoRecord]:
		return [ r for r in self.records ]
	
	##### virtual methods for VCFGenoBase #####
	def impute(self) -> None:
		hs = self.imputer.impute()
		self.fill([hs])
	
	##### virtual methods for VCFRefFillable #####
	def is_deep(self, i: int) -> bool:
		return i in self.set_deep_ids
	
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		self.imputer.update_genotypes_each_marker(h_table[0][k], i)
