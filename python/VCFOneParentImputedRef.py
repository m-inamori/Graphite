from __future__ import annotations

# coding: utf-8
# VCFOneParentImputedRef.py
# 片親だけimputeされていてもう片親はknown

from VCF import VCFSmall
from GenoRecord import GenoRecord
from VCFFamily import VCFFamilyRecord
from VCFRefFillable import VCFRefFillable
from ParentProgenyRefImputer import ParentProgenyRefImputer
from Map import *


#################### VCFOneParentImputedRef ####################

class VCFOneParentImputedRef(VCFRefFillable):
	def __init__(self, samples: list[str], records: list[VCFFamilyRecord],
					ref_haps: list[list[int]], should_impute_mat: bool,
					map_: Map, deep_ids: list[int], vcf: VCFSmall):
		VCFRefFillable.__init__(self, samples, vcf)
		self.records: list[VCFFamilyRecord] = records
		self.imputer = ParentProgenyRefImputer(records, ref_haps,
												should_impute_mat,
												map_, deep_ids, 0.01)
		self.should_impute_mat = should_impute_mat
		self.set_deep_ids = set(deep_ids)
	
	##### virtual methods for VCFGenoBase #####
	def __len__(self) -> int:
		return len(self.records)
	
	def get_record(self, i: int) -> GenoRecord:
		return self.records[i]
	
	def get_records(self) -> list[GenoRecord]:
		return [ r for r in self.records ]
	
	##### virtual methods for VCFFamilyBase #####
	def get_family_record(self, i: int) -> VCFFamilyRecord:
		return self.records[i]
	
	##### virtual methods for VCFImputable #####
	def impute(self) -> None:
		hs = self.imputer.impute()
		self.fill([hs])
	
	##### virtual methods for VCFRefFillable #####
	def is_deep(self, i: int) -> bool:
		return i in self.set_deep_ids
	
	# firstからlastまでdeepでk番目のハプロタイプで埋める
	def fill_all(self, first: int, last: int, k: int,
								h_table: list[list[int]]) -> None:
		for i in range(first, last):
			self.imputer.update_genotypes_each_marker(h_table[0][k], i)
