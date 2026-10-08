from __future__ import annotations

# coding: utf-8
# VCFOneParentImputedRoughRef.py
# 片側だけimputeされている
# 親だけでDPで補完する
# 子でもペナルティをつける
# 例えば、親のGenotypeが0|1で子に0|0があったらペナルティ

from VCF import VCFSmall
from VCFGeno import VCFGenoBase
from GenoRecord import GenoRecord
from VCFFamily import VCFFamilyRecord
from VCFRefFillable import VCFRefFillable
from ParentRefImputer import *
from ProgenyRefImputer import *
from Map import *


#################### VCFOneParentImputedRoughRef ####################

class VCFOneParentImputedRoughRef(VCFRefFillable):
	def __init__(self, samples: list[str], records: list[VCFFamilyRecord],
					ref_haps: list[list[int]], should_impute_mat: bool,
					map_: Map, deep_ids: list[int], vcf: VCFSmall):
		VCFRefFillable.__init__(self, samples, vcf)
		self.records: list[VCFFamilyRecord] = records
		self.parent_imputer = ParentRefImputer(records, map_,
												not should_impute_mat,
												ref_haps, deep_ids, 0.01)
		self.prog_imputer = ProgenyRefImputer(records, map_, deep_ids, 0.01)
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
		h_table: list[list[int]] = []
		hs_parent = self.parent_imputer.impute()
		h_table.append(hs_parent)
		for i in range(self.num_progenies()):
			hs = self.prog_imputer.impute(i)
			h_table.append(hs)
		self.fill(h_table)
	
	##### virtual methods for VCFRefFillable #####
	def is_deep(self, i: int) -> bool:
		return i in self.set_deep_ids
	
	# firstからlastまでdeepでk番目のハプロタイプで埋める
	def fill_all(self, first: int, last: int, k: int,
								h_table: list[list[int]]) -> None:
		for i in range(first, last):
			self.parent_imputer.update_genotypes_each_marker(h_table[0][k], i)
			for j in range(self.num_progenies()):
				self.prog_imputer.update_genotypes_each_marker(
													h_table[j+1][k], i, j)
