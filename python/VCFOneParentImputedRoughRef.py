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
from VCFFamily import VCFFamilyBase, VCFFamilyRecord
from VCFImputable import VCFImputable
from VCFRefFillable import VCFRefFillable
from ParentRefImputer import ParentRefImputer
from ProgenyRefImputer import ProgenyRefImputer
from Map import Map


#################### VCFOneParentImputedRoughRef ####################

class VCFOneParentImputedRoughRef(VCFFamilyBase, VCFImputable, VCFRefFillable):
	def __init__(self, samples: list[str], records: list[VCFFamilyRecord],
					ref_haps: list[list[int]], should_impute_mat: bool,
					map_: Map, deep_ids: list[int], vcf: VCFSmall):
		VCFFamilyBase.__init__(self, samples, vcf)
		VCFImputable.__init__(self)
		VCFRefFillable.__init__(self, deep_ids)
		self.records: list[VCFFamilyRecord] = records
		self.parent_imputer = ParentRefImputer(records, not should_impute_mat,
												ref_haps, map_, deep_ids, 0.01)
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
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		self.parent_imputer.update_genotypes_each_marker(h_table[0][k], i)
		for j in range(self.num_progenies()):
			h = h_table[j+1][k]
			self.prog_imputer.update_genotypes_each_marker(h, i, j)
