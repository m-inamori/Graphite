from __future__ import annotations

# coding: utf-8
# VCFImputedAndUnknownRef.py
# 片親がimputeされていて、もう片親はUnknown
# まず片親

from VCF import VCFSmall
from VCFGeno import VCFGenoBase
from GenoRecord import GenoRecord
from VCFFamily import VCFFamilyBase, VCFFamilyRecord
from VCFImputable import VCFImputable
from VCFRefFillable import VCFRefFillable
from ProgenyRefImputerByOneParent import ProgenyRefImputerByOneParent
from ProgenyImputer import ProgenyImputer
from Map import *


#################### VCFImputedAndUnknownRef ####################

class VCFImputedAndUnknownRef(VCFFamilyBase, VCFImputable, VCFRefFillable):
	def __init__(self, samples: list[str], records: list[VCFFamilyRecord],
					ref_haps: list[list[int]], is_mat_imputed: bool,
					map_: Map, deep_ids: list[int], orig_vcf: VCFSmall):
		VCFFamilyBase.__init__(self, samples, orig_vcf)
		VCFImputable.__init__(self)
		VCFRefFillable.__init__(self, deep_ids)
		self.records: list[VCFFamilyRecord] = records
		self.imputer = ProgenyRefImputerByOneParent(records, ref_haps,
														is_mat_imputed,
														map_, deep_ids, 0.01)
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
		# 最初の後代をimpute
		hs = self.imputer.impute(0)
		self.fill([hs])
	
	##### virtual methods for VCFRefFillable #####
	def is_deep(self, i: int) -> bool:
		return i in self.set_deep_ids
	
	# firstからlastまでdeepでk番目のハプロタイプで埋める
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		self.imputer.update_genotypes_each_marker(h_table[0][k], i, 0)
