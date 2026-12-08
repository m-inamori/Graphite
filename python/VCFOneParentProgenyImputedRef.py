from __future__ import annotations

# coding: utf-8
# VCFOneParentProgenyImputedRef.py
# 片親だけimputeされていてもう片親はknown

from VCF import VCFSmall
from GenoRecord import GenoRecord
from VCFFamily import VCFFamilyBase, VCFFamilyRecord
from VCFImputable import VCFImputable
from VCFRefFillable import VCFRefFillable
from RefImputerByParentProgeny import RefImputerByParentProgeny
from Map import *
from Genotype import Genotype


#################### VCFOneParentProgenyImputedRef ####################

class VCFOneParentProgenyImputedRef(VCFFamilyBase,
									VCFImputable, VCFRefFillable):
	def __init__(self, samples: list[str], records: list[VCFFamilyRecord],
					ref_haps: list[list[int]], should_impute_mat: bool,
					map_: Map, deep_ids: list[int], orig_vcf: VCFSmall):
		VCFFamilyBase.__init__(self, samples, orig_vcf)
		VCFImputable.__init__(self)
		VCFRefFillable.__init__(self, deep_ids)
		self.records: list[VCFFamilyRecord] = records
		self.imputer = RefImputerByParentProgeny(records, ref_haps,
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
	
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		self.imputer.update_genotypes_each_marker(h_table[0][k], i)
	
	##### non-virtual methods #####
	def should_impute_index(self) -> int:
		return int(not self.should_impute_mat)
