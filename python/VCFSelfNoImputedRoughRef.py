from __future__ import annotations

# coding: utf-8
# VCFSelfNoImputedRoughRef.py
# 自殖でimputedなサンプルが一つもない

from GenoRecord import GenoRecord
from VCF import VCFSmall
from VCFSelf import VCFSelfBase, VCFSelfRecord
from VCFImputable import VCFImputable
from VCFRefFillable import VCFRefFillable
from SelfParentRefImputerLessImputed import SelfParentRefImputerLessImputed
from SelfProgenyRefImputer import SelfProgenyRefImputer
from Map import Map


#################### VCFSelfNoImputedRoughRef ####################

class VCFSelfNoImputedRoughRef(VCFSelfBase, VCFImputable, VCFRefFillable):
	def __init__(self, samples: list[str],
						records: list[VCFSelfRecord],
						ref_haps: list[list[int]],
						map_: Map, deep_ids: list[int], orig_vcf: VCFSmall):
		VCFSelfBase.__init__(self, samples, orig_vcf)
		VCFImputable.__init__(self)
		VCFRefFillable.__init__(self, deep_ids)
		self.records: list[VCFSelfRecord] = records
		self.parent_imputer = SelfParentRefImputerLessImputed(records,
																ref_haps, map_,
																deep_ids, 0.01)
		self.prog_imputer = SelfProgenyRefImputer(records, map_, deep_ids, 0.01)
		self.set_deep_ids = set(deep_ids)
	
	##### virtual methods for VCFGenoBase #####
	def __len__(self) -> int:
		return len(self.records)
	
	def get_record(self, i: int) -> GenoRecord:
		return self.records[i]
	
	def get_records(self) -> list[GenoRecord]:
		return [ r for r in self.records ]
	
	##### virtual methods for VCFSelfBase #####
	def get_self_record(self, i: int) -> VCFSelfRecord:
		return self.records[i]
	
	##### virtual methods for VCFImputable #####
	def impute(self) -> None:
		h_table = []
		hs_parent = self.parent_imputer.impute()
		h_table.append(hs_parent)
		for iprog in range(self.num_progenies()):
			hs_prog = self.prog_imputer.impute(iprog)
			h_table.append(hs_prog)
		self.fill(h_table)
	
	##### virtual methods for VCFRefFillable #####
	def is_deep(self, i: int) -> bool:
		return i in self.set_deep_ids
	
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		self.parent_imputer.update_genotypes_each_marker(h_table[0][k], i)
		for iprog in range(self.num_progenies()):
			h = h_table[iprog+1][k]
			self.prog_imputer.update_genotypes_each_marker(h, i, iprog)
