from __future__ import annotations

# coding: utf-8
# VCFLargeNoRef.py
# 両親ともにRefになく後代ともphasedとN/A

from VCF import VCFSmall
from GenoRecord import GenoRecord
from VCFGeno import VCFGenoBase, VCFGeno
from VCFFamily import VCFFamilyBase, VCFFamilyRecord
from VCFImputable import VCFImputable
from VCFRefFillable import VCFRefFillable
from ParentNoRefImputer import *
from ParentRefImputer import *
from ProgenyRefImputer import *
from Map import *
from Genotype import Genotype


#################### VCFLargeNoRef ####################

class VCFLargeNoRef(VCFFamilyBase, VCFImputable, VCFRefFillable):
	def __init__(self, samples: list[str], records: list[VCFFamilyRecord],
									map_: Map, ref_haps: list[list[int]],
									deep_ids: list[int], orig_vcf: VCFSmall):
		VCFFamilyBase.__init__(self, samples, orig_vcf)
		VCFImputable.__init__(self)
		VCFRefFillable.__init__(self, deep_ids)
		self.records: list[VCFFamilyRecord] = records
		self.mat_imputer = ParentNoRefImputer(records, map_, True,
												ref_haps, deep_ids, 0.01)
		self.pat_imputer = ParentRefImputer(records, True, ref_haps,
												map_, deep_ids, 0.01)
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
		hs_mat = self.mat_imputer.impute()
		h_table.append(hs_mat)
		hs_pat = self.pat_imputer.impute()
		h_table.append(hs_pat)
		for i in range(self.num_progenies()):
			hs = self.prog_imputer.impute(i)
			h_table.append(hs)
		
		self.fill(h_table)
	
	##### virtual methods for VCFRefFillable #####
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		self.mat_imputer.update_genotypes_each_marker(h_table[0][k], i)
		self.pat_imputer.update_genotypes_each_marker(h_table[1][k], i)
		for j in range(self.num_progenies()):
			self.prog_imputer.update_genotypes_each_marker(
													h_table[j+2][k], i, j)
	
	##### non-virtual methods #####
	def ref_allele(self, h: int, i: int) -> int:
		return self.mat_imputer.ref_haps[h][i]
	
	def gt_from_ref(self, i: int, h1: int, h2: int) -> int:
		return Genotype.from_alleles(self.ref_allele(h1, i),
									 self.ref_allele(h2, i))
	
	def is_deep(self, i: int) -> bool:
		return i in self.set_deep_ids
