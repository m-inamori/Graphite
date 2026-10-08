from __future__ import annotations

# coding: utf-8
# VCFLargeOneRef.py
# 片親がRefにあって、もう片親と後代がphasedとN/A

from collections import defaultdict, Counter
from math import log
from typing import List, Tuple, Optional, IO, Dict, Iterator, Sequence

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from GenoRecord import GenoRecord
from VCFFamily import *
from VCFRefFillable import VCFRefFillable
from ParentRefImputer import *
from ProgenyRefImputer import *
from Map import *
from Genotype import Genotype


#################### VCFLargeOneRef ####################

class VCFLargeOneRef(VCFRefFillable):
	def __init__(self, samples: list[str], records: list[VCFFamilyRecord],
								map_: Map, is_mat_ref: bool, ref_vcf: VCFGeno,
								deep_ids: list[int], orig_vcf: VCFSmall):
		VCFRefFillable.__init__(self, samples, orig_vcf)
		self.records: list[VCFFamilyRecord] = records
		self.is_mat_ref: bool = is_mat_ref
		ref_haps = ref_vcf.create_ref_haps()
		self.parent_imputer = ParentRefImputer(records, map_, is_mat_ref,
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
	# firstからlastまでdeepでk番目のハプロタイプで埋める
	def fill_all(self, first: int, last: int, k: int,
									h_table: list[list[int]]) -> None:
		for i in range(first, last):
			self.parent_imputer.update_genotypes_each_marker(h_table[0][k], i)
			for j in range(self.num_progenies()):
				self.prog_imputer.update_genotypes_each_marker(
												h_table[j+1][k], i, j)
	
	##### non-virtual methods #####
	def ref_allele(self, h: int, i: int) -> int:
		return self.parent_imputer.ref_haps[h][i]
	
	def gt_from_ref(self, i: int, h1: int, h2: int) -> int:
		return Genotype.from_alleles(self.ref_allele(h1, i),
									 self.ref_allele(h2, i))
	
	def is_deep(self, i: int) -> bool:
		return i in self.set_deep_ids
