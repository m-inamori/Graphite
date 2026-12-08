from __future__ import annotations

# coding: utf-8
# VCFBothKnown.py
# 両親ともimputeされていない
# 母親を補完する

from collections import defaultdict, Counter
from math import log
from typing import List, Tuple

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from GenoRecord import GenoRecord
from VCFFamily import VCFFamilyBase, VCFFamilyRecord
from VCFImputable import VCFImputable
from VCFRefFillable import VCFRefFillable
from ParentRefImputer import ParentRefImputer
from KnownParentRefImputer import KnownParentRefImputer
from ProgenyRefImputer import *


#################### VCFBothKnownRef ####################

DP = List[Tuple[float, int]]	# (log of probability, prev h)
MIN_PROB = -1e300

class VCFBothKnownRef(VCFFamilyBase, VCFImputable, VCFRefFillable):
	def __init__(self, samples: list[str], records: list[VCFFamilyRecord],
						ref_haps1: list[list[int]], ref_haps2: list[list[int]],
						map_: Map, deep_ids: list[int], orig_vcf: VCFSmall):
		VCFFamilyBase.__init__(self, samples, orig_vcf)
		VCFImputable.__init__(self)
		VCFRefFillable.__init__(self, deep_ids)
		self.mat_imputer = KnownParentRefImputer(records, True, ref_haps1,
														map_, deep_ids, 0.01)
		self.pat_imputer = ParentRefImputer(records, True, ref_haps2,
														map_, deep_ids, 0.01)
		self.prog_imputer = ProgenyRefImputer(records, map_, deep_ids, 0.01)
		self.records: list[VCFFamilyRecord] = records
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
	
	##### non-virtual methods #####
	def impute(self) -> None:
		hs_mat = self.mat_imputer.impute()
		hs_pat = self.pat_imputer.impute()
		hs_progs = []
		for i in range(self.num_progenies()):
			hs_prog = self.prog_imputer.impute(i)
			hs_progs.append(hs_prog)
		h_table = [hs_mat, hs_pat] + hs_progs
		self.fill(h_table)
	
	##### virtual methods for VCFRefFillable #####
	def is_deep(self, i: int) -> bool:
		return i in self.set_deep_ids
	
	# firstからlastまでdeepでk番目のハプロタイプで埋める
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		self.mat_imputer.update_genotypes_each_marker(h_table[0][k], i)
		self.pat_imputer.update_genotypes_each_marker(h_table[1][k], i)
		for j in range(self.num_progenies()):
			h = h_table[j+2][k]
			self.prog_imputer.update_genotypes_each_marker(h, i, j)
