from __future__ import annotations

# coding: utf-8
# VCFOneParentKnownRef.py
# 片側だけ知られている


from collections import defaultdict, Counter
from math import log
from typing import List, Tuple, Optional, IO, Dict, Iterator, Sequence

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from GenoRecord import GenoRecord
from VCFFamily import *
from VCFRefFillable import VCFRefFillable
from KnownParentRefImputer import KnownParentRefImputer
from Map import *
from Genotype import Genotype


#################### VCFOneParentKnownRef ####################

class VCFOneParentKnownRef(VCFRefFillable):
	def __init__(self, samples: list[str], records: list[VCFFamilyRecord],
							ref_haps: list[list[int]], is_mat_known: bool,
							map_: Map, deep_ids: list[int], vcf: VCFSmall):
		VCFRefFillable.__init__(self, samples, vcf)
		self.records = records
		self.imputer = KnownParentRefImputer(records, is_mat_known,
												ref_haps, map_, deep_ids, 0.01)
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
		hs = self.imputer.impute()
		self.fill([hs])
	
	##### virtual methods for VCFRefFillable #####
	def is_deep(self, i: int) -> bool:
		return i in self.set_deep_ids
	
	# firstからlastまでdeepでk番目のハプロタイプで埋める
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		self.imputer.update_genotypes_each_marker(h_table[0][k], i)
