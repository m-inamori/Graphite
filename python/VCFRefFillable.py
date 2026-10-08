from __future__ import annotations

# coding: utf-8
# VCFRefFillable.py
# 薄いサンプルでHMMを行い、あとで埋める

from abc import abstractmethod

from VCF import VCFSmall
from GenoRecord import GenoRecord
from VCFFamily import *
from VCFImputable import VCFImputable
from ParentNoRefImputer import *
from ParentRefImputer import *
from ProgenyRefImputer import *
from Map import *
from Genotype import Genotype


#################### VCFRefFillable ####################

class VCFRefFillable(VCFImputable):
	def __init__(self, samples: list[str], vcf: VCFSmall):
		VCFImputable.__init__(self, samples, vcf)
	
	@abstractmethod
	def is_deep(self, i: int) -> bool:
		pass
	
	def gt_from_parents(self, i: int, h1: int, h2: int) -> int:
		a1 = (self.get_record(i).geno[0] >> h1) & 1
		a2 = (self.get_record(i).geno[1] >> h2) & 1
		return Genotype.from_alleles(a1, a2)
	
	# firstからlastまでdeepでk番目のハプロタイプで埋める
	@abstractmethod
	def fill_all(self, first: int, last: int, k: int,
									h_table: list[list[int]]) -> None:
		pass
	
	def fill_each_top(self, id: int, h_table: list[list[int]]) -> None:
		self.fill_all(0, id, 0, h_table)
	
	def fill_each_bottom(self, id: int, h_table: list[list[int]]) -> None:
		self.fill_all(id+1, len(self), len(h_table[0])-1, h_table)
	
	def mid_point(self, id1: int, id2: int) -> int:
		s = self.get_record(id1).pos + self.get_record(id2).pos
		for i in range(id1+1, id2):
			if self.get_record(i).pos * 2 >= s:
				return i
		else:
			return id2
	
	def fill_each(self, i: int, id1: int, id2: int,
							h_table: list[list[int]]) -> None:
		mid = self.mid_point(id1, id2)
		self.fill_all(id1+1, mid, i, h_table)
		self.fill_all(mid, id2, i+1, h_table)
	
	def fill(self, h_table: list[list[int]]) -> None:
		deep_ids = [ i for i in range(len(self)) if self.is_deep(i) ]
		self.fill_each_top(deep_ids[0], h_table)
		for i in range(len(deep_ids) - 1):
			self.fill_each(i, deep_ids[i], deep_ids[i+1], h_table)
		self.fill_each_bottom(deep_ids[-1], h_table)
