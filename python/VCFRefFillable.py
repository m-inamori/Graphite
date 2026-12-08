from __future__ import annotations

# coding: utf-8
# VCFRefFillable.py
# 薄いサンプルでHMMを行ったあとで埋める

from abc import ABC, abstractmethod

from GenoRecord import GenoRecord


#################### VCFRefFillable ####################

class VCFRefFillable(ABC):
	def __init__(self, deep_ids: list[int]):
		self.deep_ids = deep_ids
		self.set_deep_ids = set(deep_ids)
	
	@abstractmethod
	def __len__(self) -> int:
		pass
	
	@abstractmethod
	def get_record(self, i: int) -> GenoRecord:
		pass
	
	# iをk番目のdeepなレコードのハプロタイプで埋める
	@abstractmethod
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		pass
	
	def is_deep(self, id: int) -> bool:
		return id in self.set_deep_ids
	
	def fill_top(self, id: int, h_table: list[list[int]]) -> None:
		self.fill_range(0, id, 0, h_table)
	
	def fill_bottom(self, id: int, h_table: list[list[int]]) -> None:
		self.fill_range(id+1, len(self), len(h_table[0])-1, h_table)
	
	def mid_point(self, id1: int, id2: int) -> int:
		s = self.get_record(id1).pos + self.get_record(id2).pos
		for i in range(id1+1, id2):
			if self.get_record(i).pos * 2 >= s:
				return i
		else:
			return id2
	
	def fill_mid(self, i: int, id1: int, id2: int,
							h_table: list[list[int]]) -> None:
		mid = self.mid_point(id1, id2)
		self.fill_range(id1+1, mid, i, h_table)
		self.fill_range(mid, id2, i+1, h_table)
	
	def fill_range(self, first: int, last: int, k: int,
									h_table: list[list[int]]) -> None:
		for i in range(first, last):
			self.fill_each(i, k, h_table)
	
	def fill(self, h_table: list[list[int]]) -> None:
		deep_ids = [ i for i in range(len(self)) if self.is_deep(i) ]
		self.fill_top(deep_ids[0], h_table)
		for i in range(len(deep_ids) - 1):
			self.fill_mid(i, deep_ids[i], deep_ids[i+1], h_table)
		self.fill_bottom(deep_ids[-1], h_table)
