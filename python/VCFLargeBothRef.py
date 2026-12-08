from __future__ import annotations

# coding: utf-8
# VCFLargeBothRef.py
# 両親がRefにあって、後代がphasedとN/A

from VCF import VCFSmall
from VCFGeno import VCFGeno
from GenoRecord import GenoRecord
from VCFFamily import VCFFamilyRecord, VCFFamilyBase
from VCFImputable import VCFImputable
from VCFRefFillable import VCFRefFillable
from ProgenyRefImputer import ProgenyRefImputer
from Map import Map
from Genotype import Genotype


#################### VCFLargeBothRef ####################

class VCFLargeBothRef(VCFFamilyBase, VCFImputable, VCFRefFillable):
	def __init__(self, samples: list[str], records: list[VCFFamilyRecord],
							map_: Map, deep_ids: list[int], orig_vcf: VCFSmall):
		VCFFamilyBase.__init__(self, samples, orig_vcf)
		VCFImputable.__init__(self)
		VCFRefFillable.__init__(self, deep_ids)
		self.records: list[VCFFamilyRecord] = records
		self.imputer = ProgenyRefImputer(records, map_, deep_ids, 0.01)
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
		for i in range(self.num_progenies()):
			hs = self.imputer.impute(i)
			h_table.append(hs)
		
		self.fill(h_table)
	
	##### virtual methods for VCFRefFillable #####
	def is_deep(self, i: int) -> bool:
		return i in self.set_deep_ids
	
	# firstからlastまでdeepでk番目のハプロタイプで埋める
	def fill_each(self, i: int, k: int, h_table: list[list[int]]) -> None:
		record = self.get_record(i)
		for j in range(self.num_progenies()):
			self.imputer.update_genotypes_each_marker(h_table[j][k], i, j)
	
	@staticmethod
	def is_deep_record(record: VCFFamilyRecord) -> bool:
		return any(not Genotype.is_NA(gt) for gt in record.progeny_gts())
