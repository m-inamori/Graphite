from __future__ import annotations

# coding: utf-8
# VCFOneParentImputedRough.py
# 片側だけimputeされている
# 親だけでDPで補完する
# 子でもペナルティをつける
# 例えば、親のGenotypeが0|1で子に0|0があったらペナルティ

from VCF import VCFSmall
from VCFGeno import VCFGenoBase
from GenoRecord import GenoRecord
from VCFFamily import VCFFamilyBase, VCFFamilyRecord
from VCFImputable import VCFImputable
from ParentImputer import ParentImputer
from ProgenyImputer import ProgenyImputer
from Map import Map


#################### VCFOneParentImputedRough ####################

class VCFOneParentImputedRough(VCFFamilyBase, VCFImputable):
	def __init__(self, samples: list[str], records: list[VCFFamilyRecord],
					ref_haps: list[list[int]], should_impute_mat: bool,
					map_: Map, orig_vcf: VCFSmall):
		VCFFamilyBase.__init__(self, samples, orig_vcf)
		VCFImputable.__init__(self)
		self.records: list[VCFFamilyRecord] = records
		self.parent_imputer = ParentImputer(records, should_impute_mat,
														ref_haps, map_, 0.01)
		self.prog_imputer = ProgenyImputer(records, map_, 0.01)
	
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
		self.parent_imputer.impute()
		for i in range(self.num_progenies()):
			self.prog_imputer.impute(i)
