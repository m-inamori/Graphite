from __future__ import annotations

# coding: utf-8
# VCFSelfNoImputedRough.py
# 自殖でimputedなサンプルが一つもない

from VCF import VCFSmall
from VCFGeno import VCFGenoBase
from VCFSelf import VCFSelfBase, VCFSelfRecord
from VCFImputable import VCFImputable
from GenoRecord import GenoRecord
from SelfParentImputerLessImputed import *
from SelfProgenyImputer import *
from Map import *


#################### VCFSelfNoImputedRough ####################

class VCFSelfNoImputedRough(VCFSelfBase, VCFImputable):
	def __init__(self, samples: list[str],
						records: list[VCFSelfRecord],
						ref_haps: list[list[int]],
						map_: Map, orig_vcf: VCFSmall):
		VCFSelfBase.__init__(self, samples, orig_vcf)
		VCFImputable.__init__(self)
		self.records: list[VCFSelfRecord] = records
		self.parent_imputer = SelfParentImputerLessImputed(records, ref_haps,
																	map_, 0.01)
		self.prog_imputer = SelfProgenyImputer(records, map_, 0.01)
	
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
		self.parent_imputer.impute()
		for iprog in range(self.num_progenies()):
			self.prog_imputer.impute(iprog)
