from __future__ import annotations

# coding: utf-8
# VCFSelfNoImputed.py
# 自殖でimputedなサンプルが一つもない

from VCF import VCFSmall
from VCFSelf import VCFSelfBase, VCFSelfRecord
from VCFImputable import VCFImputable
from GenoRecord import GenoRecord
from SelfImputer import SelfImputer
from Map import *


#################### VCFSelfNoImputed ####################

class VCFSelfNoImputed(VCFSelfBase, VCFImputable):
	def __init__(self, samples: list[str],
						records: list[VCFSelfRecord],
						ref_haps: list[list[int]],
						map_: Map, vcf: VCFSmall) -> None:
		VCFSelfBase.__init__(self, samples, vcf)
		VCFImputable.__init__(self)
		self.records: list[VCFSelfRecord] = records
		self.imputer = SelfImputer(records, ref_haps, map_, 0.01)
	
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
		self.imputer.impute()
