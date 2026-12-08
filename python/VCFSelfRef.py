from __future__ import annotations

# coding: utf-8
# VCFSelfRef.py
# 自殖で親がRefにあって後代がphasedとN/A

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from GenoRecord import GenoRecord
from VCFSelf import VCFSelfBase, VCFSelfRecord
from VCFImputable import VCFImputable
from ProgenySelfRefImputer import ProgenySelfRefImputer
from Map import Map


#################### VCFSelfRef ####################

class VCFSelfRef(VCFSelfBase, VCFImputable):
	def __init__(self, samples: list[str], records: list[VCFSelfRecord],
												map_: Map, orig_vcf: VCFSmall):
		VCFSelfBase.__init__(self, samples, orig_vcf)
		VCFImputable.__init__(self)
		self.records: list[VCFSelfRecord] = records
		self.imputer = ProgenySelfRefImputer(records, map_, 0.01)
	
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
		for i in range(self.num_progenies()):
			self.imputer.impute(i)
