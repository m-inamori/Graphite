from __future__ import annotations

# coding: utf-8
# VCFFamily.py

from itertools import count, groupby
from abc import abstractmethod

from VCF import VCFSmall, VCFRecord
from VCFGeno import VCFGenoBase, VCFGeno
from GenoRecord import GenoRecord
from pedigree import *
from Genotype import Genotype


#################### VCFSelfRecord ####################

class VCFSelfRecord(GenoRecord):
	def __init__(self, pos: int, geno: list[int]):
		super().__init__(pos, geno)
	
	def parent_gt(self) -> int:
		return self.geno[0]
	
	def unphased_parent(self) -> int:
		return self.unphased(0)
	
	def is_parent_ref_homo(self) -> bool:
		return self.is_ref_homo(0)
	
	def is_parent_alt_homo(self) -> bool:
		return self.is_alt_homo(0)
	
	def is_parent_hetero(self) -> bool:
		return self.is_hetero(0)
	
	def is_parent_NA(self) -> bool:
		return self.is_NA(0)
	
	def get_parent_allele(self, j: int) -> int:
		return self.get_allele(0, j)
	
	def progeny_gts(self) -> list[int]:
		return self.geno[1:]
	
	def num_progenies(self) -> int:
		return len(self.geno) - 1


#################### VCFSelfBase ####################

class VCFSelfBase(VCFGenoBase):
	def __init__(self, samples: list[str], vcf: VCFSmall) -> None:
		VCFGenoBase.__init__(self, samples, vcf)
	
	@abstractmethod
	def get_self_record(self, i: int) -> VCFSelfRecord:
		pass
	
	def parent(self) -> str:
		return self.get_samples()[0]
	
	def num_progenies(self) -> int:
		return len(self.get_samples()) - 1
	
	def extract(self, samples: list[str]) -> VCFGeno:
		cs = self.extract_columns(samples)
		new_records: list[GenoRecord] = []
		for i in range(len(self)):
			record = self.get_record(i)
			pos = record.pos
			geno = [ record.geno[c] for c in cs ]
			new_record = GenoRecord(pos, geno)
			new_records.append(record)
		return VCFGeno(samples, new_records, self.vcf)


#################### VCFSelf ####################

class VCFSelf(VCFSelfBase):
	def __init__(self, samples: list[str],
						records: list[VCFSelfRecord], orig_vcf: VCFSmall):
		VCFSelfBase.__init__(self, samples, orig_vcf)
		self.records = records
	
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
	
	# vcf1にあるsampleはvcf1から、
	# そうでないsampleはvcf2からGenotypeを取って新たなVCFを作る
	@staticmethod
	def create_by_two_vcfs(vcf1: VCFGenoBase, vcf2: VCFSmall,
										samples: list[str]) -> VCFSelf:
		# samplesは[mat, pat, prog1, ...]の前提
		columns1 = vcf1.extract_columns(samples)
		columns2 = vcf2.extract_columns(samples)
		new_records: list[VCFSelfRecord] = []
		for i in range(len(vcf1)):
			record1: GenoRecord = vcf1.get_record(i)
			record2: VCFRecord = vcf2.get_record(i)
			geno: list[int] = []
			for i in range(len(samples)):
				if columns1[i] != -1:
					geno.append(record1.geno[columns1[i]])
				elif columns2[i] != -1:
					geno.append(Genotype.all_gt_to_int(record2.v[columns2[i]]))
				else:	# どちらのVCFにもそのサンプルは無い
					geno.append(Genotype.NA)
			new_record = VCFSelfRecord(record1.pos, geno)
			new_records.append(new_record)
		return VCFSelf(samples, new_records, vcf2)
