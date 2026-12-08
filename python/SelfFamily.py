from __future__ import annotations

# coding: utf-8
# SelfFamily.py
# 自殖の家系

from typing import Optional

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from VCFSelf import VCFSelfRecord
from VCFImputable import VCFImputable, VCFPair
from GenoRecord import GenoRecord
from Map import Map
from KnownFamily import KnownFamily
from VCFSelfParentImputed import VCFSelfParentImputed
from VCFSelfProgenyImputed import VCFSelfProgenyImputed
from OptionSmall import OptionSmall


#################### SelfFamily ####################

def create_record(record: GenoRecord, indices: list[int]) -> VCFSelfRecord:
	pos = record.pos
	geno = [ record.geno[i] for i in indices ]
	return VCFSelfRecord(pos, geno)

def create_family_vcf(orig_vcf: VCFSmall, records: list[GenoRecord],
								ref_haps: list[list[int]],
								family: KnownFamily,
								imputed_samples: list[str],
								op: OptionSmall) -> Optional[VCFPair]:
	set_imputed_samples = set(imputed_samples)
	# imputedな後代のindex
	prog_indices = [ i for i, s in enumerate(family.progenies)
										if s in set_imputed_samples ]
	if family.mat in set_imputed_samples:
		# 親がimputedならimputedな後代はVCFに含めない
		indices = [0] + [ i+2 for i, s in enumerate(family.progenies)
										if s not in set_imputed_samples ]
		samples = [family.mat] + [ s for s in family.progenies
										if s not in set_imputed_samples ]
		new_records: list[VCFSelfRecord] = [ create_record(r, indices)
														for r in records ]
		vcf1 = VCFSelfParentImputed(samples, new_records, op.map, orig_vcf)
		return VCFPair(vcf1, vcf1)
	elif prog_indices:
		# 親がimputedでないならimputedな後代を一つだけVCFに含める
		samples = ([family.mat, family.progenies[prog_indices[0]]] +
								[ s for s in family.progenies
										if s not in set_imputed_samples ])
		indices = ([0, prog_indices[0]+1] + 
								[ i for i, s in enumerate(family.progenies)
											if s not in set_imputed_samples ])
		new_records = [ create_record(r, indices) for r in records ]
		vcf2 = VCFSelfProgenyImputed(samples, new_records,
											ref_haps, 0, op.map, orig_vcf)
		return VCFPair(vcf2, vcf2)
	else:
		return None

def impute(orig_vcf: VCFSmall, imputed_vcf: VCFGeno, ref_haps: list[list[int]],
										families: list[KnownFamily],
										imputed_samples: list[str],
										op: OptionSmall) -> Optional[VCFGeno]:
	vcfs: list[VCFImputable] = []
	vcfs_base: list[VCFGenoBase] = []
	set_imputed_samples = set(imputed_samples)
	for family in families:
		vcf = VCFGeno.create_by_two_vcfs(imputed_vcf,
											orig_vcf, family.samples())
		pair = create_family_vcf(orig_vcf, vcf.records, ref_haps,
												family, imputed_samples, op)
		if pair is not None:
			vcfs.append(pair.imp)
			vcfs_base.append(pair.base)
	
	if not vcfs:
		return None
	
	for vcf1 in vcfs:
		vcf1.impute()
	
	print("%d self families have been imputed." % len(families))
	new_vcf = VCFGeno.join(vcfs_base, orig_vcf.samples)
	return new_vcf

__all__ = ['impute']
