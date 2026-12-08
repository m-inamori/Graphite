from __future__ import annotations

# coding: utf-8
# SelfFamilyRef.py
# 自殖の家系

from typing import Optional

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from VCFSelf import VCFSelfRecord
from VCFImputable import VCFImputable, VCFPair
from VCFSelfParentImputedRef import VCFSelfParentImputedRef
from VCFSelfProgenyImputedRef import VCFSelfProgenyImputedRef
import RefCommon
from KnownFamily import KnownFamily
from OptionSmall import OptionSmall


#################### SelfFamilyRef ####################

def create_record(record: VCFSelfRecord, indices: list[int]) -> VCFSelfRecord:
	pos = record.pos
	geno = [ record.geno[i] for i in indices ]
	return VCFSelfRecord(pos, geno)

def create_family_vcf(orig_vcf: VCFSmall, records: list[VCFSelfRecord],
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
		deep_ids = [ i for i, r in enumerate(records)
						if any(not r.is_NA(i) for i in indices[1:]) ]
		vcf1 = VCFSelfParentImputedRef(samples, new_records,
											op.map, deep_ids, orig_vcf)
		return VCFPair(vcf1, vcf1)
	elif prog_indices:
		# 親がimputedでないならimputedな後代を一つだけVCFに含める
		samples = ([family.mat, family.progenies[prog_indices[0]]] +
								[ s for s in family.progenies
										if s not in set_imputed_samples ])
		indices = ([0, prog_indices[0]+2] + 
								[ i+2 for i, s in enumerate(family.progenies)
											if s not in set_imputed_samples ])
		deep_ids = [ i for i, r in enumerate(records)
						if any(not r.is_NA(i) for i in [0] + indices[2:]) ]
		new_records = [ create_record(r, indices) for r in records ]
		vcf2 = VCFSelfProgenyImputedRef(samples, new_records,
										ref_haps, 0, op.map, deep_ids, orig_vcf)
		return VCFPair(vcf2, vcf2)
	else:
		return None

def impute(orig_vcf: VCFSmall, phased_vcf: VCFGeno, ref_haps: list[list[int]],
										families: list[KnownFamily],
										imputed_samples: list[str],
										op: OptionSmall) -> Optional[VCFGeno]:
	vcfs: list[VCFImputable] = []
	vcfs_base: list[VCFGenoBase] = []
	set_imputed_samples = set(imputed_samples)
	for family in families:
		samples = family.samples()
		vcf = VCFGeno.extract_samples(samples, orig_vcf);
		records = RefCommon.merge_self_records(phased_vcf, vcf, samples)
		pair = create_family_vcf(orig_vcf, records, ref_haps,
											family, imputed_samples, op)
		if pair is not None:
			vcfs.append(pair.imp)
			vcfs_base.append(pair.base)
	
	if not vcfs:
		return None
	
	for vcf1 in vcfs:
		vcf1.impute()
	
	new_vcf = VCFGeno.join(vcfs_base, orig_vcf.samples)
	
	print("%d self families have been imputed." % len(families))
	return new_vcf

__all__ = ['impute']
