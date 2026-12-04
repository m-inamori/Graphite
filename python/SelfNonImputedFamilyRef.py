from __future__ import annotations

# coding: utf-8
# SelfFamily.py
# 自殖の家系

from itertools import count
from typing import Optional

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from VCFSelfImputable import VCFSelfImputable
from VCFSelfNoImputedRef import VCFSelfNoImputedRef
from VCFSelfNoImputedRoughRef import VCFSelfNoImputedRoughRef
from GenoRecord import GenoRecord
import RefCommon
from ReferenceHaplotype import filter_haplotypes
from pedigree import Family
from KnownFamily import *
from OptionSmall import OptionSmall


#################### SelfNonImputedFamilyRef ####################

def is_deep(record: GenoRecord) -> bool:
	return any(not record.is_NA(i) for i in range(len(record.geno)))

def is_small(samples: list[str], NH: int,
						DM: int, L: int, op: OptionSmall) -> bool:
	N = len(samples) - 1
	R: float = NH**2 * 4**N * (2*NH + 2*N - 1) / op.precision_ratio
	return R * DM < 10**8 and R < 10**5 and L * R * DM < 10**9

def is_small_ref(NH: int, DM: int, L: int, op: OptionSmall) -> bool:
	R = NH**2 * (2*NH - 1) / op.precision_ratio
	return R * DM < 10**8 and R < 10**5 and L * R * DM < 10**9

# is_smallが通るギリギリのNHを求める
def compute_upper_NH(DM: int, L: int, op: OptionSmall) -> int:
	for NH in count(2):
		R = NH**2 * (2*NH - 1) / op.precision_ratio
		if not (R * DM < 10**8 and R < 10**5 and L * R * DM < 10**9):
			break
	return NH - 1

def create_family_vcf(samples: list[str],
						records: list[GenoRecord],
						num_families: int,
						ref_haps: list[list[int]],
						vcf: VCFSmall,
						op: OptionSmall) -> Optional[VCFSelfImputable]:
	deep_ids = [ i for i, r in enumerate(records) if is_deep(r) ]
	NH = compute_upper_NH(len(deep_ids), num_families, op)
	if is_small(samples, len(ref_haps), len(deep_ids), num_families, op):
		return VCFSelfNoImputedRef(samples, records, ref_haps,
											op.map, deep_ids, vcf)
	elif is_small_ref(len(ref_haps), len(deep_ids), num_families, op):
		return VCFSelfNoImputedRoughRef(samples, records, ref_haps,
											op.map, deep_ids, vcf)
	elif NH >= 10:
		NH3 = min(20, NH)
		gts = [ r.geno[0] for r in records ]
		filtered_ref_haps = filter_haplotypes(ref_haps, gts, NH3)
		return VCFSelfNoImputedRoughRef(samples, records, filtered_ref_haps,
														op.map, deep_ids, vcf)
	else:
		return None

def impute(orig_vcf: VCFSmall, phased_vcf: VCFGeno, ref_haps: list[list[int]],
										families: list[KnownFamily],
										op: OptionSmall) -> Optional[VCFGeno]:
	vcfs: list[VCFGenoBase] = []
	for family in families:
		samples = [family.mat] + family.progenies
		vcf = VCFGeno.extract_samples(samples, orig_vcf);
		records = RefCommon.merge_records(phased_vcf, vcf, samples)
		vcf1 = create_family_vcf(samples, records, len(families),
												ref_haps, orig_vcf, op)
		if vcf1 is not None:
			vcf1.impute()
			vcfs.append(vcf1)
	
	if not vcfs:
		return None
	
	new_vcf = VCFGeno.join(vcfs, orig_vcf.samples)
	
	print("%d self families have been imputed." % len(families))
	return new_vcf

__all__ = ['impute']
