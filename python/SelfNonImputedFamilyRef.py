from __future__ import annotations

# coding: utf-8
# SelfFamily.py
# 自殖の家系

from itertools import count
from typing import Optional

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from VCFSelf import VCFSelfRecord
from VCFImputable import VCFImputable, VCFPair
from VCFSelfNoImputedRef import VCFSelfNoImputedRef
from VCFSelfNoImputedRoughRef import VCFSelfNoImputedRoughRef
import RefCommon
from ReferenceHaplotype import filter_haplotypes
from pedigree import Family
from KnownFamily import *
from OptionSmall import OptionSmall


#################### SelfNonImputedFamilyRef ####################

def is_deep(record: VCFSelfRecord) -> bool:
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
						records: list[VCFSelfRecord],
						num_families: int,
						ref_haps: list[list[int]],
						vcf: VCFSmall,
						op: OptionSmall) -> VCFPair:
	deep_ids = [ i for i, r in enumerate(records) if is_deep(r) ]
	NH = compute_upper_NH(len(deep_ids), num_families, op)
	if is_small(samples, len(ref_haps), len(deep_ids), num_families, op):
		vcf1 = VCFSelfNoImputedRef(samples, records, ref_haps,
											op.map, deep_ids, vcf)
		return VCFPair(vcf1, vcf1)
	elif is_small_ref(len(ref_haps), len(deep_ids), num_families, op):
		vcf2 = VCFSelfNoImputedRoughRef(samples, records, ref_haps,
											op.map, deep_ids, vcf)
		return VCFPair(vcf2, vcf2)
	else:
		NH3 = min(20, max(10, NH))	# 10以上20以下
		gts = [ r.geno[0] for r in records ]
		filtered_ref_haps = filter_haplotypes(ref_haps, gts, NH3)
		vcf3 = VCFSelfNoImputedRoughRef(samples, records, filtered_ref_haps,
														op.map, deep_ids, vcf)
		return VCFPair(vcf3, vcf3)

def impute(orig_vcf: VCFSmall, phased_vcf: VCFGeno, ref_haps: list[list[int]],
										families: list[KnownFamily],
										op: OptionSmall) -> Optional[VCFGeno]:
	vcfs: list[VCFImputable] = []
	vcfs_base: list[VCFGenoBase] = []
	for family in families:
		samples = [family.mat] + family.progenies
		vcf = VCFGeno.extract_samples(samples, orig_vcf);
		records = RefCommon.merge_self_records(phased_vcf, vcf, samples)
		pair = create_family_vcf(samples, records, len(families),
												ref_haps, orig_vcf, op)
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
