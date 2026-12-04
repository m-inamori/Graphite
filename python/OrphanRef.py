from __future__ import annotations

# coding: utf-8
# OrphanRef.py
# 孤立したサンプルをimputeする

from itertools import count
from typing import Optional

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from VCFOrphanRef import VCFOrphanRef
from VCFOrphanRoughRef import VCFOrphanRoughRef
from GenoRecord import GenoRecord
import RefCommon
from KnownFamily import *
from ReferenceHaplotype import filter_haplotypes
from OptionSmall import OptionSmall


#################### OrphanRef ####################

def is_small(NH: int, DM: int, op: OptionSmall) -> bool:
	R = NH**2 * (2*NH - 1) / op.precision_ratio
	return R * DM < 10**8 and R < 10**5

# is_smallが通るギリギリのNHを求める
def compute_upper_NH(DM: int, op: OptionSmall) -> int:
	for NH in count(2):
		if not is_small(NH, DM, op):
			break
	return NH - 1

def impute_samples(samples: list[str], records: list[GenoRecord],
							ref_haps: list[list[int]], vcf: VCFSmall,
							op: OptionSmall) -> Optional[VCFGenoBase]:
	N = len(samples)
	deep_ids = [ i for i, r in enumerate(records)
						if any(not r.is_NA(j) for j in range(N)) ]
	NH = compute_upper_NH(len(deep_ids), op)
	if is_small(len(ref_haps), len(deep_ids), op):
		vcf1 = VCFOrphanRef(samples, records, ref_haps, op.map, deep_ids, vcf)
		vcf1.impute()
		return vcf1
	elif NH >= 10:
		NH2 = min(20, NH)
		ref_haps_table = []
		for i, sample in enumerate(samples):
			gts = [ r.geno[i] for r in records ]
			ref_haps_table.append(filter_haplotypes(ref_haps, gts, NH2))
		vcf2 = VCFOrphanRoughRef(samples, records, ref_haps_table,
													op.map, deep_ids, vcf)
		vcf2.impute()
		return vcf2
	else:
		return None

def impute(samples: list[str], orig_vcf: VCFSmall, ref_haps: list[list[int]],
				phased_vcf: VCFGeno, op: OptionSmall) -> Optional[VCFGenoBase]:
	if not samples:
		return None
	
	vcf = VCFGeno.extract_samples(samples, orig_vcf);
	records = RefCommon.expand_records(vcf, phased_vcf)
	vcf1 = impute_samples(samples, records, ref_haps, orig_vcf, op)
	if vcf1 is not None:
		print("%d orphan samples have been imputed." % len(samples))
	return vcf1

__all__ = ['impute']
