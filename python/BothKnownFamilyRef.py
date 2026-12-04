from __future__ import annotations

# coding: utf-8
# BothKnownFamilyRef.py
# 両親が分っているがphasingされていない家系を補完する

from functools import reduce
from collections import defaultdict, Counter
from typing import List, Tuple, Optional, IO, Dict, Iterator, Sequence

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from VCFFamily import *
from VCFBothKnownRef import VCFBothKnownRef
from Map import *
import RefCommon
from ReferenceHaplotype import filter_haplotypes
from Genotype import Genotype
from OptionSmall import OptionSmall


#################### BothKnownFamilyRef ####################

def is_deep(record: VCFFamilyRecord) -> bool:
	return any(not Genotype.is_NA(gt) for gt in record.geno)

def is_small(ref_haps: list[list[int]], L: int, op: OptionSmall) -> bool:
	M = len(ref_haps[0])				# マーカー数
	NH = len(ref_haps)
	R = NH**2 * (2*NH - 1) / op.precision_ratio
	return R * M < 10**8 and R < 10**5 and L * R * M < 10**9

# is_smallが通るギリギリのNHを求める
def compute_upper_NH(M: int, L: int, op: OptionSmall) -> int:
	for NH in count(2):
		R = NH**2 * (2*NH - 1) / op.precision_ratio
		if not (R * M < 10**8 and R < 10**5 and L * R * M < 10**9):
			break
	return NH - 1

def impute_family(family: Family, records: list[VCFFamilyRecord],
					num_families: int, ref_haps: list[list[int]],
					vcf: VCFSmall, op: OptionSmall) -> Optional[VCFGenoBase]:
	NH = compute_upper_NH(len(records), num_families, op)
	deep_ids = [ i for i, r in enumerate(records) if is_deep(r) ]
	if is_small(ref_haps, num_families, op):
		vcf1 = VCFBothKnownRef(family.samples(), records,
								ref_haps, ref_haps, op.map, deep_ids, vcf)
		vcf1.impute()
		return vcf1
	elif NH >= 10:
		NH2 = min(20, NH)
		gts_mat = [ r.geno[0] for r in records ]
		gts_pat = [ r.geno[1] for r in records ]
		ref_haps_mat = filter_haplotypes(ref_haps, gts_mat, NH2)
		ref_haps_pat = filter_haplotypes(ref_haps, gts_pat, NH2)
		vcf2 = VCFBothKnownRef(family.samples(), records,
							ref_haps_mat, ref_haps_pat, op.map, deep_ids, vcf)
		vcf2.impute()
		return vcf2
	else:
		return None

def impute(orig_vcf: VCFSmall, phased_vcf: VCFGeno, ref_haps: list[list[int]],
			families: list[Family], op: OptionSmall) -> Optional[VCFGenoBase]:
	vcfs: list[VCFGenoBase] = []
	for family in families:
		vcf = VCFGeno.extract_samples(family.samples(), orig_vcf);
		records = RefCommon.merge_family_records(phased_vcf,
													vcf, family.samples())
		family_vcf = impute_family(family, records, len(families),
													ref_haps, orig_vcf, op)
		if family_vcf is not None:
			vcfs.append(family_vcf)
	
	if not vcfs:
		return None
	
	print("%d families whose parents are known have been imputed." %
															len(families))
	new_vcf = VCFGeno.join(vcfs, orig_vcf.samples)
	return new_vcf

__all__ = ['impute']
