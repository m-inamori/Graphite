from __future__ import annotations

# coding: utf-8
# ImputedAndKnownFamilyRef.py
# リファレンスがあって、
# 片親がphasingされて片親は分っているがphasingされていない家系を補完する

from itertools import count
from typing import Optional, Sequence

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from VCFFamily import *
from VCFImputable import VCFImputable, VCFPair
from VCFOneParentImputedRef import VCFOneParentImputedRef
from VCFOneParentImputedRoughRef import VCFOneParentImputedRoughRef
from VCFOneParentImputedFast import VCFOneParentImputedFast
import ImputedAndKnownFamily
from Genotype import Genotype
import RefCommon
from ReferenceHaplotype import filter_haplotypes
from OptionSmall import OptionSmall


#################### ImputedAndKnownFamilyRef ####################

def is_deep(record: VCFFamilyRecord, index: int) -> bool:
	return (not Genotype.is_NA(record.geno[index]) or
			any(not Genotype.is_NA(gt) for gt in record.geno[2:]))

def collect_deep_markers(records: list[VCFFamilyRecord],
								should_impute_mat: bool) -> list[int]:
	index = int(not should_impute_mat)
	return [ i for i, r in enumerate(records) if is_deep(r, index) ]

# HMMにrefを使っても計算量が十分に小さいか
def is_small(family: Family, M: int,
				ref_haps: list[list[int]], L: int, op: OptionSmall) -> bool:
	N = family.num_progenies()
	if N > 2:
		return False
	
	NH = len(ref_haps)
	R: float = NH**2 * 4**N * (2*NH + 2*N - 1) / op.precision_ratio
	return R * M < 10**8 and R < 10**5 and L * R * M < 10**9

def is_small_ref(M: int, NH: int, L: int, op: OptionSmall) -> bool:
	R = NH**2 * (2*NH - 1) / op.precision_ratio
	return R * M < 10**8 and R < 10**5 and L * R * M < 10**9

# is_small_refが通るギリギリのNHを求める
def compute_upper_NH(M: int, L: int, op: OptionSmall) -> int:
	for NH in count(2):
		if not is_small_ref(M, NH, L, op):
			break
	return NH - 1

def create_family_vcf(family: Family, records: list[VCFFamilyRecord],
							should_impute_mat: bool, num_families: int,
							ref_haps: list[list[int]],
							vcf: VCFSmall, op: OptionSmall) -> VCFPair:
	deep_ids = collect_deep_markers(records, should_impute_mat)
	DM = len(deep_ids)
	NH = compute_upper_NH(DM, num_families, op)
	if is_small(family, DM, ref_haps, num_families, op):
		vcf1 = VCFOneParentImputedRef(family.samples(), records, ref_haps,
									  should_impute_mat, op.map, deep_ids, vcf)
		return VCFPair(vcf1, vcf1)
	elif is_small_ref(DM, len(ref_haps), num_families, op):
		vcf2 = VCFOneParentImputedRoughRef(family.samples(), records, ref_haps,
														should_impute_mat,
														op.map, deep_ids, vcf)
		return VCFPair(vcf2, vcf2)
	elif NH >= 10:
		NH3 = min(20, NH)
		col = 0 if should_impute_mat else 1
		gts = [ r.geno[col] for r in records ]
		filtered_ref_haps = filter_haplotypes(ref_haps, gts, NH3)
		vcf3 = VCFOneParentImputedRoughRef(family.samples(), records,
										   filtered_ref_haps, should_impute_mat,
										   op.map, deep_ids, vcf)
		return VCFPair(vcf3, vcf3)
	else:
		# ここは滅多に来ないし速いから、Refバージョンにしない
		vcf4 = VCFOneParentImputedFast(family.samples(), records,
											should_impute_mat, op.map, vcf)
		return VCFPair(vcf4, vcf4)

def impute(orig_vcf: VCFSmall, phased_vcf: VCFGeno,
									ref_haps: list[list[int]],
									families: list[Family],
									non_imputed_parents: list[str],
									op: OptionSmall) -> Optional[VCFGenoBase]:
	vcfs: list[VCFImputable] = []
	vcfs_base: list[VCFGenoBase] = []
	for family in families:
		vcf = VCFGeno.extract_samples(family.samples(), orig_vcf)
		records = RefCommon.merge_family_records(phased_vcf,
													vcf, family.samples())
		should_impute_mat = family.mat in non_imputed_parents
		pair = create_family_vcf(family, records, should_impute_mat,
										len(families), ref_haps, orig_vcf, op)
		vcfs.append(pair.imp)
		vcfs_base.append(pair.base)
	
	for vcf_family in vcfs:
		vcf_family.impute()
	
	if not vcfs:
		return None
	
	print("%d families whose one parent is imputed and the other parent is"
									" known have been imputed." % len(vcfs))
	new_vcf = VCFGeno.join(vcfs_base, orig_vcf.samples)
	return new_vcf

__all__ = ['impute']
