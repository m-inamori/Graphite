from __future__ import annotations

# coding: utf-8
# OneKnownFamilyRef.py
# 片親がimputeされていてもう片親はunknownな家系を補完する

from itertools import count
from typing import Optional

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from VCFFamily import *
from VCFImputable import VCFImputable
from VCFOneParentKnownRef import VCFOneParentKnownRef
import OneKnownFamily
import RefCommon
from KnownFamily import *
from ReferenceHaplotype import filter_haplotypes
from Genotype import Genotype
from OptionSmall import OptionSmall


#################### OneKnownFamilyRef ####################

# HMMにrefを使っても計算量が十分に小さいか
def is_small(ref_haps: list[list[int]], L: int, op: OptionSmall) -> bool:
	M = len(ref_haps[0])				# マーカー数
	NH = len(ref_haps)
	R = NH**2 * (2*NH - 1) / op.precision_ratio
	return R * M < 10**8 and R < 10**5 and L * R * M < 10**9

# is_smallが通るギリギリのNHを求める
def compute_upper_NH(family: Family, M: int, L: int, op: OptionSmall) -> int:
	for NH in count(2):
		R = NH**2 * (2*NH - 1) / op.precision_ratio
		if not (R * M < 10**8 and R < 10**5 and L * R * M < 10**9):
			break
	return NH - 1

def is_deep(record: VCFFamilyRecord, should_impute_mat: bool) -> bool:
	index = 0 if should_impute_mat else 1
	return (not Genotype.is_NA(record.geno[index]) or
			any(not Genotype.is_NA(gt) for gt in record.progeny_gts()))


def create_family_vcf(family: KnownFamily, records: list[VCFFamilyRecord],
					num_families: int, ref_haps: list[list[int]],
					vcf: VCFSmall, op: OptionSmall) -> Optional[VCFImputable]:
	NH = compute_upper_NH(family, len(vcf), num_families, op)
	deep_ids = [ i for i, r in enumerate(records)
									if is_deep(r, family.mat_known) ]
	if is_small(ref_haps, num_families, op):
		return VCFOneParentKnownRef(family.samples(), records, ref_haps,
										family.mat_known, op.map, deep_ids, vcf)
	elif NH >= 10:
		NH2 = min(20, NH)
		if family.mat_known:
			gts = [ r.geno[0] for r in records ]
			ref_haps = filter_haplotypes(ref_haps, gts, NH2)
		else:
			gts = [ r.geno[1] for r in records ]
			ref_haps = filter_haplotypes(ref_haps, gts, NH2)
		return VCFOneParentKnownRef(family.samples(), records, ref_haps,
										family.mat_known, op.map, deep_ids, vcf)
	else:
		return None

def impute(orig_vcf: VCFSmall, phased_vcf: VCFGeno, ref_haps: list[list[int]],
									families: list[KnownFamily],
									op: OptionSmall) -> Optional[VCFGenoBase]:
	vcfs: list[VCFGenoBase] = []
	for family in families:
		vcf = VCFGeno.extract_samples(family.samples(), orig_vcf);
		records = RefCommon.merge_family_records(phased_vcf,
													vcf, family.samples())
		vcf1 = create_family_vcf(family, records, len(families),
													ref_haps, orig_vcf, op)
		if vcf1 is not None:
			vcf1.impute()
			index = 0 if family.mat_known else 1
			imputed_samples = [vcf1.samples[index]]
			vcf2 = vcf1.extract_by_samples(imputed_samples)
			vcfs.append(vcf2)
	
	if not vcfs:
		return None
	
	print("%d families whose one parent is known and the other parent is"
								" unknown have been imputed." % len(families))
	new_vcf = VCFGeno.join(vcfs, orig_vcf.samples)
	return new_vcf

__all__ = ['impute']
