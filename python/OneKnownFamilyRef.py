from __future__ import annotations

# coding: utf-8
# OneKnownFamilyRef.py
# 片親がimputeされていてもう片親はunknownな家系を補完する

from itertools import count
from typing import Optional

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from VCFFamily import *
from VCFImputable import VCFImputable, VCFPair
from VCFOneParentKnownRef import VCFOneParentKnownRef
import OneKnownFamily
import RefCommon
from KnownFamily import *
from ReferenceHaplotype import filter_haplotypes
from Genotype import Genotype
from OptionSmall import OptionSmall


#################### OneKnownFamilyRef ####################

# HMMにrefを使っても計算量が十分に小さいか
def is_small(NH: int, M: int, L: int, op: OptionSmall) -> bool:
	R = NH**2 * (2*NH - 1) / op.precision_ratio
	return R * M < 10**8 and R < 10**5 and L * R * M < 10**9

# is_smallが通るギリギリのNHを求める
def compute_upper_NH(M: int, L: int, op: OptionSmall) -> int:
	for NH in count(2):
		if not is_small(NH, M, L, op):
			break
	return NH - 1

def is_deep(record: VCFFamilyRecord, should_impute_mat: bool) -> bool:
	index = 0 if should_impute_mat else 1
	return (not Genotype.is_NA(record.geno[index]) or
			any(not Genotype.is_NA(gt) for gt in record.progeny_gts()))


def create_family_vcf(family: KnownFamily, records: list[VCFFamilyRecord],
					num_families: int, ref_haps: list[list[int]],
					vcf: VCFSmall, op: OptionSmall) -> Optional[VCFPair]:
	NH = compute_upper_NH(len(vcf), num_families, op)
	deep_ids = [ i for i, r in enumerate(records)
									if is_deep(r, family.mat_known) ]
	if is_small(len(ref_haps), len(vcf), num_families, op):
		vcf1 = VCFOneParentKnownRef(family.samples(), records, ref_haps,
										family.mat_known, op.map, deep_ids, vcf)
		return VCFPair(vcf1, vcf1)
	elif NH >= 10:
		NH2 = min(20, NH)
		if family.mat_known:
			gts = [ r.geno[0] for r in records ]
			ref_haps = filter_haplotypes(ref_haps, gts, NH2)
		else:
			gts = [ r.geno[1] for r in records ]
			ref_haps = filter_haplotypes(ref_haps, gts, NH2)
		vcf2 = VCFOneParentKnownRef(family.samples(), records, ref_haps,
										family.mat_known, op.map, deep_ids, vcf)
		return VCFPair(vcf2, vcf2)
	else:
		return None

def impute(orig_vcf: VCFSmall, phased_vcf: VCFGeno, ref_haps: list[list[int]],
									families: list[KnownFamily],
									op: OptionSmall) -> Optional[VCFGenoBase]:
	vcfs: list[VCFImputable] = []
	vcfs_base: list[VCFGenoBase] = []
	for family in families:
		vcf = VCFGeno.extract_samples(family.samples(), orig_vcf);
		records = RefCommon.merge_family_records(phased_vcf,
													vcf, family.samples())
		vcf1 = create_family_vcf(family, records, len(families),
													ref_haps, orig_vcf, op)
		if vcf1 is not None:
			vcfs.append(vcf1.imp)
			vcfs_base.append(vcf1.base)
	
	if not vcfs:
		return None
	
	for vcf_imp in vcfs:
		vcf_imp.impute()
	
	print("%d families whose one parent is known and the other parent is"
								" unknown have been imputed." % len(families))
	new_vcf = VCFGeno.join(vcfs_base, orig_vcf.samples)
	return new_vcf

__all__ = ['impute']
