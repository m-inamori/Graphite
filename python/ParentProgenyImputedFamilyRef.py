from __future__ import annotations

# coding: utf-8
# ParentProgenyImputedFamilyRef.py
# リファレンスがあって、
# 片親と後代がphasingされて片親は分っているがphasingされていない家系を補完する

from typing import Optional, Sequence

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from VCFFamily import VCFFamily, VCFFamilyRecord
from VCFImputable import *
from VCFOneParentProgenyImputedRef import VCFOneParentProgenyImputedRef
from KnownFamily import KnownFamily
from Map import *
import RefCommon
from Genotype import Genotype
from OptionSmall import OptionSmall


#################### ParentProgenyImputedFamilyRef ####################

# HMMにrefを使っても計算量が十分に小さいか
def is_small(NH: int, M: int, L: int, P: int, op: OptionSmall) -> bool:
	R = (NH * (NH+P*2+1) << (P*2+1)) / op.precision_ratio
	return R * M < 10**8 and R < 10**5 and L * R * M < 10**9

# 適正な後代の個数を調べる
def compute_upper_num_progenies(NH: int, M: int, L: int, P: int,
													op: OptionSmall) -> int:
	for p in range(1, P+1):
		if not is_small(NH, M, L, p, op):
			return p - 1
	else:
		return P

def reduce_progenies(imputed_indices: list[int],
						num_families: int,
						ref_haps: list[list[int]],
						family: KnownFamily,
						op: OptionSmall) -> list[str]:
	# フルに計算するときもsampleを並べ替えるので、新たにsamplesを作る
	num_progs = len(family.samples()) - len(imputed_indices) - 1
	NH = len(ref_haps)
	M = len(ref_haps[0])
	# 計算量に合わせてimputeする後代の数を減らす
	p = compute_upper_num_progenies(NH, M, num_families, num_progs, op)
	samples = family.samples()
	new_samples = samples[:2] + [samples[imputed_indices[1]]]
	for i in range(2, len(samples)):
		if len(new_samples) == p + 3:
			break
		if i not in imputed_indices:
			new_samples.append(samples[i])
	
	return new_samples

def is_deep(record: VCFFamilyRecord, imputed_indices: list[int]) -> bool:
	return any(not record.is_NA(i) for i in range(len(record.geno))
										if i not in imputed_indices)

def create_family_vcf(family: KnownFamily, records: list[VCFFamilyRecord],
						num_families: int, ref_haps: list[list[int]],
						imputed_indices: list[int], orig_vcf: VCFSmall,
						op: OptionSmall) -> VCFImputable:
	vcf = VCFFamily(family.samples(), records, orig_vcf)
	should_impute_mat = imputed_indices[0] == 1
	deep_ids = [ i for i, r in enumerate(vcf.records)
								if is_deep(r, imputed_indices) ]
	samples = reduce_progenies(imputed_indices, num_families,
												ref_haps, family, op)
	vcf = vcf.extract(samples)
	
	return VCFOneParentProgenyImputedRef(samples, vcf.records,
											ref_haps, should_impute_mat,
											op.map, deep_ids, orig_vcf)

def impute(orig_vcf: VCFSmall, phased_vcf: VCFGeno,
									ref_haps: list[list[int]],
									families: list[KnownFamily],
									imputed_indices: list[list[int]],
									op: OptionSmall) -> Optional[VCFGeno]:
	vcfs: list[VCFGenoBase] = []
	for i, family in enumerate(families):
		vcf = VCFGeno.extract_samples(family.samples(), orig_vcf);
		records = RefCommon.merge_family_records(phased_vcf,
													vcf, family.samples())
		vcf1 = create_family_vcf(family, records, len(families),
									ref_haps, imputed_indices[i], orig_vcf, op)
		vcf1.impute()
		parent = family.mat if imputed_indices[i][0] == 1 else family.pat
		imputed_samples = [parent] + vcf1.samples[3:]
		vcf2 = vcf1.extract_by_samples(imputed_samples)
		vcfs.append(vcf2)
	
	if not vcfs:
		return None
	
	print("%d families whose one parent and"
					" one progeny is imputed have been imputed." % len(vcfs))
	new_vcf = VCFGeno.join(vcfs, orig_vcf.samples)
	return new_vcf

__all__ = ['impute', 'impute_family']
