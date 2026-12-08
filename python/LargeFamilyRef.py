# coding: utf-8
# LargeFamilyRef.py

from __future__ import annotations
from itertools import *
import sys
from typing import Optional

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from VCFFamily import VCFFamilyRecord, VCFFamilyBase
from VCFImputable import VCFImputable, VCFPair
from VCFLargeBothRef import VCFLargeBothRef
from VCFLargeOneRef import VCFLargeOneRef
from VCFLargeNoRef import VCFLargeNoRef
import LargeFamily
import RefCommon
from Map import Map
from KnownFamily import KnownFamily
from option import *
from Genotype import Genotype
from common import *


#################### LargeFamilyRef ####################

# 親がphasedかどうかで異なるクラスのVCFにする
# リファレンスにしかないpositionは./.で埋めて
# リファレンスにないpositionは捨てる
def create_family_vcf(vcf_family: VCFFamilyBase,
								ref_vcf: VCFGeno,
								orig_vcf: VCFSmall, gmap: Map) -> VCFPair:
	samples = vcf_family.samples
	records = RefCommon.merge_family_records(ref_vcf, vcf_family, samples)
	is_mat_ref = vcf_family.mat() in ref_vcf.samples
	is_pat_ref = vcf_family.pat() in ref_vcf.samples
	ref_haps = ref_vcf.create_ref_haps()
	if is_mat_ref and is_pat_ref:
		deep_ids = [ i for i, r in enumerate(records)
					 if any(not Genotype.is_NA(gt) for gt in r.progeny_gts()) ]
		vcf1 = VCFLargeBothRef(samples, records, gmap, deep_ids, orig_vcf)
		return VCFPair(vcf1, vcf1)
	elif (not is_mat_ref) and (not is_pat_ref):
		deep_ids = [ i for i, r in enumerate(records)
						if any(not Genotype.is_NA(gt) for gt in r.geno) ]
		vcf2 = VCFLargeNoRef(vcf_family.samples, records,
								gmap, ref_haps, deep_ids, orig_vcf)
		return VCFPair(vcf2, vcf2)
	else:
		j = int(is_mat_ref)
		deep_ids = [ i for i, r in enumerate(records)
					 if not Genotype.is_NA(r.geno[j]) or
					 any(not Genotype.is_NA(gt) for gt in r.progeny_gts()) ]
		vcf3 = VCFLargeOneRef(samples, records, gmap, is_mat_ref,
											ref_haps, deep_ids, orig_vcf)
		return VCFPair(vcf3, vcf3)

def impute(families: list[KnownFamily], orig_vcf: VCFSmall, ref_vcf: VCFGeno,
							gmap: Map, option: Option) -> Optional[VCFGeno]:
	vcfs_family = LargeFamily.impute_all_families(orig_vcf, families,
															gmap, option)
	vcfs: list[VCFImputable] = []
	vcfs_base: list[VCFGenoBase] = []
	for vcf_family in vcfs_family:
		pair = create_family_vcf(vcf_family, ref_vcf, orig_vcf, gmap)
		vcfs.append(pair.imp)
		vcfs_base.append(pair.base)
	
	for vcf in vcfs:
		vcf.impute()
	
	if vcfs_base:
		print("%d large families have been imputed." % len(vcfs))
		return VCFGeno.join(vcfs_base, orig_vcf.samples)
	else:
		return None

__all__ = ['impute']
