from __future__ import annotations

# coding: utf-8
# OneImputedFamily.py
# 片親がimputeされていてもう片親はunknownな家系を補完する

from typing import Optional

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from VCFFamily import *
from VCFImputable import VCFImputable, VCFPair
from Map import *
from VCFOneParentImputed import VCFOneParentImputed
from VCFOneParentImputedRough import VCFOneParentImputedRough
from VCFImputedAndUnknown import VCFImputedAndUnknown
from KnownFamily import *
from OptionSmall import OptionSmall


#################### OneImputedFamily ####################

def create_family_vcf(family: KnownFamily, is_mat_imputed: bool,
						records: list[VCFFamilyRecord],
						num_families: int, ref_haps: list[list[int]],
						vcf: VCFSmall, op: OptionSmall) -> VCFImputedAndUnknown:
	return VCFImputedAndUnknown(family.samples(), records, ref_haps,
												is_mat_imputed, op.map, vcf)

def impute(orig_vcf: VCFSmall, imputed_vcf: VCFGeno, ref_haps: list[list[int]],
									families: list[KnownFamily],
									op: OptionSmall) -> Optional[VCFGenoBase]:
	vcfs: list[VCFImputable] = []
	vcfs_base: list[VCFGenoBase] = []
	set_imputed_samples = set(imputed_vcf.samples)
	for family in families:
		samples = [family.mat, family.pat] + family.progenies
		is_mat_imputed = family.mat in set_imputed_samples
		vcf = VCFFamily.create_by_two_vcfs(imputed_vcf, orig_vcf, samples)
		vcf1 = create_family_vcf(family, is_mat_imputed, vcf.records,
									len(families), ref_haps, orig_vcf, op)
		vcfs.append(vcf1)
		vcfs_base.append(vcf1)
	
	if not vcfs:
		return None
	
	for vcf_imp in vcfs:
		vcf_imp.impute()
	
	print("%d families whose one parent is imputed and the other parent is"
								" unknown have been imputed." % len(families))
	new_vcf = VCFGeno.join(vcfs_base, orig_vcf.samples)
	return new_vcf

__all__ = ['impute']
