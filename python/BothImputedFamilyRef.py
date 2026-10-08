from __future__ import annotations

# coding: utf-8
# BothImputedFamilyRef.py
# リファレンスがあって、両親がimputeされている家系を補完する

from typing import Optional

from VCF import VCFSmall
from VCFGeno import VCFGenoBase, VCFGeno
from VCFFamily import *
from VCFLargeBothRef import VCFLargeBothRef
from Map import *
from Genotype import Genotype
from KnownFamily import KnownFamily
import RefCommon
from OptionSmall import OptionSmall


#################### BothImputedFamilyRef ####################

def is_deep(record: VCFFamilyRecord) -> bool:
	return any(not Genotype.is_NA(gt) for gt in record.progeny_gts())

def impute(orig_vcf: VCFSmall, phased_vcf: VCFGenoBase,
			families: list[KnownFamily], op: OptionSmall) -> Optional[VCFGeno]:
	vcfs: list[VCFGenoBase] = []
	for family in families:
		vcf = VCFGeno.extract_samples(family.samples(), orig_vcf);
		records = RefCommon.merge_family_records(phased_vcf,
													vcf, family.samples())
		deep_ids = [ i for i, r in enumerate(records) if is_deep(r) ]
		family_vcf = VCFLargeBothRef(vcf.samples, records,
										op.map, deep_ids, orig_vcf)
		family_vcf.impute()
		vcfs.append(family_vcf)
	
	if not vcfs:
		return None
	
	new_vcf = VCFGeno.join(vcfs, orig_vcf.samples)
	print("%d both parent imputed families have been imputed." % len(vcfs))
	return new_vcf

__all__ = ['impute']
