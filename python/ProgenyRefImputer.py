from __future__ import annotations

# coding: utf-8
# ProgenyRefImputer.py
# 親がphasedのときに後代をimputeする
# リファレンスがあるとき用
# phasedの遺伝子型を考慮する

from math import log
from typing import List, Tuple

from VCFFamily import VCFFamilyRecord
from VCFHMMRef import *
from Genotype import Genotype


#################### ProgenyRefImputer ####################

MIN_PROB = -1e300

class ProgenyRefImputer(VCFHMMRef[VCFFamilyRecord]):
	DP = List[Tuple[float, int]]	# (log of probability, prev h)
	
	def __init__(self, records: list[VCFFamilyRecord],
						map_: Map, deep_ids: list[int], w: float):
		VCFHMMRef.__init__(self, records, map_)
		self.records: list[VCFFamilyRecord] = records
		self.deep_ids: list[int] = deep_ids
		# crossover values
		# 後代
		self.Cc = [ Map.Kosambi(self.dist(r1, r2))
							for r1, r2 in zip(records, records[1:]) ]
		self.DCc = [ Map.Kosambi(self.dist(self.records[id1],
										   self.records[id2]))
						for id1, id2 in zip(self.deep_ids, self.deep_ids[1:]) ]
	
	##### non-virtual methods #####
	def num_progenies(self) -> int:
		return len(self.records[0].geno) - 2
	
	def DM(self) -> int:
		return len(self.deep_ids)
	
	# ハプロタイプを決めたときのGenotype
	def gt_by_haplotypes(self, hc: int, mat_gt: int, pat_gt: int) -> int:
		hc1 = hc & 1
		hc2 = hc >> 1
		return ((mat_gt >> hc1) & 1) | (((pat_gt >> hc2) & 1) << 1)
	
	# i: record index, j: progeny index
	def emission_probability(self, i: int, j: int, h: int,
									mat_gt: int, pat_gt: int) -> float:
		record = self.records[i]
		gt = record.geno[j+2]
		phased_gt = self.gt_by_haplotypes(h, mat_gt, pat_gt)
		return self.E[phased_gt][gt]
	
	def progeny_transition_probability(self, i: int,
											prev_hc: int, hc: int) -> float:
		cc = self.DCc[i-1]	# 後代の遷移確率
		hc1 = hc & 1
		hc2 = hc >> 1
		prev_hc1 = prev_hc & 1
		prev_hc2 = prev_hc >> 1
		# 遷移確率 0なら(1-c)、1ならcを掛ける
		return (log(cc if prev_hc1 != hc1 else 1.0 - cc) +
				log(cc if prev_hc2 != hc2 else 1.0 - cc))
	
	def initialize_dp(self, j: int) -> list[DP]:
		dp = [ [ (MIN_PROB, 0) ] * 4 for _ in range(self.DM()) ]
		id = self.deep_ids[0]
		record = self.records[id]
		mat_gt = record.mat_gt()
		pat_gt = record.pat_gt()
		for h in range(4):		# hidden state
			E = self.emission_probability(id, j, h, mat_gt, pat_gt)
			dp[0][h] = (E, h)
		return dp
	
	def update_dp(self, i: int, j: int, dp: list[DP]) -> None:
		id = self.deep_ids[i]
		record = self.records[id]
		mat_gt = record.mat_gt() & 3
		pat_gt = record.pat_gt() & 3
		
		for hc in range(4):		# hidden state
			E_all = self.emission_probability(id, j, hc, mat_gt, pat_gt)
			
			cc = self.DCc[i-1]	# transition probability
			hc1 = hc & 1
			hc2 = hc >> 1
			
			for prev_hc in range(4):
				prev_hc1 = prev_hc & 1
				prev_hc2 = prev_hc >> 1
				# 遷移確率 0なら(1-c)、1ならcを掛ける
				Tc = (log(cc if prev_hc1 != hc1 else 1.0 - cc) +
					  log(cc if prev_hc2 != hc2 else 1.0 - cc))
				
				prob = dp[i-1][prev_hc][0] + (Tc + E_all)
				dp[i][hc] = max(dp[i][hc], (prob, prev_hc))
	
	def update_genotypes_each_marker(self, h: int, id: int, j: int) -> None:
		record = self.records[id]
		mat_gt = record.mat_gt()
		pat_gt = record.pat_gt()
		gtc_int = self.gt_by_haplotypes(h, mat_gt, pat_gt)
		record.geno[j+2] = gtc_int | 4
	
	def update_genotypes(self, j: int, hs: list[int]) -> None:
		M = len(self.records)
		for i in range(self.DM()):
			id = self.deep_ids[i]
			self.update_genotypes_each_marker(hs[i], id, j)
	
	# j: index of progeny
	def impute(self, j: int) -> list[int]:
		# DP
		# 外側から、マーカー、ハプロタイプの状態
		dp = self.initialize_dp(j)
		for i in range(1, self.DM()):
			self.update_dp(i, j, dp)
		
		hs = self.trace_back(dp)
		self.update_genotypes(j, hs)
		return hs
