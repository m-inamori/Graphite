from __future__ import annotations

# coding: utf-8
# SelfProgenyRefImputer.py
# 親が自殖で親がimputedなとき後代をimputeする

from math import log
from typing import List, Tuple, TypeVar

from GenoRecord import GenoRecord
from VCFHMMRef import VCFHMMRef
from Map import Map


#################### SelfProgenyRefImputer ####################

GR = TypeVar('GR', bound=GenoRecord)

MIN_PROB = -1e300

class SelfProgenyRefImputer(VCFHMMRef[GR]):
	DP = List[Tuple[float, int]]	# (log of probability, prev h)
	
	def __init__(self, records: list[GR], map_: Map,
								deep_ids: list[int], w: float):
		VCFHMMRef.__init__(self, records, map_)
		self.records: list[GR] = records
		self.deep_ids: list[int] = deep_ids
		# crossover values
		# 後代
		self.DCc = [ Map.Kosambi(self.dist(self.records[id1],
										   self.records[id2]))
						for id1, id2 in zip(self.deep_ids, self.deep_ids[1:]) ]
	
	def DM(self) -> int:
		return len(self.deep_ids)
	
	def num_progenies(self) -> int:
		return len(self.records[0].geno) - 1
	
	def progeny_genotype(self, h: int, parent_gt: int) -> int:
		hc2, hc1 = divmod(h, 2)
		return ((parent_gt >> hc1) & 1) | (((parent_gt >> hc2) & 1) << 1)
	
	# i: record index
	def emission_probability(self, h: int, parent_gt: int, oc: int) -> float:
		gt_prog = self.progeny_genotype(h, parent_gt)
		return self.E[gt_prog][oc&3]
	
	def initialize_dp(self, iprog: int) -> list[DP]:
		dp = [ [ (MIN_PROB, 0) ] * 4 for _ in range(self.DM()) ]
		id = self.deep_ids[0]
		record = self.records[id]
		parent_gt = self.records[id].geno[0]
		# observed progeny
		oc = record.unphased(iprog+1)
		for h in range(4):		# hidden state
			E_all = self.emission_probability(h, parent_gt, oc)
			dp[0][h] = (E_all, h)
		return dp
	
	def transition_probability(self, h: int, prev_h: int, cc: float) -> float:
		h2, h1 = divmod(h, 2)
		prev_h2, prev_h1 = divmod(prev_h, 2)
		# 遷移確率 0なら(1-c)、1ならcを掛ける
		return (log(cc if h1 != prev_h1 else 1.0 - cc) +
				log(cc if h2 != prev_h2 else 1.0 - cc))
	
	def update_dp(self, i: int, iprog: int, dp: list[DP]) -> None:
		id = self.deep_ids[i]
		record = self.records[id]
		cc = self.DCc[i-1]	# 遷移確率
		parent_gt = record.geno[0]
		# observed progs
		oc = record.unphased(iprog+1)
		
		for h in range(4):		# hidden state
			E_all = self.emission_probability(h, parent_gt, oc)
			
			for prev_h in range(4):
				T_all = self.transition_probability(h, prev_h, cc)
				
				prob = dp[i-1][prev_h][0] + (T_all + E_all)
				dp[i][h] = max(dp[i][h], (prob, prev_h))
	
	def update_genotypes_each_marker(self, h: int, id: int, iprog: int) -> None:
		record = self.records[id]
		parent_gt = record.geno[0]
		prog_gt = self.progeny_genotype(h, parent_gt)
		record.geno[iprog+1] = prog_gt | 4
	
	def update_genotypes(self, hs: list[int], iprog: int) -> None:
		for i in range(self.DM()):
			id = self.deep_ids[i]
			self.update_genotypes_each_marker(hs[i], id, iprog)
	
	def impute(self, iprog: int) -> list[int]:
		# DP
		# 外側から、マーカー、ハプロタイプの状態
		M = len(self.records)
		dp = self.initialize_dp(iprog)
		for i in range(1, self.DM()):
			self.update_dp(i, iprog, dp)
		
		hs = self.trace_back(dp)
		self.update_genotypes(hs, iprog)
		return hs
