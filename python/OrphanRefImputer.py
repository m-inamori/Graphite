from __future__ import annotations

# coding: utf-8
# OrphanRefImputer.py
# 孤立したサンプルをimputeする

from math import log
from typing import List, Tuple

from GenoRecord import GenoRecord
from VCFHMMRef import VCFHMMRef
from Map import Map


#################### OrphanRefImputer ####################

MIN_PROB = -1e300

class OrphanRefImputer(VCFHMMRef[GenoRecord]):
	DP = List[Tuple[float, int]]	# (log of probability, prev h)
	
	def __init__(self, records: list[GenoRecord],
						ref_haps: list[list[int]], map_: Map,
						deep_ids: list[int], w: float):
		VCFHMMRef.__init__(self, records, map_)
		self.records: list[GenoRecord] = records
		self.ref_haps	= ref_haps
		self.deep_ids: list[int] = deep_ids
		self.prev_h_table = self.collect_possible_previous_hidden_states()
		# crossover values
		# 親は直接の後代でないので、乗り換え確率を高くする
		K = 5						# 親の遷移確率の子に対する倍率
		self.DCp = [ Map.Kosambi(self.dist(self.records[id1],
										   self.records[id2]) * K)
						for id1, id2 in zip(self.deep_ids, self.deep_ids[1:]) ]
	
	def NH(self) -> int:
		return len(self.ref_haps)
	
	def DM(self) -> int:
		return len(self.deep_ids)
	
	def compute_phased_gt_by_refhaps(self, hp: int, i: int) -> int:
		hp2, hp1 = divmod(hp, self.NH())
		return self.ref_haps[hp1][i] | (self.ref_haps[hp2][i] << 1)
	
	def emission_probability(self, i: int, h: int, orphan_gt: int) -> float:
		record = self.records[i]
		phased_gt = self.compute_phased_gt_by_refhaps(h, i)
		return self.E[phased_gt][orphan_gt]
	
	def transition_probability(self, i: int, prev_hp: int, hp: int) -> float:
		cp = self.DCp[i-1]	# 親の遷移確率
		hp2, hp1 = divmod(hp, self.NH())
		prev_hp2, prev_hp1 = divmod(prev_hp, self.NH())
		# 遷移確率 0なら(1-c)、1ならcを掛ける
		return (log(cp if prev_hp1 != hp1 else 1.0 - cp) +
				log(cp if prev_hp2 != hp2 else 1.0 - cp))
	
	def initialize_dp(self, io: int, L: int, M: int) -> list[DP]:
		dp = [ [ (MIN_PROB, 0) ] * L for _ in range(self.DM()) ]
		id = self.deep_ids[0]
		record = self.records[id]
		orphan_gt = record.unphased(io)
		for h in range(L):		# hidden state
			E_all = self.emission_probability(id, h, orphan_gt)
			dp[0][h] = (E_all, h)
		return dp
	
	# hidden stateに対して、可能な前のhidden stateを集めておく
	def collect_possible_previous_hidden_states(self) -> list[list[int]]:
		L = self.NH()**2
		prev_h_table: list[list[int]] = [ [] for _ in range(L) ]
		for h in range(L):		# hidden state
			hp2, hp1 = divmod(h, self.NH())
			# 両側乗り換えることはないとする
			# non-phasedの親のあり得る前の状態
			for h1 in range(self.NH()):
				prev_h1 = h1 + hp2 * self.NH()
				prev_h_table[h].append(prev_h1)
			for h2 in range(self.NH()):
				if h2 == hp2:	# for duplication
					continue
				prev_h1 = hp1 + h2 * self.NH()
				prev_h_table[h].append(prev_h1)
		
		return prev_h_table
	
	def update_dp(self, i: int, io: int, dp: list[DP]) -> None:
		id = self.deep_ids[i]
		record = self.records[id]
		# observed parent
		orphan_gt = record.unphased(io)
		
		for h in range(self.NH()**2):		# hidden state
			E_all = self.emission_probability(id, h, orphan_gt)
			
			for prev_h in self.prev_h_table[h]:
				To = self.transition_probability(i, prev_h, h)
				prob = dp[i-1][prev_h][0] + (To + E_all)
				dp[i][h] = max(dp[i][h], (prob, prev_h))
	
	def update_genotypes_each_marker(self, h: int, id: int, io: int) -> None:
		record = self.records[id]
		phased_gt = self.compute_phased_gt_by_refhaps(h, id)
		self.records[id].geno[io] = phased_gt | 4
	
	def update_genotypes(self, hs: list[int], io: int) -> None:
		for i in range(self.DM()):
			id = self.deep_ids[i]
			self.update_genotypes_each_marker(hs[i], id, io)
	
	def impute(self, io: int) -> list[int]:
		L = self.NH()**2			# ハプロタイプの状態数
		
		# DP
		# 外側から、マーカー、ハプロタイプの状態
		dp = self.initialize_dp(io, L, self.DM())
		for i in range(1, self.DM()):
			self.update_dp(i, io, dp)
		
		hs = self.trace_back(dp)
		self.update_genotypes(hs, io)
		return hs
