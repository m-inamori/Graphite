from __future__ import annotations

# coding: utf-8
# KnownParentRefImputer.py
# 片親だけ知られているときimputeする
# 後代も考慮する

from itertools import product
from math import log
from typing import List, Tuple

from VCFGeno import *
from VCFFamily import VCFFamilyRecord
from VCFHMMRef import *
from Genotype import Genotype


#################### KnownParentRefImputer ####################

MIN_PROB = -1e300

class KnownParentRefImputer(VCFHMMRef[VCFFamilyRecord]):
	DP = List[Tuple[float, int]]	# (log of probability, prev h)
	
	def __init__(self, records: list[VCFFamilyRecord], is_mat_known: bool,
										 ref_haps: list[list[int]], map_: Map,
										 deep_ids: list[int], w: float):
		VCFHMMRef.__init__(self, records, map_, )
		self.records: list[VCFFamilyRecord] = records
		self.is_mat_known: bool = is_mat_known
		self.ref_haps = ref_haps
		self.prev_h_table = self.collect_possible_previous_hidden_states()
		self.Ec = self.calc_Ep(w)
		self.Epc = self.calc_Epc(w)
		self.deep_ids: list[int] = deep_ids
		# crossover values
		# 親は直接の後代でないので、乗り換え確率を高くする
		K = 5						# 親の遷移確率の子に対する倍率
		self.DCp = [ Map.Kosambi(self.dist(self.records[id1],
										   self.records[id2]) * K)
						for id1, id2 in zip(self.deep_ids, self.deep_ids[1:]) ]
	
	##### non-virtual methods #####
	def should_impute_index(self) -> int:
		return int(not self.is_mat_known)
	
	# 親の排出確率
	def calc_Ep(self, w: float) -> list[list[float]]:
		# hidden   0|0: 0, 1|0: 1, 0|1: 2, 1|1: 3
		# observed 0/0: 0, 0/1: 1, 1/1: 2, N/A: 3
		E1 = [ [1.0-w*2,       w/2,       w/2, w],
			   [    w/2, 0.5-3*w/4, 0.5-3*w/4, w],
			   [    w/2, 0.5-3*w/4, 0.5-3*w/4, w],
			   [    w/2,       w/2,   1.0-w*2, w] ]
		return [ [ log(p) for p in v ] for v in E1 ]
	
	# 片親から後代の排出確率
	def calc_Epc(self, w: float) -> list[list[float]]:
		# hidden   0|0: 0, 1|0: 1, 0|1: 2, 1|1: 3
		# observed 0/0: 0, 0/1: 1, 1/1: 2, N/A: 3
		E1 = [ [0.5-3*w/4, 0.5-3*w/4,       w/2, w],
			   [  (1-w)/3,   (1-w)/3,   (1-w)/3, w],
			   [  (1-w)/3,   (1-w)/3,   (1-w)/3, w],
			   [      w/2, 0.5-3*w/4, 0.5-3*w/4, w] ]
		return [ [ log(p) for p in v ] for v in E1 ]
	
	def NH(self) -> int:
		return len(self.ref_haps)
	
	def DM(self) -> int:
		return len(self.deep_ids)
	
	def num_progenies(self) -> int:
		return len(self.records[0].geno) - 2
	
	def num_states(self) -> int:
		return self.NH()**2
	
	def compute_phased_gt_by_refhaps(self, hp: int, i: int) -> int:
		hp2, hp1 = divmod(hp, self.NH())
		return self.ref_haps[hp1][i] | (self.ref_haps[hp2][i] << 1)
	
	def progs_emission_probability(self, i: int, parent_gt: int) -> float:
		record = self.records[i]
		Ec = 0.0
		for j in range(self.num_progenies()):
			gt = record.geno[j+2]
			oc = Genotype.unphased(gt)
			Ec += self.Epc[parent_gt][oc]
		return Ec
	
	def emission_probability(self, id: int, h: int) -> float:
		index = self.should_impute_index()
		parent_gt = self.records[id].geno[index]
		phased_gt = self.compute_phased_gt_by_refhaps(h, id)
		return (self.E[phased_gt][parent_gt] +
				self.progs_emission_probability(id, phased_gt))
	
	def parent_transition_probability(self, i: int,
											prev_hp: int, hp: int) -> float:
		cp = self.DCp[i-1]	# 親の遷移確率
		hp2, hp1 = divmod(hp, self.NH())
		prev_hp2, prev_hp1 = divmod(prev_hp, self.NH())
		# 遷移確率 0なら(1-c)、1ならcを掛ける
		return (log(cp if prev_hp1 != hp1 else 1.0 - cp) +
				log(cp if prev_hp2 != hp2 else 1.0 - cp))
	
	def initialize_dp(self) -> list[DP]:
		L = self.NH()**2			# 親のハプロタイプの状態数
		dp = [ [ (MIN_PROB, 0) ] * L for _ in range(self.DM()) ]
		id = self.deep_ids[0]
		for h in range(L):		# hidden state
			E_all = self.emission_probability(id, h)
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
	
	def update_dp(self, i: int, dp: list[DP]) -> None:
		id = self.deep_ids[i]
		for h in range(self.NH()**2):		# hidden state
			E_all = self.emission_probability(id, h)
			for prev_h in self.prev_h_table[h]:
				Tp = self.parent_transition_probability(i, prev_h, h)
				prob = dp[i-1][prev_h][0] + (Tp + E_all)
				dp[i][h] = max(dp[i][h], (prob, prev_h))
	
	def update_genotypes_each_marker(self, h: int, id: int) -> None:
		record = self.records[id]
		phased_gt = self.compute_phased_gt_by_refhaps(h, id)
		j = self.should_impute_index()
		self.records[id].geno[j] = phased_gt | 4
	
	def update_genotypes(self, hs: list[int]) -> None:
		for i in range(self.DM()):
			id = self.deep_ids[i]
			self.update_genotypes_each_marker(hs[i], id)
	
	def impute(self) -> list[int]:
		L = self.NH()**2			# 親のハプロタイプの状態数
		
		# DP
		# 外側から、マーカー、ハプロタイプの状態
		dp = self.initialize_dp()
		for i in range(1, self.DM()):
			self.update_dp(i, dp)
		
		hs = self.trace_back(dp)
		self.update_genotypes(hs)
		return hs
