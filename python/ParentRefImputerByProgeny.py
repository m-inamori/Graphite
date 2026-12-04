from __future__ import annotations

# coding: utf-8
# ParentRefImputerByProgeny.py
# 後代がimputedで片親がknownな家系の補完
# 後代が複数だと難しいので一つでimputedとする

from math import log
from typing import List, Tuple

from VCFFamily import VCFFamilyRecord
from VCFHMMRef import *
from Genotype import Genotype


#################### ParentRefImputerByProgeny ####################

MIN_PROB = -1e300

class ParentRefImputerByProgeny(VCFHMMRef[VCFFamilyRecord]):
	DP = List[Tuple[float, int]]	# (log of probability, prev h)
	
	def __init__(self, records: list[VCFFamilyRecord],
								should_impute_mat: bool,
								ref_haps: list[list[int]],
								map_: Map,
								deep_ids: list[int], w: float):
		VCFHMMRef.__init__(self, records, map_)
		self.records: list[VCFFamilyRecord] = records
		self.ref_haps = ref_haps
		self.should_impute_mat = should_impute_mat
		self.prev_h_table = self.collect_possible_previous_hidden_states()
		self.deep_ids: list[int] = deep_ids
		# crossover values
		# 後代
		self.DCc = [ Map.Kosambi(self.dist(self.records[id1],
										   self.records[id2]))
						for id1, id2 in zip(self.deep_ids, self.deep_ids[1:]) ]
		K = 5						# 親の遷移確率の子に対する倍率
		# 親は直接の後代でないので、乗り換え確率を高くする
		self.DCp = [ Map.Kosambi(self.dist(self.records[id1],
										   self.records[id2]) * K)
						for id1, id2 in zip(self.deep_ids, self.deep_ids[1:]) ]
	
	def NH(self) -> int:
		return len(self.ref_haps)
	
	def DM(self) -> int:
		return len(self.deep_ids)
	
	def num_states(self) -> int:
		return self.NH() * 4
	
	def should_imputed_index(self) -> int:
		return int(not self.should_impute_mat)
	
	# ハプロタイプを決めたときのGenotype
	def gt_by_haplotypes(self, hc1: int, hc2: int,
								mat_gt: int, pat_gt: int) -> int:
		return ((mat_gt >> hc1) & 1) | (((pat_gt >> hc2) & 1) << 1)
	
	def compute_parent_gt(self, i: int, h: int) -> int:
		hw = h & 1			# 後代のどちらに親から渡ったか
		hc = (h >> 1) & 1	# 親のどちらから後代に渡ったか
		hp = h >> 2			# 後代に渡っていない方
		prog_allele = self.records[i].get_allele(1, hw)		# 親から渡ったアレル
		if hc == 0:
			return prog_allele | (self.ref_haps[hp][i] << 1)
		else:
			return self.ref_haps[hp][i] | (prog_allele << 1)
	
	# i: record index
	def emission_probability(self, i: int, h: int) -> float:
		parent_phased_gt = self.compute_parent_gt(i, h)
		index = self.should_imputed_index()
		parent_gt = self.records[i].unphased(index)
		return self.E[parent_phased_gt][parent_gt]	# parent emission
	
	def transition_probability(self, i: int, prev_h: int, h: int) -> float:
		cc = self.DCc[i-1]	# 後代の遷移確率
		cp = self.DCp[i-1]	# 親の遷移確率
		hc = (h >> 1) & 1
		hp = h >> 2
		prev_hc = (prev_h >> 1) & 1
		prev_hp = prev_h >> 2
		
		# 遷移確率 0なら(1-c)、1ならcを掛ける
		return (log(cc if prev_hc != hc else 1.0 - cc) +
				log(cp if prev_hp != hp else 1.0 - cp))
	
	def initialize_dp(self) -> list[DP]:
		L = self.NH() << 2
		dp = [ [ (MIN_PROB, 0) ] * L for _ in range(self.DM()) ]
		id = self.deep_ids[0]
		for h in range(L):		# hidden state
			E_all = self.emission_probability(id, h)
			dp[0][h] = (E_all, h)
		return dp
	
	# hidden stateに対して、可能な前のhidden stateを集めておく
	def collect_possible_previous_hidden_states(self) -> list[list[int]]:
		L = self.num_states()
		prev_h_table: list[list[int]] = [ [] for _ in range(L) ]
		for h in range(L):		# hidden state
			# 後代のどちらに親から渡ってくるか
			# これは不変
			hw = h & 1
			hc = (h >> 1) & 1	# 親のどちらが渡ってくるか
			hp = h >> 2			# 親の後代に渡ってこない方
			# 複数が同時に乗り換えることはないとする
			for prev_h in range(hw, L, 2):
				prev_hc = (prev_h >> 1) & 1
				prev_hp = prev_h >> 2
				if prev_hp == hp or prev_hc == hc:
					prev_h_table[h].append(prev_h)
		
		return prev_h_table
	
	def update_dp(self, i: int, dp: list[DP]) -> None:
		L = self.num_states()
		id = self.deep_ids[i]
		for h in range(L):		# hidden state
			E_all = self.emission_probability(id, h)
			for prev_h in self.prev_h_table[h]:
				Tp = self.transition_probability(i, prev_h, h)
				prob = dp[i-1][prev_h][0] + (Tp + E_all)
				dp[i][h] = max(dp[i][h], (prob, prev_h))
	
	def update_genotypes_each_marker(self, h: int, id: int) -> None:
		record = self.records[id]
		# 後代のどちらに渡ったかでGenotypeが入れ替わる可能性がある
		is_swapped = self.should_impute_mat ^ (h & 1) == 0
		index = self.should_imputed_index()
		parent_gt = self.compute_parent_gt(id, h)
		record.geno[index] = parent_gt | 4
		if is_swapped:
			gt = record.geno[index]
			record.geno[index] = Genotype.inverse(gt)
	
	def update_genotypes(self, hs: list[int]) -> None:
		for i in range(self.DM()):
			id = self.deep_ids[i]
			self.update_genotypes_each_marker(hs[i], id)
	
	def impute(self) -> list[int]:
		# DP
		dp = self.initialize_dp()
		for i in range(1, self.DM()):
			self.update_dp(i, dp)
		
		hs = self.trace_back(dp)
		self.update_genotypes(hs)
		return hs
