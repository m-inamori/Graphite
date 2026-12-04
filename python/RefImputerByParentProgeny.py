from __future__ import annotations

# coding: utf-8
# RefImputerByParentProgeny.py
# 後代がimputedで片親がimputedもう片親がknownな家系の補完
# 残りの後代も補完する

from math import log
from typing import List, Tuple

from VCFFamily import VCFFamilyRecord
from VCFHMMRef import VCFHMMRef
from Map import Map
from Genotype import Genotype


#################### RefImputerByParentProgeny ####################

MIN_PROB = -1e300

class RefImputerByParentProgeny(VCFHMMRef[VCFFamilyRecord]):
	DP = List[Tuple[float, int]]	# (log of probability, prev h)
	
	def __init__(self, records: list[VCFFamilyRecord],
						ref_haps: list[list[int]], should_impute_mat: bool,
						map_: Map, deep_ids: list[int], w: float):
		VCFHMMRef.__init__(self, records, map_)
		self.should_impute_mat = should_impute_mat
		self.records: list[VCFFamilyRecord] = records
		self.ref_haps = ref_haps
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
	
	##### non-virtual methods #####
	def DM(self) -> int:
		return len(self.deep_ids)
	
	def NH(self) -> int:
		return len(self.ref_haps)
	
	def should_imputed_index(self) -> int:
		return int(not self.should_impute_mat)
	
	def num_should_impute_progenies(self) -> int:
		return len(self.records[0].geno) - 3
	
	def num_states(self) -> int:
		return len(self.ref_haps) << (self.num_should_impute_progenies()*2+3)
	
	def decode(self, h: int) -> tuple[int, int, int, int, list[int]]:
		# 他に後代があるとき、non-imputedな親が乗り換えていないとうまくいかない
		hw = h & 1				# imputedな後代のどちらが母親由来か
		hp1 = (h >> 1) & 1		# imputedな親から後代にどちらが渡っているか
		hp21 = (h >> 2) & 1		# non-imputedな親のどちらから後代に渡ったか
		np = self.num_should_impute_progenies()
		hc = [ (h >> i) & 1 for i in range(3, np*2+3) ]
		hp22 = h >> (np*2 + 3)	# non-imputedな親にどのリファレンスが使われたか
		return (hw, hp1, hp21, hp22, hc)
	
	# ハプロタイプを決めたときの親のGenotype
	def parent_gt_by_haplotypes(self, i: int, hw: int, hp1: int,
											hp2: int, prog_gt: int) -> int:
		if hp1 == 0:
			return ((prog_gt >> (1 - hw)) & 1) | (self.ref_haps[hp2][i] << 1)
		else:
			return (self.ref_haps[hp2][i] << 1) | ((prog_gt >> (1 - hw)) & 1)
	
	# ハプロタイプを決めたときの後代のGenotype
	def progeny_gt_by_haplotypes(self, j: int, hc: list[int],
										mat_gt: int, pat_gt: int) -> int:
		return ((mat_gt >> hc[j*2]) & 1) | ((pat_gt >> hc[j*2+1]) & 1)
	
	def compute_gts(self, i: int, h: int) -> list[int]:
		gts = [0] * (self.num_should_impute_progenies() + 1)
		hw, hp1, hp21, hp22, hc = self.decode(h)
		record = self.records[i]
		prog_gt = record.geno[2]	# imputed progeny
		parent_gt = self.parent_gt_by_haplotypes(i, hw, hp21, hp22, prog_gt)
		gts[0] = parent_gt
		mat_gt = parent_gt if self.should_impute_mat else record.geno[0]
		pat_gt = record.geno[1] if self.should_impute_mat else parent_gt
		for j in range(self.num_should_impute_progenies()):
			gts[j+1] = self.progeny_gt_by_haplotypes(j, hc, mat_gt, pat_gt)
		return gts
	
	# i: record index
	def emission_probability(self, i: int, h: int) -> float:
		record = self.records[i]
		phased_gts = self.compute_gts(i, h)
		hw, hp1, hp21, hp22, hc = self.decode(h)
		index = self.should_imputed_index()
		non_imputed_parent_gt = record.geno[index]
		imputed_parent_gt = record.geno[1-index]
		# imputedな親からimputedな後代へ渡っているアレルは一致しているか
		parent_a = (imputed_parent_gt >> hp1) & 1
		progeny_a = (record.geno[2] >> hw) & 1
		E = log(0.99) if parent_a == progeny_a else log(0.01)
		E += self.E[phased_gts[0]][non_imputed_parent_gt]
		for j in range(self.num_should_impute_progenies()):
			gt = record.geno[j+3]
			E += self.E[phased_gts[j+1]][gt]
		return E
	
	def transition_probability(self, i: int, prev_h: int, h: int) -> float:
		cc = self.DCc[i-1]	# 後代の遷移確率
		cp = self.DCp[i-1]	# 親の遷移確率
		_, prev_hp1, prev_hp21, prev_hp22, prev_hc = self.decode(prev_h)
		__, hp1, hp21, hp22, hc = self.decode(h)
		
		# 遷移確率 0なら(1-c)、1ならcを掛ける
		T = (log(cc if prev_hp1 != hp1 else 1.0 - cc) +
			 log(cc if prev_hp21 != hp21 else 1.0 - cc) +
			 log(cp if prev_hp22 != hp22 else 1.0 - cp))
		for j in range(len(hc)):
			T += log(cc if prev_hc[j] != hc[j] else 1.0 - cc)
		return T
	
	def initialize_dp(self) -> list[DP]:
		L = self.num_states()
		dp = [ [ (MIN_PROB, 0) ] * L for _ in range(self.DM()) ]
		id = self.deep_ids[0]
		record = self.records[id]
		for h in range(L):		# hidden state
			E_all = self.emission_probability(id, h)
			dp[0][h] = (E_all, h)
		return dp
	
	# hidden stateに対して、可能な前のhidden stateを集めておく
	def collect_possible_previous_hidden_states(self) -> list[list[int]]:
		L = self.num_states()
		prev_h_table: list[list[int]] = [ [] for _ in range(L) ]
		for h in range(L):		# hidden state
			hw, hp1, hp21, hp22, hc = self.decode(h)
			# 複数が同時に乗り換えることはないとする
			for prev_h in range(hw, L, 2):
				_, prev_hp1, prev_hp21, prev_hp22, prev_hc = self.decode(prev_h)
				counter = (int(prev_hp1 != hp1) +
						   int(prev_hp21 != hp21) +
						   int(prev_hp22 != hp22))
				for j in range(len(hc)):
					counter += int(prev_hc[j] != hc[j])
				if counter <= 1:
					prev_h_table[h].append(prev_h)
		
		return prev_h_table
	
	def update_dp(self, i: int, dp: list[DP]) -> None:
		id = self.deep_ids[i]
		record = self.records[id]
		L = self.num_states()
		for h in range(L):		# hidden state
			E_all = self.emission_probability(id, h)
			for prev_h in self.prev_h_table[h]:
				Tp = self.transition_probability(i, prev_h, h)
				prob = dp[i-1][prev_h][0] + (Tp + E_all)
				dp[i][h] = max(dp[i][h], (prob, prev_h))
	
	def update_genotypes_each_marker(self, h: int, id: int) -> None:
		index = self.should_imputed_index()
		record = self.records[id]
		gts = self.compute_gts(id, h)
		record.geno[index] = gts[0] | 4
		# imputedなprogenyはhwが1なら反転する
		record.geno[2] = Genotype.inverse(record.geno[2])
		for j in range(3, self.num_should_impute_progenies()+3):
			record.geno[j] = gts[j-2] | 4
	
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
