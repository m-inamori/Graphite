from __future__ import annotations

# coding: utf-8
# SelfRefImputer.py
# 自殖で親と後代を一度にimputeする

from math import log
from typing import List, Tuple

from GenoRecord import GenoRecord
from VCFSelf import VCFSelfRecord
from VCFHMMRef import VCFHMMRef
from Map import Map
from Genotype import Genotype


#################### SelfRefImputer ####################

MIN_PROB = -1e300

class SelfRefImputer(VCFHMMRef[VCFSelfRecord]):
	DP = List[Tuple[float, int]]	# (log of probability, prev h)
	
	def __init__(self, records: list[VCFSelfRecord],
							ref_haps: list[list[int]],
							map_: Map, deep_ids: list[int], w: float):
		VCFHMMRef.__init__(self, records, map_)
		self.records: list[VCFSelfRecord] = records
		self.ref_haps = ref_haps
		self.deep_ids: list[int] = deep_ids
		self.prev_h_table = self.collect_possible_previous_hidden_states()
		# crossover values
		# 後代
		self.DCc = [ Map.Kosambi(self.dist(self.records[id1],
										   self.records[id2]))
						for id1, id2 in zip(self.deep_ids, self.deep_ids[1:]) ]
		K = 5		# 親の遷移確率の子に対する倍率
		# 親は直接の後代でないので、乗り換え確率を高くする
		self.DCp = [ Map.Kosambi(self.dist(self.records[id1],
										   self.records[id2]) * K)
						for id1, id2 in zip(self.deep_ids, self.deep_ids[1:]) ]
	
	def NH(self) -> int:
		return len(self.ref_haps)
	
	def DM(self) -> int:
		return len(self.deep_ids)
	
	def num_states(self) -> int:
		return self.NH()**2 << (self.num_progenies() * 2)
	
	def num_progenies(self) -> int:
		return len(self.records[0].geno) - 1
	
	def decode_state(self, h: int) -> tuple[int, int, int]:
		PH = self.num_progenies() * 2	
		hc = h & ((1 << PH) - 1)
		hp = h >> PH
		hp2, hp1 = divmod(hp, self.NH())
		return (hp1, hp2, hc)
	
	def compute_parent_phased_gt(self, h: int, i: int) -> int:
		hp1, hp2, hc = self.decode_state(h)
		return self.ref_haps[hp1][i] | (self.ref_haps[hp2][i] << 1)
	
	def compute_progeny_phased_gts(self, hc: int, parent_gt: int) -> list[int]:
		return [ ((parent_gt >> (hc >> (j*2))) & 1) |
				 ((parent_gt >> (hc >> (j*2+1))) & 1) << 1
							for j in range(self.num_progenies()) ]
	
	def progs_emission_probability(self, hc: int, ocs: list[int],
												parent_gt: int) -> float:
		phased_gts = self.compute_progeny_phased_gts(hc, parent_gt)
		Ec = 0.0
		for j in range(self.num_progenies()):
			Ec += self.E[phased_gts[j]][ocs[j]]
		return Ec
	
	def parent_genotype(self, hp1: int, hp2: int, i: int) -> int:
		return self.ref_haps[hp1][i] | (self.ref_haps[hp2][i] << 1)
	
	# i: record index
	def emission_probability(self, i: int, h: int,
									op: int, ocs: list[int]) -> float:
		hp1, hp2, hc = self.decode_state(h)
		gt_parent = self.parent_genotype(hp1, hp2, i)
		Ep = self.E[gt_parent][op]	# parent emission
		# progenies emission
		Ec = self.progs_emission_probability(hc, ocs, gt_parent)
		return Ep + Ec
	
	def initialize_dp(self) -> list[DP]:
		L = self.num_states()
		dp = [ [ (MIN_PROB, 0) ] * L for _ in range(self.DM()) ]
		id = self.deep_ids[0]
		record = self.records[id]
		op = record.unphased(0)		# observed parent
		# observed progenies
		ocs = [ record.unphased(j+1) for j in range(self.num_progenies()) ]
		for h in range(L):		# hidden state
			E_all = self.emission_probability(id, h, op, ocs)
			dp[0][h] = (E_all, h)
		return dp
	
	def is_only_one_or_zero_crossover(self, hp1: int, hp2: int, hc: int,
														prev_h: int) -> bool:
		prev_hp1, prev_hp2, prev_hc = self.decode_state(prev_h)
		if hp1 != prev_hp1 and hp2 != prev_hp2:
			return False
		elif hp1 == prev_hp1 and hp2 == prev_hp2:
			d = hc ^ prev_hc
			counter = 0
			while d > 0:
				if (d & 1) == 1:
					counter += 1
					if counter > 1:
						return False
				d >>= 1
			return True
		else:	# 片側が乗り換える
			return hc == prev_hc
	
	# hidden stateに対して、可能な前のhidden stateを集めておく
	def collect_possible_previous_hidden_states(self) -> list[list[int]]:
		L = self.num_states()
		prev_h_table: list[list[int]] = [ [] for _ in range(L) ]
		for h in range(L):		# hidden state
			hp1, hp2, hc = self.decode_state(h)
			# 複数乗り換えることはないとする
			for prev_h in range(L):
				if self.is_only_one_or_zero_crossover(hp1, hp2, hc, prev_h):
					prev_h_table[h].append(prev_h)
		
		return prev_h_table
	
	def parent_transition_probability(self, i: int, hp1: int, hp2: int,
										prev_hp1: int, prev_hp2: int) -> float:
		cp = self.DCp[i-1]	# 親の遷移確率
		return (log(cp if hp1 != prev_hp1 else 1.0 - cp) +
				log(cp if hp2 != prev_hp2 else 1.0 - cp))
	
	def progeny_transition_probability(self, i: int, hc: int,
													prev_hc: int) -> float:
		T = 0.0
		cc = self.DCc[i-1]	# 後代の遷移確率
		for j in range(self.num_progenies()*2):
			if ((hc >> j) & 1) != ((prev_hc >> j) & 1):
				T += log(cc)
			else:
				T += log(1.0 - cc)
		return T
	
	def transition_probability(self, i: int, h: int, prev_h: int) -> float:
		hp1, hp2, hc = self.decode_state(h)
		prev_hp1, prev_hp2, prev_hc = self.decode_state(prev_h)
		Tp = self.parent_transition_probability(i, hp1, hp2, prev_hp1, prev_hp2)
		Tc = self.progeny_transition_probability(i, hc, prev_hc)
		return Tp + Tc
	
	def update_dp(self, i: int, dp: list[DP]) -> None:
		L = self.num_states()
		id = self.deep_ids[i]
		record = self.records[id]
		op = record.unphased(0)		# observed parent
		# observed progs
		ocs = [ record.unphased(i+1) for i in range(self.num_progenies()) ]
		
		for h in range(L):		# hidden state
			E_all = self.emission_probability(id, h, op, ocs)
			
			for prev_h in self.prev_h_table[h]:
				T_all = self.transition_probability(i, h, prev_h)
				
				prob = dp[i-1][prev_h][0] + (T_all + E_all)
				dp[i][h] = max(dp[i][h], (prob, prev_h))
	
	def update_genotypes_each_marker(self, h: int, id: int) -> None:
		record = self.records[id]
		hp1, hp2, hc = self.decode_state(h)
		parent_gt = self.parent_genotype(hp1, hp2, id)
		record.geno[0] = parent_gt | 4
		prog_phased_gts = self.compute_progeny_phased_gts(hc, parent_gt)
		for j in range(self.num_progenies()):
			record.geno[j+1] = prog_phased_gts[j] | 4
	
	def update_genotypes(self, hs: list[int]) -> None:
		for i in range(self.DM()):
			id = self.deep_ids[i]
			self.update_genotypes_each_marker(hs[i], id)
	
	def impute(self) -> list[int]:
		# DP
		# 外側から、マーカー、ハプロタイプの状態
		dp = self.initialize_dp()
		for i in range(1, self.DM()):
			self.update_dp(i, dp)
		
		hs = self.trace_back(dp)
		self.update_genotypes(hs)
		return hs
