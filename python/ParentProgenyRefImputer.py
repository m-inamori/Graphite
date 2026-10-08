from __future__ import annotations

# coding: utf-8
# ParentProgenyRefImputer.py
# 親がphasedのときに後代をimputeする

from itertools import product
from math import log
from typing import List, Tuple

from VCFFamily import VCFFamilyRecord
from VCFHMMRef import VCFHMMRef
from Map import Map
from Genotype import Genotype


#################### ParentProgenyRefImputer ####################

MIN_PROB = -1e300

class ParentProgenyRefImputer(VCFHMMRef[VCFFamilyRecord]):
	DP = List[Tuple[float, int]]	# (log of probability, prev h)
	
	def __init__(self, records: list[VCFFamilyRecord],
							ref_haps: list[list[int]],
							should_impute_mat: bool, map_: Map,
							deep_ids: list[int], w: float):
		VCFHMMRef.__init__(self, records, map_)
		self.should_impute_mat = should_impute_mat
		self.records: list[VCFFamilyRecord] = records
		self.ref_haps = ref_haps
		self.deep_ids: list[int] = deep_ids
		self.prev_h_table = self.collect_possible_previous_hidden_states()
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
	def NH(self) -> int:
		return len(self.ref_haps)
	
	def DM(self) -> int:
		return len(self.deep_ids)
	
	def should_imputed_index(self) -> int:
		return int(not self.should_impute_mat)
	
	def num_progenies(self) -> int:
		return len(self.records[0].geno) - 2
	
	# ハプロタイプを決めたときのGenotype
	def gt_by_haplotypes(self, hc1: int, hc2: int,
								mat_gt: int, pat_gt: int) -> int:
		return ((mat_gt >> hc1) & 1) | (((pat_gt >> hc2) & 1) << 1)
	
	# i: record index, j: progeny index
	def emission_probability(self, i: int, h: int, op: int, ocs: list[int],
												phased_parent_gt: int) -> float:
		N = self.num_progenies()
		hp = h >> (N*2)
		hp2, hp1 = divmod(hp, self.NH())
		non_phased_parent_gt = (self.ref_haps[hp1][i] |
								(self.ref_haps[hp2][i] << 1))
		mat_gt = (non_phased_parent_gt if self.should_impute_mat
										else phased_parent_gt)
		pat_gt = (phased_parent_gt if self.should_impute_mat
										else non_phased_parent_gt)
		Ep = self.E[non_phased_parent_gt][op]	# parent emission
		# 後代の排出確率を計算
		Ec = 0.0
		for j in range(N):
			hc2, hc1 = divmod((h >> (j * 2)) & 3, 2)
			gtc = self.gt_by_haplotypes(hc1, hc2, mat_gt, pat_gt)
			Ec += self.E[gtc][ocs[j]]
		return Ep + Ec
	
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
	
	def initialize_dp(self) -> list[DP]:
		L = self.NH()**2 << (2*self.num_progenies())
		dp = [ [ (MIN_PROB, 0) ] * L for _ in range(self.DM()) ]
		phased_col = 1 if self.should_impute_mat else 0
		non_phased_col = 0 if self.should_impute_mat else 1
		id = self.deep_ids[0]
		record = self.records[id]
		phased_parent_gt = record.geno[phased_col] & 3
		op = record.unphased(non_phased_col)	# observed parent
		# observed progs
		ocs = [ record.unphased(k) for k in range(2, len(record.geno)) ]
		for h in range(L):		# hidden state
			E_all = self.emission_probability(id, h, op, ocs, phased_parent_gt)
			dp[0][h] = (E_all, h)
		return dp
	
	# hidden stateに対して、可能な前のhidden stateを集めておく
	def collect_possible_previous_hidden_states(self) -> list[list[int]]:
		N = self.num_progenies()
		L = self.NH()**2 << (2*N)
		Lc = 1 << (2*N)				# 子のハプロタイプの状態数
		prev_h_table: list[list[int]] = [ [] for _ in range(L) ]
		for h in range(L):		# hidden state
			hc = h & (Lc - 1)
			hp = h >> (N*2)
			hp2, hp1 = divmod(hp, self.NH())
			# 両側乗り越えることはないとする
			# non-phasedの親のあり得る前の状態
			prev_hps = []
			for h1 in range(self.NH()):
				prev_h1 = h1 + hp2 * self.NH()
				prev_hps.append(prev_h1)
			for h2 in range(self.NH()):
				if h2 == hp2:	# for duplication
					continue
				prev_h1 = hp1 + h2 * self.NH()
				prev_hps.append(prev_h1)
			
			# 後代のあり得る前の状態
			prev_hcs = []
			for hc1 in range(1 << (N*2)):
				t = hc ^ hc1		# 乗り換えたかをビットで表す
				# 乗り換えは合わせて1回まで許容できる
				if sum(1 for k in range(N*2) if ((t >> k) & 1) == 1) <= 1:
					prev_hcs.append(hc1)
			
			for prev_hp, prev_hc in product(prev_hps, prev_hcs):
				if prev_hp == hp or prev_hc == hc:
					prev_h = (prev_hp << (N*2)) | prev_hc
					prev_h_table[h].append(prev_h)
		
		return prev_h_table
	
	def compute_non_phased_parent_gt(self, h: int, i: int) -> int:
		N = self.num_progenies()
		hp = h >> (N*2)
		hp2, hp1 = divmod(hp, self.NH())
		return self.ref_haps[hp1][i] | (self.ref_haps[hp2][i] << 1)
	
	def update_dp(self, i: int, dp: list[DP]) -> None:
		N = self.num_progenies()
		L = self.NH()**2 << (2*N)
		Lc = 1 << (2*N)				# 子のハプロタイプの状態数
		id = self.deep_ids[i]
		record = self.records[id]
		phased_col = 1 if self.should_impute_mat else 0
		non_phased_col = 0 if self.should_impute_mat else 1
		cc = self.DCc[i-1]	# 遷移確率
		cp = self.DCp[i-1]	# 親の遷移確率
		phased_parent_gt = record.geno[phased_col] & 3
		op = record.unphased(non_phased_col)	# observed parent
		# observed progs
		ocs = [ record.unphased(k) for k in range(2, len(record.geno)) ]
		
		for h in range(L):		# hidden state
			E_all = self.emission_probability(id, h, op, ocs, phased_parent_gt)
			
			hc = h & (Lc - 1)
			hp2, hp1 = divmod(h >> (N*2), self.NH())
			
			for prev_h in self.prev_h_table[h]:
				t1 = prev_h ^ hc	# 乗り換えしていないかしたかをbitで
				# 遷移確率 0なら(1-c)、1ならcを掛ける
				Tc = 0.0
				for j in range(N*2):
					Tc += log(cc if ((t1 >> j) & 1) == 1 else 1.0 - cc)
				# 親側の遷移
				prev_hp2, prev_hp1 = divmod(prev_h >> (N * 2), self.NH())
				Tp = (log(cp if prev_hp1 != hp1 else 1.0 - cp) +
					  log(cp if prev_hp2 != hp2 else 1.0 - cp))
				
				prob = dp[i-1][prev_h][0] + (Tc + Tp + E_all)
				dp[i][h] = max(dp[i][h], (prob, prev_h))
	
	def update_genotypes_each_marker(self, h: int, id: int) -> None:
		index = self.should_imputed_index()
		record = self.records[id]
		record.geno[index] = self.compute_non_phased_parent_gt(h, id) | 4
		
		mat_gt = record.geno[0] & 3
		pat_gt = record.geno[1] & 3
		
		for j in range(self.num_progenies()):	# 個々の後代
			hc2, hc1 = divmod((h >> (j * 2)) & 3, 2)
			gtc_int = self.gt_by_haplotypes(hc1, hc2, mat_gt, pat_gt)
			record.geno[j+2] = gtc_int | 4
	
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
