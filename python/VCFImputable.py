from __future__ import annotations

# coding: utf-8
# VCFImputable.py

from abc import ABC, abstractmethod

from VCFGeno import VCFGenoBase


#################### VCFImputable ####################

class VCFImputable(ABC):
	def __init__(self) -> None:
		pass
	
	@abstractmethod
	def impute(self) -> None:
		pass

class VCFPair:
	def __init__(self, a: VCFImputable, b: VCFGenoBase):
		self.imp = a
		self.base = b
