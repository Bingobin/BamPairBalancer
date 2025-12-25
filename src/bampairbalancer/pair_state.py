from dataclasses import dataclass


@dataclass
class PairState:
    count: int = 0
    both_mapped: bool = False
    proper: bool = False
    min_mapq: int = 10**9
