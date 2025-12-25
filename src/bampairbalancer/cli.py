import argparse
import random

from .logging_utils import setup_logger
from .sampler import run_sampling


def parse_args():
    p = argparse.ArgumentParser(
        description=(
            "Randomly subsample N paired-end read pairs from a coordinate-sorted BAM. "
            "If strict criteria are insufficient, relax criteria with warnings and keep sampling."
        )
    )
    p.add_argument("-i", "--input", required=True, help="Input BAM (coordinate-sorted; rmdup recommended)")
    p.add_argument("-o", "--output", required=True, help="Output BAM (unsorted; you can sort afterwards)")
    p.add_argument("-n", "--num_pairs", type=int, required=True, help="Target number of read PAIRS to keep")
    p.add_argument("--seed", type=int, default=2025, help="Random seed (default: 2025)")
    p.add_argument("--mapq_strict", type=int, default=30, help="Strict MAPQ threshold (default: 30)")
    p.add_argument("--mapq_relaxed", type=int, default=0, help="Relaxed MAPQ threshold (default: 0)")
    p.add_argument("--log_every", type=int, default=2_000_000, help="Log progress every N records (default: 2,000,000)")
    p.add_argument("-p", "--threads", type=int, default=1, help="htslib threads for BAM I/O (default: 1)")
    p.add_argument(
        "--fill_mode",
        choices=["relax", "repeat_tier1"],
        default="relax",
        help="Fill strategy when Tier1 is insufficient: relax (default) or repeat_tier1",
    )
    p.add_argument(
        "--tier1_only",
        action="store_true",
        help="Deprecated; use --fill_mode repeat_tier1",
    )
    p.add_argument("-v", "--verbose", action="count", default=0, help="Verbose logs (-v, -vv)")
    return p.parse_args()


def main():
    args = parse_args()
    logger = setup_logger(args.verbose)
    rng = random.Random(args.seed)
    if args.tier1_only:
        args.fill_mode = "repeat_tier1"
    run_sampling(args, logger, rng)


if __name__ == "__main__":
    main()
