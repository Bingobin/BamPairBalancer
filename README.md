# BamPairBalancer

Randomly subsample N paired-end read pairs from a coordinate-sorted BAM. If strict criteria are insufficient, the tool relaxes criteria with warnings and keeps sampling.

## Layout

- `src/bampairbalancer/` - library code
- `bam_pair_balancer.py` - compatibility entrypoint

## Quick start

```bash
python bam_pair_balancer.py -i input.bam -o output.bam -n 100000
```

Or run the module directly:

```bash
python -m bampairbalancer -i input.bam -o output.bam -n 100000
```

Fill modes:

- `--fill_mode relax` (default): QualityRelaxFill
- `--fill_mode repeat_tier1`: StrictRepeatFill

Example (Tier1-only):

```bash
python -m bampairbalancer -i input.bam -o output.bam -n 100000 --fill_mode repeat_tier1
```

## Parameters

- `-i, --input`: Input BAM (coordinate-sorted; rmdup recommended)
- `-o, --output`: Output BAM (unsorted; you can sort afterwards)
- `-n, --num_pairs`: Target number of read pairs to keep
- `--seed`: Random seed (default: 2025)
- `--mapq_strict`: Strict MAPQ threshold for Tier1 (default: 30)
- `--mapq_relaxed`: Relaxed MAPQ threshold for Tier2/Tier3 (default: 0)
- `--log_every`: Log progress every N records (default: 2,000,000)
- `-p, --threads`: htslib threads for BAM I/O (default: 1)
- `--fill_mode`: Fill strategy when Tier1 is insufficient (`relax` or `repeat_tier1`)
- `--tier1_only`: Deprecated; use `--fill_mode repeat_tier1`
- `-v, --verbose`: Increase log verbosity (`-v`, `-vv`)

## Notes

- Input BAM should be coordinate-sorted; rmdup is recommended.
- Output BAM is unsorted; you can sort afterwards.
