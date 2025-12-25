import time
from collections import defaultdict
from typing import Dict, List, Tuple

import pysam

from .pair_state import PairState


def is_secondary_or_supp(r):
    return r.is_secondary or r.is_supplementary


def update_pair_state(state: PairState, r):
    """
    state fields:
      count: number of records seen for this qname (after excluding secondary/supp)
      both_mapped: True if we have evidence both mates mapped (approx via not r.is_unmapped and mate not unmapped)
      proper: True if any record says proper_pair
      min_mapq: min mapping_quality among mapped reads (unmapped treated as -1)
    """
    state.count += 1
    if r.is_proper_pair:
        state.proper = True

    if not r.is_unmapped:
        mq = r.mapping_quality
        if mq < state.min_mapq:
            state.min_mapq = mq
    else:
        if -1 < state.min_mapq:
            state.min_mapq = -1

    if (not r.is_unmapped) and (not r.mate_is_unmapped):
        state.both_mapped = True


def tier_of_pair(state: PairState, mapq_strict: int, mapq_relaxed: int):
    """
    Return tier label for a pair (lower number = stricter / preferred).
    Only pairs with count==2 are considered valid "complete pairs".

    Tier1: proper pair, both mapped, min_mapq >= mapq_strict
    Tier2: proper pair, both mapped, min_mapq >= mapq_relaxed
    Tier3: both mapped, min_mapq >= mapq_relaxed   (allow not-proper)
    Tier4: complete pair (count==2) regardless mapping (last resort)
    """
    if state.count != 2:
        return None

    min_mq = state.min_mapq
    both_mapped = state.both_mapped
    proper = state.proper

    if proper and both_mapped and min_mq >= mapq_strict:
        return 1
    if proper and both_mapped and min_mq >= mapq_relaxed:
        return 2
    if both_mapped and min_mq >= mapq_relaxed:
        return 3
    return 4


def collect_pair_states(bam, log_every: int, logger):
    pair_state: Dict[str, PairState] = defaultdict(PairState)
    n_records = 0
    n_skipped_sec_supp = 0

    for r in bam.fetch(until_eof=True):
        n_records += 1
        if is_secondary_or_supp(r):
            n_skipped_sec_supp += 1
            continue
        update_pair_state(pair_state[r.query_name], r)

        if log_every > 0 and (n_records % log_every == 0):
            logger.info(
                f"  scanned {n_records:,} records ... unique qnames so far {len(pair_state):,} "
                f"(skipped sec/supp {n_skipped_sec_supp:,})"
            )

    return pair_state, n_records, n_skipped_sec_supp


def build_tier_lists(
    pair_state: Dict[str, PairState], mapq_strict: int, mapq_relaxed: int
) -> Tuple[Dict[int, List[str]], int]:
    tier_lists = {1: [], 2: [], 3: [], 4: []}
    incomplete = 0
    for q, st in pair_state.items():
        if st.count != 2:
            incomplete += 1
            continue
        if st.min_mapq == 10**9:
            st.min_mapq = -1
        tier = tier_of_pair(st, mapq_strict, mapq_relaxed)
        tier_lists[tier].append(q)

    return tier_lists, incomplete


def select_qnames(tier_lists, num_pairs: int, logger, rng, fill_mode: str):
    selected = []
    need = num_pairs

    if len(tier_lists[1]) >= need:
        logger.info("Enough Tier1 pairs. Sampling only Tier1.")
        selected = rng.sample(tier_lists[1], need)
        need = 0
    else:
        if fill_mode == "repeat_tier1":
            logger.warning(
                f"Tier1 pairs insufficient: have {len(tier_lists[1]):,}, need {need:,}. "
                "StrictRepeatFill enabled; will output all Tier1 pairs."
            )
            selected.extend(tier_lists[1])
            need -= len(tier_lists[1])
            return selected, need
        logger.warning(
            f"Tier1 pairs insufficient: have {len(tier_lists[1]):,}, need {need:,}. "
            "Will include all Tier1 and relax criteria."
        )
        selected.extend(tier_lists[1])
        need -= len(tier_lists[1])

        if need > 0:
            if len(tier_lists[2]) >= need:
                logger.warning("Relax step: using Tier2 to fill remaining pairs.")
                selected.extend(rng.sample(tier_lists[2], need))
                need = 0
            else:
                logger.warning(
                    f"Tier2 still insufficient: have {len(tier_lists[2]):,}, need {need:,}. "
                    "Will include all Tier2 and relax further."
                )
                selected.extend(tier_lists[2])
                need -= len(tier_lists[2])

        if need > 0:
            if len(tier_lists[3]) >= need:
                logger.warning("Relax step: using Tier3 (allow not-proper-pair) to fill remaining pairs.")
                selected.extend(rng.sample(tier_lists[3], need))
                need = 0
            else:
                logger.warning(
                    f"Tier3 still insufficient: have {len(tier_lists[3]):,}, need {need:,}. "
                    "Will include all Tier3 and relax to last resort."
                )
                selected.extend(tier_lists[3])
                need -= len(tier_lists[3])

        if need > 0:
            if len(tier_lists[4]) >= need:
                logger.warning("Last resort: using Tier4 (any complete pairs) to fill remaining pairs.")
                selected.extend(rng.sample(tier_lists[4], need))
                need = 0
            else:
                logger.warning(
                    f"Even Tier4 cannot fill target: have {len(tier_lists[4]):,}, need {need:,}. "
                    "Will output ALL available complete pairs (target not reached)."
                )
                selected.extend(tier_lists[4])
                need -= len(tier_lists[4])

    return selected, need


def write_selected_reads(
    input_path: str,
    output_path: str,
    selected_set,
    log_every: int,
    logger,
    threads: int,
):
    bam = pysam.AlignmentFile(input_path, "rb", threads=threads)
    out = pysam.AlignmentFile(output_path, "wb", template=bam, threads=threads)

    written_records = 0
    written_qnames = set()
    n_records = 0

    for r in bam.fetch(until_eof=True):
        n_records += 1
        if r.query_name in selected_set:
            if is_secondary_or_supp(r):
                continue
            out.write(r)
            written_records += 1
            written_qnames.add(r.query_name)

        if log_every > 0 and (n_records % log_every == 0):
            logger.info(
                f"  pass2 scanned {n_records:,} records ... written {written_records:,} records "
                f"({len(written_qnames):,} qnames)"
            )

    bam.close()
    out.close()

    return written_qnames, written_records, n_records


def run_sampling(args, logger, rng):
    t0 = time.time()
    logger.info(f"Input BAM: {args.input}")
    logger.info(f"Output BAM: {args.output}")
    logger.info(f"Target pairs: {args.num_pairs:,}")
    logger.info(f"Seed: {args.seed}")
    logger.info(f"MAPQ strict: {args.mapq_strict}, MAPQ relaxed: {args.mapq_relaxed}")
    logger.info("Pass1: scanning BAM to collect candidate pair IDs (qname) by tiers ...")

    bam = pysam.AlignmentFile(args.input, "rb", threads=args.threads)
    pair_state, n_records, n_skipped_sec_supp = collect_pair_states(bam, args.log_every, logger)
    bam.close()

    logger.info(
        f"Pass1 done. scanned records={n_records:,}, qnames={len(pair_state):,}, "
        f"skipped sec/supp={n_skipped_sec_supp:,}"
    )

    tier_lists, incomplete = build_tier_lists(pair_state, args.mapq_strict, args.mapq_relaxed)

    for k in (1, 2, 3, 4):
        logger.info(f"Tier{k} candidate pairs: {len(tier_lists[k]):,}")
    if incomplete:
        logger.warning(f"Incomplete qnames (count!=2) excluded: {incomplete:,}")

    selected, need = select_qnames(tier_lists, args.num_pairs, logger, rng, args.fill_mode)
    selected_set = set(selected)
    logger.info(f"Selected pairs total: {len(selected_set):,} (target was {args.num_pairs:,})")
    if need > 0:
        logger.warning(f"FINAL WARNING: target not met. Still short by {need:,} pairs.")

    logger.info("Pass2: writing selected reads to output BAM ...")
    written_qnames, written_records, _ = write_selected_reads(
        args.input, args.output, selected_set, args.log_every, logger, args.threads
    )

    dt = time.time() - t0
    logger.info(
        f"Done. Written qnames={len(written_qnames):,}, records={written_records:,}, elapsed={dt:.1f}s"
    )

    if len(written_qnames) != len(selected_set):
        logger.warning(
            f"Output qnames ({len(written_qnames):,}) != selected qnames ({len(selected_set):,}). "
            "This can happen if some mates were filtered out (sec/supp) or missing."
        )
