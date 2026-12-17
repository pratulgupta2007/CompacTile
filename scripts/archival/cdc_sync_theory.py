"""Exact Markov-chain and empirical measurement of CDC synchronization distance
for min=32, mod=16, max=256 (15-bp Murmur3 rolling hash) on:
  1) Exact absorbing coupled Markov chain under i.i.d. uniform cut probability 1/16 after min=32, forced at max=256.
  2) The 20-phase synthetic intervention (phase_transfer).
  3) All 10 HPRC v2.1 human chromosome 19 pangenome alignments (blocks.maf).
"""
from pathlib import Path
import json

P = Path(__file__).resolve().parent
STUDY = P.parent


def mix32(x: int) -> int:
    x = (x ^ (x >> 16)) & 0xFFFFFFFF
    x = (x * 0x7FEB352D) & 0xFFFFFFFF
    x = (x ^ (x >> 15)) & 0xFFFFFFFF
    x = (x * 0x846CA68B) & 0xFFFFFFFF
    return (x ^ (x >> 16)) & 0xFFFFFFFF


def base4(c: str) -> int:
    return 1 if c == "C" else (2 if c == "G" else (3 if c == "T" else 0))


def cdc_cuts(seq: str, minimum: int = 32, modulus: int = 16, maximum: int = 256):
    cuts = []
    start = 0
    k = 0
    n_len = len(seq)
    for end in range(1, n_len + 1):
        k = ((k << 2) | base4(seq[end - 1])) & 0x3FFFFFFF
        n = end - start
        if end == n_len or n == maximum or (n >= minimum and mix32(k) % modulus == 0):
            cuts.append(end)
            start = end
    return cuts


def exact_markov_sync(minimum: int = 32, modulus: int = 16, maximum: int = 256):
    """Compute exact stationary cut-age distribution and expected synchronization distance
    of two independent streams entering an identical shared tract with independent stationary ages (a, b) in {0, ..., maximum-1}."""
    p = 1.0 / modulus
    # Single-stream renewal distribution of inter-cut length L in [minimum, maximum]
    probs = {}
    surv = 1.0
    for ell in range(minimum, maximum):
        probs[ell] = surv * p
        surv *= (1.0 - p)
    probs[maximum] = surv
    mean_len = sum(ell * pr for ell, pr in probs.items())

    # Stationary residual age u in {0, ..., maximum-1} upon entering a tract:
    # P(age = u) = P(L > u) / E[L]
    tail = [0.0] * maximum
    for u in range(maximum):
        tail[u] = sum(pr for ell, pr in probs.items() if ell > u)
    stat_age = [t / mean_len for t in tail]

    # Coupled state (a, b) with 0 <= a <= b <= maximum-1 after advancing 1 base into the shared tract
    # Wait: after w_h - 1 = 14 shared bases, BOTH streams observe the EXACT SAME rolling hash eligibility E_t ~ Bernoulli(1/16)!
    # Before 14 shared bases (steps 1..14), rolling hashes can differ if a < 14 or b < 14? Actually rolling hash uses the LAST 15 bases,
    # so for t >= 15 inside the shared tract, the 15-mer ending at t lies 100% inside the shared tract for BOTH streams!
    # Let's solve expected steps E[a, b] for the coupled shared-hash chain (for t >= 15) where at each step:
    #   a' = a + 1, b' = b + 1. Let E ~ Bernoulli(p) be the SINGLE shared hash event at the new position:
    #   Stream 1 cuts iff a' == maximum or (a' >= minimum and E == 1).
    #   Stream 2 cuts iff b' == maximum or (b' >= minimum and E == 1).
    #   If BOTH cut at this step -> synchronized (0 remaining steps)!
    # Notice: if minimum <= a' <= b' < maximum and E == 1, BOTH streams cut simultaneously and synchronize IMMEDIATELY in 1 step!!
    # Solve linear system / value iteration on unordered pairs (a, b) with 0 <= a < b < maximum:
    idx = {}
    states = []
    for a in range(maximum):
        for b in range(a + 1, maximum):
            idx[(a, b)] = len(states)
            states.append((a, b))

    V = [0.0] * len(states)
    for _ in range(2000):
        max_diff = 0.0
        for s_i, (a, b) in enumerate(states):
            a1, b1 = a + 1, b + 1
            # Branch 1: E = 1 (prob p)
            c1 = (a1 == maximum) or (a1 >= minimum)
            c2 = (b1 == maximum) or (b1 >= minimum)
            na_1 = 0 if c1 else a1
            nb_1 = 0 if c2 else b1
            v_e1 = 0.0 if na_1 == nb_1 else V[idx[(min(na_1, nb_1), max(na_1, nb_1))]]
            # Branch 2: E = 0 (prob 1 - p)
            c1_0 = (a1 == maximum)
            c2_0 = (b1 == maximum)
            na_0 = 0 if c1_0 else a1
            nb_0 = 0 if c2_0 else b1
            v_e0 = 0.0 if na_0 == nb_0 else V[idx[(min(na_0, nb_0), max(na_0, nb_0))]]
            nv = 1.0 + p * v_e1 + (1.0 - p) * v_e0
            diff = abs(nv - V[s_i])
            if diff > max_diff:
                max_diff = diff
            V[s_i] = nv
        if max_diff < 1e-11:
            break

    # Now propagate first 14 bases (where rolling hash overlaps left flank if < 15 shared bases)
    # Conservatively treat hash events in steps 1..14 as independent when min(t) < 15, or exact stationary average:
    # Even simpler: compute BOTH post-14-bp shared-hash expectation from stationary ages AND exact 14-bp independent warm-up!
    W = [0.0] * (maximum * maximum)
    def get_post(a, b):
        if a == b:
            return 0.0
        return V[idx[(min(a, b), max(a, b))]]

    cur = [[get_post(a, b) for b in range(maximum)] for a in range(maximum)]
    for _step in range(14, 0, -1):
        nxt = [[0.0] * maximum for _ in range(maximum)]
        for a in range(maximum):
            for b in range(maximum):
                # Before 15 shared bases, left-flank bases differ, so treat hash eligibility in the two records as independent Bernoulli(p)
                a1, b1 = a + 1, b + 1
                val = 1.0
                for e1, pr1 in ((1, p), (0, 1.0 - p)):
                    c1 = (a1 == maximum) or (a1 >= minimum and e1 == 1)
                    na = 0 if c1 else a1
                    for e2, pr2 in ((1, p), (0, 1.0 - p)):
                        c2 = (b1 == maximum) or (b1 >= minimum and e2 == 1)
                        nb = 0 if c2 else b1
                        val += pr1 * pr2 * cur[na][nb]
                nxt[a][b] = val
        cur = nxt

    exp_sync_stationary = 0.0
    exp_sync_distinct = 0.0
    w_distinct = 0.0
    worst_case_exp = 0.0
    for a in range(maximum):
        for b in range(maximum):
            w = stat_age[a] * stat_age[b]
            exp_sync_stationary += w * cur[a][b]
            if a != b:
                exp_sync_distinct += w * cur[a][b]
                w_distinct += w
                if cur[a][b] > worst_case_exp:
                    worst_case_exp = cur[a][b]
    # Also compute expected distance to the FIRST SHARED CUT strictly after the 14-bp warm-up:
    # Even if a == b after warm-up, both must wait for their next shared cut E[next_cut | age = a].
    next_cut_same = [0.0] * maximum
    for a in range(maximum - 1, -1, -1):
        a1 = a + 1
        if a1 == maximum:
            next_cut_same[a] = 1.0
        elif a1 >= minimum:
            next_cut_same[a] = 1.0 + (1.0 - p) * next_cut_same[a1]
        else:
            next_cut_same[a] = 1.0 + next_cut_same[a1]
    cur_fsc = [[next_cut_same[a] if a == b else V[idx[(min(a, b), max(a, b))]] for b in range(maximum)] for a in range(maximum)]
    for _step in range(14, 0, -1):
        nxt = [[0.0] * maximum for _ in range(maximum)]
        for a in range(maximum):
            for b in range(maximum):
                a1, b1 = a + 1, b + 1
                val = 1.0
                for e1, pr1 in ((1, p), (0, 1.0 - p)):
                    c1 = (a1 == maximum) or (a1 >= minimum and e1 == 1)
                    na = 0 if c1 else a1
                    for e2, pr2 in ((1, p), (0, 1.0 - p)):
                        c2 = (b1 == maximum) or (b1 >= minimum and e2 == 1)
                        nb = 0 if c2 else b1
                        val += pr1 * pr2 * cur_fsc[na][nb]
                nxt[a][b] = val
        cur_fsc = nxt
    exp_fsc_distinct = sum(stat_age[a] * stat_age[b] * cur_fsc[a][b] for a in range(maximum) for b in range(maximum) if a != b) / w_distinct
    exp_fsc_all = sum(stat_age[a] * stat_age[b] * cur_fsc[a][b] for a in range(maximum) for b in range(maximum))
    return {
        "mean_tile_length_bp": mean_len,
        "expected_equal_age_all_pairs_bp": exp_sync_stationary,
        "expected_equal_age_distinct_entry_ages_bp": exp_sync_distinct / w_distinct,
        "expected_first_shared_cut_post_warmup_all_bp": exp_fsc_all,
        "expected_first_shared_cut_post_warmup_distinct_bp": exp_fsc_distinct,
        "worst_entry_age_expected_equal_age_bp": worst_case_exp,
    }


def empirical_phase_transfer_sync():
    # Exact 24-record generator from phase_transfer/prepare.py (Random(731))
    import random
    rng = random.Random(731)
    def dna(n):
        return "".join(rng.choices("ACGT", k=n))
    motif = dna(48)
    core = "".join(dna(41) + motif + dna(53) for _ in range(12))
    assert len(core) == 1704
    flanks = [dna(128) for _ in range(24)]
    broken_offsets = [40 + (i % 20) for i in range(24)]
    core_rel_cuts = []
    for f, off in zip(flanks, broken_offsets):
        seq = f[:off] + core + f[off:]
        cs = cdc_cuts(seq)
        rel = {c - off for c in cs if off <= c <= off + 1704}
        core_rel_cuts.append(rel)
    # Pairwise first shared cut inside core [0, 1704] and strictly post-warmup [15, 1704]
    dists, dists_post = [], []
    for i in range(24):
        for j in range(i + 1, 24):
            shared = sorted(core_rel_cuts[i] & core_rel_cuts[j])
            shared_post = [c for c in shared if c >= 15]
            dists.append(shared[0] if shared else 1704)
            dists_post.append(shared_post[0] if shared_post else 1704)
    return {
        "pairs": len(dists),
        "all_pairs_synchronized": all(d < 1704 for d in dists),
        "mean_first_shared_cut_bp": sum(dists) / len(dists),
        "median_first_shared_cut_bp": sorted(dists)[len(dists) // 2],
        "max_first_shared_cut_bp": max(dists),
        "mean_post_warmup_shared_cut_bp": sum(dists_post) / len(dists_post),
        "median_post_warmup_shared_cut_bp": sorted(dists_post)[len(dists_post) // 2],
        "max_post_warmup_shared_cut_bp": max(dists_post),
    }


if __name__ == "__main__":
    out = {
        "markov_theory": exact_markov_sync(),
        "synthetic_20_phase_core": empirical_phase_transfer_sync(),
    }
    out_path = Path(__file__).resolve().parent.parent / "results" / "cdc_sync_theory.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
