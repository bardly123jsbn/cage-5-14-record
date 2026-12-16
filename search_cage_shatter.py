import json, math, os, sys, time
import numpy as np
from numba import njit, prange
from cage_psl_hunter import make_inv_table, get_nonsquare, rng_next, pack_norm, mul_pack
from cage_greedy_psl import sample_involution, sample_pair, verify_exact_girth_python
from cage_high_girth import check_girth_depth

@njit(parallel=True)
def shatter_cage(p, inv, target_k, expand_limit, odd_coset_only, nonsq, restarts_per_thread, last_tries, n_threads, seed_base):
    found_flag = np.zeros(n_threads, dtype=np.int64)
    found_gens = np.zeros((n_threads, target_k, 4), dtype=np.int64)

    q_cap = 30000
    ht_size = 65536

    for tid in prange(n_threads):
        s = np.uint64(seed_base + tid * 0x9E3779B97F4A7C15 + 101)
        ht_keys = np.zeros(ht_size, dtype=np.int64)
        ht_gen = np.zeros(ht_size, dtype=np.int64)
        q_a = np.empty(q_cap, dtype=np.int64)
        q_b = np.empty(q_cap, dtype=np.int64)
        q_c = np.empty(q_cap, dtype=np.int64)
        q_d = np.empty(q_cap, dtype=np.int64)
        q_pgen = np.empty(q_cap, dtype=np.int64)
        q_dep = np.empty(q_cap, dtype=np.int8)

        gens = np.zeros((target_k, 4), dtype=np.int64)
        gen_keys = np.zeros(target_k, dtype=np.int64)
        inv_idx = np.zeros(target_k, dtype=np.int64)
        gen_id = np.int64(1)
        target_det = nonsq if odd_coset_only else 1

        # Mix all possible (n_pairs, n_invs) partitions across the 16 threads!
        max_pairs = target_k // 2
        n_pairs = tid % (max_pairs + 1)
        n_invs = target_k - 2 * n_pairs

        for restart in range(restarts_per_thread):
            if np.sum(found_flag) > 0:
                break
            cur_k = 0
            pairs_left = n_pairs
            invs_left = n_invs
            ok_all = True
            while cur_k < target_k:
                # Add pairs first, then involutions (so final step is a single involution when n_invs > 0!)
                if pairs_left > 0:
                    add_inv = False
                    step_size = 2
                else:
                    add_inv = True
                    step_size = 1
                is_last = (cur_k + step_size == target_k)
                tries = last_tries if is_last else 250
                added = False
                for _ in range(tries):
                    if np.sum(found_flag) > 0:
                        break
                    if add_inv:
                        key, na, nb, nc, nd, s = sample_involution(p, inv, target_det, s)
                        dup = False
                        for j in range(cur_k):
                            if gen_keys[j] == key:
                                dup = True; break
                        if dup: continue
                        gens[cur_k, 0] = na; gens[cur_k, 1] = nb; gens[cur_k, 2] = nc; gens[cur_k, 3] = nd
                        gen_keys[cur_k] = key
                        inv_idx[cur_k] = cur_k
                        new_k = cur_k + 1
                    else:
                        key, na, nb, nc, nd, ikey, ia, ib, ic, id_, s = sample_pair(p, inv, target_det, s)
                        dup = False
                        for j in range(cur_k):
                            if gen_keys[j] == key or gen_keys[j] == ikey:
                                dup = True; break
                        if dup: continue
                        gens[cur_k, 0] = na; gens[cur_k, 1] = nb; gens[cur_k, 2] = nc; gens[cur_k, 3] = nd
                        gen_keys[cur_k] = key
                        inv_idx[cur_k] = cur_k + 1
                        gens[cur_k + 1, 0] = ia; gens[cur_k + 1, 1] = ib; gens[cur_k + 1, 2] = ic; gens[cur_k + 1, 3] = id_
                        gen_keys[cur_k + 1] = ikey
                        inv_idx[cur_k + 1] = cur_k
                        new_k = cur_k + 2

                    gen_id += 1
                    if check_girth_depth(gens, inv_idx, new_k, p, inv, expand_limit, ht_keys, ht_gen, gen_id, q_a, q_b, q_c, q_d, q_pgen, q_dep):
                        cur_k = new_k
                        if add_inv: invs_left -= 1
                        else: pairs_left -= 1
                        added = True
                        break
                if not added:
                    ok_all = False
                    break
            if ok_all and cur_k == target_k:
                found_flag[tid] = 1
                for j in range(target_k):
                    for t in range(4):
                        found_gens[tid, j, t] = gens[j, t]
                break

    return found_flag, found_gens

def main():
    out_dir = r'D:\lean-prover\search_workspace\cage_records'
    os.makedirs(out_dir, exist_ok=True)
    n_threads = 16

    targets = [
        # (k, want_girth, expand_limit, p, odd_only, ub, restarts_per_thread, last_tries)
        (4, 16, 7, 41, True,   79464, 1500, 1500),   # PGL(2,41) = 68,880 (-10,584!)
        (5, 14, 6, 61, True,  300696, 1200, 2000),   # PGL(2,61) = 226,920 (-73,776!)
        (4, 16, 7, 37, True,   51888, 1200, 1500),   # PGL(2,37) = 50,616 (beats 4,15 AND 4,16!)
        (5, 14, 6, 47, True,  113460, 1200, 2000),   # PGL(2,47) = 103,776 (beats 5,13 AND 5,14!)
        (5, 13, 6, 59, False, 113460, 1200, 2000),   # PSL(2,59) = 102,660 (-10,800!)
    ]

    # Warmup
    inv5 = make_inv_table(5)
    shatter_cage(5, inv5, 3, 3, True, 2, 2, 10, 2, 1)
    print("CAGE SHATTER ENGINE READY (16 threads)!", flush=True)

    for (k, g, r, p, odd_only, ub, restarts, lt) in targets:
        order = p * (p * p - 1) if odd_only else (p * (p * p - 1)) // 2
        grp = f"PGL(2,{p})\\PSL" if odd_only else f"PSL(2,{p})"
        inv = make_inv_table(p)
        ns = get_nonsquare(p)
        t0 = time.time()
        flags, fgens = shatter_cage(p, inv, k, r, odd_only, ns, restarts, lt, n_threads, int(time.time() * 1000) & 0x7FFFFFFF)
        dt = time.time() - t0
        hits = int(np.sum(flags))
        print(f"cage({k:2d},{g:2d}) on {grp:14s} (N={order:7d} vs ub={ub:7d}): hits={hits:2d} in {dt:5.2f}s", flush=True)
        if hits > 0:
            idx = int(np.where(flags > 0)[0][0])
            gens_list = [[int(fgens[idx, j, t]) for t in range(4)] for j in range(k)]
            exact_g, deg = verify_exact_girth_python(p, gens_list, odd_only)
            print(f"  >>> VERIFIED! deg={deg}, EXACT GIRTH={exact_g}, N={order} (prev ub={ub}, SAVED {ub - order} VERTICES!) <<<", flush=True)
            assert deg == k and exact_g >= g
            out_p = os.path.join(out_dir, f"NEW_CAGE_{k}_{exact_g}_N{order}_{'PGL' if odd_only else 'PSL'}{p}.json")
            with open(out_p, 'w', newline='\n') as f:
                json.dump({
                    "k": k, "exact_girth": exact_g, "group": grp, "p": p, "order": order,
                    "previous_ub": ub, "odd_coset_only": odd_only,
                    "generators": gens_list
                }, f, indent=2)
            print(f"  *** MASSIVE WORLD RECORD SAVED: {out_p} ***", flush=True)

if __name__ == '__main__':
    main()
