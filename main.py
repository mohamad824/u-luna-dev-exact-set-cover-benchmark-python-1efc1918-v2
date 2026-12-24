import sys
import os
import math


def solve(U, masks):
    full_mask = (1 << U) - 1

    union = 0
    for m in masks:
        union |= m
    if union != full_mask:
        return -1

    # dedupe + drop empty subsets
    uniq = {}
    for m in masks:
        if m:
            uniq[m] = None
    masks = list(uniq.keys())
    masks.sort(key=lambda m: m.bit_count(), reverse=True)

    # dominance reduction: drop any mask that is a subset of an already-kept mask
    kept = []
    for m in masks:
        skip = False
        for k in kept:
            if (m | k) == k:
                skip = True
                break
        if not skip:
            kept.append(m)
    masks = kept

    max_set_size = max(m.bit_count() for m in masks)

    # greedy upper bound UB
    uncovered = full_mask
    ub = 0
    while uncovered:
        best_m = 0
        best_pop = 0
        for m in masks:
            pc = (m & uncovered).bit_count()
            if pc > best_pop:
                best_pop = pc
                best_m = m
        uncovered &= ~best_m
        ub += 1

    # fractional-packing dual weights -> lower bound LB
    y = [1.0 / max_set_size] * U
    for _ in range(30):
        y = [v * 1.08 for v in y]
        for m in masks:
            s = 0.0
            mm = m
            while mm:
                low = mm & -mm
                s += y[low.bit_length() - 1]
                mm ^= low
            if s > 1.0:
                f = (1.0 / s) ** 0.5
                mm = m
                while mm:
                    low = mm & -mm
                    y[low.bit_length() - 1] *= f
                    mm ^= low
    max_set_sum = 0.0
    for m in masks:
        s = 0.0
        mm = m
        while mm:
            low = mm & -mm
            s += y[low.bit_length() - 1]
            mm ^= low
        if s > max_set_sum:
            max_set_sum = s
    if max_set_sum > 0.0:
        inv = 1.0 / max_set_sum
        y = [v * inv for v in y]
    lb = math.ceil(sum(y) - 1e-9)
    if lb >= ub:
        return ub

    # sets containing each element
    elem_sets = [[] for _ in range(U)]
    for m in masks:
        mm = m
        while mm:
            low = mm & -mm
            elem_sets[low.bit_length() - 1].append(m)
            mm ^= low

    # essential-set reduction (exact): an element covered by exactly one mask
    # forces that mask into every cover
    ess_masks = set()
    for e in range(U):
        if len(elem_sets[e]) == 1:
            ess_masks.add(elem_sets[e][0])
    base = len(ess_masks)
    essential_union = 0
    for m in ess_masks:
        essential_union |= m
    start_uncovered = full_mask & ~essential_union
    if start_uncovered == 0:
        return base

    # residual maximum coverage per additional set
    res_max_size = 0
    for m in masks:
        pc = (m & start_uncovered).bit_count()
        if pc > res_max_size:
            res_max_size = pc

    # greedy residual upper bound
    uncovered = start_uncovered
    rub = 0
    while uncovered:
        best_m = 0
        best_pop = 0
        for m in masks:
            pc = (m & uncovered).bit_count()
            if pc > best_pop:
                best_pop = pc
                best_m = m
        uncovered &= ~best_m
        rub += 1
    ub = base + rub

    # residual fractional-packing lower bound (zero weight on covered elements)
    yy = [v if (start_uncovered >> e) & 1 else 0.0 for e, v in enumerate(y)]
    max_set_sum = 0.0
    for m in masks:
        s = 0.0
        mm = m
        while mm:
            low = mm & -mm
            s += yy[low.bit_length() - 1]
            mm ^= low
        if s > max_set_sum:
            max_set_sum = s
    if max_set_sum > 0.0:
        inv = 1.0 / max_set_sum
        yy = [v * inv for v in yy]
    lb = base + math.ceil(sum(yy) - 1e-9)
    if lb >= ub:
        return ub

    # byte tables for fast weight-sum of a mask (40 bits -> 5 bytes)
    tab = [[0.0] * 256 for _ in range(5)]
    for t in range(5):
        row = tab[t]
        base_b = t * 8
        for b in range(1, 256):
            lowbit = b & -b
            epos = base_b + lowbit.bit_length() - 1
            row[b] = row[b ^ lowbit] + (yy[epos] if epos < U else 0.0)

    def weight_sum(mask_val):
        return (tab[0][mask_val & 255]
                + tab[1][(mask_val >> 8) & 255]
                + tab[2][(mask_val >> 16) & 255]
                + tab[3][(mask_val >> 24) & 255]
                + tab[4][(mask_val >> 32) & 255])

    # sets containing each element, presorted by descending weight-sum
    for e in range(U):
        elem_sets[e].sort(key=weight_sum, reverse=True)

    # branch on the rarest uncovered element (ties by dual weight)
    element_order = sorted([e for e in range(U) if (start_uncovered >> e) & 1],
                           key=lambda e: (len(elem_sets[e]), -yy[e]))

    seen = {}

    def dfs(uncovered, depth, limit):
        if uncovered == 0:
            return True
        rem = limit - depth
        if weight_sum(uncovered) > rem + 1e-9:
            return False
        pc = uncovered.bit_count()
        if pc > rem * res_max_size:
            return False
        d = seen.get(uncovered)
        if d is not None and d <= depth:
            return False
        seen[uncovered] = depth
        first = -1
        for e in element_order:
            if (uncovered >> e) & 1:
                first = e
                break
        for m in elem_sets[first]:
            if m & uncovered and dfs(uncovered & ~m, depth + 1, limit):
                return True
        return False

    # iterative deepening: exact optimum only, never return greedy/LB unverified
    result = ub
    limit = ub - 1
    while limit >= lb:
        seen.clear()
        if dfs(start_uncovered, base, limit):
            result = limit
            limit -= 1
        else:
            break
    return result


def main():
    data = sys.stdin.buffer.read()
    grader = False
    output_path = None
    if not data:
        indir = "/input"
        if os.path.isdir(indir):
            files = os.listdir(indir)
            if files:
                input_file = files[0]
                id_str = input_file[:-3]
                with open(os.path.join(indir, input_file), "rb") as f:
                    data = f.read()
                grader = True
                output_path = os.path.join("/output", id_str + ".out")
                os.makedirs("/output", exist_ok=True)
    if not data:
        return

    nums = list(map(int, data.split()))
    pos = 0
    T = nums[pos]
    pos += 1
    out_lines = []
    for _ in range(T):
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(M):
            k = nums[pos]
            pos += 1
            mask = 0
            for _ in range(k):
                mask |= 1 << nums[pos]
                pos += 1
            masks.append(mask)
        out_lines.append(str(solve(U, masks)))

    text = "\n".join(out_lines) + "\n"
    if grader:
        with open(output_path, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


main()
