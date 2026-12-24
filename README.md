# Exact Set Cover Benchmark (Python)

[![make.fun](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/mohamad824/u-luna-dev-exact-set-cover-benchmark-python-1efc1918-v2/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/mohamad824/u-luna-dev-exact-set-cover-benchmark-python-1efc1918-v2/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Python 3 solver for the Exact Set Cover problem. Finds the minimum number of subsets needed to cover all elements {0..U-1}, or -1 if impossible. Exact optimum only, least CPU time.

## Input Format

- Line 1: integer T (number of test cases, 1 <= T <= 64)
- Each test case:
  - Line: U M (1 <= U <= 40, 1 <= M <= 64)
  - M lines: each starts with k followed by k element indices in [0, U-1]

## Output

- T lines, each containing the minimum number of subsets to cover all elements, or -1 if impossible

## How to Run

### Local verification
```bash
python3 main.py < sample_in.txt | diff -u - sample_out.txt
```

### Grader mode
The program is run as `python3 -P -s main.py` with no argument. It reads the only file in `/input` (`<id>.in`) and writes answers to `/output/<id>.out` (creating `/output` if needed).

```bash
python3 -P -s main.py
```

## Algorithm

Exact branch and bound over int bitmasks:
- parse all ints via map(int, data.split()) and walk with an index pointer
- union check -> -1 if some element is uncovered
- dedupe, drop empty, sort by popcount desc, dominance reduction (drop masks subset of a kept mask)
- essential-set reduction: elements covered by exactly one mask force that mask
- greedy upper bound; fractional-packing dual lower bound (30 iterations, byte-table weight sums)
- DFS with memo on uncovered mask, branching on the rarest uncovered element, packing + popcount pruning
- iterative deepening from UB-1 down to LB; greedy/LB are never returned unverified
