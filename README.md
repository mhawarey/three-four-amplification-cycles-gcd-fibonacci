# Lucas Multipliers and Cycles with Three or Four Amplifications in GCD-Augmented Fibonacci Recurrences: Reproduction Code

This repository reproduces every computation in

> Hawarey, M. (2026). Lucas Multipliers and Cycles with Three or Four Amplifications in GCD-Augmented Fibonacci Recurrences. *AIR Journal of Mathematics and Computational Sciences*. This paragraph will be updated with complete citation info once the paper is published.

## The objects

- **The recurrence.** C(n) = C(n−1) + C(n−2) + gcd(C(n−1), C(n−2)).
- **The cofactor map.** Its gcd dynamics is the map R(α, β) = (β/g, (α+β+1)/g) on coprime pairs, where g = gcd(β, α+1).
- **Amplifications.** A step with g > 1 is an amplification.
- **The cycle multiplier.** For a cycle of period q, G is the product of the step multipliers over one period.

The script finds every cycle of R that has exactly three amplifications (k = 3, q ≤ 300) or exactly four (k = 4, q ≤ 168) and cycle multiplier equal to the Lucas number L_q. All arithmetic is exact.

## Usage

```
pip install cypari2
python reproduce.py --quick                   # about 1 minute: reduced census ranges
python reproduce.py                           # full run: about 5.4 CPU hours (82 min on 4 cores)
python reproduce.py existence states known    # selected parts; --procs=N sets the number of processes
```

Python 3.10 or later is required. The script uses PARI/GP (through cypari2) to factor L_q and to prove each prime factor prime. Every check prints `[OK]` or `[FAIL]`, and the run ends with `ALL CHECKS PASSED` (exit code 0) or a list of the failed checks.

## Parts and the paper's labels

| Part | Reproduces |
|---|---|
| `unit` | Corollary 4: the determinant G − φ^q is a unit only for q even and G = L_q |
| `obstruction` | Theorem 6: L_q is even iff 3 divides q; the only small case, (2, 2, 2; 2, 3, 3) and its rotations, carries no cycle |
| `existence` | Theorems 7–8, formula (4), Table A1: the 16 cycles of period 28 (k = 3) and the 9 of period 82 (k = 4), each confirmed by iterating R; for k = 2, formula (4) gives the 79-digit state of period 188 |
| `census` | Theorem 9, Table 1, Figure 1: 98 + 53 periods; 501,169,419 + 513,921,393 patterns; 1,761 + 4,711 cycles; every prime factor proved prime |
| `states` | Theorem 6 (check) and Proposition 10: all 1,093,512 states are pairs of odd numbers, and both entries are at least F_{2q+1} − 1 |
| `observation` | Conjecture 1 (Section 6), checked on the census: every cycle has a multiplier with a prime factor that is not a primitive prime divisor of F_{2q} |
| `known` | Section 4: the cycles with 6 and 19 amplifications (periods 22 and 65) have the odd cycle multipliers 40,095 and 38,406,643,198,875 |

## Outputs

The full run writes three files:

- `cycles_k3.txt` and `cycles_k4.txt`: one line per cycle, giving k, q, (q_1, …, q_k), (g_1, …, g_k) and the state σ(p) from formula (4). Each cycle appears once, as the lexicographically least rotation of its pattern.
- `figure1_data.csv`: the number of patterns and of cycles for each period (Figure 1).

## Citation

See `CITATION.cff`. License: MIT (see `LICENSE`).
