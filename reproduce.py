#!/usr/bin/env python3
"""reproduce.py: reproduces the computations of
  M. Hawarey, "Lucas Multipliers and Cycles with Three or Four Amplifications in GCD-Augmented Fibonacci
  Recurrences" (2026).

Recurrence C(n) = C(n-1) + C(n-2) + gcd(C(n-1), C(n-2)); cofactor map R(a, b) = (b/g, (a+b+1)/g), g = gcd(b, a+1).
A pair (a, b) has the golden coordinate Y = (2a - b + 1) + (b - a) phi in Z[phi]; Y = x + y phi belongs to the pair
(x + y - 1, x + 2y - 1); the content of x + y phi is gcd(x, y). A pattern p = (q_1..q_k; g_1..g_k) carries a cycle with
exactly k amplifications iff conditions (i)-(iv) of Lemma 3 hold; with G = L_q and q even, Y_0 is given by (3).

Parts (labels follow the paper; each part prints the numbers quoted there):
  unit         Corollary 4: G - phi^q is a unit iff q is even and G = L_q (scan q <= 20, G <= 10^4)
  obstruction  Theorem 6: L_q is even iff 3 | q; the cases q <= 2k for k = 3, 4 (only k = 3, q = 6 needs a check)
  existence    Theorems 7-8, formula (4), Table A1: all cycles of the least periods 28 (k = 3) and 82 (k = 4), their
               states by (4), each confirmed by iterating R; boundary k = 2: (4) gives the 79-digit state at q = 188
  census       Theorem 9, Table 1, Figure 1: all patterns with G = L_q, k = 3 (q <= 300) and k = 4 (q <= 168), every
               prime factor of L_q proved prime; writes cycles_k3.txt, cycles_k4.txt, figure1_data.csv;
               the same code with k = 2 finds the least period 188
  states       Theorem 6 (check), Proposition 10, Introduction: every state of every census cycle is a pair of odd
               numbers and has both entries >= F_{2q+1} - 1; state sizes in digits
  observation  Conjecture 1 (Section 6): in every census cycle some step multiplier has a prime factor that is not
               a primitive prime divisor of F_{2q}
  known        Section 4: the cycles with 6 and 19 amplifications (periods 22 and 65) have odd cycle multipliers

Usage:  python reproduce.py --quick           about 1 min: census k = 3 for q <= 130, k = 4 for q <= 106
        python reproduce.py                   full: about 5.4 CPU hours for 'census' (82 min on 4 cores)
        python reproduce.py census states     selected parts;  --procs=N sets the number of processes
'states' and 'observation' use the cycles found by 'census' in the same run, or else cycles_k3.txt and cycles_k4.txt.
Requirements: Python >= 3.10; cypari2 (pip install cypari2) for factoring and primality proofs. All arithmetic is
exact. License: MIT."""
import os, sys, time, multiprocessing as mp
from math import gcd, comb

F, L = [0, 1], [2, 1]
def _ext(n):
    while len(F) <= n + 3: F.append(F[-1] + F[-2]); L.append(L[-1] + L[-2])
def fib(n): _ext(n); return F[n]
def luc(n): _ext(n); return L[n]
def mul(x, y): a, b = x; c, d = y; return (a*c + b*d, a*d + b*c + b*d)        # phi^2 = phi + 1
def phipow(n): return (fib(n - 1), fib(n)) if n >= 1 else (1, 0)
def pair_of(Y): x, y = Y; return (x + y - 1, x + 2*y - 1)
def R(s): a, b = s; g = gcd(b, a + 1); return (b // g, (a + b + 1) // g), g
def V(m): return (fib(m + 1), fib(m + 2))
def fmt(n): return f"{n:,}"
def head(t): print(f"\n=== {t} ===", flush=True)
def check(name, cond):
    print(f"  [{'OK' if cond else 'FAIL'}] {name}", flush=True)
    if not cond: FAILS.append(name)
FAILS = []

def sigma(qs, gs):
    """Formula (4): the state after the last amplification of the pattern (q_1..q_k; g_1..g_k), with G = L_q."""
    q, k = sum(qs), len(qs); a, b = V(2 * q); P = 1
    for j in range(1, k):
        T = sum(qs[j:]); v = V(q + T); a += P * (gs[j - 1] - 1) * v[0]; b += P * (gs[j - 1] - 1) * v[1]; P *= gs[j - 1]
    v = V(q); return (a - P * v[0], b - P * v[1])

def orbit(s0, q):
    """Iterates R q times from s0; returns (closes after exactly q steps and not before, multipliers, states)."""
    s, gs, states = s0, [], []
    for i in range(q):
        states.append(s); s, g = R(s); gs.append(g)
        if s == s0 and i < q - 1: return False, gs, states
    return s == s0, gs, states

def compositions(n, k):
    if k == 1: yield (n,); return
    for a in range(1, n - k + 2):
        for rest in compositions(n - a, k - 1): yield (a,) + rest
def ordered_factorizations(n, k, divs):
    if k == 1:
        if n >= 2: yield (n,)
        return
    for d in divs:
        if d >= 2 and n % d == 0 and n // d >= 2 ** (k - 1):
            for rest in ordered_factorizations(n // d, k - 1, divs): yield (d,) + rest
def is_least_rotation(qs, gs):
    p = tuple(zip(qs, gs)); return all(p <= p[i:] + p[:i] for i in range(1, len(p)))

def lemma3(qs, gs):
    """Lemma 3 with G = L_q (q even): None if the pattern carries a cycle, else the failing condition.
    (i) and (ii) hold automatically for q >= 4 (Corollary 4); they are checked anyway."""
    q = sum(qs); S0 = S1 = 0; P = 1; tail = q
    for qj, gj in zip(qs, gs):                                  # S = sum_j P_{j-1} (phi^{q_j} - 1) phi^{T_j}
        tail -= qj; a, b = mul((fib(qj - 1) - 1, fib(qj)), phipow(tail)); S0 += P * a; S1 += P * b; P *= gj
    Y = mul(phipow(q), (S0, S1)); Y = (Y[0] + 1, Y[1])           # (3): Y_0 = 1 + phi^q S
    W = Y
    for j, (qj, gj) in enumerate(zip(qs, gs)):
        w = W
        for i in range(qj):
            if gcd(w[0] - 1, w[1]) != 1: return "iii"               # (iii): c(phi^i Y_{j-1} - 1) = 1
            w = (w[1], w[0] + w[1])
        c = gcd(w[0] - 1, w[1])
        if c % gj: return "i"                                       # (i): Y_j integral
        if c != gj: return "iii"                                    # c(Y_j - 1) > 1: (iii) at i = 0 of segment j + 1
        W = (1 + (w[0] - 1) // gj, w[1] // gj)
    if W != Y: return "closure"
    s0 = pair_of(Y)
    if min(s0) < 1: return "ii"
    ok, ms, _ = orbit(s0, q)                                        # independent confirmation by iterating R
    if not ok: return "iv"
    if sum(g > 1 for g in ms) != len(qs): return "count"
    return None

def _job(args):
    K, q, facts = args; t0 = time.process_time(); n = 0; found = []; why = {}
    comps = list(compositions(q, K))
    for gs in facts:
        for qs in comps:
            if not is_least_rotation(qs, gs): continue
            n += 1; r = lemma3(qs, gs)
            if r is None: found.append((qs, gs))
            else: why[r] = why.get(r, 0) + 1
    return K, q, n, found, why, time.process_time() - t0

def periods(K, Q):
    return [q for q in range(2 * K + 1, Q + 1) if q % 2 == 0 and q % 3]   # Corollary 4 and Theorem 6

def run_census(K, Q, procs, pari):
    head(f"Theorem 9, k = {K}: all patterns with G = L_q, q <= {Q}")
    qs_ = periods(K, Q); jobs = []; facinfo = {}; proved = True
    for q in qs_:
        f = pari.factor(luc(q)); ps = [(int(p), int(e)) for p, e in zip(f[0], f[1])]
        proved &= all(bool(pari.isprime(p)) for p, _ in ps)          # isprime: a primality proof (APRCL / ECPP)
        facinfo[q] = ps
        divs = [1]
        for p, e in ps: divs = [d * p ** i for d in divs for i in range(e + 1)]
        facts = list(ordered_factorizations(luc(q), K, sorted(divs)))
        step = max(1, (2 * 10**6 * K) // max(1, comb(q - 1, K - 1)))
        for i in range(0, len(facts), step): jobs.append((K, q, facts[i:i + step]))
    jobs.sort(key=lambda j: -len(j[2]) * comb(j[1] - 1, K - 1))
    per = {q: [] for q in qs_}; npat = {q: 0 for q in qs_}; why = {}; cpu = 0.0
    with mp.Pool(procs) as pool:
        for K_, q, n, found, w, t in pool.imap_unordered(_job, jobs):
            per[q] += found; npat[q] += n; cpu += t
            for r, c in w.items(): why[r] = why.get(r, 0) + c
    cyc = {q: sorted(v) for q, v in per.items() if v}
    tot = sum(len(v) for v in cyc.values())
    print(f"  periods searched (q even, 3 does not divide q, 2k < q <= {Q}): {len(qs_)}")
    print(f"  patterns (one rotation each): {fmt(sum(npat.values()))}")
    print(f"  cycles: {fmt(tot)} at {len(cyc)} periods; least period {min(cyc)} with {len(cyc[min(cyc)])} cycles")
    qmax = max(cyc, key=lambda q: len(cyc[q]))
    print(f"  largest yield: q = {qmax} with {fmt(len(cyc[qmax]))} cycles")
    print(f"  every prime factor of every L_q proved prime: {proved}")
    print(f"  failing patterns by condition of Lemma 3: {why}")
    print(f"  CPU time: {cpu:,.0f} s")
    print(f"  Table 1 (k = {K}): q, Omega(L_q), cycles")
    for q in sorted(cyc): print(f"    {q:4d}  {sum(e for _, e in facinfo[q]):2d}  {len(cyc[q])}")
    return dict(cyc=cyc, npat=npat, why=why, proved=proved, fac=facinfo, n_periods=len(qs_))

EXPECT = {3: dict(Q=300, periods=98, patterns=501169419, cycles=1761, nper=38, least=28, at_least=16, maxq=260, maxc=1036),
          4: dict(Q=168, periods=53, patterns=513921393, cycles=4711, nper=11, least=82, at_least=9, maxq=140, maxc=3557)}

def part_unit(a):
    head("Corollary 4: for G >= 4 with G > phi^q (R2), G - phi^q is a unit iff q is even and G = L_q (q <= 20, G <= 10^4)")
    bad = 0; units = []
    for q in range(1, 21):
        for G in range(4, 10**4 + 1):
            if not (G >= luc(q) if q % 2 == 0 else G >= luc(q) + 1): continue   # G > phi^q = L_q - psi^q
            N = G * G - luc(q) * G + (-1) ** q                  # norm of G - phi^q
            if abs(N) == 1:
                units.append((q, G))
                if not (q % 2 == 0 and G == luc(q)): bad += 1
    print(f"  unit determinants found: {len(units)}; all with q even and G = L_q: {bad == 0}")
    check("Corollary 4 on the scanned range", bad == 0 and sorted(units) == [(q, luc(q)) for q in range(4, 21, 2) if luc(q) <= 10**4])

def part_obstruction(a):
    head("Theorem 6: parity of L_q; the cases q <= 2k for k = 3, 4")
    check("L_q is even iff 3 | q (q <= 1000)", all((luc(q) % 2 == 0) == (q % 3 == 0) for q in range(1000)))
    print(f"  L_4 = {luc(4)}, L_6 = {luc(6)} = 2 * 3^2, L_8 = {luc(8)}")
    left = [(qs, gs) for gs in {(2, 3, 3), (3, 2, 3), (3, 3, 2)} for qs in [(2, 2, 2)]]
    check("pattern (2, 2, 2; {2, 3, 3}) carries no cycle (Lemma 3)", all(lemma3(qs, gs) is not None for qs, gs in left))

def part_existence(a):
    head("Theorems 7-8, formula (4), Table A1: the cycles of the least periods")
    import cypari2; pari = cypari2.Pari()
    for K, q in ((3, 28), (4, 82)):
        r = run_census_small(K, q, pari)
        print(f"  k = {K}, q = {q}: L_{q} = {r['fac']}; {len(r['cyc'])} cycles; multiplier sets {sorted({tuple(sorted(g)) for _, g in r['cyc']})}")
        for qs, gs in r["cyc"]:
            s = sigma(qs, gs); ok, ms, _ = orbit(s, q)
            amp = [i for i, g in enumerate(ms) if g > 1]; want = [sum(qs[:j + 1]) - 1 for j in range(K)]
            check(f"{qs} {gs}: digits {len(str(s[0]))}; iterating R from (4) closes after {q} steps, amplifies at {want}",
                  ok and amp == want and [ms[i] for i in amp] == list(gs))
        qs, gs = r["cyc"][0]; s = sigma(qs, gs)
        print(f"  first pattern {qs} {gs}: sigma(p) = ({s[0]}, {s[1]})")
    # boundary k = 2: (4) is the state sigma* of the two-amplification paper (least period 188 with G = L_q)
    head("Boundary k = 2: formula (4) at q = 188")
    r = run_census_small(2, 188, pari); (q1, q2), (g1, g2) = r["cyc"][0]
    h = min(g1, g2); qs, gs = ((q1, q2), (g1, g2)) if g1 == h else ((q2, q1), (g2, g1))   # pattern (q - s, s; h, L_q/h)
    s = sigma(qs, gs); ok, _, _ = orbit(s, 188)
    print(f"  k = 2, q = 188: {len(r['cyc'])} cycle; pattern (q - s, s; h, L_q/h) with s = {qs[1]}, h = {h}")
    print(f"  sigma(p) = sigma*(188, {qs[1]}, {h}) = ({s[0]}, {s[1]})")
    check("formula (4) with k = 2 gives the 79-digit state of period 188", ok and len(str(s[0])) == 79 == len(str(s[1])))

def run_census_small(K, q, pari):
    f = pari.factor(luc(q)); ps = [(int(p), int(e)) for p, e in zip(f[0], f[1])]
    divs = [1]
    for p, e in ps: divs = [d * p ** i for d in divs for i in range(e + 1)]
    cyc = []
    for gs in ordered_factorizations(luc(q), K, sorted(divs)):
        for qs in compositions(q, K):
            if is_least_rotation(qs, gs) and lemma3(qs, gs) is None: cyc.append((qs, gs))
    return dict(cyc=sorted(cyc), fac=" * ".join(f"{p}" + (f"^{e}" if e > 1 else "") for p, e in ps))

CENSUS = {}
def part_census(a):
    import cypari2; pari = cypari2.Pari(); pari.allocatemem(2 * 10**9, silent=True)
    for K in (3, 4):
        Q = (130 if K == 3 else 106) if a["quick"] else EXPECT[K]["Q"]
        r = run_census(K, Q, a["procs"], pari); CENSUS[K] = r; e = EXPECT[K]
        with open(f"cycles_k{K}.txt", "w") as f:
            for q in sorted(r["cyc"]):
                for qs, gs in r["cyc"][q]:
                    s = sigma(qs, gs); f.write(f"{K} {q} {qs} {gs} {s[0]} {s[1]}\n")
        print(f"  wrote cycles_k{K}.txt")
        check("every failing pattern fails condition (iii)", set(r["why"]) <= {"iii"})
        check("all prime factors proved prime", r["proved"])
        if not a["quick"]:
            tot = sum(len(v) for v in r["cyc"].values())
            check(f"k = {K}: {e['periods']} periods, {fmt(e['patterns'])} patterns, {fmt(e['cycles'])} cycles at {e['nper']} periods, "
                  f"least {e['least']} ({e['at_least']}), q = {e['maxq']}: {fmt(e['maxc'])}",
                  r["n_periods"] == e["periods"] and sum(r["npat"].values()) == e["patterns"] and tot == e["cycles"]
                  and len(r["cyc"]) == e["nper"] and min(r["cyc"]) == e["least"] and len(r["cyc"][e["least"]]) == e["at_least"]
                  and len(r["cyc"][e["maxq"]]) == e["maxc"])
    with open("figure1_data.csv", "w") as f:
        f.write("k,q,patterns,cycles\n")
        for K, r in CENSUS.items():
            for q in sorted(r["npat"]): f.write(f"{K},{q},{r['npat'][q]},{len(r['cyc'].get(q, []))}\n")
    print("  wrote figure1_data.csv (Figure 1)")
    if not a["quick"]:
        tp = sum(sum(r["npat"].values()) for r in CENSUS.values()); tc = sum(sum(len(v) for v in r["cyc"].values()) for r in CENSUS.values())
        print(f"  total: {fmt(tp)} patterns, {fmt(tc)} cycles ({tc / tp * 1e6:.1f} per million patterns)")
    head("Section 6: the same code with k = 2 (boundary): least period with G = L_q")
    least = next(q for q in periods(2, 400) if run_census_small(2, q, pari)["cyc"])
    check(f"least period for k = 2 is {least}", least == 188)

def load_cycles():
    if CENSUS: return [(K, q, qs, gs) for K, r in CENSUS.items() for q in r["cyc"] for qs, gs in r["cyc"][q]]
    out = []
    for K in (3, 4):
        for line in open(f"cycles_k{K}.txt"):
            k, q, rest = line.split(None, 2); i = rest.index(")") + 1; j = rest.index(")", i) + 1
            out.append((int(k), int(q), eval(rest[:i]), eval(rest[i:j])))
    return out

def part_states(a):
    head("Theorem 6 (check), Proposition 10, Introduction: all states of all census cycles")
    cyc = load_cycles(); n = 0; odd = True; ratio = None; rq = None; dmin, dmax = 10**9, 0
    for K, q, qs, gs in cyc:
        s = sigma(qs, gs); ok, ms, states = orbit(s, q); assert ok
        for st in states:
            n += 1; odd &= st[0] % 2 == 1 and st[1] % 2 == 1
            r = min(st) / fib(2 * q + 1)
            if ratio is None or r < ratio: ratio, rq = r, q
            check_bound = min(st) >= fib(2 * q + 1) - 1
            if not check_bound: FAILS.append(f"Proposition 10 at q = {q}")
        dmin = min(dmin, len(str(s[0]))); dmax = max(dmax, len(str(s[1])))
    print(f"  cycles: {fmt(len(cyc))}; states: {fmt(n)}; all states pairs of odd numbers: {odd}")
    print(f"  least ratio min(alpha, beta) / F_(2q+1): {ratio:.6f} (at q = {rq}); F_57 - 1 = {fmt(fib(57) - 1)}")
    print(f"  states of {dmin} to {dmax} digits")
    check("Theorem 6: every state has both entries odd", odd)
    check("Proposition 10: both entries >= F_(2q+1) - 1", not any(x.startswith("Proposition 10") for x in FAILS))

def part_observation(a):
    head("Conjecture 1: a multiplier with a prime factor that is not a primitive prime divisor of F_2q")
    import cypari2; pari = cypari2.Pari()
    cyc = load_cycles(); fails = 0; cache = {}
    for K, q, qs, gs in cyc:
        if q not in cache:
            ds = [d for d in range(1, q) if q % d == 0 and (q // d) % 2 == 1]
            cache[q] = {p for p in map(int, pari.factor(luc(q))[0]) if any(luc(d) % p == 0 for d in ds)}
        if not any(g % p == 0 for g in gs for p in cache[q]): fails += 1
    print(f"  cycles without such a multiplier: {fails} of {fmt(len(cyc))}")
    check("Conjecture 1 holds for every census cycle", fails == 0)

def part_known(a):
    head("Section 4: the known cycles with 6 and 19 amplifications (author's earlier work)")
    for s0, q, k, G in (((97, 157), 22, 6, 40095), ((4003, 6477), 65, 19, 38406643198875)):
        ok, ms, _ = orbit(s0, q); prod = 1
        for g in ms: prod *= g
        print(f"  from {s0}: period {q}, {sum(g > 1 for g in ms)} amplifications, G = {fmt(prod)} (L_{q} = {fmt(luc(q))})")
        check(f"period {q}, {k} amplifications, G = {fmt(G)}, odd", ok and sum(g > 1 for g in ms) == k and prod == G and G % 2 == 1)

PARTS = {"unit": part_unit, "obstruction": part_obstruction, "existence": part_existence, "census": part_census,
         "states": part_states, "observation": part_observation, "known": part_known}
if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    a = dict(quick="--quick" in sys.argv, procs=os.cpu_count() or 1)
    for x in sys.argv[1:]:
        if x.startswith("--procs="): a["procs"] = int(x.split("=")[1])
    sel = args or list(PARTS)
    for p in sel:
        if p not in PARTS: sys.exit(f"unknown part {p}; parts: {', '.join(PARTS)}")
    t0 = time.time()
    for p in sel: PARTS[p](a)
    print(f"\nwall time {time.time() - t0:,.0f} s;", "ALL CHECKS PASSED" if not FAILS else f"FAILED: {FAILS}")
    sys.exit(1 if FAILS else 0)
