"""Run every computer verification used in the paper
"Maximal matchings in triangulations of convex polygons: the minimum and the growth rate" (main.tex).

  python verify_all.py            all steps (about 20 minutes on a laptop, < 1 GB of memory, <= 2 worker processes)
  python verify_all.py --verbose  also print the full output of every step
  python verify_all.py --full     also run the optional cross-check X1: exhaustive search for 3 <= n <= 16
                                  (3,707,851 triangulations; not part of any proof, about one minute more)

Each step runs one self-contained script of this folder in a subprocess (python -B, so nothing is written next to
the scripts), checks its exit code and the OK lines it must print, and reports one line with its runtime and the
statements of main.tex it supports.  All arithmetic in the scripts is exact (Python integers, fractions.Fraction,
exact arithmetic in Q(rho) = Q[x]/(P_rho) with rigorous rational enclosures of rho, or numpy int64 with an asserted
bound; step C2 also uses a float filter with outward rounding and an explicit margin, and decides the inconclusive
cases exactly).  The script ends with "ALL OK" when every step passed.  The certificate of Theorem 6.4 is stored
compressed (growth/cert_crit_crit635.json.gz) and read through gzip by the checkers.

Second version: the exhaustive base case of Theorem 1 is n <= 9 (step A1; the former search up to n = 16 is the
optional step X1), step A9 evaluates the centroid bound (2) of Section 5 for 10 <= n <= 16 (Theorem 5.1 for n >= 10), step B6
derives the sharper constants of Theorem 7.2 from the certificate of Theorem 6.4, and step B7 checks the facts on
the doubly capped zigzag used in Lemma 6.2 and Theorem 7.3 (and the exact maxima for n <= 17).

Requirements: Python >= 3.8 and numpy.  Some scripts contain further sections marked "exploratory",
"informational" or "not used"; they are run but are not used in the paper.  The scripts were written together with
earlier research notes, and the lemma numbers in their own docstrings and output refer to those notes; the
statements of main.tex that each step supports are given in the step descriptions below (and in Appendix B of
main.tex).

Steps marked [proof] are part of a proof; steps marked [cross-check] re-verify by brute force statements that are
proved by hand in the paper, or re-verify other steps.  Steps C1 and C2 are independent checks written during a
referee audit, from the text of the paper, separately from the other scripts (C2 imports none of them).
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
MIN = os.path.join(HERE, 'minimum')
GRO = os.path.join(HERE, 'growth')

# (name, folder, argv, required substrings of the output, statements supported)
STEPS = [
    ('A1', MIN, ['verify_fan_min.py'],
     ['OK  C: p_k recurrence', 'OK  D: for 3 <= n <= 9 the minimum of mm over all triangulations is f_n and the fans '
      'are the only minimizers', 'ALL OK'],
     '[proof] Prop. 5.6 (base case 3 <= n <= 9, 625 triangulations, section D; 9-state gluing = brute force for '
     'n <= 9, section A); [cross-check] Prop. 2.3 (fan formula)'),
    ('A2', MIN, ['padovan_bases.py'],
     ['OK  Padovan inequalities', 'ALL OK'],
     '[proof] the 30 base values of Lemma A.2(f); [cross-check] Lemma A.2 (a)-(g) on large ranges'),
    ('A3', MIN, ['verify_superadditivity_v3.py'],
     ["OK  B': mm(Q) + e_t(Q) >= p_{m+2} + p_{m-1}", 'OK  A:', 'OK  B:', 'OK  C:', 'OK  D:', 'ALL OK'],
     "[proof] Lemma 3.6 for m <= 4 (section B'); [cross-check] Lemmas 2.5, 3.4-3.7, Thm. 3.8, Thm. 3.9 (n <= 10)"),
    ('A4', MIN, ['verify_fan_v4.py'],
     ['OK  A:', 'OK  B: g_j(u) = p * x_L^T Gamma_Q x_R', 'ALL OK'],
     '[cross-check] Lemma 3.1 (decomposition) and Lemma 4.2 (gain matrices, gain formula), n <= 10'),
    ('A5', MIN, ['verify_mq_direct.py'],
     ['OK  Theta_Q from the 9-state vector = direct enumeration', 'ALL OK'],
     '[proof] Lemma 4.4(2) (mu_m, m <= 9; Theta_Q from its definition = Theta_Q from the 9-state vector, 6917 pockets)'),
    ('A6', MIN, ['verify_fan_v6.py'],
     ['OK  A: Padovan recurrence; p_x p_y >= p_{x+y-2}; p_x p_y >= 2 p_{x+y-4}', 'OK  B: Lemma 2', 'ALL OK'],
     '[proof] Gamma_A (App. A.3, section B); [cross-check] Lemma A.2(e), Lemma A.6, Lemma A.7 (21279 contexts)'),
    ('A7', MIN, ['verify_p3_v7a.py'],
     ['OK  A:', 'OK  B: mu_m = 1,1,4,5,10,15,24,36,55', 'OK  C: Theorem 3 core', 'OK  D: Lemma 6', 'OK  E:',
      'OK  F:', 'ALL OK'],
     '[proof] Lemma A.2(f), block minima, Lemma 4.4(2) (A, B); Prop. A.9 (C); Lemma A.10 (D); Prop. A.8 (E); '
     '[cross-check] Prop. 4.7 (E), Thm. 4.6 for m <= 6, n <= 18 (F)'),
    ('A8', MIN, ['check_v7b.py', 'cert_v7b_D8_N8_7_5.pkl'],
     ['OK  0: labelled gluing = brute force', 'cert_v7b_D8_N8_7_5.pkl: D = 8, N0 = 8, lam = 7/5',
      'cert_v7b_D8_N8_7_5.pkl: mm(T) > f_n for 17 <= n <= 32 (exact)', 'ALL OK'],
     '[proof] Theorem 5.1 (certificate: closure conditions of Lemma 5.3; bound (2) > f_n for n >= 17); '
     '[cross-check] Lemmas 2.7, 2.8 (step 0)'),
    ('A9', MIN, ['centroid_small_n.py', 'cert_v7b_D8_N8_7_5.pkl'],
     ['OK  centroid bound (2) for 10 <= n <= 16', 'OK  cross-checks:', 'ALL OK'],
     '[proof] Theorem 5.1 for 10 <= n <= 16 (bound (2) = 53, 78, 121, 184, 258, 361, 543 > f_n; uses the '
     'closure checked by A8); [cross-check] bound = exact minimum over Delta <= 8 for 10 <= n <= 13'),
    ('B1', GRO, ['check_core.py'],
     ['9 429 ok', 'B(e,x)=Lx'],
     '[cross-check] Lemma 2.7 (9-state gluing) and Lemma 2.8 (closing vector chi), n <= 9; '
     'L, R = JLJ and J G(x, y) = G(Jy, Jx) (Sec. 6.2)'),
    ('B2', GRO, ['check_crit.py', 'cert_crit_crit635.json.gz'],
     ['[OK] critical certificate (gamma = rho exactly): 760 vertices, all 577600 ordered pairs certified',
      '[OK] max_q chi.q = 3 rho^-2 exactly'],
     '[proof] Theorem 6.4 (760-vertex certificate in Q(rho)^9) => Theorem 2: mm(T) <= 3 rho^(n-3)'),
    ('B3', GRO, ['crit_exact.py', 'check', 'cert_crit_crit635.json.gz'],
     ['[OK] critical certificate: 760 vertices, 577600 pairs'],
     '[cross-check] Theorem 6.4: second, separately written exact checker (shares core.py and qrho.py)'),
    ('B4', GRO, ['verify_strip_certificate.py'],
     ['[OK] L, R, c reproduce brute-force mm', '[OK] A^T w_L = rho w_L exactly', '[OK] T_A(f) in D for all 36'],
     '[proof] strip certificate (36 vertices, JSR(L, R) = rho; not used in the paper); w_L > 0: Lemma 6.2'),
    ('B5', GRO, ['data_table.py'],
     ['OK  maxima by Pareto dynamic programming', 'ALL OK'],
     '[proof] Table 1 (exact maxima n <= 15, minima, zigzag values); Prop. 6.3 (coefficients), char. poly of A'),
    ('B6', GRO, ['sharp_bounds.py', 'cert_crit_crit635.json.gz'],
     ['OK  (1) lambda0 = max weight on q0', "OK  (2) C(q3, G(q, q')) <= 7 rho^-5 for all 577600 ordered pairs",
      'OK  (3) C(q3, G(q0, G(q0, q0))) = 7 rho^-5 exactly', 'OK  (4)', 'ALL OK'],
     '[proof] Lemma 7.1 (lambda0 = 242062656025/2^40, from the stored weights), Theorem 7.2: '
     'mm(T) <= 0.5998516 rho^n (n >= 6), the bound 7 rho^(n-5) (n >= 4) being the first step of its proof; '
     'uses the certificate checked by B2'),
    ('B7', GRO, ['zstar.py'],
     ["OK  A: A' (A without the zero row/column UF) is primitive", 'OK  B: v(Z_n**) = G(R y, J A^(n-10) y)',
      'OK  C: exact maxima for 3 <= n <= 17', 'ALL OK'],
     '[proof] Lemma 6.2 (rho simple and strictly dominant for A), Theorem 7.3 (c_* exact in Q(rho)), '
     'mm(Z_n**) = mm_max(n) for 11 <= n <= 17, mm_max(16) = 1385, mm_max(17) = 2243 (Section 8, Conjecture 8.1)'),
    ('C1', HERE, ['bf_states.py'],
     ['OK  text of Lemma 7.1 == core.TRANS == mmcore.GLUE on all 81 basis pairs',
      'OK  9-state vectors from the definition == gluing of Lemma 7.1, J and chi of Lemma 7.2, '
      'all 626 rooted triangulations with n <= 9',
      'OK  closing form of Lemma 7.2 == brute-force mm on all 2054 splits', 'ALL OK'],
     '[cross-check, independent] Lemmas 2.7, 2.8: 9-state vectors from the definition (brute force) vs gluing, J, '
     'chi, and closing form vs brute-force mm, n <= 9'),
    ('C2', HERE, ['indep_crit.py'],
     ['OK  P(0) = 1, P(1) = -2', 'OK  own eigenvectors', 'OK  (i) all 760 vectors are >= 0',
      'OK  <chi, q> <= 3 rho^-2 for all q',
      'OK  (ii) independent check: all 577600 ordered pairs certified', 'ALL OK'],
     '[cross-check, independent] Theorem 6.4: third checker, own Q(rho) arithmetic, own gluing table and '
     'eigenvectors, imports no other script'),
]

# optional cross-check (python verify_all.py --full), not part of any proof
OPTIONAL = [
    ('X1', MIN, ['verify_fan_min.py', '--full'],
     ['OK  D: for 3 <= n <= 16 the minimum of mm over all triangulations is f_n and the fans are the only '
      'minimizers', 'ALL OK'],
     '[cross-check, optional] exhaustive search for 3 <= n <= 16 (3,707,851 triangulations): minimum f_n, '
     'attained only by the fans'),
]


def run_step(step, verbose):
    name, cwd, argv, required, supports = step
    cmd = [sys.executable, '-B'] + argv
    env = dict(os.environ)
    env.update(PYTHONIOENCODING='utf-8', PYTHONDONTWRITEBYTECODE='1', NW='2', OPENBLAS_NUM_THREADS='1',
               OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    t0 = time.time()
    proc = subprocess.run(cmd, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, encoding='utf-8', errors='replace')
    dt = time.time() - t0
    out = proc.stdout
    if verbose:
        print(out.rstrip())
    missing = [r for r in required if r not in out]
    where = os.path.basename(cwd) + '/' + ' '.join(argv)
    if proc.returncode != 0 or missing:
        print(f'FAIL  {name}: {where}  (exit code {proc.returncode}, {dt:.1f}s)')
        for r in missing:
            print(f'      missing output line: {r!r}')
        tail = '\n'.join(out.rstrip().splitlines()[-25:])
        print('      last lines of output:\n' + '\n'.join('      | ' + s for s in tail.splitlines()))
        return False
    print(f'OK  {name}: {where}  [{dt:.1f}s]\n      {supports}', flush=True)
    return True


def main():
    verbose = '--verbose' in sys.argv
    t0 = time.time()
    print(f'verify_all.py: python {sys.version.split()[0]}', flush=True)
    steps = STEPS + (OPTIONAL if '--full' in sys.argv else [])
    for step in steps:
        if not os.path.exists(os.path.join(step[1], step[2][0])):
            print(f'FAIL  {step[0]}: script not found: {step[2][0]}')
            sys.exit(1)
        if not run_step(step, verbose):
            print(f'FAILED  total runtime {time.time() - t0:.1f}s')
            sys.exit(1)
    print(f'ALL OK  total runtime {time.time() - t0:.1f}s')


if __name__ == '__main__':
    main()
