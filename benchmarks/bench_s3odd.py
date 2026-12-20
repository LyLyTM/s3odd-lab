"""Benchmark / verification tables for s3odd-lab (arXiv:2612.28583).

15 tables.  Exact: extremal numbers and labelled extremal counts by
seeded maximum-clique branch-and-bound, Theorem 1.3 classification check
against dihedral images of the Definition 1.2 forms, orbit structure,
book/cut-height bookkeeping, conflict degrees, near-extremal counts,
saturation numbers.  Labelled heuristic (seeded): greedy maximal families
and iterated local search at larger n.
"""

import random
import statistics
import sys
import time
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from s3odd_lab.core import (  # noqa: E402
    all_forms,
    classification_check,
    conflict_degrees,
    count_families_of_size,
    cut_heights,
    descending_runs,
    ears,
    even_family,
    ex_formula,
    extremal_families,
    family_stats,
    form_family,
    form_orbits,
    forms_s3,
    greedy_maximal,
    is_maximal,
    is_s3_free,
    local_search,
    page,
    saturation_number,
    tri_type,
    triangles,
)


def table(title):
    print(f"\n== {title} ==")


def main():
    t_start = time.time()

    table("1. Exact extremal number vs formula (seeded clique B&B)")
    print(" n   C(n,3)  ex_exact  ex_formula  labelled_extremal  nodes")
    for n in range(4, 15):
        res = extremal_families(n, collect=False)
        print(f"{n:3d} {len(triangles(n)):7d} {res['ex']:9d} "
              f"{ex_formula(n):11d} {res['count']:17d} {res['nodes']:7d}")

    table("2. Theorem 1.3 classification check, odd n <= 13")
    print(" n   ex  enumerated  dihedral_union_of_forms  equal")
    for n in (5, 7, 9, 11, 13):
        chk = classification_check(n)
        print(f"{n:3d} {chk['ex']:4d} {chk['count']:11d} "
              f"{chk['forms_union']:24d}  {chk['equal']}")

    table("3. Dihedral orbits of Definition 1.2 parameters")
    for n in (9, 11, 13, 15, 21):
        orbits = form_orbits(n)
        desc = ", ".join(
            f"{g['kind']}{g['params']}x{g['orbit_size']}" for g in orbits)
        total = sum(g["orbit_size"] for g in orbits)
        print(f"n={n}: {len(orbits)} orbits, labelled total {total}: {desc}")

    table("4. Constructions A/B/C: size, z, (p,z) trade (Prop. 8.1)")
    for n in (5, 7, 9, 13, 21):
        rows = []
        for kind, param, H in all_forms(n):
            st = family_stats(H, n)
            assert len(H) == ex_formula(n) and is_s3_free(H, n)
            rows.append(f"{kind}{param}:z={st['z']},p={st['p']}")
        print(f"n={n} ex={ex_formula(n)} mN={((n-1)//2)*(n-4)}: "
              + " ".join(rows))

    table("5. Even n: two matching constructions are the only extremals")
    for n in (6, 8, 10, 12, 14):
        res = extremal_families(n, collect=False)
        print(f"n={n}: ex={res['ex']} count={res['count']} "
              f"(constructions parity 0/1 sizes "
              f"{len(even_family(n, 0))}/{len(even_family(n, 1))})")

    table("6. Lemma 2.2 / 2.4 spot counts (must be 0 / threshold-exact)")
    for n in (9, 11):
        ear_conf = sum(1 for E in ears(n) for T in triangles(n)
                       if forms_s3(E, T, n))
        nonadj = 0
        for i in range(n):
            for j in range(n):
                if (i - j) % n in (0, 1, n - 1):
                    continue
                for qi in range(n):
                    for qj in range(n):
                        Ti, Tj = page(i, qi, n), page(j, qj, n)
                        if (tri_type(Ti, n) == 1 and tri_type(Tj, n) == 1
                                and forms_s3(Ti, Tj, n)):
                            nonadj += 1
        thresh_bad = sum(
            1 for x in range(3, n - 1) for y in range(4, n)
            if forms_s3(page(0, x, n), page(1, y, n), n) != (x < y))
        print(f"n={n}: ear conflicts={ear_conf}, nonadjacent-book page "
              f"conflicts={nonadj}, Lemma 2.4 threshold violations="
              f"{thresh_bad}")

    table("7. Cut heights / runs / defect on extremal forms (n=13)")
    n = 13
    for kind, param, H in all_forms(n):
        h, ok = cut_heights(H, n)
        dlen, nlen = descending_runs(h)
        st = family_stats(H, n)
        print(f"{kind}{param}: h={h} desc_runs={dlen} nondesc={nlen} "
              f"r={len(dlen)} p={st['p']} z={st['z']} d={st['defect']} "
              f"sep_ok={ok}")

    table("8. Link bound (2.2) slack concentration on forms (n=13)")
    for kind, param, H in all_forms(n):
        st = family_stats(H, n)
        tight = [i for i, s in enumerate(st["link_slack"]) if s == 0]
        print(f"{kind}{param}: u={st['u']} slack={st['link_slack']} "
              f"tight_vertices={len(tight)}/{n}")

    table("9. Random maximal families: proof inequalities (seeded)")
    rng = random.Random(20261220)
    for n in (9, 11, 13, 15):
        m, N = (n - 1) // 2, n - 4
        worst = {"r_over_m": 0, "p_over_rN": Fraction(0),
                 "z_minus_d": -10 ** 9, "link23": Fraction(0)}
        sizes = []
        for _ in range(200):
            H = greedy_maximal(n, rng)
            st = family_stats(H, n)
            h, ok = cut_heights(H, n)
            assert ok and all(s >= 0 for s in st["link_slack"])
            dlen, _ = descending_runs(h)
            sizes.append(len(H))
            worst["r_over_m"] = max(worst["r_over_m"], len(dlen))
            if dlen:
                worst["p_over_rN"] = max(worst["p_over_rN"],
                                         Fraction(st["p"],
                                                  len(dlen) * N))
            worst["z_minus_d"] = max(worst["z_minus_d"],
                                     st["z"] - st["defect"])
            worst["link23"] = max(worst["link23"],
                                  Fraction(2 * st["p"] + 3 * st["z"],
                                           n * N))
        print(f"n={n}: size mean={statistics.mean(sizes):.1f} "
              f"min={min(sizes)} max={max(sizes)} ex={ex_formula(n)}; "
              f"max r={worst['r_over_m']} (m={m}), max p/(rN)="
              f"{float(worst['p_over_rN']):.3f}, max z-d="
              f"{worst['z_minus_d']}, max (2p+3z)/(nN)="
              f"{float(worst['link23']):.3f}")

    table("10. Conflict-graph degrees by type (exact means)")
    for n in (7, 9, 11, 13, 15):
        deg = conflict_degrees(n)
        parts = []
        for t in (0, 1, 2):
            d = deg["by_type"][t]
            parts.append(f"type{t}: cnt={d['count']} min={d['min']} "
                         f"max={d['max']} mean={d['mean']} "
                         f"({float(d['mean']):.2f})")
        print(f"n={n}: edges={deg['edges']}; " + "; ".join(parts))
    print("mean type0 = (n-2)(n-3)/2, mean type1 = (2/3) of that, ears 0")

    table("11. Near-extremal family counts (exact, ears forced in)")
    for n in (7, 9, 11):
        ex = ex_formula(n)
        row = []
        for d in (0, 1, 2):
            c = count_families_of_size(n, ex - d)["count"]
            row.append(f"ex-{d}={c}")
        print(f"n={n} ex={ex}: " + ", ".join(row))

    table("12. Saturation number: smallest maximal S_3-free family")
    for n in range(5, 10):
        size, example, nodes = saturation_number(n)
        st = family_stats(example, n)
        assert is_maximal(example, n)
        print(f"n={n}: sat={size} ex={ex_formula(n)} ratio="
              f"{size / ex_formula(n):.3f} types={st['types']} "
              f"u={st['u']} nodes={nodes}")

    table("13. Greedy maximal size vs ex, larger n (seeded, 200 runs)")
    rng = random.Random(42)
    for n in (15, 17, 19, 21, 25):
        sizes = [len(greedy_maximal(n, rng)) for _ in range(100)]
        ex = ex_formula(n)
        print(f"n={n}: ex={ex} greedy mean={statistics.mean(sizes):.1f} "
              f"({statistics.mean(sizes)/ex:.3f} ex) min={min(sizes)} "
              f"max={max(sizes)}")

    table("14. Iterated local search vs ex (seeded, 300 rounds)")
    for n in (13, 15, 17, 19, 21):
        rng = random.Random(7)
        best, fam, used = local_search(n, rng, restarts=300)
        assert is_s3_free(fam, n)
        print(f"n={n}: ex={ex_formula(n)} ILS best={best} "
              f"({best / ex_formula(n):.3f} ex) rounds={used}")

    table("15. Type-0 content of labelled extremal families")
    for n in (7, 9, 11, 13):
        res = extremal_families(n, collect=True)
        by_z = {}
        for H in res["families"]:
            z = family_stats(H, n)["z"]
            by_z[z] = by_z.get(z, 0) + 1
        print(f"n={n}: total={res['count']} by z (0=A,1=B,2=C): "
              f"{dict(sorted(by_z.items()))}")

    print(f"\nTotal benchmark time: {time.time() - t_start:.1f}s")


if __name__ == "__main__":
    main()
