"""Benchmark tables for markoffgraph-lab (standard library only).

Run:  python3 -m benchmarks.bench
Every number printed here is recomputed by complete enumeration.
"""

import math
import time
from collections import Counter

from markoffgraph.core import (
    all_nonzero_components,
    components_mod,
    count_formula,
    degree_census,
    eccentricities,
    first_shell_deviation,
    fixed_involution_formula,
    nonzero_solutions,
    primes_upto,
    rotation_orbits,
    s3_quotient,
    shell_sizes,
    sign_flip_orbits,
    solutions_fast,
    verify_baragar,
    zero_coordinate_census,
)


def table1_counts_and_connectivity():
    print("== 1. Census counts vs formula p^2 + 3*chi(-1)*p + 1, "
          "Baragar BFS from (3,3,3) ==")
    print(f"{'p':>5} {'p mod 4':>7} {'solutions':>10} {'formula':>10} "
          f"{'nonzero':>9} {'reached':>9} {'ecc(3,3,3)':>10} {'mean dist':>9}")
    for p in (5, 7, 11, 13, 17, 19, 29, 31, 101, 499, 997):
        r = verify_baragar(p)
        print(f"{p:>5} {p % 4:>7} {len(solutions_fast(p)):>10} "
              f"{count_formula(p):>10} {r['nonzero']:>9} {r['reached']:>9} "
              f"{r['ecc_333']:>10} {r['mean_dist']:>9.3f}")


def table2_all_primes_sweep():
    print("\n== 2. Every prime 5..499: formula + connectivity sweep ==")
    primes = [p for p in primes_upto(499) if p >= 5]
    bad_count = [p for p in primes
                 if len(solutions_fast(p)) != count_formula(p)]
    bad_conn = [p for p in primes if not verify_baragar(p)["connected"]]
    print(f"primes checked: {len(primes)}; count-formula failures: "
          f"{bad_count}; connectivity failures: {bad_conn}")


def table3_degree_fixed():
    print("\n== 3. Degree census and fixed-involution vertices "
          "(formula 3(p-4-chi(-1))) ==")
    print(f"{'p':>5} {'deg 2':>7} {'deg 3':>9} {'formula':>8}")
    for p in (5, 7, 11, 13, 17, 19, 29, 101, 199):
        census = degree_census(p)
        print(f"{p:>5} {census[2]:>7} {census[3]:>9} "
              f"{fixed_involution_formula(p):>8}")
    bad = [p for p in primes_upto(199) if p >= 5
           and degree_census(p)[2] != fixed_involution_formula(p)]
    print(f"formula failures over primes 5..199: {bad}")


def table4_zero_coordinates():
    print("\n== 4. Zero-coordinate solutions and the stricter "
          "'all coordinates nonzero' reading ==")
    print(f"{'p':>5} {'exactly 1 zero':>14} {'6(p-1) if p=1(4)':>16} "
          f"{'all-nonzero verts':>17} {'components':>10} {'sizes':>18}")
    for p in (5, 7, 13, 17, 29, 37, 101):
        census = zero_coordinate_census(p)
        comps = all_nonzero_components(p)
        sizes = sorted((len(c) for c in comps), reverse=True)
        print(f"{p:>5} {census[1]:>14} "
              f"{6 * (p - 1) if p % 4 == 1 else 0:>16} "
              f"{sum(sizes):>17} {len(comps):>10} {str(sizes[:4]):>18}")
    bad = [p for p in primes_upto(300) if p >= 7
           and len(all_nonzero_components(p)) != 1]
    print(f"all-nonzero induced subgraph disconnected for 7<=p<=300: {bad}")


def table5_diameter_radius():
    print("\n== 5. Radius / diameter / eccentricity of (3,3,3) "
          "(all-pairs BFS) ==")
    print(f"{'p':>5} {'nonzero':>8} {'radius':>7} {'diameter':>8} "
          f"{'ecc(3,3,3)':>10} {'centers':>8}")
    for p in primes_upto(47):
        if p < 5:
            continue
        ecc = eccentricities(p)
        radius, diameter = min(ecc.values()), max(ecc.values())
        centers = sum(1 for v in ecc.values() if v == radius)
        print(f"{p:>5} {len(ecc):>8} {radius:>7} {diameter:>8} "
              f"{ecc[(3, 3, 3)]:>10} {centers:>8}")


def table6_quotients():
    print("\n== 6. S_3 permutation quotient and sign-flip orbits ==")
    print(f"{'p':>5} {'S3 classes':>10} {'orbit1':>7} {'orbit3':>7} "
          f"{'orbit6':>8} {'quotient maxdist':>16} {'sign orbits':>11}")
    for p in (5, 7, 13, 29, 101):
        q = s3_quotient(p)
        sign = sign_flip_orbits(p)
        print(f"{p:>5} {q['classes']:>10} {q['orbit_sizes'][1]:>7} "
              f"{q['orbit_sizes'][3]:>7} {q['orbit_sizes'][6]:>8} "
              f"{q['max_dist']:>16} {sign[4]:>11}")


def table7_rotation_and_shells():
    print("\n== 7. Rotation orbits R(x,y,z)=(y,z,yz-x) and BFS shells ==")
    print(f"{'p':>5} {'rot orbits':>10} {'max orbit':>9} {'mean orbit':>10} "
          f"{'first shell != 3*2^(k-1)':>26}")
    for p in (5, 7, 11, 13, 17, 29, 101, 499, 997):
        sizes = rotation_orbits(p)
        dev = first_shell_deviation(p)
        dev_text = (f"k={dev[0]}: {dev[1]} vs tree {dev[2]}"
                    if dev else "never")
        print(f"{p:>5} {len(sizes):>10} {max(sizes):>9} "
              f"{sum(sizes) / len(sizes):>10.2f} {dev_text:>26}")
    shells = shell_sizes(997)
    print(f"shells at p=997: {shells}")
    print(f"log2(nonzero) at p=997: "
          f"{math.log2(len(nonzero_solutions(997))):.2f}")


def table8_composite():
    print("\n== 8. Composite moduli: where connectivity breaks ==")
    print(f"{'n':>4} {'nonzero':>8} {'components':>10} {'sizes (largest first)':>40}")
    for n in (4, 6, 8, 9, 10, 12, 15, 21, 25, 27, 35):
        sols, comps = components_mod(n)
        sizes = sorted((len(c) for c in comps), reverse=True)
        shown = sizes if len(sizes) <= 8 else sizes[:8] + ["..."]
        print(f"{n:>4} {len(sols):>8} {len(comps):>10} {str(shown):>40}")


def main():
    start = time.time()
    table1_counts_and_connectivity()
    table2_all_primes_sweep()
    table3_degree_fixed()
    table4_zero_coordinates()
    table5_diameter_radius()
    table6_quotients()
    table7_rotation_and_shells()
    table8_composite()
    print(f"\ntotal benchmark time: {time.time() - start:.1f}s")


if __name__ == "__main__":
    main()
