"""Markoff graphs modulo primes: exact census and connectivity checks.

Scope and honesty note
----------------------
This lab is based only on the abstract of arXiv:2612.36937 (Enrico
Jabara, "Connectivity of Markoff graphs modulo primes", submitted
22 Dec 2026).  The abstract states a proof of Baragar's conjecture:
for every prime p >= 5, every nonzero solution of

    x^2 + y^2 + z^2 = x*y*z        over F_p

can be reached from (3, 3, 3) by the three Vieta involutions

    (x, y, z) -> (y*z - x, y, z), (x, x*z - y, z), (x, y, x*y - z).

The full text was not read.  This lab does not reproduce the proof
(Wronskian/Fourier bounds for large p, congruence restrictions, exact
rank calculations, CRT sieve for the remaining range).  It verifies
the statement by complete enumeration for primes up to a few thousand,
and measures the surrounding structure exactly: solution counts,
degree/fixed-involution census, zero-coordinate solutions, the
all-coordinates-nonzero induced subgraph, diameter/radius, the S_3
permutation quotient, sign-flip orbits, rotation orbits, BFS shell
growth, and what breaks for composite moduli and prime powers.

Definitions used by the lab (all elementary and stated here):
- "nonzero solution" means the triple is not (0, 0, 0).  The abstract
  says "nonzero solution"; the lab also tracks the stricter reading
  "every coordinate nonzero" separately, because the two readings
  behave differently (see all_nonzero_components).
- The Markoff graph has nonzero solutions as vertices and Vieta
  involutions as moves; a move that fixes a vertex is a loop and does
  not count toward the degree.
- Rotation means R(x, y, z) = (y, z, y*z - x): apply the first Vieta
  involution, then cyclically permute.  This is the lab's definition,
  chosen because it preserves the solution set; the abstract mentions
  "rotation orbits" without defining them in the abstract.
- Sign flips negate exactly two coordinates, which preserves both
  sides of the equation; they form a Klein four-group action.

Everything is exact integer arithmetic in the Python standard library.
"""

from collections import Counter, deque
from itertools import permutations

__all__ = [
    "primes_upto",
    "is_prime",
    "is_solution",
    "solutions_bruteforce",
    "solutions_fast",
    "nonzero_solutions",
    "count_formula",
    "legendre_minus_one",
    "vieta_neighbors",
    "components",
    "bfs_distances",
    "verify_baragar",
    "degree_census",
    "fixed_involution_count",
    "fixed_involution_formula",
    "fixed_involution_factorization_oracle",
    "zero_coordinate_census",
    "all_nonzero_components",
    "eccentricities",
    "s3_quotient",
    "sign_flip_orbits",
    "rotation",
    "rotation_orbits",
    "shell_sizes",
    "first_shell_deviation",
    "solutions_mod",
    "components_mod",
]


# ----------------------------------------------------------------------
# Primes
# ----------------------------------------------------------------------

def primes_upto(n):
    """All primes <= n by sieve."""
    if n < 2:
        return []
    sieve = [True] * (n + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, n + 1, i):
                sieve[j] = False
    return [i for i, ok in enumerate(sieve) if ok]


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    r = int(n ** 0.5)
    return all(n % d for d in range(3, r + 1, 2))


def legendre_minus_one(p):
    """chi(-1) for odd prime p: +1 if p = 1 (mod 4), -1 if p = 3 (mod 4)."""
    if p % 4 == 1:
        return 1
    if p % 4 == 3:
        return -1
    raise ValueError("legendre_minus_one needs an odd prime")


# ----------------------------------------------------------------------
# Solutions of x^2 + y^2 + z^2 = xyz over F_p (or Z/nZ)
# ----------------------------------------------------------------------

def is_solution(t, n):
    x, y, z = t
    return (x * x + y * y + z * z - x * y * z) % n == 0


def solutions_bruteforce(n):
    """Oracle: every triple in (Z/nZ)^3, O(n^3).  Works for any n."""
    return [
        (x, y, z)
        for x in range(n)
        for y in range(n)
        for z in range(n)
        if (x * x + y * y + z * z - x * y * z) % n == 0
    ]


def solutions_fast(p):
    """All solutions over F_p for an odd prime p, in O(p^2).

    For each (x, y), z satisfies z^2 - (xy) z + (x^2 + y^2) = 0, so z
    exists iff the discriminant D = (xy)^2 - 4(x^2 + y^2) is a square
    mod p; a precomputed square-root table gives both roots.
    """
    if p == 2 or not is_prime(p):
        raise ValueError("solutions_fast needs an odd prime")
    roots = {}
    for i in range(p):
        roots.setdefault(i * i % p, []).append(i)
    inv2 = pow(2, -1, p)
    sols = []
    for x in range(p):
        x2 = x * x
        for y in range(p):
            d = ((x * y) ** 2 - 4 * (x2 + y * y)) % p
            for s in roots.get(d, ()):  # s = sqrt(D)
                sols.append((x, y, ((x * y + s) * inv2) % p))
    return sols


def nonzero_solutions(p):
    """Solutions over F_p other than (0, 0, 0)."""
    return [t for t in solutions_fast(p) if t != (0, 0, 0)]


def count_formula(p):
    """Closed form fitted and census-verified by this lab.

    For odd primes p >= 5 the total number of solutions (including
    (0,0,0)) is p^2 + 3p + 1 when p = 1 (mod 4) and p^2 - 3p + 1 when
    p = 3 (mod 4); equivalently p^2 + 3*chi(-1)*p + 1.  The lab
    verifies this by enumeration for every prime up to 997; it does
    not claim a proof.  p = 2 gives 5 and p = 3 gives 1 by brute
    force, outside the formula's range.
    """
    if p == 2:
        return 5
    if p == 3:
        return 1
    return p * p + 3 * legendre_minus_one(p) * p + 1


# ----------------------------------------------------------------------
# The Markoff graph
# ----------------------------------------------------------------------

def vieta_neighbors(t, n):
    """The three Vieta involutions applied to t modulo n (loops kept)."""
    x, y, z = t
    return [((y * z - x) % n, y, z), (x, (x * z - y) % n, z),
            (x, y, (x * y - z) % n)]


def components(vertices, n):
    """Connected components of the Vieta graph induced on `vertices`."""
    vertex_set = set(vertices)
    seen = set()
    comps = []
    for start in vertices:
        if start in seen:
            continue
        comp = []
        queue = deque([start])
        seen.add(start)
        while queue:
            u = queue.popleft()
            comp.append(u)
            for v in vieta_neighbors(u, n):
                if v in vertex_set and v not in seen:
                    seen.add(v)
                    queue.append(v)
        comps.append(comp)
    return comps


def bfs_distances(p, source, vertex_set):
    """BFS distances from source inside the induced Vieta graph."""
    dist = {source: 0}
    queue = deque([source])
    while queue:
        u = queue.popleft()
        for v in vieta_neighbors(u, p):
            if v in vertex_set and v not in dist:
                dist[v] = dist[u] + 1
                queue.append(v)
    return dist


def verify_baragar(p):
    """Check Baragar connectivity for prime p by complete enumeration.

    Returns a dict with the number of nonzero solutions, how many BFS
    from (3,3,3) reaches, the eccentricity of (3,3,3), and the mean
    distance.  For p >= 5 the abstract's theorem says reached == total.
    """
    sols = nonzero_solutions(p)
    source = (3 % p, 3 % p, 3 % p)
    dist = bfs_distances(p, source, set(sols))
    values = list(dist.values())
    return {
        "p": p,
        "nonzero": len(sols),
        "reached": len(dist),
        "connected": len(dist) == len(sols),
        "ecc_333": max(values) if values else None,
        "mean_dist": sum(values) / len(values) if values else None,
    }


def degree_census(p):
    """Counter of distinct-neighbour degrees over nonzero solutions."""
    census = Counter()
    for t in nonzero_solutions(p):
        census[len(set(vieta_neighbors(t, p)) - {t})] += 1
    return census


def fixed_involution_count(p):
    """Nonzero solutions fixed by at least one Vieta involution.

    Also returns the distribution of how many involutions fix a vertex.
    """
    dist = Counter()
    for t in nonzero_solutions(p):
        dist[sum(1 for v in vieta_neighbors(t, p) if v == t)] += 1
    return dist


def fixed_involution_formula(p):
    """3 * (p - 4 - chi(-1)) for p >= 5, census-verified by this lab.

    A vertex fixed by the x-involution satisfies 2x = yz; substituting
    into the equation gives (y^2 - 4)(z^2 - 4) = 16 (see the oracle
    below).  The lab verifies the closed form by enumeration for
    every prime up to 199; no vertex is fixed by two involutions in
    that range, and the degree census is exactly {2: formula,
    3: rest} there.
    """
    return 3 * (p - 4 - legendre_minus_one(p))


def fixed_involution_factorization_oracle(p):
    """Count x-involution-fixed solutions via (y^2-4)(z^2-4) = 16.

    Independent of the graph code: enumerate (y, z) satisfying the
    factored equation, set x = yz/2, and keep genuine solutions.
    """
    inv2 = pow(2, -1, p)
    count = 0
    for y in range(p):
        for z in range(p):
            if ((y * y - 4) * (z * z - 4) - 16) % p == 0:
                t = ((y * z * inv2) % p, y, z)
                if t != (0, 0, 0) and is_solution(t, p):
                    count += 1
    return count


def zero_coordinate_census(p):
    """Solutions by number of zero coordinates.

    x = 0 forces y^2 + z^2 = 0, which has nonzero solutions iff
    chi(-1) = +1 (p = 1 mod 4), namely y = +/- i z.  Two zero
    coordinates force the third to be zero.  So exactly-one-zero
    solutions number 6(p-1) when p = 1 (mod 4) and 0 when p = 3 (mod 4).
    """
    census = Counter()
    for t in solutions_fast(p):
        census[sum(1 for c in t if c == 0)] += 1
    return census


def all_nonzero_components(p):
    """Components of the induced subgraph on all-coordinates-nonzero
    solutions.  This is the stricter reading of "nonzero solution";
    it is NOT what the abstract claims, and it already fails at p = 5
    (four components of size 4) while holding for 7 <= p <= 300 in the
    lab's census, because Vieta moves may need to pass through a
    zero-coordinate vertex.
    """
    sols = [t for t in solutions_fast(p) if all(c != 0 for c in t)]
    return components(sols, p)


def eccentricities(p):
    """Eccentricity of every nonzero solution (all-pairs BFS; small p)."""
    sols = nonzero_solutions(p)
    vertex_set = set(sols)
    return {t: max(bfs_distances(p, t, vertex_set).values()) for t in sols}


# ----------------------------------------------------------------------
# Symmetries: S_3 quotient, sign flips, rotation
# ----------------------------------------------------------------------

def s3_quotient(p):
    """Permutation classes of nonzero solutions and quotient BFS.

    Returns (class count, orbit-size Counter, max quotient distance
    from the class of (3,3,3), reached class count).  Orbit sizes are
    1 (only (3,3,3) itself in the census range), 3 (exactly two equal
    coordinates; p - 2 such classes in the census range), and 6.
    """
    classes = {}
    for t in nonzero_solutions(p):
        classes.setdefault(tuple(sorted(t)), []).append(t)
    orbit_sizes = Counter(len(v) for v in classes.values())
    start = tuple(sorted((3 % p, 3 % p, 3 % p)))
    dist = {start: 0}
    queue = deque([start])
    while queue:
        u = queue.popleft()
        for v in vieta_neighbors(u, p):
            r = tuple(sorted(v))
            if r not in dist:
                dist[r] = dist[u] + 1
                queue.append(r)
    return {
        "classes": len(classes),
        "orbit_sizes": orbit_sizes,
        "reached": len(dist),
        "max_dist": max(dist.values()),
    }


def sign_flip_orbits(p):
    """Orbits under negating exactly two coordinates (Klein four)."""
    sols = nonzero_solutions(p)
    seen = set()
    sizes = []
    for t in sols:
        if t in seen:
            continue
        x, y, z = t
        orbit = {(x, y, z), ((-x) % p, (-y) % p, z),
                 ((-x) % p, y, (-z) % p), (x, (-y) % p, (-z) % p)}
        seen |= orbit
        sizes.append(len(orbit))
    return Counter(sizes)


def rotation(t, p):
    """R(x, y, z) = (y, z, yz - x): first Vieta involution, then cycle."""
    x, y, z = t
    return (y, z, (y * z - x) % p)


def rotation_orbits(p):
    """Orbit sizes of the rotation map on nonzero solutions."""
    sols = nonzero_solutions(p)
    seen = set()
    sizes = []
    for t in sols:
        if t in seen:
            continue
        cur, size = t, 0
        while cur not in seen:
            seen.add(cur)
            size += 1
            cur = rotation(cur, p)
        sizes.append(size)
    return sizes


def shell_sizes(p):
    """BFS shell sizes around (3,3,3): shell k = vertices at distance k."""
    sols = nonzero_solutions(p)
    dist = bfs_distances(p, (3 % p, 3 % p, 3 % p), set(sols))
    shells = Counter(dist.values())
    return [shells[k] for k in range(max(shells) + 1)]


def first_shell_deviation(p):
    """First shell k >= 1 whose size differs from the tree value 3*2^(k-1).

    In a 3-regular tree shell k would hold exactly 3*2^(k-1) vertices;
    the first deviation marks where BFS fronts first collide or hit
    fixed-involution vertices.  Returns (k, actual, tree_value) or None.
    """
    shells = shell_sizes(p)
    for k in range(1, len(shells)):
        tree = 3 * 2 ** (k - 1)
        if shells[k] != tree:
            return k, shells[k], tree
    return None


# ----------------------------------------------------------------------
# Composite moduli: where the prime statement breaks
# ----------------------------------------------------------------------

def solutions_mod(n):
    """All solutions over Z/nZ by brute force (small n only)."""
    return solutions_bruteforce(n)


def components_mod(n):
    """Components of the Vieta graph on nonzero solutions mod n.

    For composite n the graph need not be connected: prime powers
    split heavily (mod 4 and mod 8 even have 7 isolated vertices,
    the nonzero triples with coordinates in {0, n/2}, which every
    Vieta involution fixes), and squarefree n = ab couples the two
    prime graphs through simultaneous moves, so component counts
    multiply in a coupled way rather than staying at one.  The
    exceptions n in {6, 15, 21} are connected only because one factor
    is 3, whose solution set is just {(0,0,0)}, leaving the other
    prime's graph untouched via CRT.
    """
    sols = [t for t in solutions_bruteforce(n) if t != (0, 0, 0)]
    return sols, components(sols, n)
