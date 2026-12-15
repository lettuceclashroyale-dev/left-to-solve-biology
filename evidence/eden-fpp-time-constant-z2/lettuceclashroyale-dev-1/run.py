"""Three-row drift certificate for rate-one exponential FPP on Z^2.

Only integer and rational verification. See README.md for the two comparisons,
normalizations, finite cutoffs, and attribution to the open-wall construction.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
import json

D = 10**17
MASS = (
    39103988130558294, 18890674138710876, 8679253706115983,
    2500973988039508, 224999177844652, 148328272276345,
    224176119070, 2899756541317, 485774441512,
    166944631590,
)
SHIFT = (
    159773403552083264, 20381917679135164, 14850715762337380,
    4971435241989365, -3534230267525790, 1079856815930932,
    -59554676524411, -41318112792402, 11957307364274,
)
Y = (
    159476430001548352, -175538094288708064, -463324194266663360,
    39350555394888856, 25755474588194004, 1114746455834178,
    -301035893312233, -1000000000000000000, 1000000000000000000,
    -128076389339305904, -39053074256217760, 1002634432623752,
    424386609611852, -155491031653407680, -147536764504229952,
    6990528675857767, -650119104039319, 1263989838455873,
    111135040763020880, -14357626920660840, -1544078725740761,
    104324539828840, 5289207934783857, -580554560882350,
    -960666234469, 201849631933137, -17297937337527,
    2765336739653,
)
Z = (
    18271236201001048, -4248865788831037, 3694582164740814,
    16179521009969756, 12676845643199344, 5042976692604600,
    2541596590709603, 223931054726118, -35904462289450,
    -15971481356259, -5494691401901, 11000612357558408,
    4029526694292785, 39457373487293776, 18165426941216952,
    18933895741096220, 2658718788719910, 273912435752453,
    164519844774048, -49148570593290, -93441746053,
    1880814257703949, 79525279240788864, 47885345917688744,
    25458143970388280, 10178251957927072, 1626485398749665,
    485229113089080, -79285450628161, 2275577511250,
    88955866661996416, -24735304196834844, 8921388908636030,
    2846533935273672, 1501011267361714, 2334777223159216,
    -61435862073724, 97997394137111, -7200021077062869,
    20945734113828340, 11230273728773362, 4796478970911179,
    2132241294333840, -80016375552070, 95940890011391,
    -1811833950695631, -504358124239632, 476315592306118,
    273861267755955, 313626569839482, -36663967997139,
    1037808276405458, 840169544979102, -163604165757758,
    73945883915606, 20085339213407, 66496212241142,
    10856762814078, 11109779581690, -8649699801809,
    -64753252465252, 13468885500810, -1161172807606,
    596348833394, -19651362131, -83825918900,
)

WEIGHTS = tuple(MASS[abs(u)] for u in range(-9, 10))
STEPS = range(-27, 28)
OUTSIDE = range(-36, 37)


def check(condition, label):
    if not condition:
        raise ValueError(label)


def kernel():
    """Coefficients of D times the convolved part of E at height zero."""
    h = {(0, 0): 2*D}
    for (u, v), w in zip(combinations(range(-3, 5), 2), Y, strict=True):
        h[u, v], h[v, u] = 4*w, -4*w
    for k, c in enumerate(SHIFT, 1):
        for t in range(-k, 0):
            for pair in ((t, t+k), (t+k, t)):
                h[pair] = h.get(pair, 0) - c
    return tuple((u, v, w) for (u, v), w in h.items())


H = kernel()
DIRECT = tuple(zip(combinations(range(-5, 7), 2), Z, strict=True))


@lru_cache(None)
def cdf(t):
    return sum(w for j, w in enumerate(WEIGHTS, -9) if t+j >= 0)


def oriented(i, j, end=False):
    """Matrix D^4 B_ij(s_x,s_y), or a single column for E_0(s_x,1)."""
    levels = range(i-9, max(i+9, j))
    columns = []
    for y in ([None] if end else STEPS):
        g = {t: D if end else (cdf(t-y) if t >= j else 0)
             for t in range(levels.start-9, levels.stop+9)}
        pg = {t: sum(w*g[t+k] for k, w in enumerate(WEIGHTS, -9))
              for t in levels}
        columns.append((g, pg))
    matrix = []
    for x in STEPS:
        pa = {t: cdf(t-x) for t in levels}
        left = {t: 0 for t in levels}
        for u, v, w in H:
            left[i+v] += w*pa[i+u]
        for t in range(i, j):
            left[t] += 4*D*(j-t)*pa[t]
        raw = {t: 0 for t in levels}
        for (u, v), w in DIRECT:
            if x <= i+u:
                raw[i+v] += w
            if x <= i+v:
                raw[i+u] -= w
        row = []
        for g, pg in columns:
            a = sum(w*pg[t] for t, w in left.items())
            b = sum(w*g[t] for t, w in raw.items())
            row.append(a + 4*D**2*b)
        matrix.append(row)
    return matrix


def contacts():
    tables = []
    for d in range(19):
        a, b = oriented(-d, 0), oriented(0, -d)
        tables.append([[v + b[y][x] for y, v in enumerate(row)]
                       for x, row in enumerate(a)])
    return tables


def index(t):
    return max(0, min(54, t+27))


def certificate():
    check(len(MASS) == 10 and len(SHIFT) == 9, 'dimensions')
    check(min(MASS) > 0 and sum(WEIGHTS) == D, 'law')
    pairs = contacts()
    end = [row[0] for row in oriented(0, 0, True)]

    def contact(i, j, x, y):
        a = pairs[min(abs(i-j), 18)]
        h = max(i, j)
        u, v = index(x-h), index(y-h)
        return a[u][v] if i <= j else a[v][u]

    def extended(i, j, k):
        # D^5 C_ij(s_x, G_k s_y). For a fixed x, compute each of
        # the 73 possible y columns by mixing deterministic thresholds.
        location = [max(k, t) for t in range(-45, 46)]
        matrix = []
        for x in OUTSIDE:
            z = [contact(i, j, x, t) for t in location]
            row = [sum(w*v for w, v in zip(WEIGHTS, z[a:a+19]))
                   for a in range(73)]
            matrix.append(row)
        return matrix

    peak, n = 0, 0
    for i, j, k in product(range(-27, 1), repeat=3):
        if i > k or max(i, j, k) != 0:
            continue
        a = extended(i, j, k)
        b = extended(k, j, i) if k != i else a
        for row, col in zip(a, zip(*b)):
            peak = max(peak, max(u+v for u, v in zip(row, col)))
            n += len(row)
    check(n == 6192298, 'three-row count')
    edge, n = 0, 0
    for i, j in product(range(-27, 1), repeat=2):
        if max(i, j) != 0:
            continue
        for y in OUTSIDE:
            z = sum(w*end[index(max(j, y+u)-i)]
                    for u, w in enumerate(WEIGHTS, -9))
            edge = max(edge, D*contact(i, j, -36, y) + 2*z)
            n += 1
    check(n == 4015, 'end count')
    return peak, edge


def lower():
    peak, edge = certificate()
    print('interior and end maxima in units D^-5', peak, edge)
    eta = Q(max(peak, edge), D**5)
    check(eta <= Q(2, 10**17), "local error cap")
    speed = Q(sum(k*w for k, w in enumerate(SHIFT, 1)), D)
    length, initial, s = 25*10**11, 3*10**6, Q(8, 10**6)
    variance = Q(sum(j*j*w for j, w in enumerate(WEIGHTS, -9)), D)
    check(initial**2 >= 2*length*variance, 'initial maximum')
    r = speed + (2*length+1)*eta/8
    check(r > 0 and 0 < initial < length and 0 < s < 1, 'domains')
    check(Q(27, 10)**31 > 8*length, 'logarithm')
    return (1-s/2)*(1-Q(initial, length))/r - 31/(s*length)


def strip(width=6, depth=3, rounds=350):
    """The front column is in the least significant width bits."""
    unit = 10**10
    full = (1 << (depth * width)) - 1
    states = [1]
    index = {1: 0}
    edges = []
    for mask in states:  # extend this list until closed
        moves = []
        advance = 0
        for t in range(depth * width):
            if not mask & (1 << t):
                continue
            col, row = divmod(t, width)
            if col == 0:
                moves.append(((mask << width) & full) | (1 << row))
                advance += 1
            for u in (t-1, t+1, t-width, t+width):
                if 0 <= u < depth * width and not (mask & (1 << u)):
                    c, r = divmod(u, width)
                    if abs(c-col) + abs(r-row) == 1:
                        moves.append(mask | (1 << u))
        for v in moves:
            if v not in index:
                index[v] = len(states)
                states.append(v)
        edges.append((unit * advance, [index[v] for v in moves]))
    value = [0] * len(states)
    for _ in range(rounds):
        drift = [a + sum(map(value.__getitem__, ns)) - len(ns)*w
                 for (a, ns), w in zip(edges, value)]
        value = [w + d // (2 * depth * width) for w, d in zip(value, drift)]
    return len(states), min(drift), unit


def main():
    lo = lower()
    count, minimum, unit = strip()
    print('strip states, minimum scaled drift', count, minimum)
    check(count == 67637 and minimum > 0, 'strip')
    hi = Q(unit, minimum)
    check(Q(3950275, 10**7) < lo < hi < Q(497174, 10**6), 'bounds')
    print(json.dumps({'interval': [str(lo), str(hi)]}))


if __name__ == '__main__':
    main()
