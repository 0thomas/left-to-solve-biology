"""Exact proof and complete compressed witnesses for six-state characters.

Python 3.12 standard library only. Integer masks encode finite sets. Bit zero
of a taxon set is taxon 0. Bit d of a set of cases means omit column d,
except that the final bit k means retain the whole matrix.
"""
import base64
import collections
import functools
import itertools
import json
import sys
import lzma


H = 3072
WIDTH = 13


def bits(s):
    while s:
        yield s & -s
        s &= s - 1


def index(low):
    return low.bit_length() - 1


def interval(a, b):
    return (1 << b) - (1 << a) if a < b else 0


def pair(i, j):
    return (1 << i) | (1 << j)


def example(h):
    n = 5*h + 3
    universe = (1 << n) - 1
    cols = []

    def add(*blocks):
        remaining = universe
        for b in blocks:
            assert b & remaining == b
            remaining ^= b
        col = tuple(b for b in blocks if b) + tuple(bits(remaining))
        assert 2 <= len(col) <= 6
        cols.append(col)

    add(3, universe ^ 3)
    for u in range(0, 5*h, 5):
        add(pair(u, u+2), interval(u+3, n), interval(0, u-2))
        add(pair(u+2, u+3), interval(u+6, n), interval(0, u) | (1 << (u+1)))
        add(pair(u+3, u+4), interval(0, u) | pair(u+1, u+6), interval(u+7, n))
        add(pair(u+4, u+5), interval(0, u+4) | (1 << (u+6)),
            interval(u+9, n) & ~(1 << (u+11)))
    end = pair(n-3, n-1)
    add(end, universe ^ end)
    assert len(cols) == 4*h+2
    return n, cols


def crosses_twice(col, s):
    found = False
    for b in col:
        if b & s and b & ~s:
            if found:
                return True
            found = True
    return False


@functools.cache
def patterns(w, tail, tests):
    # Cell 0 is all taxa preceding i. Cell 1 is taxon i. Cells 2..w
    # are the rest of the window. If present, cell w+1 is the suffix.
    result = []
    for t in range(2, 1 << (w+1+tail), 4):
        bad = -1
        for j, col in enumerate(tests):
            if crosses_twice(col, t):
                if bad != -1:
                    break
                bad = j
        else:
            result.append((t, bad))
    return result


def splits(n, cols):
    # If i is the first 1, all positions i+13,...,n-1 agree.
    # Otherwise let l >= i+13 differ from the last position and choose
    # the least multiple u of 5 >= i+3. Then u+6 <= l <= n-2.
    # At u the first two columns both have a block containing 0,i
    # and a distinct block containing l,n-1. Two defects are fatal.
    k = len(cols)
    active = [[] for _ in range(n)]
    for j, col in enumerate(cols):
        spans = [(index(b & -b), index(b)) for b in col if b & (b-1)]
        sites = set()
        for (a, b), (c, d) in itertools.combinations(spans, 2):
            # Neither crossing block can be wholly in the constant
            # prefix or the constant suffix.
            sites.update(range(max(1, max(a, c)-WIDTH+1), min(b, d)+1))
        for i in sites:
            active[i].append(j)
    for i in range(1, n):
        w = min(WIDTH, n-i)
        left = (1 << i)-1
        tail = interval(i+w, n)
        window = (1 << w)-1

        def project(b):
            return (int(bool(b & left)) | (((b >> i) & window) << 1)
                    | (int(bool(b & tail)) << (w+1)))

        ids, tests = [], []
        for j in active[i]:
            col = tuple(v for v in map(project, cols[j]) if v & (v-1))
            if len(col) >= 2:
                ids.append(j)
                tests.append(col)
        for t, bad in patterns(w, bool(tail), tuple(tests)):
            s = ((t >> 1) & window) << i
            if t >> (w+1):
                s |= tail
            yield s, (k if bad == -1 else ids[bad])


def all_trees(n, cols):
    k = len(cols)
    cases = (1 << (k+1)) - 1
    omissions = (1 << k) - 1
    root = (1 << n) - 2
    cuts = list(splits(n, cols))
    clean = sum(j == k for s, j in cuts)
    # A proper child is smaller as a positive integer. In each unordered
    # division exactly one child contains the parent's least element.
    least = collections.defaultdict(list)
    ways = {}
    alternatives = {}
    for s, bad in sorted(cuts):
        allowed = cases if bad == k else 1 << bad
        twice = 0
        parts = []
        low = s & -s
        if s == low:
            once = allowed
        else:
            once = 0
            for a in least[index(low)]:
                if a & s != a:
                    continue
                b = s ^ a
                if b not in ways:
                    continue
                wa, ma = ways[a]
                wb, mb = ways[b]
                ok = wa & wb & allowed
                if ok:
                    twice |= ok & (once | ma | mb)
                    once |= ok
                    parts.append((a, b, ok))
        if once:
            ways[s] = once, twice
            alternatives[s] = parts
            least[index(low)].append(s)
    # Each deletion has a tree, the full set has none. No deletion has two.
    assert ways[root] == (omissions, 0)
    count = len(ways)
    del ways, least
    # Follow the successful alternatives for all k cases simultaneously.
    needed = {root: omissions}
    joins = {}
    for s in sorted(alternatives, reverse=True):
        if s not in needed or not s & (s-1):
            continue
        pending = needed[s]
        joins[s] = []
        for a, b, ok in alternatives[s]:
            use = ok & needed[s]
            if use:
                assert not use & ~pending
                pending ^= use
                joins[s].append((a, b, use))
                for child in (a, b):
                    old = needed.get(child, 0)
                    assert not old & use
                    needed[child] = old | use
        assert not pending
    # The unrooted tree has taxon 0 at the edge to "root". For labelling
    # insert one binary root on that edge. Include this vertex in the data.
    needed[1] = omissions
    needed[root | 1] = omissions
    joins[root | 1] = [(1, root, omissions)]
    witness = [0]*k
    for s, j in cuts:
        if j != k and s in needed:
            witness[j] = s
    assert all(witness)
    return needed, joins, (clean, len(cuts), count), witness


def components(col, needed):
    # For each union of states missing leaf 0, look up all cases exposing
    # this union. Only such edges can separate whole states in a display.
    states = sorted(col, key=lambda x: not x & 1)
    possible = [0]
    for b in states[1:]:
        possible += [s | b for s in possible]
    return [(s, needed[s]) for s in possible[1:] if s in needed]


def color(col, needed, case):
    # Select edges distinguishing all labels. A laminar cut refines at
    # most one undistinguished part. Return None if separation fails.
    pieces = [sum(col)]
    selected = []
    for s, use in components(col, needed):
        if not case & use:
            continue
        for j, p in enumerate(pieces):
            r = s & p
            if r and r != p:
                selected.append(s)
                pieces[j] = r
                pieces.append(p ^ r)
                break
        if len(pieces) == len(col):
            break
    if len(pieces) != len(col):
        return None
    assert set(pieces) == set(col)
    seen = 0
    changes = []
    for s in sorted(selected):
        b = s & ~seen
        changes.append((s, col.index(b)+1))
        seen |= s
    assert sum(col) ^ seen == next(b for b in col if b & 1)
    return changes


def ranges(s):
    # Maximal runs represented by alternating start and stop indices.
    return [index(b) for b in bits(s ^ (s << 1))]


def unranges(v, size):
    assert len(v) % 2 == 0 and v and 0 <= v[0] and v[-1] <= size
    assert all(x < y for x, y in zip(v, v[1:]))
    return sum(interval(a, b) for a, b in zip(v[::2], v[1::2]))


def certificate(n, cols, needed, joins):
    k = len(cols)
    cases = (1 << k)-1
    ids = {1 << i: i for i in range(n)}
    nodes = []
    for s in sorted(joins):
        ids[s] = len(ids)
        nodes.append([[ids[a], ids[b], ranges(use)] for a, b, use in joins[s]])
    labels = []
    for j, col in enumerate(cols):
        words = []
        pending = cases ^ (1 << j)
        while pending:
            changes = color(col, needed, pending & -pending)
            assert changes is not None
            use = pending
            for s, _ in changes:
                use &= needed[s]
            assert use
            words.append([ranges(use), [[ids[s], val] for s, val in changes]])
            pending ^= use
        labels.append(words)
    return dict(n=n, k=k, matrix=[[ranges(s) for s in col] for col in cols],
                forks=nodes, labels=labels)


def check_certificate(data, cols):
    # Check only the printed data and the definition of the input.
    # Each mask represents all the omissions on which this statement holds.
    n, k = data['n'], data['k']
    universe = (1 << n)-1
    cases = (1 << k)-1
    actual = [tuple(unranges(x, n) for x in col) for col in data['matrix']]
    assert len(actual) == k and actual == cols
    below = [1 << i for i in range(n)]
    active = [cases]*n
    incoming = [0]*n
    for options in data['forks']:
        mask, clade = 0, 0
        for a, b, intervals in options:
            use = unranges(intervals, k)
            assert 0 <= a < len(below) and 0 <= b < len(below)
            assert not mask & use and not below[a] & below[b]
            mask |= use
            for v in (a, b):
                assert use & active[v] == use and not incoming[v] & use
                incoming[v] |= use
            pair_union = below[a] | below[b]
            assert not clade or clade == pair_union
            clade = pair_union
        assert mask
        below.append(clade)
        active.append(mask)
        incoming.append(0)
    assert below[-1] == universe and active[-1] == cases
    assert incoming[-1] == 0 and incoming[:-1] == active[:-1]
    assert len(data['labels']) == k
    for j, (col, words) in enumerate(zip(actual, data['labels'])):
        root_state = next(b for b in col if b & 1)
        pending = cases ^ (1 << j)
        for intervals, changes in words:
            use = unranges(intervals, k)
            assert use & pending == use and len(changes) == len(col)-1
            pending ^= use
            done = 0
            for v, label in sorted(changes, key=lambda p: below[p[0]].bit_count()):
                assert 0 <= v < len(below)-1 and use & active[v] == use
                assert 1 <= label <= len(col)
                # Descendant assignments take precedence over this one.
                assert below[v] & ~done == col[label-1]
                done |= below[v]
            assert universe ^ done == root_state
        assert not pending


def mutation(col, x, to):
    return tuple(c for j in range(6)
                 if (c := ((col[j] if j < len(col) else 0) & ~x)
                         | (x if j == to else 0)))


def repairs(cols, witness, needed):
    result = []
    hit = 0
    for j, (col, edge) in enumerate(zip(cols, witness)):
        # Every repair of column j must work on its unique deletion tree.
        # At a defective edge it has to remove an entire crossing on one
        # side, so only a lone occurrence there can possibly be changed.
        assert needed[edge] == 1 << j and crosses_twice(col, edge)
        candidates = set()
        for b in col:
            if b & edge and b & ~edge:
                for x in (b & edge, b & ~edge):
                    if x & (x-1) == 0:
                        candidates.add(x)
        row = []
        for x in sorted(candidates):
            for to in range(6):
                if to < len(col) and col[to] & x:
                    continue
                new = mutation(col, x, to)
                if color(new, needed, 1 << j) is not None:
                    row.append([index(x), to+1])
                    hit |= x
        assert row
        result.append(row)
    assert hit == sum(cols[0])
    return result


def code(data, decode=False):
    """Delta code the four lists separately, in order of outer records."""
    out = dict(n=data['n'], k=data['k'])
    for name in ('matrix', 'forks', 'labels', 'repairs'):
        prior = {}

        def visit(item, position):
            if type(item) is int:
                before = prior.get(position, 0)
                actual = before + item if decode else item
                prior[position] = actual
                return actual if decode else actual-before
            return [visit(v, position+(i,)) for i, v in enumerate(item)]

        out[name] = [visit(row, ()) for row in data[name]]
    return out


def encode(data):
    raw = json.dumps(code(data), separators=(',', ':')).encode('ascii')
    return base64.b64encode(lzma.compress(raw, preset=2)).decode('ascii')


def decode(payload):
    return code(json.loads(lzma.decompress(base64.b64decode(payload))), True)




def small_test():
    for h in (1, 2, 3):
        n, cols = example(h)
        k = len(cols)
        # Compare with every possible split, with no window assumption.
        exact = {}
        for s in range(2, 1 << n, 2):
            bad = [j for j, col in enumerate(cols) if crosses_twice(col, s)]
            if len(bad) <= 1:
                exact[s] = bad[0] if bad else k
        assert sorted(splits(n, cols)) == sorted(exact.items())
        needed, joins, stats, witness = all_trees(n, cols)
        data = certificate(n, cols, needed, joins)
        check_certificate(data, cols)
        edits = repairs(cols, witness, needed)
        # Check all single-entry changes directly against every tree edge.
        for j, col in enumerate(cols):
            expected = []
            edge_set = [s for s, use in needed.items() if use >> j & 1]
            for a in range(n):
                for v in range(6):
                    if v < len(col) and col[v] >> a & 1:
                        continue
                    p = mutation(col, 1 << a, v)
                    if not any(crosses_twice(p, s) for s in edge_set):
                        expected.append([a, v+1])
            assert edits[j] == expected


def main(h):
    small_test()
    n, cols = example(h)
    k = len(cols)
    needed, joins, stats, witness = all_trees(n, cols)
    print("tree counts checked", n, k, stats, file=sys.stderr, flush=True)
    data = certificate(n, cols, needed, joins)
    del joins
    print("trees encoded", len(data['forks']), file=sys.stderr, flush=True)
    edits = repairs(cols, witness, needed)
    del needed, witness
    data['repairs'] = edits
    totals = sum(len({x for x, v in row}) for row in edits), sum(map(len, edits))
    print("repair counts", totals, file=sys.stderr, flush=True)
    payload = encode(data)
    del data
    printed = decode(payload)
    check_certificate(printed, cols)
    assert printed['repairs'] == edits
    print("verified certificate", len(payload), file=sys.stderr)
    print(json.dumps(dict(encoding="JSON-deltas+xz+base64", certificate=payload,
                          clean=stats[0], at_most_one_defect=stats[1],
                          full_displays=0, displays_per_deletion=1,
                          editable_positions=totals[0], successful_edits=totals[1])))
    print(json.dumps(dict(interval=[str(k), str(k)])))


if __name__ == '__main__':
    main(H)
