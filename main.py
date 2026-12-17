"""Fastest maze shortest-path solver (Python 3.13, standard library only).

Reads the single file in /input, writes one answer per maze to /output.

Strategy per maze, cheapest first:
1. Monotone DFS: only steps that reduce the Manhattan distance to E.
   Any path it finds has length == Manhattan distance, hence optimal.
   It is run with an expansion budget; failure is cheap in most mazes
   where it cannot succeed.
2. Bucket A* (Dial's algorithm on f = g + h, LIFO inside a bucket)
   for medium wall densities where a near-Manhattan path is likely,
   with an abort budget that falls back to BFS.
3. Adaptive BFS on a padded byte grid: plain level BFS while the
   frontier is narrow, switching to bidirectional BFS for dense
   mazes or to a bitset BFS (Python ints as bit sets) when the
   frontier is wide in an open maze.  The bitset search switches
   back to frontier BFS if the frontier stays narrow (corridor).
"""
from os import listdir, makedirs

# byte translation tables
T_WALL = bytes.maketrans(b"#\n.SE", b"\x01\x01\x00\x00\x00")  # wall=1 free=0
T_UNSEEN = bytes(range(256))  # placeholder, replaced below
_t = bytearray(b"0" * 256)
_t[0] = 49  # grid byte 0 (free, unseen) -> '1'
_t[3] = 49  # grid byte 3 (visited from E side, unseen from S) -> '1'
T_UNSEEN = bytes(_t)
_t = bytearray(b"0" * 256)
_t[1] = 49  # marker byte 1 -> '1'
T_MARK = bytes(_t)
_t = bytearray(range(256))
_t[0] = 1
_t[1] = 0
T_INVERT = bytes(_t)
# expand one byte to its 8 bits, LSB first
T_EXPAND = [bytes(((b >> i) & 1) for i in range(8)) for b in range(256)]


def _grid(m, W):
    """Padded byte grid: wall/visited=1, free=0, stride W, wall border
    rows above and below; the newline column is the right wall and the
    previous row's newline is the left wall, so no bounds checks."""
    g = bytearray(b"\x01" * (len(m) + 2 * W))
    g[W:W + len(m)] = m.translate(T_WALL)
    return g


def _mono(m, W, s, e, sr, sc, er, ec, budget):
    """DFS using only Manhattan-reducing steps.

    Returns (True, expansions) if E is reached (answer = Manhattan
    distance), (False, expansions) if the monotone region is
    exhausted, or (None, expansions) if the budget ran out.
    Preferring the axis with more remaining distance keeps the
    search near-diagonal and almost backtrack-free in open mazes.
    """
    seen = bytearray(len(m))
    seen[s] = 1
    stack = [s]
    ap = stack.append
    pop = stack.pop
    exp = 0
    while stack:
        p = pop()
        exp += 1
        if p == e:
            return True, exp
        if exp > budget:
            return None, exp
        r, c = divmod(p, W)
        if r < er:
            qv = p + W
        elif r > er:
            qv = p - W
        else:
            qv = -1
        if c < ec:
            qh = p + 1
        elif c > ec:
            qh = p - 1
        else:
            qh = -1
        if qv >= 0 and qh >= 0:
            if abs(er - r) >= abs(ec - c):
                if m[qh] >= 46 and not seen[qh]:
                    seen[qh] = 1
                    ap(qh)
                if m[qv] >= 46 and not seen[qv]:
                    seen[qv] = 1
                    ap(qv)
            else:
                if m[qv] >= 46 and not seen[qv]:
                    seen[qv] = 1
                    ap(qv)
                if m[qh] >= 46 and not seen[qh]:
                    seen[qh] = 1
                    ap(qh)
        elif qv >= 0:
            if m[qv] >= 46 and not seen[qv]:
                seen[qv] = 1
                ap(qv)
        elif qh >= 0:
            if m[qh] >= 46 and not seen[qh]:
                seen[qh] = 1
                ap(qh)
    return False, exp


def _e_isolated(m, W, C, s, e, budget=512):
    """True if E's whole component is explored within budget without
    reaching S (then the answer is -1)."""
    seen = bytearray(len(m))
    seen[e] = 1
    stack = [e]
    ap = stack.append
    exp = 0
    last = len(m) - W
    while stack:
        p = stack.pop()
        exp += 1
        if exp > budget:
            return False
        c = p % W
        if c > 0:
            q = p - 1
            if m[q] >= 46 and not seen[q]:
                if q == s:
                    return False
                seen[q] = 1
                ap(q)
        if c < C - 1:
            q = p + 1
            if m[q] >= 46 and not seen[q]:
                if q == s:
                    return False
                seen[q] = 1
                ap(q)
        if p >= W:
            q = p - W
            if m[q] >= 46 and not seen[q]:
                if q == s:
                    return False
                seen[q] = 1
                ap(q)
        if p < last:
            q = p + W
            if m[q] >= 46 and not seen[q]:
                if q == s:
                    return False
                seen[q] = 1
                ap(q)
    return True


def _astar(m, W, s, e, sr, sc, er, ec, man):
    """Bucket A*: f = g + h takes values man, man+2, ...; buckets are
    lists used as stacks.  Returns the distance, or None if aborted
    (too many expansions with f far above the Manhattan bound)."""
    g = _grid(m, W)
    s += W
    e += W
    sr += 1
    er += 1
    dist = [-1] * len(g)
    dist[s] = 0
    buckets = [None] * 64
    buckets[0] = [s | (sr << 19) | (sc << 30)]
    bi = 0
    exp = 0
    cap = 20000 + 20 * man
    while bi < len(buckets):
        b = buckets[bi]
        if not b:
            bi += 1
            continue
        ent = b.pop()
        p = ent & 524287
        if g[p] == 2:
            continue
        g[p] = 2
        gu = dist[p]
        if p == e:
            return gu
        exp += 1
        if exp > cap and bi > 16:
            return None
        gv = gu + 1
        r = (ent >> 19) & 2047
        c = ent >> 30
        q = p - 1
        if not g[q] and (dist[q] < 0 or dist[q] > gv):
            dist[q] = gv
            idx = bi if c > ec else bi + 1
            if idx >= len(buckets):
                buckets.extend([None] * (idx - len(buckets) + 64))
            bb = buckets[idx]
            if bb is None:
                buckets[idx] = [q | (r << 19) | ((c - 1) << 30)]
            else:
                bb.append(q | (r << 19) | ((c - 1) << 30))
        q = p + 1
        if not g[q] and (dist[q] < 0 or dist[q] > gv):
            dist[q] = gv
            idx = bi if c < ec else bi + 1
            if idx >= len(buckets):
                buckets.extend([None] * (idx - len(buckets) + 64))
            bb = buckets[idx]
            if bb is None:
                buckets[idx] = [q | (r << 19) | ((c + 1) << 30)]
            else:
                bb.append(q | (r << 19) | ((c + 1) << 30))
        q = p - W
        if not g[q] and (dist[q] < 0 or dist[q] > gv):
            dist[q] = gv
            idx = bi if r > er else bi + 1
            if idx >= len(buckets):
                buckets.extend([None] * (idx - len(buckets) + 64))
            bb = buckets[idx]
            if bb is None:
                buckets[idx] = [q | ((r - 1) << 19) | (c << 30)]
            else:
                bb.append(q | ((r - 1) << 19) | (c << 30))
        q = p + W
        if not g[q] and (dist[q] < 0 or dist[q] > gv):
            dist[q] = gv
            idx = bi if r < er else bi + 1
            if idx >= len(buckets):
                buckets.extend([None] * (idx - len(buckets) + 64))
            bb = buckets[idx]
            if bb is None:
                buckets[idx] = [q | ((r + 1) << 19) | (c << 30)]
            else:
                bb.append(q | ((r + 1) << 19) | (c << 30))
    return -1


def _bitset_finish(g, W, frontier, da, e, thresh):
    """Continue BFS from `frontier` (grid indices at distance da) with
    bitset levels.  Bit position of grid index i is len(g)-1-i, which
    is the order int(ascii_bits, 2) produces.  Switches back to
    frontier BFS if the frontier stays narrow."""
    lg = len(g)
    unseen = int(bytes(g).translate(T_UNSEEN), 2)
    marker = bytearray(lg)
    for p in frontier:
        marker[p] = 1
    f = int(bytes(marker).translate(T_MARK), 2)
    eb = 1 << (lg - 1 - e)
    d = da
    narrow = 0
    while f:
        d += 1
        f = ((f << 1) | (f >> 1) | (f << W) | (f >> W)) & unseen
        if f & eb:
            return d
        unseen ^= f
        if d & 15 == 0:
            if f.bit_count() * 2 < thresh:
                narrow += 1
                if narrow >= 2:
                    break
            else:
                narrow = 0
    else:
        return -1
    if not f:
        return -1
    # Convert back: expand unseen bits to one byte per grid cell.
    raw = unseen.to_bytes((lg + 7) // 8, "little")
    expanded = b"".join(T_EXPAND[b] for b in raw)
    pad = len(expanded) - lg
    g2 = bytearray(expanded[::-1][pad:].translate(T_INVERT))
    cur = []
    ff = f
    while ff:
        lsb = ff & -ff
        cur.append(lg - lsb.bit_length())
        ff ^= lsb
    while cur:
        if len(cur) == 1:
            # corridor chain walk, as in _bfs
            p = cur[0]
            while True:
                nxt1 = -1
                cnt = 0
                for q in (p - 1, p + 1, p - W, p + W):
                    if not g2[q]:
                        cnt += 1
                        nxt1 = q
                if cnt != 1:
                    break
                g2[nxt1] = 1
                d += 1
                p = nxt1
                if p == e:
                    return d
            cur = [p]
            if cnt == 0:
                return -1
        d += 1
        nxt = []
        ap = nxt.append
        for p in cur:
            q = p - 1
            if not g2[q]:
                g2[q] = 1
                ap(q)
            q = p + 1
            if not g2[q]:
                g2[q] = 1
                ap(q)
            q = p - W
            if not g2[q]:
                g2[q] = 1
                ap(q)
            q = p + W
            if not g2[q]:
                g2[q] = 1
                ap(q)
        if g2[e]:
            return d
        cur = nxt
    return -1


def _bfs(m, W, s, e, man, wf, cells):
    """Adaptive BFS: pre-expand a little from E (detects a small E
    component), then level BFS from S, switching to bidirectional
    BFS in dense mazes or bitset BFS in open mazes with a wide
    frontier.  Meet distance da+db is exact: before the expanding
    level the two visited balls are disjoint, so the true distance
    is at least da+db, and the meeting cell shows it is at most that.
    """
    g = _grid(m, W)
    s += W
    e += W
    g[s] = 2
    g[e] = 3
    A = [s]
    B = [e]
    da = 0
    db = 0
    bseen = 1
    while B and bseen < 1024:
        db += 1
        nxt = []
        ap = nxt.append
        for p in B:
            q = p - 1
            v = g[q]
            if not v:
                g[q] = 3
                ap(q)
            elif v == 2:
                return da + db
            q = p + 1
            v = g[q]
            if not v:
                g[q] = 3
                ap(q)
            elif v == 2:
                return da + db
            q = p - W
            v = g[q]
            if not v:
                g[q] = 3
                ap(q)
            elif v == 2:
                return da + db
            q = p + W
            v = g[q]
            if not v:
                g[q] = 3
                ap(q)
            elif v == 2:
                return da + db
        B = nxt
        bseen += len(B)
        if len(B) > 256:
            break
    if not B:
        return -1
    bit_ok = wf < 0.36
    thresh = cells // 2000
    if thresh < 64:
        thresh = 64
    bi = False
    while A:
        if len(A) == 1 and not bi:
            # Walk a single-cell frontier (corridor) without allocating
            # a new frontier list per level.
            p = A[0]
            while True:
                nxt1 = -1
                cnt = 0
                q = p - 1
                v = g[q]
                if not v:
                    cnt += 1
                    nxt1 = q
                elif v == 3:
                    return da + 1 + db
                q = p + 1
                v = g[q]
                if not v:
                    cnt += 1
                    nxt1 = q
                elif v == 3:
                    return da + 1 + db
                q = p - W
                v = g[q]
                if not v:
                    cnt += 1
                    nxt1 = q
                elif v == 3:
                    return da + 1 + db
                q = p + W
                v = g[q]
                if not v:
                    cnt += 1
                    nxt1 = q
                elif v == 3:
                    return da + 1 + db
                if cnt != 1:
                    break
                g[nxt1] = 2
                da += 1
                p = nxt1
            A = [p]
            if cnt == 0:
                return -1
        if bi and len(B) < len(A):
            db += 1
            nxt = []
            ap = nxt.append
            for p in B:
                q = p - 1
                v = g[q]
                if not v:
                    g[q] = 3
                    ap(q)
                elif v == 2:
                    return da + db
                q = p + 1
                v = g[q]
                if not v:
                    g[q] = 3
                    ap(q)
                elif v == 2:
                    return da + db
                q = p - W
                v = g[q]
                if not v:
                    g[q] = 3
                    ap(q)
                elif v == 2:
                    return da + db
                q = p + W
                v = g[q]
                if not v:
                    g[q] = 3
                    ap(q)
                elif v == 2:
                    return da + db
            B = nxt
            if not B:
                return -1
            continue
        da += 1
        nxt = []
        ap = nxt.append
        for p in A:
            q = p - 1
            v = g[q]
            if not v:
                g[q] = 2
                ap(q)
            elif v == 3:
                return da + db
            q = p + 1
            v = g[q]
            if not v:
                g[q] = 2
                ap(q)
            elif v == 3:
                return da + db
            q = p - W
            v = g[q]
            if not v:
                g[q] = 2
                ap(q)
            elif v == 3:
                return da + db
            q = p + W
            v = g[q]
            if not v:
                g[q] = 2
                ap(q)
            elif v == 3:
                return da + db
        A = nxt
        if not A:
            return -1
        if bit_ok:
            if len(A) > thresh and (man - da > 40 or da > 60):
                return _bitset_finish(g, W, A, da, e, thresh)
        elif not bi and len(A) > 64:
            bi = True
    return -1


def _wall_frac(m, cells):
    if len(m) <= 16384:
        return m.count(b"#") / cells if cells else 0.0
    total = 0
    step = len(m) // 8
    for i in range(8):
        total += m[i * step:i * step + 1024].count(b"#")
    return total / 8192.0


def solve_maze(m):
    s = m.find(b"S")
    e = m.find(b"E")
    nl = m.find(b"\n")
    if nl < 0:
        # single row
        lo, hi = (s, e) if s < e else (e, s)
        return -1 if m.find(b"#", lo, hi) >= 0 else hi - lo
    C = nl
    W = C + 1
    R = (len(m) + 1) // W
    sr, sc = divmod(s, W)
    er, ec = divmod(e, W)
    man = abs(sr - er) + abs(sc - ec)
    if man == 1:
        return 1
    cells = R * C
    budget = 6 * man + 1000
    if budget > 16000:
        budget = 16000
    found, _exp = _mono(m, W, s, e, sr, sc, er, ec, budget)
    if found:
        return man
    wf = _wall_frac(m, cells)
    if found is False and 0.18 <= wf <= 0.31 and man >= 80 and cells >= 4000:
        e_budget = 512 if cells > 60000 else 128 if cells > 15000 else 64
        if _e_isolated(m, W, C, s, e, e_budget):
            return -1
        r = _astar(m, W, s, e, sr, sc, er, ec, man)
        if r is not None:
            return r
    return _bfs(m, W, s, e, man, wf, cells)


def solve(data):
    data = data.rstrip(b"\n")
    if not data:
        return []
    return [solve_maze(m) for m in data.split(b"\n\n")]


def main():
    name = listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read()
    answers = solve(data)
    makedirs("/output", exist_ok=True)
    out = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open("/output/" + out, "w") as fh:
        fh.write("\n".join(map(str, answers)))
        if answers:
            fh.write("\n")


if __name__ == "__main__":
    main()
