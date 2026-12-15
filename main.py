#!/usr/bin/env python3
"""Sokoban fewest-push solver (make.fun Sokoban Blitz brief).

Exact push-by-push A* over positions (box set + player's walkable area):

  * Heuristic: minimum-weight assignment of boxes to distinct goals by
    per-goal pull-BFS distance (ignoring other boxes).  Admissible and
    consistent, and strong enough that solvable levels expand little more
    than the solution path.  An infinite assignment (some boxes can only
    reach the same goals) proves a position unsolvable and prunes it.
    With very many goals it falls back to sum-of-nearest-goal distances.
  * Dead squares: cells from which no goal is reachable by pushes are
    never pushed onto (subsumes corner/wall deadlocks).
  * Region dominance: for a fixed box set, a player inside an
    already-reached walkable region at no greater cost is the same
    position.  Regions are resolved lazily on pop (most pushed nodes are
    never expanded), except that a box set generated a second time gets
    its region flooded and registered at push time so duplicates prune
    at generation when the search must exhaust (unsolvable levels).

Boards are Python-int bitmasks (<= 12x12 = 144 cells); the player's
walkable region is a bitmask flood fill.  Input/output follow the brief:
read the single .in file in $MAKEFUN_INPUT_DIR (default /input), write the
matching .out in $MAKEFUN_OUTPUT_DIR (default /output).  With no input
file present, fall back to stdin/stdout (the listing's sample check).
"""
import heapq
import os
import sys
from itertools import permutations


def solve_level(R, C, rows):
    walls = 0
    goals = 0
    boxes = 0
    player = -1
    nbox = 0
    ngoal = 0
    for r in range(R):
        row = rows[r]
        base = r * C
        for c in range(C):
            ch = row[c]
            if ch == '#':
                walls |= 1 << (base + c)
            elif ch == 'G':
                goals |= 1 << (base + c)
                ngoal += 1
            elif ch == 'B':
                boxes |= 1 << (base + c)
                nbox += 1
            elif ch == '*':
                boxes |= 1 << (base + c)
                goals |= 1 << (base + c)
                nbox += 1
                ngoal += 1
            elif ch == 'P':
                player = base + c
            elif ch == '+':
                player = base + c
                goals |= 1 << (base + c)
                ngoal += 1
    if nbox == 0 or boxes & ~goals == 0:
        return 0
    if nbox > ngoal:
        return -1

    N = R * C
    full = (1 << N) - 1
    free_all = full & ~walls
    not_first = 0  # cells with c > 0
    not_last = 0   # cells with c < C-1
    for r in range(R):
        base = r * C
        not_first |= ((1 << (C - 1)) - 1) << (base + 1)
        not_last |= ((1 << (C - 1)) - 1) << base

    # Per-goal pull distances: gdist[g][cell] = pushes to bring a box from
    # cell to goal g (ignoring other boxes), INF if impossible.  Reverse
    # pull BFS from each goal.  dist = min over goals; live = dist < INF.
    INF = 10 ** 6
    deltas = (-C, C, -1, 1)
    goal_cells = []
    g = goals
    while g:
        lsb = g & -g
        goal_cells.append(lsb.bit_length() - 1)
        g ^= lsb
    # Bitmask layer dilation: predecessors of a frontier cell x are box
    # cells b with b + d = x and stand cell b - d not a wall, for each
    # push direction d.  horiz masks kill row wrap; free_all kills the
    # outer ring, so vertical bounds need no explicit check.
    horiz = not_first & not_last
    walls_l = walls << 1
    walls_r = walls >> 1
    walls_d = walls << C
    walls_u = walls >> C
    gdist = []
    for gc in goal_cells:
        dist_g = [INF] * N
        dist_g[gc] = 0
        live_g = 1 << gc
        frontier = live_g
        layer = 0
        while frontier:
            layer += 1
            pred = (((frontier >> 1) & horiz & ~walls_l)
                    | ((frontier << 1) & horiz & ~walls_r)
                    | ((frontier >> C) & ~walls_d)
                    | ((frontier << C) & ~walls_u))
            pred &= free_all & ~live_g
            if not pred:
                break
            f = pred
            while f:
                lsb = f & -f
                dist_g[lsb.bit_length() - 1] = layer
                f ^= lsb
            live_g |= pred
            frontier = pred
        gdist.append(dist_g)
    cell_dist = [None] * N
    live = 0
    for i in range(N):
        row = tuple(gd[i] for gd in gdist)
        if min(row) < INF:
            live |= 1 << i
            cell_dist[i] = row
    if boxes & ~live:
        return -1
    dead = free_all & ~live

    # Matching heuristic: min-weight assignment of boxes to distinct
    # goals by pull distance.  Admissible and consistent (one push moves
    # one box one cell, changing any assignment cost by at most 1).
    # Enumerated by goal permutations when there are few, by subset DP
    # for more goals, and replaced by sum-of-nearest-goal distances when
    # goals are too many for either.  Cached per box set.
    nperm = 1
    for k in range(nbox):
        nperm *= ngoal - k
    perms = (list(permutations(range(ngoal), nbox))
             if nbox <= 4 and nperm <= 120 else None)
    h_cache = {}
    h_cache_get = h_cache.get

    def h_match(bmask):
        h = h_cache_get(bmask)
        if h is not None:
            return h
        rows = []
        b = bmask
        while b:
            lsb = b & -b
            rows.append(cell_dist[lsb.bit_length() - 1])
            b ^= lsb
        if perms is not None:
            if nbox == 4:
                r0, r1, r2, r3 = rows
                h = min(r0[a] + r1[b] + r2[c] + r3[d]
                        for a, b, c, d in perms)
            elif nbox == 3:
                r0, r1, r2 = rows
                h = min(r0[a] + r1[b] + r2[c] for a, b, c in perms)
            elif nbox == 2:
                r0, r1 = rows
                h = min(r0[a] + r1[b] for a, b in perms)
            elif nbox == 1:
                h = min(rows[0])
            else:
                h = 0
        elif ngoal <= 8:
            dp = {0: 0}
            for row in rows:
                ndp = {}
                for mask, val in dp.items():
                    for gi in range(ngoal):
                        if not mask >> gi & 1:
                            nm = mask | (1 << gi)
                            nv = val + row[gi]
                            if nv < ndp.get(nm, 10 ** 18):
                                ndp[nm] = nv
                dp = ndp
            h = min(dp.values())
        else:
            h = sum(min(row) for row in rows)
        h_cache[bmask] = h
        return h

    # Possible pushes per box cell: (dest_bit, stand_bit).  Dest must not be
    # a wall or dead square; stand must not be a wall.
    pushes = [None] * N
    live_cells = live
    while live_cells:
        lsb = live_cells & -live_cells
        i = lsb.bit_length() - 1
        live_cells ^= lsb
        r, c = divmod(i, C)
        lst = []
        for d in deltas:
            dest = i + d
            stand = i - d
            if d == -1 and c == 0:
                continue
            if d == 1 and c == C - 1:
                continue
            if d == -C and r == 0:
                continue
            if d == C and r == R - 1:
                continue
            # stand is in bounds iff dest is (outer ring is walls, and a
            # non-wall cell is never on the outer ring)
            dbit = 1 << dest
            if walls & dbit or dead & dbit or walls >> stand & 1:
                continue
            lst.append((dbit, 1 << stand))
        pushes[i] = lst

    def region(boxes_mask, p):
        free = free_all & ~boxes_mask
        reg = 1 << p
        while True:
            e = reg | ((((reg & not_last) << 1) | ((reg & not_first) >> 1)
                        | (reg << C) | (reg >> C)) & free)
            if e == reg:
                return reg
            reg = e

    start_region = region(boxes, player)
    h0 = h_match(boxes)
    if h0 >= INF:
        return -1
    # A* over positions with the matching heuristic (see h_match above).
    # Heap entries carry only the player cell.  The walkable region is
    # resolved lazily when a node is popped -- most pushed nodes are never
    # expanded, so flooding on push would mostly be wasted work -- except
    # that a box set generated a second time gets its region flooded and
    # registered at push time, so same-region duplicates are pruned at
    # generation instead of accumulating in the heap (which matters when
    # the search must exhaust, e.g. unsolvable levels).
    # regions_of[box set] = [(region mask, cheapest g known for it)], or
    # None while a lazy push is outstanding with no region registered;
    # best[(box set, region mask)] = g at which it was expanded.
    regions_of = {boxes: [(start_region, 0)]}
    regions_get = regions_of.get
    best = {}
    best_get = best.get
    heappush = heapq.heappush
    heappop = heapq.heappop
    heap = [(h0, 0, boxes, player)]
    not_goals = ~goals
    while heap:
        _f, neg_g, bmask, p = heappop(heap)
        g = -neg_g
        if bmask & not_goals == 0:
            return g
        # Resolve the player's walkable region for this box set.
        reg = None
        lst = regions_get(bmask)
        if lst is not None:
            pbit = 1 << p
            for idx, (rm, rg) in enumerate(lst):
                if rm & pbit:
                    if rg < g:
                        reg = -1  # same region reached cheaper: dominated
                    else:
                        if rg > g:
                            lst[idx] = (rm, g)
                        reg = rm
                    break
        if reg == -1:
            continue
        if reg is None:
            reg = region(bmask, p)
            if lst is None:
                regions_of[bmask] = [(reg, g)]
            else:
                lst.append((reg, g))
        key = (bmask, reg)
        if best_get(key, 1 << 30) <= g:
            continue
        best[key] = g
        ng = g + 1
        b = bmask
        while b:
            lsb = b & -b
            i = lsb.bit_length() - 1
            b ^= lsb
            for dbit, sbit in pushes[i]:
                if bmask & dbit or not reg & sbit:
                    continue
                nb = bmask ^ lsb ^ dbit
                # Player ends on cell i.  Skip if that region of nb is
                # already known at no greater cost.
                lst = regions_get(nb, False)
                known = False
                if lst:
                    dominated = False
                    for idx, (rm, rg) in enumerate(lst):
                        if rm & lsb:
                            if rg <= ng:
                                dominated = True
                            else:
                                lst[idx] = (rm, ng)
                                known = True
                            break
                    if dominated:
                        continue
                nh = h_cache_get(nb)
                if nh is None:
                    nh = h_match(nb)
                if nh >= INF:
                    continue
                if not known:
                    if lst is False:
                        regions_of[nb] = None  # first sighting: stay lazy
                    else:
                        # Repeat box set: flood and register the region
                        # now so duplicates prune at generation.
                        nreg = region(nb, i)
                        if lst is None:
                            regions_of[nb] = [(nreg, ng)]
                        else:
                            lst.append((nreg, ng))
                heappush(heap, (ng + nh, -ng, nb, i))
    return -1


def solve_text(text):
    toks = text.split()
    if not toks:
        return ''
    it = iter(toks)
    t = int(next(it))
    out = []
    for _ in range(t):
        R = int(next(it))
        C = int(next(it))
        rows = [next(it) for _ in range(R)]
        out.append(str(solve_level(R, C, rows)))
    return '\n'.join(out) + '\n'


def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name = None
    try:
        for fn in sorted(os.listdir(in_dir)):
            if fn.endswith('.in'):
                name = fn
                break
    except OSError:
        pass
    if name is None:
        sys.stdout.write(solve_text(sys.stdin.read()))
        return
    with open(os.path.join(in_dir, name), 'r') as f:
        text = f.read()
    ans = solve_text(text)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + '.out'), 'w') as f:
        f.write(ans)


if __name__ == '__main__':
    main()
