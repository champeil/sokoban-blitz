# Sokoban Blitz — fewest-push solver

![Sokoban Blitz](docs/intro.png)

Exact solver for the make.fun *Sokoban Blitz: Fewest-Push Solver in Least
CPU* brief, built for reuse. For each level in a batch it prints the fewest
box pushes that put every box on a goal, or `-1` if impossible. Boxes need
not equal goals in number: extra goals may stay empty, more boxes than
goals is unsolvable, and a level with every box already on a goal is `0`.

## I/O contract

`main.py` (Python 3.13, standard library only) runs once per test: it reads
the single `.in` file in `$MAKEFUN_INPUT_DIR` (default `/input`) and writes
the matching `.out` in `$MAKEFUN_OUTPUT_DIR` (default `/output`). With no
input file present it falls back to stdin/stdout.

Input: first line `T`; per level a line `R C` then `R` rows of `C`
characters (`#` wall, `.` floor, `G` goal, `B` box, `P` player, `*` box on
goal, `+` player on goal). Output: `T` lines, one integer per level.

## Algorithm

Push-by-push A\* over positions, where a position is the box set plus the
player's walkable area (walking is free, so only pushes branch). Boards are
Python-int bitmasks (at most 12×12).

- **Matching heuristic**: per-goal pull-BFS distances (pushes to bring a
  box from each cell to that goal, ignoring other boxes; computed by
  bitmask layer dilation). The heuristic is the minimum-weight assignment
  of boxes to *distinct* goals by those distances, cached per box set.
  One push moves one box one cell and changes any assignment cost by at
  most 1, so it is admissible and consistent and A\* returns the exact
  optimum. It is far stronger than sum-of-nearest-goal distances:
  solvable levels expand little more than the solution path. An infinite
  assignment (the boxes can only reach the same goals) proves a position
  unsolvable and prunes it outright — most unsolvable levels die at the
  root or within a few pushes. Assignment is enumerated by goal
  permutations when there are few, by subset DP for more goals, and
  replaced by sum-of-nearest-goal distances when goals are too many
  (> 8) for either.
- **Dead squares**: cells no goal is reachable from by pushes are never
  pushed onto, and a box starting on one makes the level unsolvable.
  This subsumes corner and wall deadlocks. (2×2-block and freeze
  deadlock checks were tried and removed: the matching prune already
  captures their value, and the checks cost more than they save.)
- **Lazy region dominance**: for a fixed box set, a player inside an
  already-reached walkable region at no greater cost is the same
  position. Heap entries carry only the player cell and the walkable
  region (bitmask flood fill) is resolved on pop, since most pushed
  nodes are never expanded — except that a box set generated a second
  time gets its region flooded and registered at push time, so
  same-region duplicates prune at generation instead of accumulating in
  the heap when the search must exhaust (unsolvable levels).

The brief bounds levels (≤ 4 boxes, answer ≤ 40, ≤ 2,500 reachable
positions per level, 0.82 s per test); the matching heuristic keeps even
much larger open rooms and exhaust-the-search unsolvable levels fast
(see benchmarks).

## Verification

- Public examples (`ex1-brief`, `ex2-edges`, `p1-practice`) match the
  reference outputs exactly; `grade-local --worktree` (process driver)
  scores 100, 3/3, with byte-identical regrade.
- Differential testing against an independent step-level 0-1 BFS reference
  (walk = 0, push = 1, exact player cell, no pruning) on handcrafted and
  410 random levels (114 solvable, 296 unsolvable; 418 checks total,
  0 mismatches), with the reference move path simulated to confirm the
  push count and that every box ends on a goal.
- Answers also match the previous solver version on 14 hard 4-box
  levels, 8 unsolvable stress levels, and 292 random many-goal levels
  (5–16 goals, exercising the DP and sum-of-nearest fallbacks).
  See `~/workspace/makefun/sokoban-blitz-notes/verify.py` (kept outside
  this repo).

## Benchmarks (local, Python 3.12, in-process, best of reps)

Before = previous version (sum-of-nearest heuristic, eager flood fill);
after = this version. Same machine, process time, answers identical.

| levels | before | after | speedup |
| --- | ---: | ---: | ---: |
| practice batch (6) | 7.1 ms | 2.2 ms | 3.3× |
| 12×12 open room, 2 boxes, answer 12 | 0.7 ms | 0.6 ms | 1.2× |
| 10×10 room, 4 boxes, answer 14 | 21 ms | 0.9 ms | 22× |
| 12×12 open room, 4 boxes, answer 18 | 207 ms | 1.8 ms | 113× |
| 14 hard 4-box levels (answers 10–23) | 2.24 s | 25 ms | 88× |
| 8 unsolvable stress levels | 2.54 s | 345 ms | 7.4× |
| 12-goal level (sum fallback) | 0.9 ms | 1.1 ms | 0.9× |

Remaining cost is concentrated in unsolvable levels whose matching bound
stays finite, where the search must exhaust; per-goal setup dominates
tiny levels with many goals.

## License

MIT.
