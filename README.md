# Fastest Python 3.13 Maze Shortest-Path Solver

[![make.fun · u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/zelucian/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/rank.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/leaderboard)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/zelucian/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/reward.svg)](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

`main.py` reads the single test file in `/input`, solves every maze in it,
and writes one shortest-path length (or `-1`) per maze to `/output`.
Python 3.13 standard library only.

## Algorithm

Each maze is attacked with the cheapest exact method that fits its shape,
in this order:

1. **Monotone DFS.** Only steps that reduce the Manhattan distance to `E`
   are allowed, preferring the axis with more remaining distance (which
   keeps the search near-diagonal). Any path found this way has length
   exactly equal to the Manhattan distance, so it is optimal. This solves
   open, lattice, room and low-to-medium random-wall mazes in roughly one
   expansion per step of the path. It runs under an expansion budget, so
   mazes where it cannot succeed (barriers, perfect mazes, corridors)
   usually fail after a handful of expansions, and the worst case waste
   is capped.
2. **Bucket A\*.** For medium wall densities (sampled wall fraction
   0.18–0.31) where the monotone search proved no Manhattan-length path
   exists, A\* with the Manhattan heuristic runs with Dial buckets
   (`f = g + h` only takes values `man, man+2, ...`) and LIFO order
   inside a bucket. A small-component check from `E` runs first, and an
   expansion/f-growth abort falls back to BFS, so no-path and detour
   traps cannot blow up.
3. **Adaptive BFS** on a padded byte grid (the newline column and two
   padding rows act as walls, so neighbour checks need no bounds tests).
   A short pre-expansion from `E` detects a small `E` component
   immediately. Then plain level BFS runs while the frontier is narrow
   (corridors, serpentines, perfect mazes). In dense mazes it switches
   to bidirectional BFS once the frontier is wide; in open mazes it
   switches to a bitset BFS where Python integers are bit sets and one
   level is a handful of big-int shifts/ands. If the bitset frontier
   stays narrow (the maze turns into a corridor), it converts back to
   frontier BFS. The bidirectional meeting distance `da + db` is exact
   because the two visited balls are disjoint before the meeting level.

Parsing is bytes-level throughout: one read, split on blank lines,
`bytes.translate` for grid construction, and sampled wall-fraction
estimation instead of a full scan.
