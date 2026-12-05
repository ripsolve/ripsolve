# Changelog

## Unreleased

### Changed behaviour you will notice

- **`--time-limit` counts from when the command starts**, so reading the model is part
  of it. On a large file that is much of the wait: `neos-3402454-bohle`'s 346MB take
  about twenty seconds to read, and a 60-second limit returned after 106s. It now
  returns after 62s. The library's `Options::time_limit` is unchanged and still covers
  the solve alone.
- **Heuristics run on work budgets, not shares of the time limit.** The feasibility
  jump is given work in proportion to the model's nonzeros, and the RINS and reduced
  cost neighbourhood searches a number of simplex iterations scaled from the root
  relaxation, with ten cut rounds at their roots. The time shares they had remain as
  backstops. What they find no longer depends on the limit or on how busy the machine
  is wherever the run has time to spare: `mc11` at 60 seconds on one thread, run
  twice under load, now finds the same points in the same order. Where the root's own
  cut loop runs into its share of the limit, which on short runs is common, results
  still vary, so at 30 seconds two runs agree about as often as before. Over 54
  instances at 30 seconds `drayage-100-23` goes from 506846 to 178247, `n5-3` from
  9331 to 8938 and `neos-911970` from 56.87 to 55.33; none is worse beyond what
  repeated runs of one build show.
  `Options` gains `deadline`, a moment to stop at that nothing takes a share of,
  `max_iterations` and `improvement_iterations`.

### Fixed

- **The time limit holds on the largest models.** Two things ran past it. The
  reduction ahead of the search was not charged to it: the deadline was set after
  it, so `square47` reduced for 148 seconds and then searched for 80. And the
  interior point method's ordering counted each row's starting degree without a look
  at the clock, a minute on `neos-3402454-bohle`'s 2.9M rows. At 80 seconds,
  `square47` ended at 185 seconds and now at 80, `square41` 110 to 80, `bohle` 117
  to 82, `bab2`, `ns1760995` and `roi5alpha10n8` from 101-110 to 80.

- **A singular basis is repaired without listing a logical twice.** The repair swaps a
  logical into the position the factorization could not pivot, preferring the one of
  the same index, and took it even when it was already basic at another position. A
  later repair there parked it while the first position still listed it, and phase 1
  then read a violation off a column it priced as nonbasic: the cold dual entry on
  `piperout-27` reported a relaxation whose optimum is 7114.21 infeasible. It now
  finds the optimum in 11724 pivots.
- **A bound proven before a restart is kept.** A later pass that stopped before proving
  a bound of its own reported none: `h80x6320d` at 30 seconds on one thread said "no
  bound proven" after its first pass had proven 6344, and now reports a gap of 1.55%.
- **The feasibility jump reads the clock by work done, not by moves.** A move on a
  dense model rescores thousands of columns, and 512 moves between readings took
  `ns1952667` to 64 seconds against a 60-second limit. It now stops at 60.1.
- **Time limits held on models with very dense rows.** Three loops were quadratic in
  row length and none of them checked the clock: coefficient tightening in presolve
  recomputed a row's activity for every entry, and the conflict-driven search and the
  fixing heuristics reread every row whose slack had not changed. `pb-fit2d` at a
  60-second limit returned after 285s and now returns after 63s; `nw04` at a 10-second
  limit on one thread ran to 14s and now stops on time. The conflict-driven search also
  checks the deadline on every conflict, not every 64th.
- **A search stopped by the clock no longer says NodeLimit.** A node whose LP runs into
  the deadline is skipped, and when the skipped nodes were the last ones the tree
  emptied and reported a node limit nobody had set. Five of MIPLIB's benchmark
  instances did this at 60 seconds, among them `tbfp-network` and `eilA101-2`; they
  now report TimeLimit.
- **A pass that stopped to restart no longer claims to be optimal.** The serial search
  left its status as it stood when it broke off to restart with nodes still open. The
  restart loop discarded it, but a pass that settled its model is now the answer rather
  than a reason to restart, and that exposed it: `h80x6320d` reported an optimum of 6386
  against MIPLIB's 6382. The search also asks whether to restart only of a node it would
  solve, so a root whose cuts had closed the gap ends the search instead.
- **Feasibility jump no longer panics on crossed bounds.** A column whose bounds arrive
  crossed by rounding, `[25, 24.999999999999986]` on `h80x6320d`, made `f64::clamp`
  panic.
- Separating implied-bound cuts reads each clique once rather than once per column in
  it. The cuts are the same.
- **The simplex reads the clock often enough on large LPs.** It read it every 256
  pivots whatever the model's size, and a pivot on `neos-3402454-bohle` takes about a
  tenth of a second, so half a minute could pass between readings. The interval now
  shrinks with the LP's size, down to every pivot.
- **A phase 1 that never ended on wide-ranging columns.** The primal ratio test leaves
  out rows whose entry is too small to pivot on, and left them out of limiting the step
  as well, so a step could push a feasible variable in such a row out of bounds. On
  `leo1`, whose columns run from 1 to 9e7, phase 1 flipped one binary back and forth
  for a million iterations; its relaxation now solves in 1103, and `leo2`'s in 1956.
  Where the step was already feasible nothing changes.
- A root relaxation that ran out of iterations before the deadline reported
  `NodeLimit`, a limit nobody had set. It now keeps solving until the deadline, and
  reports `TimeLimit` if that comes first.

### Performance

- **Improvement sub-searches no longer enumerate rows.** Each RINS, RENS and reduced
  cost neighbourhood search runs the reductions again on its own model, and with them
  the enumeration of short binary rows, which on dense knapsack rows gives up on every
  row after the work is spent. Three such searches spent 16 ms of a 48 ms solve of a
  random 30-by-30 BILP enumerating and found nothing. The solve of the original model
  still enumerates, unchanged. On six random BILPs of 30 to 50 variables, one thread,
  the solve takes 10 to 39% less time (`max_30var_30con` 49 ms to 30 ms).

- **A node's two children share the factors of its basis.** The LP kept the
  factorizations of recent bases, but a solve that started from one took it out, so
  the second child of a node, and the second probe of a strong-branching pair, always
  refactorized. The solve now takes a copy and keeps the entry. The tree searches
  about 30% more nodes in the same time; over fifty MIPLIB instances at 80 seconds on
  twelve threads it closes 31 against 32 (the one lost, `neos-1171448`, varies from
  run to run) and finds better incumbents on `hypothyroid-k1`, `n5-3`, `timtab1` and
  `drayage-25-23`.
- **Node LPs perturb their costs on every model, and a perturbed solve stops at the
  cutoff.** Perturbation was kept to models where at least a tenth of the columns
  carry a cost, so on one with few costs a stalled node handed over to the primal
  method, which proves an infeasible node slowly: `app1-1` at one thread spent 33 of
  its 40 seconds of node LP in infeasible nodes and searched 431 nodes. A perturbed
  solve, though, never stopped at the incumbent's cutoff, since the objective it
  climbs is the shifted one. When that passes the cutoff the solve now asks what the
  real costs prove at its basis, the bound HiGHS computes the same way, and stops if
  it is past. `app1-1` then searches 1834 nodes. Over fifty MIPLIB instances at 80
  seconds on twelve threads it closes 32 against 31, gaining `neos-1582420` and
  `nw04` and losing `dano3_3`.
- **MIR aggregation looks up its cancelling rows once per round.** Which row
  cancels a continuous column depends only on the column, the sign it carries and
  the rows already summed, but it was searched for afresh from every starting row,
  reading the column's whole length each time. The shortest few tight rows per
  column and sign are now kept for the round, which gives the same cuts: `app1-1`,
  with continuous columns in 1225 of its 3649 rows, cuts the same 39 root rounds in
  3.9 seconds rather than 15.0, and closes at 80 seconds on twelve threads, which
  it did not; `rd-rplusc-21` spent 43 seconds on its one round, past an 80 second
  limit to 90, and now 0.4. Over fifty MIPLIB instances at 80 seconds it closes 33
  against 32 and loses none.
- **Columns whose bounds have met leave `reduce` together.** Taken out one at a
  time, each entry was found in its row by a linear search: `square47` fixes 59297
  columns out of rows averaging 444 entries and spent 148 seconds in presolve and
  `reduce`, now 12; `square41` 63 to 9. Both ran far past an 80 second limit (185
  and 110 seconds), now 101 and 89, most of the rest being the reading of the file.
  The reduced models are the same.

- **Propagated RENS also where the root found a poor point.** HiGHS runs its RENS at
  the root whatever it holds; here it runs after the root RINS rounds, where the gap
  is still above 1% and the chain has not run it already. After RINS rather than
  before, since on `cbs-cta` RINS takes the pump's point to the optimum at once and
  RENS ahead of it spent 25 seconds on a worse one. Over 50 instances at 80 seconds on
  twelve threads (the 31 closed and 19 HiGHS closes that this does not), run
  alternately with the build before: 34 closed against 31, none wrong.
  `neos-1171448` closes in 37 seconds, `swath1` in 19, and `air05` in 72;
  `neos-960392` ends at -232 where it ended at -181, against -238.
- **RENS as HiGHS runs it, where the relaxation's box holds no point.** When fixing
  every integer the root relaxation leaves integral gives a sub-model with no point,
  the integers are instead fixed one at a time at the relaxation's values, the most
  locked first, each fixing propagated, until 60% are decided; the rest keep their
  whole domains. A sub-model proved empty is tried again deciding 30%, then 15%.
  Inside that sub-search the same is done again, ahead of the dive, pump and jump,
  two levels down, as HiGHS's sub-MIPs run RENS of their own.
  `nursesched-sprint02` closes in 56 seconds at 80 on twelve threads, where it held
  270 against an optimum of 58. Over the 89 instances of the 240 that close or end
  with no point, five more end with one, `piperout-08` and `piperout-27` at their
  optima, and `istanbul-no-cutoff`, `neos-3216931-puriri` and `traininstance6`; none
  closed before fails to close, and `ns1208400` goes from 2.5 to 5.5 seconds.
- **A column out of an inequality that holds with equality at an optimum.** HiGHS's
  aggregator, for one-sided rows: a continuous column whose bounds its rows imply
  has a reduced cost of zero at every dual solution, and when that, with the signs
  of its other rows, forces the row's dual to the sign the row gives it anyway, the
  row can be an equation without changing the optimum of the LP left with the
  integers fixed, whatever they are; the column then comes out of it. One row at a
  time, on the model the last one left, and only where a column comes out.
  `CMS750_4` goes from 13384 rows and 10198 columns to 12831 and 9901, against
  HiGHS's 12825 and 9895; `map10` and `map16715-04` from 29062 columns to 16166.
  Fourteen of the 240 instances reduce differently. On those, no closure changes;
  `neos-873061` ends at 128.37 where it ended at 12964 (the optimum is 113.66), and
  `trento1` at 4.65e7 where it ended at 1.79e7, RENS ending elsewhere. Presolve
  takes no more than 0.6 s longer on any of the 240.
- **Facing inequalities made one equation, and integer columns substituted on a
  small pivot when it divides exactly.** Two rows that are multiples of one another
  and pin their sum to one value become that equation, which the doubleton rule can
  then take a column out with. On `CMS750_4` some 1500 pairs `t_a - t_b >= d`,
  `t_b - t_a >= -d` become equations and as many time columns go, leaving 13384
  rows and 10198 columns, where HiGHS's first pass reaches the same 13384 and
  10198. Parallel rows that make no equation are left alone: merged, a facing pair
  with room between cost `neos-5107597-kakapo` its point, and dropping exact
  duplicates left `dano3_3`'s root unfinished at 80 seconds, where it had closed in
  61. Separately, an integer column defined by an
  equation whose other entries are integer multiples of its own was refused
  substitution when its coefficient was under a hundredth of the row's largest; the
  division is exact, so that rule no longer applies to it. On `rococoC10-001000`,
  123 general integers, each a sum of binaries with coefficients in the tens of
  thousands, go, leaving 618 rows and 2443 columns against HiGHS's 576 and 2442.
  The feasibility jump finds a point on `CMS750_4` in 0.8 s and on
  `rococoC10-001000` in 0.1 s; neither had one before. On the 62 instances whose
  root solves but which ended with no point, 26 now have one, against 24. The
  instances that close still close, `neos-860300` aside, whose reduced model is
  unchanged and which takes from 39 to 83 seconds from one run to the next.
- **A second feasibility jump, HiGHS's, taking turns with the first.** The search
  Luteberget and Sartor describe, as HiGHS runs it: each column keeps one candidate
  move whose score is updated for a constant cost per entry as other columns move;
  moves are chosen from a sample of the improving ones; and at a local minimum the
  violated rows' weights go up and a column from one of them moves anyway. The older
  search recomputes every touched column's move and always takes the best one. It
  never moves uphill. HiGHS finds its first point on `brazil3`, `CMS750_4`,
  `rococoC10-001000`, `app1-1`, `ns1830653` and `academictimetablesmall` by this
  search, in under four seconds, and the older one found nothing on any of them in
  the full solve. The two now alternate restarts, and the run beside the root gets
  four times the work it had. Each finds points the other does not (the older one
  finds `neos-950242`, `s250r10` and `neos-3004026-krka`). On the 62 instances whose
  root solves but which ended with no point, 24 now have one, against 14, and none
  lost one. The 30 that close still close.
- **RENS at the root, where the root heuristics find nothing.** Every integer column
  the root relaxation leaves integral is fixed there, every fractional one is held
  between the integers either side, and what is left is searched as a sub-MIP. When
  that sub-model has no point, the columns sharing a row with a free one are freed
  too, at most twice, while half the integers stay fixed. On the 62 instances whose
  root solves but which ended with no point, it finds the first point on
  `milo-v12-6-r2-40-1` and `uccase9`. Most of its sub-models hold no point at all,
  and it spent at most 18 seconds on any instance. The 30 instances that close still
  close.
- **MIR aggregation reads each row's activity once per round.** It recomputed the
  activity of every row holding the column it was cancelling, at every step, and on
  `app1-2` one separation round took 28 seconds. The first round now takes 0.02
  seconds, and the cuts are the same. Its later rounds still take up to 14 seconds,
  scanning the rows of columns that sit in thousands of them.
- **The root cut loop keeps to its share of the run.** A round's re-solve used to run
  until the run's deadline, and on 4 of 6 instances examined that took the whole run:
  `neos-950242`'s first round added 10 cuts to a root solved in 1645 pivots and then
  spent 47000 pivots and 59 seconds without finishing. The heuristics and the tree
  were never reached. Its dual method stalled and handed over to the primal method,
  without perturbing its costs, because the objective is on few columns; a cut
  round's re-solve now perturbs them anyway, and takes 133 pivots. Each re-solve is
  also held to the loop's share and to 10000 pivots or twice the root's, whichever
  is more, and the loop stops once five rounds have moved neither the bound nor the
  count of fractional columns, after its first third of the share.
  `neos-5107597-kakapo` had cut 38 rounds at an unchanged bound.
- **Feasibility jump also runs on its own thread from the start of the solve,** with
  three or more threads. Until the root is solved and cut, the other threads have
  nothing to do, and the heuristics after the root reach jump last: `neos-950242`
  waited 33 seconds for a point jump finds in one. Its point is used only where the
  root's other heuristics find none, since a poor early point sends the search
  elsewhere: given to the tree beside theirs, it took `neos-860300` from 41 seconds
  to anything between 42 seconds and unsolved at 80.
  With both changes, 12 of the 62 benchmark instances whose root relaxation solved
  without any feasible point in 80 seconds on 12 threads now have one, among them
  `neos-950242`, `net12`, `rmatr200-p5` and `s250r10`; none of them closes yet. The
  30 that closed still close, and 10% faster by geometric mean: `cbs-cta` in 21
  seconds against 37, `neos-827175` 41 against 70, `neos-787933` 30 against 51.
- **An interior-point method races the simplex methods at the root.** With three or
  more threads, a Mehrotra predictor-corrector method runs beside the primal and dual
  simplex methods on the root relaxation, and whichever finishes first is used. It
  factors the normal equations with a supernodal sparse Cholesky under an approximate
  minimum degree ordering, or factors their column form when that is smaller, as on
  models with far more rows than columns. A crossover then turns its point into a
  basis: it crashes the columns the point has off their bounds into a basis, pushes
  the remaining ones onto bounds, moves the duals until every basic reduced cost is
  zero, and finishes with a short warm simplex solve. Of the 61 benchmark roots that
  neither simplex method solves in a minute, it solves 22 in two minutes, among them
  `s100` and `s250r10`, which HiGHS's simplex and interior-point methods both fail to
  solve in two minutes; `bab6` takes 25 seconds and `neos-3988577-wolgan` 17.
  At 80 seconds on 12 threads it gets 8 of those 22 through the root where the run
  without it does not: `bab6`, `map16715-04`, `neos-3988577-wolgan`, `neos-873061`,
  `nursesched-medium-hint03`, `sing44`, `thor50dday` and `uccase12`. It costs none
  of them a root it reached before. `--no-root-interior` turns it off.
- **The interior-point method also runs on one and two threads.** On two, it shares
  the primal method's thread: the primal for an eighth of the first share, then the
  interior-point method, then the primal again, against the dual on the other thread.
  On one, it runs between the dual and the primal on half of what is left of the
  share. Over the 240 benchmark roots, one thread each, the first share then finishes
  about 199 on two threads where it finished 188, and 195 on one where it finished
  179. On 68 instances at 80 seconds, the root is reached on 11 more on one thread and
  12 more on two, `thor50dday`, `neos-3988577-wolgan` and `uccase12` among them, with
  none lost and no wrong answers. The primal's short first turn keeps easy roots as
  they were: without it, `p200x1188c`'s root went to the crossover's vertex and the
  run from 9 seconds to 40.
- **The root relaxation is solved by the dual method first.** Its costs are perturbed
  from the first pivot, whatever they are, and a model whose costs point at bounds its
  columns lack is boxed for it and finished warm without the box. Over MIPLIB's 240
  benchmark instances, root relaxations alone on one thread, the dual method takes 0.49
  of the primal's time where both finish: `neos-827175`'s takes 6191 pivots and 4
  seconds against 80128 and 56, `graph20-20-1rand`'s 1403 against 83203. It has models
  it wanders on, so it gets one and a half pivots per row and column before the primal
  method starts afresh. With this and the other entries here, the 240 at 80 seconds
  on 12 threads close 30 against 23, with no wrong answers: `dano3_3`,
  `neos-1122047`, `neos-1582420`, `neos-2987310-joes`, `neos-787933`, `neos-827175`,
  `neos-860300` and `ns1208400` close, and `neos-3381206-awhea`, whose root bound
  lands either side of an integer by chance, no longer does.
- **Solves skip the zeros of sparse vectors.** The basis solves find which positions a
  right-hand side can reach before doing any arithmetic, and the simplex loops that
  read the results read only those, where they read every row before. A dual pivot on
  `neos-1122047`, 57791 rows, goes from 3.1 to 0.8 milliseconds, on `unitcal_7` from
  2.9 to 0.7; small models are unchanged.

General MIP, which the pure binary set does not exercise. Measured on instances from
MIPLIB 2017's benchmark set that HiGHS and SCIP both close in seconds, at thirty
seconds on one thread.

- **Feasibility jump moves general integer and continuous columns.** It was binary
  only, declining any model with a general integer and leaving continuous columns where
  they started; now each such column jumps to the value in its range that minimises the
  weighted violation of its rows. It finds a first point in under three seconds on
  `neos-3381206-awhea`, `neos-1582420`, `neos-860300`, `app1-1` and `neos8`, none of
  which had one. Binary columns flip as before.
- **RINS at the root**, as soon as there is an incumbent, and not only every 500 nodes:
  the models with a poor first point are often the ones whose nodes are slow enough
  never to reach 500. Its neighbourhood is searched with the fixed columns removed from
  the model rather than pinned in it. `beasleyC3` goes from 1783 to 807 against an
  optimum of 754, and `neos-860300` from no point to 4161 against 3201.
- **MIR cuts from equality rows, from rows combined to cancel continuous columns, and
  from rows whose columns sit away from zero.** Equalities were skipped, which left a
  network model's node balances uncut; combining rows is the aggregation of Marchand and
  Wolsey; and a column with a nonzero lower bound, every time variable of a scheduling
  model, is now measured from its nearer bound instead of keeping its row out.
  `sp150x300d` closes at the root, 35 to 69, the optimum; `exp-1-500-5-5` closes where
  it ended at a 48.6% gap; `neos-3381206-awhea` closes at 453.
- **MIR puts idle fixed-charge arcs on their binaries.** A continuous column with a
  variable upper bound was substituted only when strictly nearer that bound than zero,
  and an arc carrying nothing with its binary off is at both at once, so every idle arc
  stayed as flow and the cuts read `y + x'/2 + ... >= 1`, which the next relaxation
  escapes by moving the flow. Ties now go by the coefficient's sign. `p200x1188c`'s root
  goes from 7954 to 15078, the optimum, and the model closes in 6 seconds at 60 on 12
  threads; `cbs-cta` closes in 29; `h80x6320d` ends at a 1% gap where it ended at 17%.
- **Factorizing a basis of mostly logicals is linear rather than quadratic.** The
  column singletons a basis starts with are pivoted in one sweep before the Markowitz
  elimination, which took them one at a time and rebuilt every column each one's row
  touched. On `neos8`, 46324 rows, a factorization took 1.5 seconds; the root relaxation
  goes from 52 seconds to 3.7, and the model now closes.
- **A warm dual solve stalled on zero ratios perturbs its costs** before handing the
  node to the primal method. After ten pivots in a row at a zero ratio, each nonbasic
  column's cost is shifted slightly onto the side its bound needs, the dual method runs
  on for a bounded spell, and the true costs come back at the end. Only on models where
  at least a tenth of the columns carry a cost; on nearly flat objectives it invented
  one and spent its spell optimizing it. Over the warm child solves of a fixed probe,
  pivots fall to 0.84 and time to 0.80 of what they were: `nursesched-sprint02` from
  736 pivots a child to 50, `n2seq36q` from 424 to 123, `neos-1171448` from 217 to 63.
  Timed searches are mixed.
- **Reduced costs are carried across pivots** instead of recomputed. Both simplex
  methods solved for the duals and priced every column afresh each pivot, a BTRAN and
  a pass over the whole matrix; they now update them from the pivot row, which is
  formed from the rows of the matrix it touches, and recompute them only at a
  refactorization. Optimality and infeasibility are still decided on duals computed
  from scratch. Devex reads the same pivot row instead of forming its own.
- **The LU factors are kept in both orientations**, so that every triangular solve
  skips the zeros of its right-hand side; FTRAN through `U` and BTRAN through `L'`
  read every entry of the factor whatever they were given.
- **Pivots go into the factors as Forrest-Tomlin updates**, not into an eta file
  every BTRAN replays whole. An update that would eliminate with a multiplier above a
  hundred is refused and goes into the eta file as before. The pivot element is now
  compared between the entering column and the pivot row on every pivot, and the
  basis refactorized when they disagree past 1e-7.

  Together, on the root relaxations of the 41 benchmark instances HiGHS closes within
  a minute and this solver does not, the 33 that finish take 0.58 of the time they
  did (geometric mean), 333 seconds in all against 588: `hypothyroid-k1` 103s to 39,
  `qap10` 35 to 17, `nursesched-sprint02` 13.5 to 5.4, `dano3_3` 75 to 40. Every
  optimum is unchanged. Three, `ex10`, `physiciansched6-2` and `unitcal_7`, still do
  not finish in 150 seconds.
- **Pricing and the ratio tests read state carried per column and per row.** Which
  side of its bounds each nonbasic sits on, and how far each basic variable is outside
  its bounds, are now updated as pivots change them instead of being worked out from
  the status and bounds at every scan. The primal method's pricing scan had been a
  third of its own time on `neos-827175` and `dano3_3`. On the 29 of the 41 above whose
  root relaxations finish in five seconds, root time falls to 0.90 with the same
  pivots; `neos-827175` 54s to 44, `dano3_3` 45 to 38. Child solves are unchanged.
- **A warm start whose factors are not cached no longer factorizes the all-logical
  basis** only to discard it at the refactorization that follows. Factors from a
  refactorization that failed are no longer put in the cache under the basis they do
  not belong to.

  Over the 240 benchmark instances at 80 seconds on 12 threads, 24 close against 23,
  `neos-1582420` the new one. Root cuts depend on which optimal vertex the relaxation
  ends at, and the new engine ends at different ones: `neos8` now takes 27 seconds
  against 7, its first cut round leaving the bound where it was instead of closing the
  gap, while `neos-911970` and `neos-860300` end with better bounds and
  `neos-4738912-atrato`, `swath3` and `neos17` with worse.

### Benchmarks

- The pure binary MIPLIB set, 140 instances at sixty seconds, rerun with every answer
  checked against MIPLIB's solution file: 51 closed at sixteen threads (HiGHS 46, SCIP
  45, CBC 30, Gurobi 94) and 47 at one thread with the 0.4.0 build (HiGHS 39, SCIP 41,
  CBC 31, Gurobi 81). Optima agree with MIPLIB's to within the default 1e-4 gap. The
  results are in `docs/baselines/binary-2026-10-23.json` and the README.
- `bench/benchmark_set.py` runs MIPLIB 2017's 240 benchmark instances and checks each
  answer against MIPLIB.
- MIPLIB 2017's 240 benchmark instances at 80 seconds on twelve threads, the 60
  seconds of Mittelmann's runs scaled to this machine, which runs HiGHS 1.33 times
  slower than his: 23 closed, none wrong, and no run past 82.2 seconds. The check now
  also counts a bound that passes MIPLIB's optimum as wrong. `ex10`, which closes in
  about 26 seconds, ran out of time in two of seven runs with its root relaxation
  unfinished, for reasons not yet found. The results are in
  `docs/baselines/benchmark-2026-10-25.json`.

## 0.4.0

Over this release the pure binary MIPLIB set used to track progress, 140 instances at
sixty seconds and sixteen threads, went from 22 closed to 36. For comparison on the
same run: HiGHS 46, SCIP 45, CBC 30.

### Changed behaviour you will notice

- **Root cut separation is on**, at 50 rounds of 64 cuts (`cut_rounds`,
  `cuts_per_round`). It doubles the time on generated knapsack and covering models
  that solve either way, and decides whether a MIPLIB instance is solved at all:
  `nexp-50-20-1-1` from a 47.3% gap to optimal in 1.3s.
- **A conflict-driven search runs beside the tree** on the pure binary part of a model
  (`cdcl`, `--no-cdcl`), on its own thread. Its points prune the tree and its proof
  ends the solve: the `easter_monster` sudoku from 2.4s to 14ms.
- **Doubleton aggregation is on** (`aggregate`, `--no-aggregate`), with a postsolve.
- **Node propagation, reduced cost fixing, restarts and the LP-free feasibility jump**
  are on by default; see the new options below.
- An LP file's variable with no `Bounds` entry is read as `[0, inf)`, as the format
  says, not as free; a bound at `1e30` or beyond reads as infinite.
- `search::Options` has new public fields, so code that spells every field out needs
  `..Options::default()`.

### Added

- `search::solve_with` and the `Separator` trait: rows supplied while the search runs,
  asked for at the root, at every node, and of every point before it may become the
  incumbent. It serves as a cut callback and as lazy constraints at once. A clique
  partitioning model whose 52000 transitivity rows are left to the separator solves in
  one call rather than in an outer loop of whole MIP solves.
- `Lp::fit`, `BasisState::without_rows` and `lu::Scratch`.
- Python: `Model.optimize(callback)` with gurobipy's callback API for lazy constraints
  and cuts: `GRB.Callback.MIPNODE` and `MIPSOL`, `cbGetSolution`, `cbGetNodeRel`,
  `cbLazy`, `cbCut` and `cbGet`, the `LazyConstraints` parameter, `model.Params`, and
  attributes set on the model for the callback to read (`model._vars`). The same
  lazy-constraint script returns Gurobi's answer under either module.
- `presolve::presolve_with`, which can leave out the reductions that fix a column by
  its cost.
- `Problem::to_lp`, the LP writer, in the core crate rather than private to the
  Python module, and `Problem::from_text`.
- Cut families: mixed-integer rounding with variable bound substitution, mod-2 cuts
  that combine rows, clique cuts from a conflict graph over literals, and rows
  aggregated through the bounds the model implies.
- Heuristics: fixing with propagation, a feasibility jump that needs no relaxation,
  the corners of the box, searches over the neighbourhood the root's reduced costs
  would fix and over the model rewritten through its implied bounds.
- Reduced cost fixing at the root and as the incumbent earns more, restarts on the
  model those fixings leave, and a stalled root relaxation restarted from a perturbed
  one.
- Optional, off by default and documented with what they were measured to be worth:
  symmetry handling by orbital branching (`symmetry`), root probing, rapid learning,
  and conflict analysis.
- CLI flags for each of them: `--no-node-propagation`, `--conflict-analysis`,
  `--root-probing`, `--rapid-learning`, `--no-aggregate`, `--no-cdcl`,
  `--jump-moves`, `--symmetry` and `--min-orbit`; `relax --dual` enters the
  relaxation through the dual method.
- Modules `aggregate`, `cdcl`, `compact`, `propagate` and `symmetry`.

### Python

- Packaged for PyPI as `ripsolve`, so `pip install ripsolve` works once a release is
  tagged: one abi3 wheel per platform for every CPython from 3.9, built, tested and
  published by CI on a version tag.
- `addLConstr`, `GRB.LESS_EQUAL`, `GREATER_EQUAL` and `EQUAL`; attribute names ignore
  case as gurobipy's do; and the model reads variable and constraint attributes as
  lists, `model.X`.

### Performance

- Refactorization is triggered by what the eta file has cost against what the last
  factorization cost, not by the eta file's size against the factors'. With the
  factorization's working memory kept between calls, root relaxations over the cached
  MIPLIB set are 25% faster by geometric mean on those taking half a second or more,
  identical in value on all 128 both finish, and five more finish inside 20 seconds.
- Dropping a slack cut at the root keeps the basis instead of re-solving cold, in the
  ageing and in the final purge.
- Warm-started dual solves price their leaving row by steepest edge
  (`Options::warm_steepest_edge`, on by default). Over the cached MIPLIB set at thirty
  seconds it closes `n9-3` and `ex9` and is 12% slower by geometric mean on the 32
  instances both settings close.
- The factorization no longer searches a column for rows it already holds, which was
  quadratic on a basis that fills in: `cod105`'s relaxation from 57.8s to 9.0s.
- The cut loop grows its model and warm-starts instead of rebuilding and solving cold,
  and its final purge is bounded.
- A stalling relaxation switches itself to devex pricing, and Bland's rule is left
  after a short spell.

### Correctness

- Fixing with propagation decides only binaries, and returned general integer columns
  at their fractional relaxation values; nothing downstream checked integrality.
  `neos-3381206-awhea` was reported optimal at 452 against an optimum of 453, and
  `neos-3024952-loue` optimal at a different wrong value on each run.
- An LP built for a round of root cutting did not inherit the flag the search beside
  the tree raises when it proves its point, so cutting ran on after the answer was
  known: `bnatt400` took 28 seconds where it takes 1.5.
- An integral node's incumbent is scored from its rounded point, as the root's is,
  rather than from the relaxation's objective.
- Failing to factorize a basis no longer proves a model infeasible, and neither does
  phase 1's arithmetic noise: `supportcase4` and `gasprod1-2` had been reported
  infeasible.
- The ratio test refuses a pivot negligible within its column, which on `neos-850681`
  took the basis inverse to entries of 1e15.
- A column no row constrains is no longer fixed at an infinite bound.
- A search that proved no bound reports no gap, where it reported 0.0000%, and nodes it
  skipped count against the bound it reports.
- The incumbent survives a root relaxation that does not finish.
- Mod-2 separation no longer lists a column twice when rows cancel it part way through
  a combination, which produced a cut that removed the optimum.

## 0.3.0

Neither 0.2.0 nor 0.1.x is affected by the correctness fixes below in the sense that
matters: they were wrong, and this release is where they stop being wrong.

### Changed behaviour you will notice

- **The default optimality gap is now `1e-4`, not zero.** Every established solver
  stops there, and proving the last ten-thousandth of a percent can cost more than
  everything before it: MIPLIB's `app2-1` reaches a 0.0006% gap almost at once and then
  cannot close it, running out a sixty second clock with the answer already in hand. At
  `1e-4` it finishes in about a second. Pass `--gap 0`, or set `gap_tolerance` to zero,
  to demand a proof.
- **Node-local cut separation is on**, at one node in ten. It shrinks trees where root
  cutting did not: `v064c200` 2690 nodes to 2116, `mkp_200` 72150 to 63896.
- **Root cut separation stays off** (`--cut-rounds N` enables it). It is worth turning
  on for knapsack-structured models.
- **MPS files with sections that change the model are refused** rather than read with
  the section dropped: `INDICATORS`, `SOS`, `QUADOBJ`, `QMATRIX`, `QCMATRIX`,
  `LAZYCONS`. Reading one before produced a confident answer to a different model.

### Correctness

- An MPS `INDICATORS` section was silently skipped, leaving conditional constraints
  standing unconditionally. MIPLIB's `cvrpsimple2i`, optimum 34, was reported infeasible.
- A failed factorization was reported as `Infeasible`. Failing to factorize a basis says
  nothing about whether a feasible point exists; `hypothyroid-k1` came back "Infeasible"
  where it is solvable.
- A free column displaced during singular-basis repair was parked at its upper bound,
  which for a free column is infinity.
- Time limits are now honoured during factorization and basis repair. Both are single
  operations that increment no iteration counter, so a deadline expiring inside one went
  unnoticed: a five second limit ran for 193 seconds on a 255386-row model.

### Performance

- Presolve pins singleton columns whose objective and single row agree on a direction.
  `neos-3048764-nadi` goes from a sixty second timeout to optimal in 0.33s at one node.
- Factorizing the all-logical starting basis was quadratic in the row count: 65 seconds
  for a 255386-row diagonal, now 50 milliseconds.
- Bland's rule is now left after a short spell and re-entered with escalation, rather
  than running an entire solve. `neos-555001`'s relaxation goes from 116953 pivots to
  4841.
- Cuts are selected by efficacy and orthogonality, aged out, and purged when slack.
  `mkp_200` with cutting on goes from 48.2s to about 10s.

### Added

- `model::Builder` assembles a model a column and a row at a time, in the sense you ask
  for, rather than filling `Problem`'s fields and negating a maximization by hand.
- `--values none|nonzero|all` prints solution values one per line, and `--solution PATH`
  writes them to a file.
- `--cuts-per-round` and `--local-cut-frequency`.

### Breaking

- `lu::Singular` is now `lu::FactorError`, with an `OutOfTime` variant.
- `BasisError` has an `OutOfTime` variant.
- `Lu::factor` and `Basis::refactorize` take a deadline.
- The CLI's `--no-cuts` became `--cut-rounds N` (0.2.0).

## 0.2.0

Never published.

## 0.1.1

Allocation reductions in the LU factorization.

## 0.1.0

First release: LP and MPS readers, presolve, cover and Gomory cuts, pseudocost
branching, primal heuristics, sparse LU, best-bound search, parallel tree search, and a
`gurobipy`-shaped Python module.
