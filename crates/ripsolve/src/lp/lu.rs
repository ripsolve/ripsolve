//! Sparse LU factorization of a basis matrix, with Markowitz pivoting.
//!
//! The dense explicit inverse this replaces costs `O(m^2)` per solve and `O(m^3)`
//! to rebuild. At `m = 1000` the rebuild alone is ~10^9 operations every 50 pivots,
//! which measured out at 0.2 seconds per branch-and-bound node, 53x slower per
//! simplex iteration than a leading commercial solver on the same model.
//!
//! # Pivot choice
//!
//! Pivots are chosen by the Markowitz criterion: among the remaining entries,
//! minimize `(r_i - 1) * (c_j - 1)`, the number of positions the elimination could
//! turn nonzero. That single rule subsumes the special cases, a column singleton
//! scores zero and is taken immediately, so an LP basis's large triangular part
//! (every logical variable contributes one) is peeled off without any separate
//! triangularization pass.
//!
//! Sparsity alone is not safe, so a candidate must also satisfy a relative
//! threshold, `|a_ij| >= tau * max|a_.j|`. Pure Markowitz would happily pivot on an
//! arbitrarily small entry and produce enormous multipliers.
//!
//! The search is bounded: it examines columns in increasing order of count and
//! stops once a pivot cannot be beaten. Searching every remaining entry at every
//! step would itself be quadratic.

use crate::lp::hvec::HVec;

/// The factorization `P B Q = L U`, with `L` unit lower triangular.
///
/// Both factors are held flat, one array of entries with a start offset per pivot
/// step, rather than as a vector per step. A factorization produces its steps in
/// order, so flat storage is what it writes naturally, and a vector per step was two
/// allocations per row of the basis every time it was refactorized.
#[derive(Clone)]
pub struct Lu {
    m: usize,
    /// Original row index of pivot `k`.
    prow: Vec<usize>,
    /// Basis position of pivot `k`.
    pcol: Vec<usize>,
    /// `prow` and `pcol` inverted: the step each row and each basis position is
    /// pivoted at.
    row_step: Vec<usize>,
    col_step: Vec<usize>,
    /// `L` by pivot step, in permuted index space: step `k`'s entries are
    /// `l_entries[l_start[k]..l_start[k + 1]]`, each `(k', multiplier)` with `k' > k`.
    l_start: Vec<usize>,
    l_entries: Vec<(usize, f64)>,
    /// `U` by pivot step, in permuted index space, laid out the same way: `(k', value)`
    /// with `k' > k`.
    u_start: Vec<usize>,
    u_entries: Vec<(usize, f64)>,
    /// Diagonal of `U`.
    diag: Vec<f64>,
    /// The same factors the other way round: `U` by column, each `(k', value)` with
    /// `k' < k`, and `L` by row, each `(k', multiplier)` with `k' < k`.
    ///
    /// Each triangular solve has a form that scatters a finished entry into the ones
    /// after it, and so skips the entries that are zero, and a form that gathers every
    /// entry into each one as it is reached, and so reads the whole factor whatever the
    /// right-hand side. Held one way only, FTRAN's pass through `U` and BTRAN's through
    /// `L'` were the gathering kind. The vectors a simplex solves for are mostly zero,
    /// 46 nonzeros in a right-hand side of 131991 on `ns1116954`, so holding both
    /// orientations lets all four passes skip.
    ut_start: Vec<usize>,
    ut_entries: Vec<(usize, f64)>,
    lt_start: Vec<usize>,
    lt_entries: Vec<(usize, f64)>,
    /// What Forrest-Tomlin updates have done to `U` since the factorization, if any;
    /// see [`Lu::replace`]. `None` is the factors as produced, solved by the plain loops.
    updated: Option<Box<Updated>>,
    /// What producing these factors cost, in the units [`Lu::cost`] describes.
    cost: usize,
}

/// `U` as Forrest-Tomlin updates have left it, over the factors as produced.
///
/// An update replaces one column of `U` with a new one and eliminates the row of the
/// same step, which moves that step to the end of the triangular order. Neither the
/// flat factors nor their order are rewritten for it: entries that leave `U` are marked
/// dead, the new columns are appended to `spikes` with their rows' copies in
/// `row_extra`, and `order` says which way round the steps now go. A refactorization
/// discards all of it.
#[derive(Clone)]
struct Updated {
    /// The steps in triangular order; a step moved to the end leaves `usize::MAX`
    /// behind.
    order: Vec<usize>,
    /// Each step's slot in `order`.
    slot: Vec<usize>,
    /// The step whose column sits at each basis position: `pcol` inverted.
    step_of: Vec<usize>,
    /// Entries no longer in `U`, by id: an entry of the factors is identified by its
    /// index in `u_entries`, a spike entry by `u_entries.len()` plus its index in
    /// `spikes`.
    dead: Vec<bool>,
    /// The id of each entry of `ut_entries`.
    ut_ids: Vec<u32>,
    /// Steps whose column has been replaced, with where the replacement is in
    /// `spikes`.
    column: Vec<Option<(u32, u32)>>,
    /// Replacement columns, `(step, value)`.
    spikes: Vec<(usize, f64)>,
    /// Entries replacement columns put in each row, `(step, value, id)`.
    row_extra: Vec<Vec<(usize, f64, u32)>>,
    /// The row operations each update eliminated its row with, in order: the row's step
    /// and `(step, multiplier)` for each row subtracted from it.
    row_etas: Vec<(usize, Vec<(usize, f64)>)>,
    /// Scratch for an update.
    work: Vec<f64>,
    spike: Vec<f64>,
}

/// Why [`Lu::replace`] refused an update. The factors are unchanged.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Unstable;

/// Working memory for [`Lu::factor`], kept between factorizations.
///
/// A factorization's bookkeeping is a vector per row and a vector per column of the
/// active submatrix, and allocating them afresh cost more than the elimination on a
/// sparse basis: 160 microseconds to factorize the 1830-row identity, against 1.2
/// milliseconds for the basis an optimal vertex of the same model has. A simplex solve
/// refactorizes every few dozen pivots, so the memory is worth keeping.
#[derive(Default)]
pub struct Scratch {
    cols: Vec<Vec<(usize, f64)>>,
    row_cols: Vec<Vec<usize>>,
    row_nz: Vec<usize>,
    row_done: Vec<bool>,
    col_done: Vec<bool>,
    scatter: Vec<f64>,
    present: Vec<bool>,
    held: Vec<u32>,
    stamp: u32,
    updated: Vec<(usize, f64)>,
    buckets: Vec<Vec<usize>>,
    col_len: Vec<usize>,
    shortlist: Vec<usize>,
    pivot_col: Vec<(usize, f64)>,
    touching: Vec<usize>,
    row_pos: Vec<usize>,
    col_pos: Vec<usize>,
}

impl Clone for Scratch {
    /// Working memory, not state: a clone starts empty and grows its own.
    fn clone(&self) -> Self {
        Self::default()
    }
}

impl Scratch {
    /// Size every buffer for a basis of `m` rows and clear what the last factorization
    /// left, keeping the allocations.
    fn reset(&mut self, m: usize) {
        fn lists<T>(v: &mut Vec<Vec<T>>, len: usize) {
            v.truncate(len);
            for inner in v.iter_mut() {
                inner.clear();
            }
            v.resize_with(len, Vec::new);
        }
        fn fill<T: Clone>(v: &mut Vec<T>, len: usize, value: T) {
            v.clear();
            v.resize(len, value);
        }
        lists(&mut self.cols, m);
        lists(&mut self.row_cols, m);
        lists(&mut self.buckets, m + 1);
        fill(&mut self.row_nz, m, 0);
        fill(&mut self.row_done, m, false);
        fill(&mut self.col_done, m, false);
        fill(&mut self.scatter, m, 0.0);
        fill(&mut self.present, m, false);
        // Stamps only ever have to differ from the live one, so they carry over.
        self.held.resize(m, 0);
        fill(&mut self.col_len, m, 0);
        self.updated.clear();
        self.shortlist.clear();
        self.pivot_col.clear();
        self.touching.clear();
    }
}

/// The basis could not be factored.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FactorError {
    /// A basis position with no acceptable pivot; the caller should replace it.
    Singular { position: usize },
    /// The caller's deadline passed mid-factorization.
    ///
    /// Factorizing is one call however long it takes, and on a large basis that is
    /// long: 255386 rows of MIPLIB's neos-4754521-awarau took 166 seconds, during
    /// which the simplex had not begun and so had nothing to check a clock between.
    /// A five second limit ran for 193.
    OutOfTime,
}

/// Relative threshold a pivot must meet against the largest entry in its column.
///
/// Relative to the column maximum, which makes the test exactly invariant to column
/// scaling, both sides scale together. That is worth knowing before reaching for
/// equilibration: scaling the basis before factorizing was implemented and
/// measured, and changed nothing. It reduced the coefficient range of a badly
/// scaled basis from 2e15 to 8e1 and left the residual where it was (1.4e-7 against
/// 3.3e-7, i.e. marginally worse), because the pivoting was never scale-naive.
///
/// Two things it does not address, either:
///
/// - A basis of independently random wide-range entries cannot be equilibrated at
///   all. Diagonal scaling has 2m degrees of freedom against m^2 entries, so the
///   residuals measured in `scale_tests` are ill-conditioning rather than bad
///   scaling, and no scaling step will fix them.
/// - Scaling the whole *model* rather than the basis is a different thing and
///   remains untried. It is what production solvers do, and the benefit is that
///   feasibility and optimality tolerances then mean the same thing in every row,
///   which this, operating inside the factorization, never touches.
const PIVOT_THRESHOLD: f64 = 0.01;

/// Columns examined per pivot search before settling for the best seen.
///
/// Four was enough for a basis averaging one or two nonzeros per column, and far too
/// few for a dense one. On MIPLIB's hypothyroid-k1, whose basis carries 126000
/// nonzeros over 5195 rows, 92% of the solve is factorization, and the narrow search
/// settles on pivots in dense rows that then propagate work: 85.8 million column
/// eliminations, 149 columns touched per pivot against an average row of 24.
///
/// Widening it takes that relaxation from 295s to 174s and *reduces* the pivot count,
/// 19081 to 15389, so the pivots are better conditioned as well as sparser. Sixteen is
/// better still there, 167s, and worse on the sparse models, so eight is the balance.
///
/// The dense models in this solver's own range are unaffected either way: they are
/// small enough that a zero-cost pivot turns up before the width binds, and their node
/// and iteration counts do not move at all.
const MAX_COLUMN_SEARCH: usize = 8;

/// Elimination steps between clock reads during a factorization.
const FACTOR_CLOCK_INTERVAL: usize = 1024;

/// A factorization's cost in eta replays: per entry an elimination touches, and per
/// row of the basis.
///
/// Measured rather than reasoned, because the two sides of the comparison they feed run
/// at very different speeds per entry. An eta entry replays in about 1.5ns, a scatter
/// and a multiply. An elimination step costs about 10ns per entry it touches, the stamp
/// and the column rebuild included, and a factorization pays about 100ns per row before
/// it eliminates anything. Fitted on three bases, from 823 to 5904 rows: the clique
/// partitioning model behind `alta_divisions` (1830 rows, 56000 entries touched, 740us),
/// `cod105` (823, 248000, 2.6ms) and `air04` (5904, 220000, 2.6ms).
const FACTOR_ENTRY_COST: usize = 7;
const FACTOR_ROW_COST: usize = 70;

/// A spike entry at or below this is left out of `U`, as the factorization leaves out
/// the entries it computes that small.
const SPIKE_ZERO: f64 = 1e-12;

/// How far a Forrest-Tomlin update's new diagonal may stray, relative to its size, from
/// the value the determinant fixes it at before the update is refused; see
/// [`Lu::replace`].
const REPLACE_TOLERANCE: f64 = 1e-8;

/// The largest multiplier a Forrest-Tomlin update may eliminate its row with before it
/// is refused; see [`Lu::replace`].
///
/// The elimination has no choice of pivot, so a multiplier is whatever an entry of `U`
/// divided by its diagonal comes to, and the factorization's own threshold lets that be
/// a hundred. The error it carries compounds from one update to the next. Over random
/// sparse bases taking 1178 updates without a refactorization, the worst solve residual
/// was 1e-4 unbounded, 5e-6 at a bound of a thousand and 3e-10 at a hundred, where the
/// product form on the same pivots reached 1e-9.
///
/// Real bases cross a hundred far more often than random ones, every seven updates on
/// `piperout-27`, so a refused update must be cheap: it goes into the product form's
/// eta file, as every pivot did before, rather than forcing a refactorization, which
/// tripled that model's relaxation. Unbounded, `qap10`'s relaxation did not finish in
/// 150 seconds; bounded at a hundred it takes 19.
const MAX_MULTIPLIER: f64 = 100.0;

/// Share of the dimension a hypersparse pass may reach before it is done whole
/// instead; see [`Lu::ftran_h`].
const HYPER_REACH: f64 = 0.10;

/// Working memory for [`Lu::ftran_h`] and [`Lu::btran_h`], kept between solves. Held
/// zeroed and unmarked between them, which each solve restores on the way out.
#[derive(Clone, Default)]
pub struct SolveWork {
    w: Vec<f64>,
    mark: Vec<bool>,
    list: Vec<usize>,
    stack: Vec<usize>,
}

impl SolveWork {
    fn ready(&mut self, m: usize) {
        if self.w.len() != m {
            self.w.clear();
            self.w.resize(m, 0.0);
            self.mark.clear();
            self.mark.resize(m, false);
        }
        self.list.clear();
    }
}

/// The id, in `entries`, of each entry of the transpose [`transpose`] makes, in the
/// same order.
fn transpose_ids(m: usize, start: &[usize], entries: &[(usize, f64)]) -> (Vec<usize>, Vec<u32>) {
    let mut out_start = vec![0usize; m + 1];
    for &(k2, _) in entries {
        out_start[k2 + 1] += 1;
    }
    for k in 0..m {
        out_start[k + 1] += out_start[k];
    }
    let mut next = out_start.clone();
    let mut ids = vec![0u32; entries.len()];
    for (i, &(k2, _)) in entries.iter().enumerate().take(start[m]) {
        ids[next[k2]] = i as u32;
        next[k2] += 1;
    }
    (out_start, ids)
}

/// A triangular factor held by step, `entries[start[k]..start[k + 1]]` as `(k', value)`,
/// held the other way round: by `k'`, as `(k, value)`, each list in increasing `k`.
fn transpose(m: usize, start: &[usize], entries: &[(usize, f64)]) -> (Vec<usize>, Vec<(usize, f64)>) {
    let mut out_start = vec![0usize; m + 1];
    for &(k2, _) in entries {
        out_start[k2 + 1] += 1;
    }
    for k in 0..m {
        out_start[k + 1] += out_start[k];
    }
    let mut next = out_start.clone();
    let mut out = vec![(0usize, 0.0f64); entries.len()];
    for k in 0..m {
        for &(k2, v) in &entries[start[k]..start[k + 1]] {
            out[next[k2]] = (k, v);
            next[k2] += 1;
        }
    }
    (out_start, out)
}

impl Lu {
    /// Factors of nothing, a placeholder for a basis that has yet to be factorized.
    /// Solving with it is a bug; it exists so the first factorization has a slot.
    pub fn empty(m: usize) -> Self {
        Self {
            m,
            prow: Vec::new(),
            pcol: Vec::new(),
            row_step: Vec::new(),
            col_step: Vec::new(),
            l_start: Vec::new(),
            l_entries: Vec::new(),
            u_start: Vec::new(),
            u_entries: Vec::new(),
            diag: Vec::new(),
            ut_start: Vec::new(),
            ut_entries: Vec::new(),
            lt_start: Vec::new(),
            lt_entries: Vec::new(),
            updated: None,
            cost: 0,
        }
    }

    pub fn dimension(&self) -> usize {
        self.m
    }

    /// Factor the basis whose columns are given as `(rows, values)` pairs.
    pub fn factor(
        m: usize,
        columns: &[(Vec<usize>, Vec<f64>)],
        zero_tol: f64,
        deadline: Option<std::time::Instant>,
    ) -> Result<Lu, FactorError> {
        Self::factor_with(m, columns, zero_tol, deadline, &mut Scratch::default())
    }

    /// [`Lu::factor`], in working memory kept from an earlier factorization.
    pub fn factor_with(
        m: usize,
        columns: &[(Vec<usize>, Vec<f64>)],
        zero_tol: f64,
        deadline: Option<std::time::Instant>,
        scratch: &mut Scratch,
    ) -> Result<Lu, FactorError> {
        debug_assert_eq!(columns.len(), m);
        scratch.reset(m);
        let Scratch {
            cols,
            row_cols,
            row_nz,
            row_done,
            col_done,
            scatter,
            present,
            held,
            stamp,
            updated,
            buckets,
            col_len,
            shortlist,
            pivot_col,
            touching,
            row_pos,
            col_pos,
        } = scratch;

        // Active submatrix, column-major by basis position.
        for (col, (rows, vals)) in cols.iter_mut().zip(columns) {
            col.extend(
                rows.iter()
                    .copied()
                    .zip(vals.iter().copied())
                    .filter(|&(_, v)| v != 0.0),
            );
        }
        // Which columns touch each row. Entries may go stale; readers filter.
        for (j, col) in cols.iter().enumerate() {
            for &(i, _) in col {
                row_cols[i].push(j);
                row_nz[i] += 1;
            }
        }

        let mut prow = Vec::with_capacity(m);
        let mut pcol = Vec::with_capacity(m);
        // Collected in original index space; permuted once the order is known.
        let mut l_start = Vec::with_capacity(m + 1);
        let mut l_entries: Vec<(usize, f64)> = Vec::new();
        let mut u_start = Vec::with_capacity(m + 1);
        let mut u_entries: Vec<(usize, f64)> = Vec::new();
        let mut diag = Vec::with_capacity(m);
        l_start.push(0);
        u_start.push(0);

        // Entries the elimination reads or writes, for [`Lu::cost`].
        let mut touched = 0usize;

        // Column singletons first, all at once. A column with one entry pivots on it
        // with no fill and no arithmetic -- its L part is empty, and its U row is just
        // what the other columns hold in that row -- which is why Markowitz takes them
        // first anyway, at a cost of zero. Taken one at a time through the elimination
        // below, though, each one rebuilds every column its row touches, so a structural
        // column of `k` nonzeros pays about `k^2` to lose its rows one logical at a time.
        // On MIPLIB's `neos8`, 46324 rows and a basis of a few hundred dense structural
        // columns among the logicals, that was 2e9 entries and 1.5 seconds a
        // factorization. One sweep over the columns does the same in their nonzeros.
        //
        // Only the singletons the basis starts with, each on a row no earlier one has
        // claimed; anything this leaves, the elimination handles as before.
        let mut claimed_step = vec![usize::MAX; m];
        for (j, col) in cols.iter().enumerate() {
            if let [(i, v)] = col[..]
                && claimed_step[i] == usize::MAX
                && v.abs() > zero_tol
            {
                claimed_step[i] = prow.len();
                row_done[i] = true;
                col_done[j] = true;
                prow.push(i);
                pcol.push(j);
                diag.push(v);
                l_start.push(l_entries.len());
            }
        }
        let singletons = prow.len();
        if singletons > 0 {
            // Each U row of a singleton step is its row's entries in the columns still
            // live, gathered in one pass and then laid out in step order.
            let mut rows_of: Vec<Vec<(usize, f64)>> = vec![Vec::new(); singletons];
            for (j, col) in cols.iter_mut().enumerate() {
                if col_done[j] {
                    continue;
                }
                touched += col.len();
                col.retain(|&(i, v)| {
                    let step = claimed_step[i];
                    if step == usize::MAX {
                        return true;
                    }
                    rows_of[step].push((j, v));
                    false
                });
            }
            for row in rows_of {
                u_entries.extend(row);
                u_start.push(u_entries.len());
            }
            for j in 0..m {
                if col_done[j] {
                    cols[j].clear();
                }
            }
            for &i in &prow {
                row_nz[i] = 0;
            }
        }

        // `held` records which rows the column being updated already holds, stamped
        // per column so that it never has to be cleared. See the fill-in step below
        // for why.

        // Columns bucketed by nonzero count, so the search reaches the sparsest few
        // without ordering the rest.
        //
        // Sorting every remaining column at every step, which is what this replaced,
        // costs `O(m^2 log m)` over a factorization and exists only to read off the
        // first `MAX_COLUMN_SEARCH` entries. On a 3186-row basis that was a third of
        // the solve. Entries are left in place when a column's length changes and
        // skipped on the way past, so an update costs a push rather than a search.
        for j in 0..m {
            col_len[j] = cols[j].len();
            buckets[col_len[j].min(m)].push(j);
        }
        // Lower bound on any live column's length. Scanning from zero each step would
        // walk `m` empty buckets per pivot and cost exactly what the sort did.
        // Elimination can only shorten a column by removing the pivot row, so this
        // moves down by one at a time and is corrected on the way past.
        let mut min_len = 0usize;

        for step in singletons..m {
            // One factorization is a single call to the caller, so the deadline has to
            // be read here or not at all until it finishes.
            if step.is_multiple_of(FACTOR_CLOCK_INTERVAL)
                && deadline.is_some_and(|d| std::time::Instant::now() >= d)
            {
                return Err(FactorError::OutOfTime);
            }
            shortlist.clear();
            let mut shortest_live = None;
            // Candidates are *popped* rather than scanned. Walking a bucket to compact
            // it costs its whole length at every step, and with `-I` every column sits
            // in the length-one bucket, so that was quadratic: factorizing the
            // all-logical basis of MIPLIB's neos-4754521-awarau, 255386 rows of
            // nothing but a diagonal, took 65 seconds. Popping stops at the few
            // candidates actually wanted, and stale entries are discarded as they
            // surface.
            // Indexing rather than iterating: the loop pops from the bucket it reads,
            // which an iterator would hold borrowed.
            #[allow(clippy::needless_range_loop)]
            'buckets: for len in min_len..=m {
                while shortlist.len() < MAX_COLUMN_SEARCH {
                    let Some(j) = buckets[len].pop() else {
                        break;
                    };
                    // The column has since been pivoted out, or moved bucket.
                    if col_done[j] || col_len[j] != len {
                        continue;
                    }
                    if shortest_live.is_none() {
                        shortest_live = Some(j);
                    }
                    shortlist.push(j);
                }
                if !shortlist.is_empty() {
                    // Everything below this length is exhausted, so later steps start
                    // here rather than walking the empty buckets again.
                    min_len = len;
                    break 'buckets;
                }
            }

            let mut best: Option<(usize, usize, f64, usize)> = None; // (row, col, value, cost)
            for (examined, &j) in shortlist.iter().enumerate() {
                if cols[j].is_empty() {
                    return Err(FactorError::Singular { position: j });
                }
                let max_abs = cols[j].iter().map(|&(_, v)| v.abs()).fold(0.0f64, f64::max);
                if max_abs <= zero_tol {
                    return Err(FactorError::Singular { position: j });
                }
                for &(i, v) in &cols[j] {
                    // Stability first: a sparser pivot is worthless if it is tiny.
                    if v.abs() < PIVOT_THRESHOLD * max_abs {
                        continue;
                    }
                    let cost = (row_nz[i].saturating_sub(1)) * (cols[j].len().saturating_sub(1));
                    if best.is_none_or(|(_, _, _, c)| cost < c) {
                        best = Some((i, j, v, cost));
                    }
                }
                // A zero-cost pivot cannot be improved on, and the search is bounded
                // regardless so that finding a pivot stays sub-quadratic.
                if best.is_some_and(|(_, _, _, c)| c == 0) || examined + 1 >= MAX_COLUMN_SEARCH {
                    break;
                }
            }

            let Some((pi, pj, pivot, _)) = best else {
                // The sparsest column still active is the one to report, matching what
                // the caller repairs by swapping in a logical.
                let position = shortest_live.unwrap_or(0);
                return Err(FactorError::Singular { position });
            };

            // Candidates that were looked at but not pivoted are still live and were
            // taken out of their bucket by the pop, so they go back.
            for &j in shortlist.iter() {
                if j != pj {
                    buckets[col_len[j].min(m)].push(j);
                }
            }

            row_done[pi] = true;
            col_done[pj] = true;
            prow.push(pi);
            pcol.push(pj);
            diag.push(pivot);

            // Scatter the pivot column, dropping its own pivot row.
            pivot_col.clear();
            pivot_col.extend(cols[pj].iter().copied().filter(|&(i, _)| i != pi));
            for &(i, v) in pivot_col.iter() {
                scatter[i] = v;
                present[i] = true;
            }

            // L takes the multipliers below the pivot.
            l_entries.extend(pivot_col.iter().map(|&(i, v)| (i, v / pivot)));
            l_start.push(l_entries.len());

            // Eliminate the pivot row from every other active column.
            touching.clear();
            touching.extend(row_cols[pi].iter().copied().filter(|&j| !col_done[j]));
            for &j in touching.iter() {
                let Some(pos) = cols[j].iter().position(|&(i, _)| i == pi) else {
                    continue;
                };
                let alpha = cols[j][pos].1;
                if alpha == 0.0 {
                    continue;
                }
                touched += cols[j].len() + pivot_col.len();
                u_entries.push((j, alpha));
                let factor = alpha / pivot;

                // col_j <- col_j - factor * pivot_col, with the pivot row removed.
                updated.clear();
                // Stamp the rows this column already has, so the fill-in step below can
                // ask in constant time. Wrapping is safe because a wrap can only make a
                // stale stamp collide with the live one, and every row of the live
                // column is restamped before it is read.
                *stamp = stamp.wrapping_add(1);
                for &(i, _) in &cols[j] {
                    held[i] = *stamp;
                }
                for &(i, v) in &cols[j] {
                    if i == pi {
                        continue;
                    }
                    let value = if present[i] {
                        v - factor * scatter[i]
                    } else {
                        v
                    };
                    if value.abs() > zero_tol {
                        updated.push((i, value));
                    } else {
                        row_nz[i] -= 1;
                    }
                }
                // Fill-in: pivot-column rows this column did not already have, asked
                // of the stamp rather than by searching the column.
                //
                // Searching it is what this did, and it is quadratic in the wrong two
                // things: the pivot column's length times the updated column's, for
                // every column the pivot row touches. It costs nothing while the basis
                // stays sparse and everything once fill-in makes it dense, which is
                // exactly the case a factorization is expensive in. On MIPLIB's
                // `cod105` -- 1024 rows, 56 nonzeros a column, and a basis that fills
                // in almost completely -- it was **182 billion** operations against 822
                // million in the elimination it belongs to, and 92% of the whole
                // relaxation. The stamp makes it 689 million and the same 8000
                // iterations go from 57.8 seconds to 9.0.
                for &(i, v) in pivot_col.iter() {
                    if held[i] != *stamp {
                        let value = -factor * v;
                        if value.abs() > zero_tol {
                            updated.push((i, value));
                            row_cols[i].push(j);
                            row_nz[i] += 1;
                        }
                    }
                }
                row_nz[pi] -= 1;
                // Swap rather than assign: `cols[j]`'s allocation becomes the next
                // iteration's buffer instead of being freed.
                std::mem::swap(&mut cols[j], updated);
                if cols[j].len() != col_len[j] {
                    col_len[j] = cols[j].len();
                    let bucket = col_len[j].min(m);
                    buckets[bucket].push(j);
                    min_len = min_len.min(bucket);
                }
            }
            u_start.push(u_entries.len());

            for &(i, _) in pivot_col.iter() {
                scatter[i] = 0.0;
                present[i] = false;
                row_nz[i] -= 1;
            }
            row_nz[pi] = 0;
            cols[pj].clear();
        }

        let cost = FACTOR_ENTRY_COST * touched + FACTOR_ROW_COST * m;

        // Translate to permuted index space, now that the pivot order is known.
        row_pos.clear();
        row_pos.resize(m, usize::MAX);
        col_pos.clear();
        col_pos.resize(m, usize::MAX);
        for k in 0..m {
            row_pos[prow[k]] = k;
            col_pos[pcol[k]] = k;
        }
        for (i, _) in l_entries.iter_mut() {
            *i = row_pos[*i];
        }
        for (j, _) in u_entries.iter_mut() {
            *j = col_pos[*j];
        }
        let (ut_start, ut_entries) = transpose(m, &u_start, &u_entries);
        let (lt_start, lt_entries) = transpose(m, &l_start, &l_entries);

        Ok(Lu {
            m,
            prow,
            pcol,
            row_step: row_pos.clone(),
            col_step: col_pos.clone(),
            l_start,
            l_entries,
            u_start,
            u_entries,
            diag,
            ut_start,
            ut_entries,
            lt_start,
            lt_entries,
            updated: None,
            cost,
        })
    }

    /// What these factors cost to produce, counted in eta entries replayed.
    ///
    /// This is the number a refactorization policy has to weigh, and the factors' own
    /// size is not it: the 1830-row basis above touches 56000 entries to produce 8000,
    /// so a policy that refactorized once the eta file outgrew the factors did so every
    /// six pivots, and spent 56% of a relaxation factorizing.
    pub fn cost(&self) -> usize {
        self.cost
    }

    fn l_col(&self, k: usize) -> &[(usize, f64)] {
        &self.l_entries[self.l_start[k]..self.l_start[k + 1]]
    }

    fn u_row(&self, k: usize) -> &[(usize, f64)] {
        &self.u_entries[self.u_start[k]..self.u_start[k + 1]]
    }

    fn u_col(&self, k: usize) -> &[(usize, f64)] {
        &self.ut_entries[self.ut_start[k]..self.ut_start[k + 1]]
    }

    fn l_row(&self, k: usize) -> &[(usize, f64)] {
        &self.lt_entries[self.lt_start[k]..self.lt_start[k + 1]]
    }

    /// Solve `B d = a`, writing `d` (indexed by basis position) into `out`.
    pub fn ftran(&self, a: &[f64], out: &mut Vec<f64>) {
        self.ftran_spike(a, out, None);
    }

    /// [`Lu::ftran`], keeping in `spike` the vector the solve has reached between `L`
    /// and `U`, `R L^-1 a`, which is what [`Lu::replace`] needs to put `a` into the
    /// factors.
    pub fn ftran_spike(&self, a: &[f64], out: &mut Vec<f64>, spike: Option<&mut Vec<f64>>) {
        let m = self.m;
        debug_assert_eq!(a.len(), m);
        // Permute the right-hand side into pivot order, then solve L z = b.
        let mut work: Vec<f64> = (0..m).map(|k| a[self.prow[k]]).collect();
        for k in 0..m {
            let z = work[k];
            if z != 0.0 {
                for &(k2, mult) in self.l_col(k) {
                    work[k2] -= mult * z;
                }
            }
        }
        if let Some(up) = &self.updated {
            for (row, eta) in &up.row_etas {
                let correction: f64 = eta.iter().map(|&(k, r)| r * work[k]).sum();
                work[*row] -= correction;
            }
        }
        if let Some(spike) = spike {
            spike.clear();
            spike.extend_from_slice(&work);
        }
        if let Some(up) = &self.updated {
            // Back-substitute U w = z, by column, in the order the updates left.
            let base = self.u_entries.len();
            for &k in up.order.iter().rev() {
                if k == usize::MAX || work[k] == 0.0 {
                    continue;
                }
                let w = work[k] / self.diag[k];
                work[k] = w;
                self.for_column(up, base, k, |k2, v| work[k2] -= v * w);
            }
        } else {
            // Back-substitute U w = z, by column.
            for k in (0..m).rev() {
                if work[k] == 0.0 {
                    continue;
                }
                let w = work[k] / self.diag[k];
                work[k] = w;
                for &(k2, v) in self.u_col(k) {
                    work[k2] -= v * w;
                }
            }
        }
        out.clear();
        out.resize(m, 0.0);
        for k in 0..m {
            out[self.pcol[k]] = work[k];
        }
    }

    /// Solve `B' y = c`, writing `y` (indexed by row) into `out`.
    pub fn btran(&self, c: &[f64], out: &mut Vec<f64>) {
        let m = self.m;
        debug_assert_eq!(c.len(), m);
        // Permute by column order, then solve U' v = c (U' is lower triangular).
        let mut work: Vec<f64> = (0..m).map(|k| c[self.pcol[k]]).collect();
        if let Some(up) = &self.updated {
            for &k in &up.order {
                if k == usize::MAX || work[k] == 0.0 {
                    continue;
                }
                let v = work[k] / self.diag[k];
                work[k] = v;
                self.for_row(up, k, |k2, u| work[k2] -= u * v);
            }
            for (row, eta) in up.row_etas.iter().rev() {
                let z = work[*row];
                if z != 0.0 {
                    for &(k, r) in eta {
                        work[k] -= r * z;
                    }
                }
            }
        } else {
            for k in 0..m {
                let v = work[k] / self.diag[k];
                work[k] = v;
                if v != 0.0 {
                    for &(k2, u) in self.u_row(k) {
                        work[k2] -= u * v;
                    }
                }
            }
        }
        // Then L' u = v, which is upper triangular in this ordering, by row of `L`.
        for k in (0..m).rev() {
            let v = work[k];
            if v != 0.0 {
                for &(k2, mult) in self.l_row(k) {
                    work[k2] -= mult * v;
                }
            }
        }
        out.clear();
        out.resize(m, 0.0);
        for k in 0..m {
            out[self.prow[k]] = work[k];
        }
    }

    /// [`Lu::ftran_spike`] on a vector that lists its nonzeros, in place: `x` comes in
    /// by row and goes out by basis position.
    ///
    /// Each triangular pass reaches only the steps the right-hand side can, which a
    /// search through the factor's graph finds before any arithmetic is done; the
    /// steps found are then taken in the factor's order. A pass whose reach passes
    /// [`HYPER_REACH`] of the dimension is done whole instead, as are the ones after
    /// it, because past that the search costs more than it saves.
    pub fn ftran_h(&self, x: &mut HVec, spike: Option<&mut HVec>, sw: &mut SolveWork) {
        let m = self.m;
        sw.ready(m);
        let limit = (HYPER_REACH * m as f64) as usize;
        let mut dense = x.dense || x.idx.len() > limit;
        if dense {
            for k in 0..m {
                sw.w[k] = x.val[self.prow[k]];
            }
        } else {
            for &i in &x.idx {
                let v = x.val[i];
                if v != 0.0 {
                    let k = self.row_step[i];
                    sw.w[k] = v;
                    sw.list.push(k);
                    sw.mark[k] = true;
                }
            }
        }
        x.reset(m);

        // L z = b.
        if !dense && !self.reach(sw, limit, |k, f| self.l_col(k).iter().for_each(|&(k2, _)| f(k2))) {
            dense = true;
        }
        if dense {
            for k in 0..m {
                let z = sw.w[k];
                if z != 0.0 {
                    for &(k2, mult) in self.l_col(k) {
                        sw.w[k2] -= mult * z;
                    }
                }
            }
        } else {
            sw.list.sort_unstable();
            for &k in &sw.list {
                let z = sw.w[k];
                if z != 0.0 {
                    for &(k2, mult) in self.l_col(k) {
                        sw.w[k2] -= mult * z;
                    }
                }
            }
        }
        if let Some(up) = &self.updated {
            for (row, eta) in &up.row_etas {
                let correction: f64 = eta.iter().map(|&(k, r)| r * sw.w[k]).sum();
                if correction != 0.0 {
                    sw.w[*row] -= correction;
                    if !dense && !sw.mark[*row] {
                        sw.mark[*row] = true;
                        sw.list.push(*row);
                    }
                }
            }
        }
        if let Some(spike) = spike {
            spike.reset(m);
            if dense {
                spike.val.copy_from_slice(&sw.w[..m]);
                spike.dense = true;
            } else {
                for &k in &sw.list {
                    spike.val[k] = sw.w[k];
                    spike.idx.push(k);
                }
            }
        }

        // U w = z.
        if let Some(up) = &self.updated {
            let base = self.u_entries.len();
            if !dense
                && !self.reach(sw, limit, |k, f| self.for_column(up, base, k, |k2, _| f(k2)))
            {
                dense = true;
            }
            if dense {
                for &k in up.order.iter().rev() {
                    if k == usize::MAX || sw.w[k] == 0.0 {
                        continue;
                    }
                    let w = sw.w[k] / self.diag[k];
                    sw.w[k] = w;
                    self.for_column(up, base, k, |k2, v| sw.w[k2] -= v * w);
                }
            } else {
                let mut list = std::mem::take(&mut sw.list);
                list.sort_unstable_by_key(|&k| std::cmp::Reverse(up.slot[k]));
                for &k in &list {
                    if sw.w[k] == 0.0 {
                        continue;
                    }
                    let w = sw.w[k] / self.diag[k];
                    sw.w[k] = w;
                    self.for_column(up, base, k, |k2, v| sw.w[k2] -= v * w);
                }
                sw.list = list;
            }
        } else {
            if !dense && !self.reach(sw, limit, |k, f| self.u_col(k).iter().for_each(|&(k2, _)| f(k2))) {
                dense = true;
            }
            let mut list = std::mem::take(&mut sw.list);
            if !dense {
                list.sort_unstable_by(|a, b| b.cmp(a));
            }
            let steps: Box<dyn Iterator<Item = usize>> =
                if dense { Box::new((0..m).rev()) } else { Box::new(list.iter().copied()) };
            for k in steps {
                if sw.w[k] == 0.0 {
                    continue;
                }
                let w = sw.w[k] / self.diag[k];
                sw.w[k] = w;
                for &(k2, v) in self.u_col(k) {
                    sw.w[k2] -= v * w;
                }
            }
            sw.list = list;
        }
        self.finish(sw, x, dense, &self.pcol);
    }

    /// [`Lu::btran`] on a vector that lists its nonzeros, in place: `x` comes in by
    /// basis position and goes out by row. See [`Lu::ftran_h`].
    pub fn btran_h(&self, x: &mut HVec, sw: &mut SolveWork) {
        let m = self.m;
        sw.ready(m);
        let limit = (HYPER_REACH * m as f64) as usize;
        let mut dense = x.dense || x.idx.len() > limit;
        if dense {
            for k in 0..m {
                sw.w[k] = x.val[self.pcol[k]];
            }
        } else {
            for &p in &x.idx {
                let v = x.val[p];
                if v != 0.0 {
                    let k = self.col_step[p];
                    sw.w[k] = v;
                    sw.list.push(k);
                    sw.mark[k] = true;
                }
            }
        }
        x.reset(m);

        // U' v = c.
        if let Some(up) = &self.updated {
            if !dense && !self.reach(sw, limit, |k, f| self.for_row(up, k, |k2, _| f(k2))) {
                dense = true;
            }
            let mut list = std::mem::take(&mut sw.list);
            if !dense {
                list.sort_unstable_by_key(|&k| up.slot[k]);
            }
            let steps: Box<dyn Iterator<Item = usize>> = if dense {
                Box::new(up.order.iter().copied().filter(|&k| k != usize::MAX))
            } else {
                Box::new(list.iter().copied())
            };
            for k in steps {
                if sw.w[k] == 0.0 {
                    continue;
                }
                let v = sw.w[k] / self.diag[k];
                sw.w[k] = v;
                self.for_row(up, k, |k2, u| sw.w[k2] -= u * v);
            }
            sw.list = list;
            for (row, eta) in up.row_etas.iter().rev() {
                let z = sw.w[*row];
                if z != 0.0 {
                    for &(k, r) in eta {
                        sw.w[k] -= r * z;
                        if !dense && !sw.mark[k] {
                            sw.mark[k] = true;
                            sw.list.push(k);
                        }
                    }
                }
            }
        } else {
            if !dense && !self.reach(sw, limit, |k, f| self.u_row(k).iter().for_each(|&(k2, _)| f(k2))) {
                dense = true;
            }
            let mut list = std::mem::take(&mut sw.list);
            if !dense {
                list.sort_unstable();
            }
            let steps: Box<dyn Iterator<Item = usize>> =
                if dense { Box::new(0..m) } else { Box::new(list.iter().copied()) };
            for k in steps {
                if sw.w[k] == 0.0 {
                    continue;
                }
                let v = sw.w[k] / self.diag[k];
                sw.w[k] = v;
                for &(k2, u) in self.u_row(k) {
                    sw.w[k2] -= u * v;
                }
            }
            sw.list = list;
        }

        // L' u = v.
        if !dense && !self.reach(sw, limit, |k, f| self.l_row(k).iter().for_each(|&(k2, _)| f(k2))) {
            dense = true;
        }
        let mut list = std::mem::take(&mut sw.list);
        if !dense {
            list.sort_unstable_by(|a, b| b.cmp(a));
        }
        let steps: Box<dyn Iterator<Item = usize>> =
            if dense { Box::new((0..m).rev()) } else { Box::new(list.iter().copied()) };
        for k in steps {
            let v = sw.w[k];
            if v != 0.0 {
                for &(k2, mult) in self.l_row(k) {
                    sw.w[k2] -= mult * v;
                }
            }
        }
        sw.list = list;
        self.finish(sw, x, dense, &self.prow);
    }

    /// Extend `sw.list` to every step reachable from it along `edges`, marking each.
    /// Gives up, returning false, once the list passes `limit`; the marks and the list
    /// are left as they are, which the caller's dense pass does not read.
    fn reach(
        &self,
        sw: &mut SolveWork,
        limit: usize,
        edges: impl Fn(usize, &mut dyn FnMut(usize)),
    ) -> bool {
        let SolveWork { list, mark, stack, .. } = sw;
        stack.clear();
        stack.extend_from_slice(list);
        while let Some(k) = stack.pop() {
            edges(k, &mut |k2| {
                if !mark[k2] {
                    mark[k2] = true;
                    list.push(k2);
                    stack.push(k2);
                }
            });
            if list.len() > limit {
                return false;
            }
        }
        true
    }

    /// Write the solve out of step space into `x` through `perm`, and leave the
    /// scratch zeroed for the next one.
    fn finish(&self, sw: &mut SolveWork, x: &mut HVec, dense: bool, perm: &[usize]) {
        let m = self.m;
        if dense {
            for (k, &p) in perm[..m].iter().enumerate() {
                x.val[p] = sw.w[k];
                sw.w[k] = 0.0;
                sw.mark[k] = false;
            }
            x.dense = true;
        } else {
            for &k in &sw.list {
                let v = sw.w[k];
                if v != 0.0 {
                    x.val[perm[k]] = v;
                    x.idx.push(perm[k]);
                }
                sw.w[k] = 0.0;
                sw.mark[k] = false;
            }
        }
        sw.list.clear();
    }

    /// Every entry `(step, value)` still in column `k` of the updated `U`, off the
    /// diagonal.
    #[inline]
    fn for_column(&self, up: &Updated, base: usize, k: usize, mut f: impl FnMut(usize, f64)) {
        if let Some((start, end)) = up.column[k] {
            for i in start as usize..end as usize {
                if !up.dead[base + i] {
                    let (k2, v) = up.spikes[i];
                    f(k2, v);
                }
            }
        } else {
            let range = self.ut_start[k]..self.ut_start[k + 1];
            for (&(k2, v), &id) in self.ut_entries[range.clone()].iter().zip(&up.ut_ids[range]) {
                if !up.dead[id as usize] {
                    f(k2, v);
                }
            }
        }
    }

    /// Every entry `(step, value)` still in row `k` of the updated `U`, off the
    /// diagonal.
    #[inline]
    fn for_row(&self, up: &Updated, k: usize, mut f: impl FnMut(usize, f64)) {
        let start = self.u_start[k];
        for (i, &(k2, v)) in self.u_row(k).iter().enumerate() {
            if !up.dead[start + i] {
                f(k2, v);
            }
        }
        for &(k2, v, id) in &up.row_extra[k] {
            if !up.dead[id as usize] {
                f(k2, v);
            }
        }
    }

    /// Updates applied since the factorization.
    pub fn replacements(&self) -> usize {
        self.updated.as_ref().map_or(0, |up| up.row_etas.len())
    }

    /// Replace the basis column at `position` by the one whose solve was `d`,
    /// `d = B^-1 a_q`, by a Forrest-Tomlin update.
    ///
    /// The new column's image under `L`, the spike `s = L^-1 a_q`, replaces column `t`
    /// of `U`, `t` the step that position was pivoted at. That leaves `U` triangular
    /// but for row `t`, whose entries lie after `t`; moving `t` to the end of the order
    /// and eliminating them with the rows they fall in restores it. The eliminations
    /// are a row operation `R`, kept and replayed by the solves between `L` and `U`.
    /// The spike is what [`Lu::ftran_spike`] kept from the solve that produced `d`;
    /// without it, it is multiplied back out as `U d`, which is the same vector at the
    /// cost of a pass over `U`.
    ///
    /// The update is refused, with the factors left as they were, when it would
    /// eliminate with a multiplier past [`MAX_MULTIPLIER`], or when the new diagonal
    /// disagrees past [`REPLACE_TOLERANCE`] with the old one times `d`'s entry at
    /// `position`, which is what the ratio of the determinants fixes it at.
    pub fn replace(
        &mut self,
        d: &[f64],
        spike: Option<&HVec>,
        position: usize,
    ) -> Result<usize, Unstable> {
        let m = self.m;
        let base = self.u_entries.len();
        if self.updated.is_none() {
            let (_, ut_ids) = transpose_ids(m, &self.u_start, &self.u_entries);
            let mut step_of = vec![0usize; m];
            for (k, &p) in self.pcol.iter().enumerate() {
                step_of[p] = k;
            }
            self.updated = Some(Box::new(Updated {
                order: (0..m).collect(),
                slot: (0..m).collect(),
                step_of,
                dead: vec![false; base],
                ut_ids,
                column: vec![None; m],
                spikes: Vec::new(),
                row_extra: vec![Vec::new(); m],
                row_etas: Vec::new(),
                work: vec![0.0; m],
                spike: vec![0.0; m],
            }));
        }
        let mut up = self.updated.take().expect("set above");
        let result = self.replace_in(&mut up, d, spike, position, base);
        self.updated = Some(up);
        result
    }

    fn replace_in(
        &mut self,
        up: &mut Updated,
        d: &[f64],
        given: Option<&HVec>,
        position: usize,
        base: usize,
    ) -> Result<usize, Unstable> {
        let t = up.step_of[position];
        // `spike` is held zeroed between updates. Where it is set from a list, the list
        // is what is read back and what zeroes it again; otherwise both are whole.
        let mut spike = std::mem::take(&mut up.spike);
        let listed = given.filter(|g| !g.dense).map(|g| g.idx.as_slice());
        if let Some(given) = given {
            if given.dense {
                spike.copy_from_slice(&given.val);
            } else {
                for &k in &given.idx {
                    spike[k] = given.val[k];
                }
            }
        } else {
            // `U w`, with `w` the solve in step order.
            spike.iter_mut().for_each(|v| *v = 0.0);
            for k in 0..self.m {
                let w = d[self.pcol[k]];
                if w == 0.0 {
                    continue;
                }
                spike[k] += self.diag[k] * w;
                self.for_column(up, base, k, |k2, v| spike[k2] += v * w);
            }
        }

        // Eliminate row t's entries, every one after t in the order, nearest first.
        let mut work = std::mem::take(&mut up.work);
        let mut pending = std::collections::BinaryHeap::new();
        self.for_row(up, t, |k2, v| {
            work[k2] = v;
            pending.push(std::cmp::Reverse(up.slot[k2]));
        });
        let mut eta = Vec::new();
        let mut diagonal = spike[t];
        let mut last = usize::MAX;
        while let Some(std::cmp::Reverse(slot)) = pending.pop() {
            if slot == last {
                continue;
            }
            last = slot;
            let c = up.order[slot];
            let value = work[c];
            work[c] = 0.0;
            if value == 0.0 {
                continue;
            }
            let r = value / self.diag[c];
            if r.abs() > MAX_MULTIPLIER {
                up.work = work;
                for &std::cmp::Reverse(slot) in pending.iter() {
                    let k = up.order[slot];
                    up.work[k] = 0.0;
                }
                up.spike = spike;
                Self::clear_spike(&mut up.spike, listed);
                return Err(Unstable);
            }
            eta.push((c, r));
            diagonal -= r * spike[c];
            self.for_row(up, c, |k2, v| {
                if work[k2] == 0.0 {
                    pending.push(std::cmp::Reverse(up.slot[k2]));
                }
                work[k2] -= r * v;
            });
        }
        up.work = work;

        let expected = self.diag[t] * d[position];
        if diagonal == 0.0
            || diagonal.is_nan()
            || (diagonal - expected).abs() > REPLACE_TOLERANCE * diagonal.abs().max(expected.abs())
        {
            up.spike = spike;
            Self::clear_spike(&mut up.spike, listed);
            return Err(Unstable);
        }

        // Commit. Column t's entries and row t's leave U.
        if let Some((start, end)) = up.column[t] {
            for i in start..end {
                up.dead[base + i as usize] = true;
            }
        } else {
            for i in self.ut_start[t]..self.ut_start[t + 1] {
                up.dead[up.ut_ids[i] as usize] = true;
            }
        }
        for i in self.u_start[t]..self.u_start[t + 1] {
            up.dead[i] = true;
        }
        for &(_, _, id) in &up.row_extra[t] {
            up.dead[id as usize] = true;
        }
        up.row_extra[t].clear();
        // The spike becomes column t, every entry above the diagonal now t is last.
        let start = up.spikes.len() as u32;
        let mut put = |k: usize, v: f64| {
            if k == t || v.abs() <= SPIKE_ZERO {
                return;
            }
            let id = (base + up.spikes.len()) as u32;
            up.spikes.push((k, v));
            up.dead.push(false);
            up.row_extra[k].push((t, v, id));
        };
        match listed {
            Some(list) => list.iter().for_each(|&k| put(k, spike[k])),
            None => spike.iter().enumerate().for_each(|(k, &v)| put(k, v)),
        }
        up.column[t] = Some((start, up.spikes.len() as u32));
        self.diag[t] = diagonal;
        up.order[up.slot[t]] = usize::MAX;
        up.slot[t] = up.order.len();
        up.order.push(t);
        let added = up.spikes.len() - start as usize + eta.len() + 1;
        up.row_etas.push((t, eta));
        up.spike = spike;
        Self::clear_spike(&mut up.spike, listed);
        Ok(added)
    }

    fn clear_spike(spike: &mut [f64], listed: Option<&[usize]>) {
        match listed {
            Some(list) => list.iter().for_each(|&k| spike[k] = 0.0),
            None => spike.fill(0.0),
        }
    }


    /// Stored nonzeros in both factors, for diagnostics and refactorization policy.
    /// Counted once, though each is held in both orientations.
    pub fn nnz(&self) -> usize {
        self.m + self.l_entries.len() + self.u_entries.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic PRNG, so a failing case is reproducible from its seed.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
        fn value(&mut self) -> f64 {
            (self.next() % 19) as f64 - 9.0
        }
    }

    /// Dense columns from sparse ones, for the reference solves.
    fn densify(m: usize, columns: &[(Vec<usize>, Vec<f64>)]) -> Vec<Vec<f64>> {
        columns
            .iter()
            .map(|(rows, vals)| {
                let mut col = vec![0.0; m];
                for (&i, &v) in rows.iter().zip(vals) {
                    col[i] = v;
                }
                col
            })
            .collect()
    }

    /// Check `B (B^-1 a) == a` and `(B' y) == c`, which pins both solves without
    /// needing a reference inverse.
    fn assert_solves(m: usize, columns: &[(Vec<usize>, Vec<f64>)], lu: &Lu, tol: f64) {
        let dense = densify(m, columns);
        let mut rng = Rng(7);
        for _ in 0..4 {
            let a: Vec<f64> = (0..m).map(|_| rng.value()).collect();

            let mut d = Vec::new();
            lu.ftran(&a, &mut d);
            // B d must reproduce a.
            for i in 0..m {
                let got: f64 = (0..m).map(|p| dense[p][i] * d[p]).sum();
                assert!((got - a[i]).abs() < tol, "ftran row {i}: {got} vs {}", a[i]);
            }

            let c: Vec<f64> = (0..m).map(|_| rng.value()).collect();
            let mut y = Vec::new();
            lu.btran(&c, &mut y);
            // y' B must reproduce c.
            for p in 0..m {
                let got: f64 = (0..m).map(|i| dense[p][i] * y[i]).sum();
                assert!(
                    (got - c[p]).abs() < tol,
                    "btran column {p}: {got} vs {}",
                    c[p]
                );
            }
        }
    }

    /// The largest residual of both solves over a few right-hand sides.
    fn residual(m: usize, columns: &[(Vec<usize>, Vec<f64>)], lu: &Lu) -> f64 {
        let dense = densify(m, columns);
        let mut rng = Rng(7);
        let mut worst = 0.0f64;
        for _ in 0..4 {
            let a: Vec<f64> = (0..m).map(|_| rng.value()).collect();
            let mut d = Vec::new();
            lu.ftran(&a, &mut d);
            for i in 0..m {
                let got: f64 = (0..m).map(|p| dense[p][i] * d[p]).sum();
                worst = worst.max((got - a[i]).abs());
            }
            let mut y = Vec::new();
            lu.btran(&a, &mut y);
            for p in 0..m {
                let got: f64 = (0..m).map(|i| dense[p][i] * y[i]).sum();
                worst = worst.max((got - a[p]).abs());
            }
        }
        worst
    }

    fn sparse(m: usize, dense: &[Vec<f64>]) -> Vec<(Vec<usize>, Vec<f64>)> {
        dense
            .iter()
            .map(|col| {
                let mut rows = Vec::new();
                let mut vals = Vec::new();
                for (i, &v) in col.iter().enumerate().take(m) {
                    if v != 0.0 {
                        rows.push(i);
                        vals.push(v);
                    }
                }
                (rows, vals)
            })
            .collect()
    }

    /// A long run of Forrest-Tomlin updates must keep solving the basis it describes.
    ///
    /// Each update replaces a random position's column with a random sparse one, after
    /// checking the new basis is comfortably nonsingular through the pivot `d[r]`, and
    /// every solve is then checked against the explicit matrix. Runs long enough for
    /// steps to be moved to the end of the order repeatedly, the same step more than
    /// once, and for spikes to land in rows earlier updates eliminated.
    #[test]
    fn forrest_tomlin_updates_keep_solving_the_basis() {
        for seed in 0..12u64 {
            let mut rng = Rng(100 + seed);
            let m = 8 + rng.below(25);
            // A sparse nonsingular start: a diagonal plus a scattering above and below.
            let mut dense: Vec<Vec<f64>> = (0..m)
                .map(|p| {
                    let mut col = vec![0.0; m];
                    col[p] = 4.0 + rng.below(5) as f64;
                    for _ in 0..rng.below(3) {
                        col[rng.below(m)] += rng.value();
                    }
                    col
                })
                .collect();
            let mut lu = loop {
                if let Ok(lu) = Lu::factor(m, &sparse(m, &dense), 1e-12, None) {
                    break lu;
                }
                let p = rng.below(m);
                dense[p][p] += 7.0;
            };
            let mut taken = 0;
            for _ in 0..10 * m {
                let position = rng.below(m);
                let mut col = vec![0.0; m];
                for _ in 0..1 + rng.below(4) {
                    col[rng.below(m)] = rng.value();
                }
                let (mut d, mut spike) = (Vec::new(), Vec::new());
                lu.ftran_spike(&col, &mut d, Some(&mut spike));
                if d[position].abs() < 0.05 {
                    continue;
                }
                let replacements = lu.replacements();
                // Alternately with the spike kept and multiplied back out.
                let spike = HVec {
                    val: spike,
                    idx: Vec::new(),
                    dense: true,
                };
                let given = (taken % 2 == 0).then_some(&spike);
                if lu.replace(&d, given, position).is_err() {
                    // Start the next run of updates from fresh factors: what is checked
                    // here is the updates, and a solve would put this one in an eta file.
                    dense[position] = col;
                    lu = Lu::factor(m, &sparse(m, &dense), 1e-12, None).unwrap();
                    continue;
                }
                assert_eq!(lu.replacements(), replacements + 1);
                dense[position] = col;
                taken += 1;
                // Against a fresh factorization of the same basis, so the check measures
                // the updates rather than how well conditioned a random basis happens
                // to be. Up to a hundred updates accumulate here without the
                // refactorization a solve would make; the product form's residual on
                // these same sequences reaches 1e-9.
                let columns = sparse(m, &dense);
                let fresh = Lu::factor(m, &columns, 1e-12, None).unwrap();
                let (updated, reference) = (residual(m, &columns, &lu), residual(m, &columns, &fresh));
                assert!(
                    updated <= 1e-8 + 100.0 * reference,
                    "seed {seed}, update {taken}: residual {updated:e} against {reference:e} refactorized"
                );
            }
            assert!(taken > m, "seed {seed}: only {taken} updates taken");
        }
    }

    #[test]
    fn hypersparse_solves_match_the_dense_ones_through_updates() {
        let close = |a: &[f64], b: &[f64]| {
            a.iter().zip(b).all(|(x, y)| (x - y).abs() <= 1e-9 * (1.0 + x.abs().max(y.abs())))
        };
        let mut sparse_solves = 0;
        for seed in 0..6u64 {
            let mut rng = Rng(700 + seed);
            let m = 200 + rng.below(200);
            let mut dense: Vec<Vec<f64>> = (0..m)
                .map(|p| {
                    let mut col = vec![0.0; m];
                    col[p] = 4.0 + rng.below(5) as f64;
                    if rng.below(3) == 0 {
                        col[rng.below(m)] += rng.value();
                    }
                    col
                })
                .collect();
            let mut lu = loop {
                if let Ok(lu) = Lu::factor(m, &sparse(m, &dense), 1e-12, None) {
                    break lu;
                }
                let p = rng.below(m);
                dense[p][p] += 7.0;
            };
            let mut sw = SolveWork::default();
            for _ in 0..3 * m {
                // A solve of each kind against the dense one, on a sparse right-hand side.
                let mut rhs = vec![0.0; m];
                for _ in 0..1 + rng.below(3) {
                    rhs[rng.below(m)] = rng.value();
                }
                let mut x = HVec::default();
                let mut want = Vec::new();
                x.set_dense(&rhs);
                lu.ftran_h(&mut x, None, &mut sw);
                lu.ftran(&rhs, &mut want);
                assert!(close(&x.val, &want), "seed {seed}: ftran_h differs");
                sparse_solves += usize::from(!x.dense);
                if !x.dense {
                    let listed: std::collections::HashSet<usize> = x.idx.iter().copied().collect();
                    assert_eq!(listed.len(), x.idx.len(), "seed {seed}: listed twice");
                    assert!((0..m).all(|i| x.val[i] == 0.0 || listed.contains(&i)), "seed {seed}: unlisted");
                }
                x.set_dense(&rhs);
                lu.btran_h(&mut x, &mut sw);
                lu.btran(&rhs, &mut want);
                assert!(close(&x.val, &want), "seed {seed}: btran_h differs");

                // Then an update through the sparse spike.
                let position = rng.below(m);
                let mut col = vec![0.0; m];
                col[position] = 3.0 + rng.value();
                if rng.below(2) == 0 {
                    col[rng.below(m)] += rng.value();
                }
                let mut d = HVec::default();
                let mut spike = HVec::default();
                d.set_dense(&col);
                lu.ftran_h(&mut d, Some(&mut spike), &mut sw);
                if d.val[position].abs() < 0.05 {
                    continue;
                }
                if lu.replace(&d.val, Some(&spike), position).is_err() {
                    dense[position] = col;
                    lu = Lu::factor(m, &sparse(m, &dense), 1e-12, None).unwrap();
                    continue;
                }
                dense[position] = col;
                let columns = sparse(m, &dense);
                let fresh = Lu::factor(m, &columns, 1e-12, None).unwrap();
                let (updated, reference) = (residual(m, &columns, &lu), residual(m, &columns, &fresh));
                assert!(updated <= 1e-8 + 100.0 * reference, "seed {seed}: residual {updated:e}");
            }
        }
        assert!(sparse_solves > 1000, "only {sparse_solves} solves stayed sparse");
    }

    #[test]
    fn factors_the_logical_basis() {
        // The all-logical starting basis is -I, the case every solve begins from.
        let m = 5;
        let columns: Vec<(Vec<usize>, Vec<f64>)> = (0..m).map(|i| (vec![i], vec![-1.0])).collect();
        let lu = Lu::factor(m, &columns, 1e-12, None).unwrap();
        assert_solves(m, &columns, &lu, 1e-9);
        // Perfectly triangular: no fill beyond the diagonal.
        assert_eq!(lu.nnz(), m);
    }

    #[test]
    fn factors_a_permuted_triangular_basis() {
        // Markowitz should peel this off with zero fill, choosing singletons first.
        let m = 4;
        let dense = vec![
            vec![0.0, 0.0, 2.0, 0.0],
            vec![1.0, 0.0, 0.0, 0.0],
            vec![0.0, 3.0, 1.0, 0.0],
            vec![0.0, 0.0, 0.0, 4.0],
        ];
        let columns = sparse(m, &dense);
        let lu = Lu::factor(m, &columns, 1e-12, None).unwrap();
        assert_solves(m, &columns, &lu, 1e-9);
    }

    #[test]
    fn factors_a_dense_basis() {
        let m = 6;
        let mut rng = Rng(11);
        loop {
            let dense: Vec<Vec<f64>> = (0..m)
                .map(|_| (0..m).map(|_| rng.value()).collect())
                .collect();
            let columns = sparse(m, &dense);
            if let Ok(lu) = Lu::factor(m, &columns, 1e-12, None) {
                assert_solves(m, &columns, &lu, 1e-6);
                return;
            }
        }
    }

    #[test]
    fn factors_random_sparse_bases() {
        // The broad net: many shapes, each verified by round-tripping both solves.
        let mut rng = Rng(2024);
        let mut factored = 0;
        for _ in 0..60 {
            let m = 8 + rng.below(20);
            // Start from the identity so the basis is generally nonsingular, then
            // scatter extra entries to force fill-in and real pivot choices.
            let mut dense: Vec<Vec<f64>> = (0..m)
                .map(|j| {
                    let mut col = vec![0.0; m];
                    col[j] = 1.0 + rng.below(4) as f64;
                    col
                })
                .collect();
            for _ in 0..(m * 3) {
                let (j, i) = (rng.below(m), rng.below(m));
                let v = rng.value();
                if v != 0.0 {
                    dense[j][i] = v;
                }
            }
            let columns = sparse(m, &dense);
            if let Ok(lu) = Lu::factor(m, &columns, 1e-12, None) {
                assert_solves(m, &columns, &lu, 1e-5);
                factored += 1;
            }
        }
        assert!(factored > 40, "only {factored} of 60 bases factored");
    }

    #[test]
    fn reports_a_singular_basis() {
        // Third column is the sum of the first two.
        let m = 3;
        let dense = vec![
            vec![1.0, 0.0, 1.0],
            vec![0.0, 1.0, 1.0],
            vec![1.0, 1.0, 2.0],
        ];
        assert!(Lu::factor(m, &sparse(m, &dense), 1e-12, None).is_err());
    }

    #[test]
    fn reports_an_empty_column_as_singular() {
        let m = 3;
        let columns = vec![
            (vec![0], vec![1.0]),
            (Vec::new(), Vec::new()),
            (vec![2], vec![1.0]),
        ];
        let err = Lu::factor(m, &columns, 1e-12, None)
            .err()
            .expect("empty column is singular");
        assert_eq!(err, FactorError::Singular { position: 1 });
    }

    #[test]
    fn markowitz_keeps_an_arrow_matrix_sparse() {
        // An arrow with the dense row and column last: pivoting on the diagonal
        // spokes first costs no fill, while pivoting on the hub first would make the
        // whole remaining matrix dense.
        let m = 30;
        let mut dense: Vec<Vec<f64>> = (0..m)
            .map(|j| {
                let mut col = vec![0.0; m];
                col[j] = 2.0;
                col
            })
            .collect();
        for col in dense.iter_mut().take(m - 1) {
            col[m - 1] = 1.0;
        }
        let hub = &mut dense[m - 1];
        for entry in hub.iter_mut().take(m - 1) {
            *entry = 1.0;
        }
        let columns = sparse(m, &dense);
        let lu = Lu::factor(m, &columns, 1e-12, None).unwrap();
        assert_solves(m, &columns, &lu, 1e-7);
        // Fill-free would be 3m - 2 nonzeros; allow slack but not densification.
        assert!(
            lu.nnz() < 4 * m,
            "fill blew up: {} nonzeros for m = {m}",
            lu.nnz()
        );
    }
}

#[cfg(test)]
mod scale_tests {
    use super::*;

    /// SplitMix64, so a failure is reproducible from its seed.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
        fn value(&mut self) -> f64 {
            let v = (self.next() % 2001) as f64 / 100.0 - 10.0;
            if v.abs() < 0.5 { 1.0 } else { v }
        }
    }

    /// A basis shaped like one the simplex actually holds: mostly unit columns from
    /// logical variables, with a minority of sparse structural columns mixed in.
    ///
    /// Structure is the point. A dense random matrix makes every pivot choice
    /// equivalent, so it cannot distinguish a good Markowitz search from a bad one.
    fn realistic_basis(
        m: usize,
        structural: usize,
        per_column: usize,
        seed: u64,
    ) -> Vec<(Vec<usize>, Vec<f64>)> {
        let mut rng = Rng(seed);
        let mut columns: Vec<(Vec<usize>, Vec<f64>)> =
            (0..m).map(|i| (vec![i], vec![-1.0])).collect();
        for _ in 0..structural {
            let target = rng.below(m);
            let mut rows: Vec<usize> = Vec::new();
            // Keep the diagonal entry so the basis stays comfortably nonsingular.
            rows.push(target);
            for _ in 0..per_column.saturating_sub(1) {
                let r = rng.below(m);
                if !rows.contains(&r) {
                    rows.push(r);
                }
            }
            let mut pairs: Vec<(usize, f64)> = rows.into_iter().map(|r| (r, rng.value())).collect();
            pairs.sort_unstable_by_key(|&(r, _)| r);
            // A strong diagonal keeps the basis well conditioned, so a residual this
            // test rejects is the factorization's fault and not the matrix's.
            for (r, v) in &mut pairs {
                if *r == target {
                    *v = 25.0;
                }
            }
            columns[target] = (
                pairs.iter().map(|&(r, _)| r).collect(),
                pairs.iter().map(|&(_, v)| v).collect(),
            );
        }
        columns
    }

    fn dense_column(m: usize, column: &(Vec<usize>, Vec<f64>)) -> Vec<f64> {
        let mut out = vec![0.0; m];
        for (&r, &v) in column.0.iter().zip(&column.1) {
            out[r] = v;
        }
        out
    }

    /// The largest relative residual of `B (B^-1 a) = a` over random right-hand
    /// sides, how much accuracy the factorization actually delivers.
    ///
    /// Checking that a solve *runs* says nothing. A factorization built on bad
    /// pivots still produces numbers; they are simply wrong enough, far enough
    /// downstream, to make the simplex conclude something false.
    fn worst_residual(m: usize, columns: &[(Vec<usize>, Vec<f64>)], lu: &Lu) -> f64 {
        let dense: Vec<Vec<f64>> = columns.iter().map(|c| dense_column(m, c)).collect();
        let mut rng = Rng(99);
        let mut worst: f64 = 0.0;
        let mut d = Vec::new();
        for _ in 0..3 {
            let a: Vec<f64> = (0..m).map(|_| rng.value()).collect();
            lu.ftran(&a, &mut d);
            let scale = a.iter().fold(0.0f64, |acc, v| acc.max(v.abs())).max(1.0);
            for i in 0..m {
                let got: f64 = (0..m).map(|p| dense[p][i] * d[p]).sum();
                worst = worst.max((got - a[i]).abs() / scale);
            }
        }
        worst
    }

    /// Coefficients spanning `10^spread` either side of one, which is what makes a
    /// basis hard to factorize accurately. A matrix of ones and twos does not
    /// distinguish a good factorization from a bad one.
    fn spread_basis(
        m: usize,
        structural: usize,
        per_column: usize,
        spread: f64,
        seed: u64,
    ) -> Vec<(Vec<usize>, Vec<f64>)> {
        let mut rng = Rng(seed);
        let mut columns: Vec<(Vec<usize>, Vec<f64>)> =
            (0..m).map(|i| (vec![i], vec![-1.0])).collect();
        for _ in 0..structural {
            let target = rng.below(m);
            let mut rows = vec![target];
            for _ in 0..per_column.saturating_sub(1) {
                let r = rng.below(m);
                if !rows.contains(&r) {
                    rows.push(r);
                }
            }
            let mut pairs: Vec<(usize, f64)> = rows
                .into_iter()
                .map(|r| {
                    let exponent = ((rng.next() % 2001) as f64 / 1000.0 - 1.0) * spread;
                    let magnitude = 10f64.powf(exponent);
                    (
                        r,
                        if rng.next().is_multiple_of(2) {
                            magnitude
                        } else {
                            -magnitude
                        },
                    )
                })
                .collect();
            pairs.sort_unstable_by_key(|&(r, _)| r);
            columns[target] = (
                pairs.iter().map(|&(r, _)| r).collect(),
                pairs.iter().map(|&(_, v)| v).collect(),
            );
        }
        columns
    }

    #[test]
    fn stays_accurate_on_a_basis_large_enough_for_pivoting_to_matter() {
        // The gap this closes: every other LU test here uses a handful of rows,
        // where any pivot order works and a Markowitz search cannot be wrong. A
        // change to pivot selection once passed the whole suite and then reported a
        // feasible LP infeasible on a 402-row model.
        //
        // Checked as a *residual*, not as "the solve ran". A factorization built on
        // bad pivots still returns numbers; they are simply wrong enough, far enough
        // downstream, for the simplex to conclude something false.
        for (m, structural) in [(200, 60), (500, 150), (900, 250)] {
            let columns = spread_basis(m, structural, 8, 0.5, 7 + m as u64);
            let lu =
                Lu::factor(m, &columns, 1e-12, None).unwrap_or_else(|e| panic!("m = {m}: {e:?}"));
            let residual = worst_residual(m, &columns, &lu);
            assert!(
                residual < 1e-7,
                "m = {m}: residual {residual:.3e}, the factorization is losing accuracy"
            );
        }
    }

    /// What the factorization does as the data gets worse conditioned.
    ///
    /// Not an assertion of quality, a record of a known limitation, measured. The
    /// factorization has no scaling step, so accuracy tracks the spread of the
    /// coefficients directly:
    ///
    /// | coefficient range | residual |
    /// |---|---|
    /// | 1x        | 6e-14 |
    /// | 10x       | 6e-10 |
    /// | 100x      | 7e-8  |
    /// | 1000x     | 2e-3  |
    /// | 10000x    | 9e0   |
    ///
    /// By a range of 1e4 the result is meaningless, and real models routinely carry
    /// 1e4 to 1e6. Equilibrating the matrix before factorizing is the standard
    /// remedy and is not implemented. This test asserts only the part that holds
    /// today, so the boundary is recorded rather than assumed away.
    #[test]
    fn accuracy_tracks_how_badly_scaled_the_data_is() {
        let m = 400;
        let well = worst_residual(
            m,
            &spread_basis(m, 120, 8, 0.0, 3),
            &Lu::factor(m, &spread_basis(m, 120, 8, 0.0, 3), 1e-12, None).unwrap(),
        );
        assert!(
            well < 1e-10,
            "uniform coefficients should factorize cleanly, got {well:.3e}"
        );

        // And the documented failure, so a future scaling step has something to beat.
        let bad_columns = spread_basis(m, 120, 8, 2.0, 3);
        let bad = worst_residual(
            m,
            &bad_columns,
            &Lu::factor(m, &bad_columns, 1e-12, None).unwrap(),
        );
        assert!(
            bad > well,
            "a 1e4 coefficient range is expected to be worse than a uniform one; \
             if this fails, scaling has been added and the bound above should be tightened"
        );
    }

    #[test]
    fn markowitz_keeps_fill_bounded_at_scale() {
        // What the pivot search is *for*. A search that picks poorly still produces
        // a usable factorization on a small matrix, and buries the solver in fill on
        // a real one, so this is checked where the difference shows.
        for (m, structural) in [(300, 90), (800, 240)] {
            let columns = spread_basis(m, structural, 8, 0.5, 11 + m as u64);
            let original: usize = columns.iter().map(|c| c.0.len()).sum();
            let lu = Lu::factor(m, &columns, 1e-12, None).unwrap();
            assert!(
                lu.nnz() < 6 * original,
                "m = {m}: {} nonzeros from {original}, fill has blown up",
                lu.nnz()
            );
        }
    }

    #[test]
    fn accuracy_survives_a_long_run_of_updates() {
        // The product-form file grows between refactorizations, and its error grows
        // with it. This is the regime the simplex spends its life in.
        let m = 400;
        let mut columns = realistic_basis(m, 120, 8, 31);
        let mut basis = crate::lp::basis::Basis::all_logical(m);
        basis.refactorize(&columns, 1e-9, None).unwrap();

        let mut rng = Rng(5);
        for step in 0..60 {
            let position = rng.below(m);
            let replacement = realistic_basis(m, 1, 6, 100 + step)[0].clone();
            let dense = dense_column(m, &replacement);
            let mut d = Vec::new();
            basis.ftran(&dense, &mut d);
            // Skip a pivot too small to be safe, exactly as the simplex would.
            if d[position].abs() < 1e-7 {
                continue;
            }
            basis.update(&d, position);
            columns[position] = replacement;
        }

        // B^-1 B must still be the identity after all of that.
        let dense: Vec<Vec<f64>> = columns.iter().map(|c| dense_column(m, c)).collect();
        let mut out = Vec::new();
        let mut worst: f64 = 0.0;
        for (j, column) in dense.iter().enumerate() {
            basis.ftran(column, &mut out);
            for (i, &got) in out.iter().enumerate() {
                let expected = if i == j { 1.0 } else { 0.0 };
                worst = worst.max((got - expected).abs());
            }
        }
        assert!(
            worst < 1e-6,
            "after 60 updates the inverse is off by {worst:.3e}"
        );
    }
}
