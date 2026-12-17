//! Aggregation multigrid for the pressure Poisson matrix, used as the
//! preconditioner of the conjugate gradient solve.
//!
//! Level 0 is the fluid-cell matrix A (symmetric positive definite). Each
//! coarser level groups the unknowns of a 2 x 2 block of cells into
//! aggregates (split where the block is not connected, so a thin wall never
//! joins the two sides), with piecewise-constant prolongation P and the
//! Galerkin operator A_c = P^T A P. Masks, periodic links and fixed-pressure
//! edges carry over to the coarse levels without special cases.
//!
//! One V-cycle: forward Gauss-Seidel, restrict the residual, recurse, add the
//! scaled coarse correction, backward Gauss-Seidel. The pre- and post-smoothers
//! are each other's transpose, so the cycle is a symmetric preconditioner. The
//! coarsest level is solved exactly by a dense Cholesky factorisation.
//! The work per cycle is O(n), so the CG iteration count stays nearly flat as
//! the grid grows, which is what lets one device run large grids.
//!
//! Storage is chosen for large grids on a phone:
//!   * the cycle runs in single precision (the conjugate gradient outside
//!     stays in double precision, so the solve converges to the same answer);
//!     the residual is scaled to order one before it is narrowed;
//!   * level 0 has no stored matrix: it reads the solver's four neighbour
//!     links per cell (off-diagonal entries are all -1), on the grid's own
//!     numbering, with one extra zero slot standing in for missing links;
//!     its sweeps visit only the fluid cells, as chains linked west to east;
//!   * a Gauss-Seidel sweep adds the unknown it has just updated last, so the
//!     other terms of the next row do not wait for it (level 0 keeps it in a
//!     register along a chain, coarse rows store their columns in that order);
//!   * coarse levels keep their off-diagonal entries in CSR form (the entries
//!     are sums of -1, exact in single precision);
//!   * the residual is restricted as it is computed, so no level stores it;
//!   * the dense factor of the coarsest level stays in double precision.

struct Level {
    n: usize,
    rowptr: Vec<u32>,
    col: Vec<u32>,
    val: Vec<f32>, // off-diagonal entries
    diag: Vec<f32>,
    dinv: Vec<f32>,
    agg: Vec<u32>, // aggregate (coarse unknown) of each unknown; empty on the coarsest level
    x: Vec<f32>,   // n + 1 entries, the last one stays zero
    b: Vec<f32>,   // n + 1 entries, the last one collects what level 0 restricts from non-fluid cells
}

pub struct Mg {
    n: usize, // grid cells
    diag0: Vec<f32>,
    dinv0: Vec<f32>, // 0 on non-fluid cells, which keeps their x at zero
    agg0: Vec<u32>,  // aggregate of each cell; non-fluid cells point at the spare slot of level 1
    x0: Vec<f32>,    // n + 1 entries, the last one stays zero
    b0: Vec<f32>,    // stays zero on non-fluid cells
    chains: Vec<(u32, u32)>, // fluid cells: first cell and length of each stretch linked west to east
    levels: Vec<Level>, // levels 1, 2, ...
    chol: Vec<f64>,     // lower triangle of the coarsest matrix, dense row-major
    cx: Vec<f64>,
    pub alpha: f32, // coarse correction scale (piecewise-constant aggregation under-corrects)
    pub sweeps: u32,
}

const COARSEST: usize = 64;
const MAX_LEVELS: usize = 16;
const CHOL_MAX: usize = 512; // dense factor of at most 512^2 doubles (2 MB)

fn find(p: &mut [u32], mut a: u32) -> u32 {
    while p[a as usize] != a {
        p[a as usize] = p[p[a as usize] as usize];
        a = p[a as usize];
    }
    a
}

fn union(p: &mut [u32], i: u32, j: u32) {
    let (a, b) = (find(p, i), find(p, j));
    if a != b {
        p[a.max(b) as usize] = a.min(b);
    }
}

/// Number the roots in order of first appearance. Returns the number of aggregates;
/// `agg[i]` is u32::MAX where `live(i)` is false.
fn number(parent: &mut [u32], agg: &mut [u32], live: &dyn Fn(usize) -> bool) -> usize {
    let n = parent.len();
    let mut id = vec![u32::MAX; n];
    let mut nc = 0usize;
    for i in 0..n {
        if !live(i) {
            agg[i] = u32::MAX;
            continue;
        }
        let root = find(parent, i as u32) as usize;
        if id[root] == u32::MAX {
            id[root] = nc as u32;
            nc += 1;
        }
        agg[i] = id[root];
    }
    nc
}

/// Galerkin product A_c = P^T A P for piecewise-constant P. `row(i, emit)` emits the
/// entries (coarse column, value) of fine row i; `agg[i]` is its coarse row (u32::MAX: none).
fn galerkin(nc: usize, agg: &[u32], row: &dyn Fn(usize, &mut dyn FnMut(u32, f32))) -> Level {
    // fine rows grouped by aggregate (counting sort)
    let mut start = vec![0u32; nc + 1];
    for &a in agg {
        if a != u32::MAX {
            start[a as usize + 1] += 1;
        }
    }
    for a in 0..nc {
        start[a + 1] += start[a];
    }
    let mut next = start.clone();
    let mut members = vec![0u32; start[nc] as usize];
    for (i, &a) in agg.iter().enumerate() {
        if a != u32::MAX {
            members[next[a as usize] as usize] = i as u32;
            next[a as usize] += 1;
        }
    }
    drop(next);
    let mut rowptr = Vec::with_capacity(nc + 1);
    let mut col: Vec<u32> = Vec::new();
    let mut val: Vec<f32> = Vec::new();
    let mut diag = vec![0f32; nc];
    let mut ent: Vec<(u32, f32)> = Vec::new();
    rowptr.push(0u32);
    for a in 0..nc {
        ent.clear();
        for &i in &members[start[a] as usize..start[a + 1] as usize] {
            row(i as usize, &mut |c, v| ent.push((c, v)));
        }
        // columns above the diagonal first, then those below, each in rising order: a forward
        // sweep then reads the unknown it has just updated last, and so does a backward
        // sweep, which walks the row from its end
        ent.sort_unstable_by_key(|e| ((e.0 as usize) < a, e.0));
        let mut last = u32::MAX;
        for &(c, v) in ent.iter() {
            if c as usize == a {
                diag[a] += v;
            } else if c == last {
                *val.last_mut().unwrap() += v;
            } else {
                col.push(c);
                val.push(v);
                last = c;
            }
        }
        rowptr.push(col.len() as u32);
    }
    col.shrink_to_fit();
    val.shrink_to_fit();
    let dinv = diag.iter().map(|&d| if d > 0.0 { 1.0 / d } else { 0.0 }).collect();
    Level { n: nc, rowptr, col, val, diag, dinv, agg: Vec::new(), x: vec![0.0; nc + 1], b: vec![0.0; nc + 1] }
}

impl Level {
    #[inline(never)]
    fn gs_forward(&mut self) {
        let (rowptr, col, val, dinv, b) = (&self.rowptr[..], &self.col[..], &self.val[..], &self.dinv[..], &self.b[..]);
        let x = &mut self.x[..];
        for i in 0..self.n {
            let mut s = b[i];
            for k in rowptr[i] as usize..rowptr[i + 1] as usize {
                s -= val[k] * x[col[k] as usize];
            }
            x[i] = s * dinv[i];
        }
    }

    #[inline(never)]
    fn gs_backward(&mut self) {
        let (rowptr, col, val, dinv, b) = (&self.rowptr[..], &self.col[..], &self.val[..], &self.dinv[..], &self.b[..]);
        let x = &mut self.x[..];
        for i in (0..self.n).rev() {
            let mut s = b[i];
            for k in (rowptr[i] as usize..rowptr[i + 1] as usize).rev() {
                s -= val[k] * x[col[k] as usize];
            }
            x[i] = s * dinv[i];
        }
    }

    /// Group the unknowns into 2 x 2 blocks of the cells (ci, cj) they stand for, split into
    /// connected parts, and build the coarse level. Returns it with its own (ci, cj).
    fn coarsen(&mut self, ci: &[i32], cj: &[i32]) -> (Level, Vec<i32>, Vec<i32>) {
        let n = self.n;
        let key = |i: usize| (ci[i].div_euclid(2), cj[i].div_euclid(2));
        let mut parent: Vec<u32> = (0..n as u32).collect();
        for i in 0..n {
            for k in self.rowptr[i] as usize..self.rowptr[i + 1] as usize {
                let j = self.col[k] as usize;
                if self.val[k] != 0.0 && key(j) == key(i) {
                    union(&mut parent, i as u32, j as u32);
                }
            }
        }
        let mut agg = vec![0u32; n];
        let nc = number(&mut parent, &mut agg, &|_| true);
        drop(parent);
        let (mut ci2, mut cj2) = (vec![0i32; nc], vec![0i32; nc]);
        for i in 0..n {
            let (a, b) = key(i);
            ci2[agg[i] as usize] = a;
            cj2[agg[i] as usize] = b;
        }
        let next = {
            let (rowptr, col, val, diag) = (&self.rowptr, &self.col, &self.val, &self.diag);
            let aggr = &agg;
            galerkin(nc, aggr, &|i, emit| {
                emit(aggr[i], diag[i]);
                for k in rowptr[i] as usize..rowptr[i + 1] as usize {
                    emit(aggr[col[k] as usize], val[k]);
                }
            })
        };
        self.agg = agg;
        (next, ci2, cj2)
    }
}

impl Mg {
    /// Build the hierarchy for an nx-wide grid of n cells. `nb` holds four links per cell
    /// (a cell index, or n for none) and `diag` the diagonal (0 on non-fluid cells).
    pub fn build(nx: usize, n: usize, nb: &[u32], diag: &[f64]) -> Option<Mg> {
        let fluid = |c: usize| diag[c] > 0.0;
        if !(0..n).any(fluid) {
            return None;
        }
        // the level-0 sweeps index without bounds checks: every link is a cell index or n
        assert!(nb.len() >= 4 * n && diag.len() >= n && nb[..4 * n].iter().all(|&b| b as usize <= n));
        let mut chains: Vec<(u32, u32)> = Vec::new();
        for c in 0..n {
            if !fluid(c) {
                continue;
            }
            match chains.last_mut() {
                Some(s) if (s.0 + s.1) as usize == c && nb[4 * c] as usize == c - 1 && nb[4 * c - 3] as usize == c => s.1 += 1,
                _ => chains.push((c as u32, 1)),
            }
        }
        chains.shrink_to_fit();
        // level 0 -> level 1
        let block = |c: usize| ((c % nx) / 2, (c / nx) / 2);
        let mut parent: Vec<u32> = (0..n as u32).collect();
        for c in 0..n {
            if !fluid(c) {
                continue;
            }
            for t in 0..4 {
                let b = nb[4 * c + t] as usize;
                if b < n && block(b) == block(c) {
                    union(&mut parent, c as u32, b as u32);
                }
            }
        }
        let mut agg0 = vec![0u32; n];
        let nc = number(&mut parent, &mut agg0, &fluid);
        drop(parent);
        let (mut ci, mut cj) = (vec![0i32; nc], vec![0i32; nc]);
        for c in 0..n {
            if agg0[c] != u32::MAX {
                let (a, b) = block(c);
                ci[agg0[c] as usize] = a as i32;
                cj[agg0[c] as usize] = b as i32;
            }
        }
        let first = {
            let aggr = &agg0;
            galerkin(nc, aggr, &|c, emit| {
                emit(aggr[c], diag[c] as f32);
                for t in 0..4 {
                    let b = nb[4 * c + t] as usize;
                    if b < n {
                        emit(aggr[b], -1.0);
                    }
                }
            })
        };
        for a in agg0.iter_mut() {
            if *a == u32::MAX {
                *a = nc as u32; // the spare slot of level 1
            }
        }
        let mut levels = vec![first];
        while levels.last().unwrap().n > COARSEST && levels.len() < MAX_LEVELS {
            let (next, ci2, cj2) = levels.last_mut().unwrap().coarsen(&ci, &cj);
            if next.n as f64 > 0.85 * levels.last().unwrap().n as f64 {
                levels.last_mut().unwrap().agg = Vec::new();
                break; // coarsening stalled (e.g. long one-cell channels)
            }
            levels.push(next);
            ci = ci2;
            cj = cj2;
        }
        let diag0: Vec<f32> = diag[..n].iter().map(|&d| d as f32).collect();
        let dinv0: Vec<f32> = diag[..n].iter().map(|&d| if d > 0.0 { (1.0 / d) as f32 } else { 0.0 }).collect();
        let mut mg = Mg {
            n,
            diag0,
            dinv0,
            agg0,
            x0: vec![0.0; n + 1],
            b0: vec![0.0; n + 1],
            chains,
            levels,
            chol: Vec::new(),
            cx: Vec::new(),
            alpha: 1.0,
            sweeps: 1,
        };
        mg.factor_coarsest();
        Some(mg)
    }

    pub fn n_levels(&self) -> usize {
        self.levels.len() + 1
    }

    fn factor_coarsest(&mut self) {
        let lv = self.levels.last().unwrap();
        let n = lv.n;
        self.chol = Vec::new();
        self.cx = Vec::new();
        if n > CHOL_MAX {
            return; // too big to factor: Gauss-Seidel sweeps instead
        }
        let mut a = vec![0.0f64; n * n];
        for i in 0..n {
            a[i * n + i] = lv.diag[i] as f64;
            for k in lv.rowptr[i] as usize..lv.rowptr[i + 1] as usize {
                a[i * n + lv.col[k] as usize] += lv.val[k] as f64;
            }
        }
        for j in 0..n {
            let mut d = a[j * n + j];
            for k in 0..j {
                d -= a[j * n + k] * a[j * n + k];
            }
            let d = if d > 1e-14 { d.sqrt() } else { 1e-7 };
            a[j * n + j] = d;
            for i in j + 1..n {
                let mut s = a[i * n + j];
                for k in 0..j {
                    s -= a[i * n + k] * a[j * n + k];
                }
                a[i * n + j] = s / d;
            }
        }
        self.chol = a;
        self.cx = vec![0.0; n];
    }

    fn solve_coarsest(&mut self) {
        let lv = self.levels.last_mut().unwrap();
        let n = lv.n;
        if self.chol.is_empty() {
            for x in lv.x.iter_mut() {
                *x = 0.0;
            }
            for _ in 0..20 {
                lv.gs_forward();
                lv.gs_backward();
            }
            return;
        }
        let (a, x) = (&self.chol, &mut self.cx);
        for i in 0..n {
            let mut s = lv.b[i] as f64;
            for k in 0..i {
                s -= a[i * n + k] * x[k];
            }
            x[i] = s / a[i * n + i];
        }
        for i in (0..n).rev() {
            let mut s = x[i];
            for k in i + 1..n {
                s -= a[k * n + i] * x[k];
            }
            x[i] = s / a[i * n + i];
            lv.x[i] = x[i] as f32;
        }
    }

    fn vcycle(&mut self, l: usize) {
        if l + 1 == self.levels.len() {
            self.solve_coarsest();
            return;
        }
        {
            let (fine, coarse) = self.levels.split_at_mut(l + 1);
            let (f, c) = (&mut fine[l], &mut coarse[0]);
            for x in f.x.iter_mut() {
                *x = 0.0;
            }
            for _ in 0..self.sweeps {
                f.gs_forward();
            }
            for x in c.b.iter_mut() {
                *x = 0.0;
            }
            // residual, restricted as it is computed
            for i in 0..f.n {
                let mut s = f.b[i] - f.diag[i] * f.x[i];
                for k in f.rowptr[i] as usize..f.rowptr[i + 1] as usize {
                    s -= f.val[k] * f.x[f.col[k] as usize];
                }
                c.b[f.agg[i] as usize] += s;
            }
        }
        self.vcycle(l + 1);
        {
            let alpha = self.alpha;
            let (fine, coarse) = self.levels.split_at_mut(l + 1);
            let (f, c) = (&mut fine[l], &coarse[0]);
            for i in 0..f.n {
                f.x[i] += alpha * c.x[f.agg[i] as usize];
            }
            for _ in 0..self.sweeps {
                f.gs_backward();
            }
        }
    }

    // The level-0 sweeps run over the chains of fluid cells (the others keep x = 0)
    // and index without bounds checks: every link is a cell index or n, the zero
    // slot, which `build` checks.

    // A Gauss-Seidel sweep is one long chain: each cell waits for the cell before it.
    // Within a chain of cells that value is kept at hand and added last, after the sum
    // of the other three neighbours, so the wait per cell is one addition and one product.

    #[inline(never)]
    fn gs0_forward(&mut self, nb: &[u32]) {
        let n = self.n;
        let (x, b, dinv) = (&mut self.x0[..n + 1], &self.b0[..n], &self.dinv0[..n]);
        let nb = &nb[..4 * n];
        for &(s, len) in &self.chains {
            let (s, e) = (s as usize, (s + len) as usize);
            unsafe {
                // west of the first cell: a cell of another chain, or the zero slot
                let mut last = *x.get_unchecked(*nb.get_unchecked(4 * s) as usize);
                for c in s..e {
                    let rest = *b.get_unchecked(c)
                        + *x.get_unchecked(*nb.get_unchecked(4 * c + 1) as usize)
                        + *x.get_unchecked(*nb.get_unchecked(4 * c + 2) as usize)
                        + *x.get_unchecked(*nb.get_unchecked(4 * c + 3) as usize);
                    last = (rest + last) * *dinv.get_unchecked(c);
                    *x.get_unchecked_mut(c) = last;
                }
            }
        }
    }

    #[inline(never)]
    fn gs0_backward(&mut self, nb: &[u32]) {
        let n = self.n;
        let (x, b, dinv) = (&mut self.x0[..n + 1], &self.b0[..n], &self.dinv0[..n]);
        let nb = &nb[..4 * n];
        for &(s, len) in self.chains.iter().rev() {
            let (s, e) = (s as usize, (s + len) as usize);
            unsafe {
                // east of the last cell
                let mut last = *x.get_unchecked(*nb.get_unchecked(4 * e - 3) as usize);
                for c in (s..e).rev() {
                    let rest = *b.get_unchecked(c)
                        + *x.get_unchecked(*nb.get_unchecked(4 * c) as usize)
                        + *x.get_unchecked(*nb.get_unchecked(4 * c + 2) as usize)
                        + *x.get_unchecked(*nb.get_unchecked(4 * c + 3) as usize);
                    last = (rest + last) * *dinv.get_unchecked(c);
                    *x.get_unchecked_mut(c) = last;
                }
            }
        }
    }

    #[inline(never)]
    fn restrict0(&mut self, nb: &[u32]) {
        let n = self.n;
        let (x, b, diag, agg) = (&self.x0[..n + 1], &self.b0[..n], &self.diag0[..n], &self.agg0[..n]);
        let nb = &nb[..4 * n];
        let cb = &mut self.levels[0].b[..];
        for v in cb.iter_mut() {
            *v = 0.0;
        }
        for &(s, len) in &self.chains {
            for c in s as usize..(s + len) as usize {
                let s = unsafe {
                    *b.get_unchecked(c) - *diag.get_unchecked(c) * *x.get_unchecked(c)
                        + *x.get_unchecked(*nb.get_unchecked(4 * c) as usize)
                        + *x.get_unchecked(*nb.get_unchecked(4 * c + 1) as usize)
                        + *x.get_unchecked(*nb.get_unchecked(4 * c + 2) as usize)
                        + *x.get_unchecked(*nb.get_unchecked(4 * c + 3) as usize)
                };
                cb[agg[c] as usize] += s;
            }
        }
    }

    /// z = M^-1 r on grid vectors. `rmax` is the largest |r|: the residual is scaled
    /// by it to order one before it is narrowed to single precision.
    /// Safety: `nb` holds the links the hierarchy was built from, unchanged.
    pub unsafe fn apply(&mut self, nb: &[u32], r: &[f64], rmax: f64, z: &mut [f64]) {
        let n = self.n;
        assert!(nb.len() >= 4 * n && r.len() >= n && z.len() >= n);
        let scale = if rmax > 0.0 { 1.0 / rmax } else { 1.0 };
        for &(s, len) in &self.chains {
            let (s, e) = (s as usize, (s + len) as usize);
            for (b, &r) in self.b0[s..e].iter_mut().zip(&r[s..e]) {
                *b = (r * scale) as f32;
            }
        }
        for x in self.x0.iter_mut() {
            *x = 0.0;
        }
        for _ in 0..self.sweeps {
            self.gs0_forward(nb);
        }
        self.restrict0(nb);
        self.vcycle(0);
        {
            let alpha = self.alpha;
            let cx = &self.levels[0].x;
            for &(s, len) in &self.chains {
                let (s, e) = (s as usize, (s + len) as usize);
                for (x, &a) in self.x0[s..e].iter_mut().zip(&self.agg0[s..e]) {
                    *x += alpha * cx[a as usize];
                }
            }
        }
        for _ in 0..self.sweeps {
            self.gs0_backward(nb);
        }
        for (z, &x) in z[..n].iter_mut().zip(&self.x0[..n]) {
            *z = x as f64 * rmax;
        }
    }
}
