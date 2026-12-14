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

pub struct Level {
    pub n: usize,
    rowptr: Vec<u32>,
    col: Vec<u32>,
    val: Vec<f64>,
    diag: Vec<f64>,
    ci: Vec<i32>,
    cj: Vec<i32>,
    agg: Vec<u32>, // aggregate (coarse unknown) of each unknown; empty on the coarsest level
    x: Vec<f64>,
    b: Vec<f64>,
    r: Vec<f64>,
}

pub struct Mg {
    levels: Vec<Level>,
    chol: Vec<f64>, // lower triangle of the coarsest matrix, dense row-major
    pub alpha: f64, // coarse correction scale (piecewise-constant aggregation under-corrects)
    pub sweeps: u32,
}

const COARSEST: usize = 64;
const MAX_LEVELS: usize = 16;

impl Level {
    fn new(n: usize, rowptr: Vec<u32>, col: Vec<u32>, val: Vec<f64>, ci: Vec<i32>, cj: Vec<i32>) -> Level {
        let mut diag = vec![0.0; n];
        for i in 0..n {
            for k in rowptr[i] as usize..rowptr[i + 1] as usize {
                if col[k] as usize == i {
                    diag[i] += val[k];
                }
            }
        }
        Level { n, rowptr, col, val, diag, ci, cj, agg: Vec::new(), x: vec![0.0; n], b: vec![0.0; n], r: vec![0.0; n] }
    }

    fn gs_forward(&mut self) {
        for i in 0..self.n {
            let mut s = self.b[i];
            for k in self.rowptr[i] as usize..self.rowptr[i + 1] as usize {
                let j = self.col[k] as usize;
                if j != i {
                    s -= self.val[k] * self.x[j];
                }
            }
            self.x[i] = s / self.diag[i];
        }
    }

    fn gs_backward(&mut self) {
        for i in (0..self.n).rev() {
            let mut s = self.b[i];
            for k in self.rowptr[i] as usize..self.rowptr[i + 1] as usize {
                let j = self.col[k] as usize;
                if j != i {
                    s -= self.val[k] * self.x[j];
                }
            }
            self.x[i] = s / self.diag[i];
        }
    }

    fn residual(&mut self) {
        for i in 0..self.n {
            let mut s = self.b[i];
            for k in self.rowptr[i] as usize..self.rowptr[i + 1] as usize {
                s -= self.val[k] * self.x[self.col[k] as usize];
            }
            self.r[i] = s;
        }
    }

    /// Group the unknowns into 2 x 2 blocks, split into connected parts; build the coarse level.
    fn coarsen(&mut self) -> Level {
        let n = self.n;
        // key of each unknown's block
        let key: Vec<(i32, i32)> = (0..n).map(|i| (self.ci[i].div_euclid(2), self.cj[i].div_euclid(2))).collect();
        // union-find over links inside the same block
        let mut parent: Vec<u32> = (0..n as u32).collect();
        fn find(p: &mut [u32], mut a: u32) -> u32 {
            while p[a as usize] != a {
                p[a as usize] = p[p[a as usize] as usize];
                a = p[a as usize];
            }
            a
        }
        for i in 0..n {
            for k in self.rowptr[i] as usize..self.rowptr[i + 1] as usize {
                let j = self.col[k] as usize;
                if j != i && key[j] == key[i] && self.val[k] != 0.0 {
                    let (a, b) = (find(&mut parent, i as u32), find(&mut parent, j as u32));
                    if a != b {
                        parent[a.max(b) as usize] = a.min(b);
                    }
                }
            }
        }
        let mut id = vec![u32::MAX; n];
        let mut nc = 0usize;
        let mut ci = Vec::new();
        let mut cj = Vec::new();
        self.agg = vec![0; n];
        for i in 0..n {
            let root = find(&mut parent, i as u32) as usize;
            if id[root] == u32::MAX {
                id[root] = nc as u32;
                ci.push(key[i].0);
                cj.push(key[i].1);
                nc += 1;
            }
            self.agg[i] = id[root];
        }
        // Galerkin product A_c = P^T A P (P piecewise constant): sum the entries per aggregate pair.
        let mut rows: Vec<Vec<(u32, f64)>> = vec![Vec::new(); nc];
        for i in 0..n {
            let a = self.agg[i] as usize;
            for k in self.rowptr[i] as usize..self.rowptr[i + 1] as usize {
                let b = self.agg[self.col[k] as usize];
                rows[a].push((b, self.val[k]));
            }
        }
        let mut rowptr = Vec::with_capacity(nc + 1);
        let mut col = Vec::new();
        let mut val = Vec::new();
        rowptr.push(0u32);
        for row in rows.iter_mut() {
            row.sort_by_key(|e| e.0);
            let mut last = u32::MAX;
            for &(c, v) in row.iter() {
                if c == last {
                    *val.last_mut().unwrap() += v;
                } else {
                    col.push(c);
                    val.push(v);
                    last = c;
                }
            }
            rowptr.push(col.len() as u32);
        }
        Level::new(nc, rowptr, col, val, ci, cj)
    }
}

impl Mg {
    /// Build the hierarchy from the level-0 matrix in CSR form, with each unknown's cell (i, j).
    pub fn build(n: usize, rowptr: Vec<u32>, col: Vec<u32>, val: Vec<f64>, ci: Vec<i32>, cj: Vec<i32>) -> Mg {
        let mut levels = vec![Level::new(n, rowptr, col, val, ci, cj)];
        while levels.last().unwrap().n > COARSEST && levels.len() < MAX_LEVELS {
            let next = levels.last_mut().unwrap().coarsen();
            if next.n as f64 > 0.85 * levels.last().unwrap().n as f64 {
                levels.last_mut().unwrap().agg.clear();
                break; // coarsening stalled (e.g. long one-cell channels)
            }
            levels.push(next);
        }
        let mut mg = Mg { levels, chol: Vec::new(), alpha: 1.0, sweeps: 1 };
        mg.factor_coarsest();
        mg
    }

    pub fn n_levels(&self) -> usize {
        self.levels.len()
    }

    fn factor_coarsest(&mut self) {
        let lv = self.levels.last().unwrap();
        let n = lv.n;
        if n > 1500 {
            self.chol.clear(); // too big to factor: Gauss-Seidel sweeps instead
            return;
        }
        let mut a = vec![0.0; n * n];
        for i in 0..n {
            for k in lv.rowptr[i] as usize..lv.rowptr[i + 1] as usize {
                a[i * n + lv.col[k] as usize] += lv.val[k];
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
        let a = &self.chol;
        for i in 0..n {
            let mut s = lv.b[i];
            for k in 0..i {
                s -= a[i * n + k] * lv.x[k];
            }
            lv.x[i] = s / a[i * n + i];
        }
        for i in (0..n).rev() {
            let mut s = lv.x[i];
            for k in i + 1..n {
                s -= a[k * n + i] * lv.x[k];
            }
            lv.x[i] = s / a[i * n + i];
        }
    }

    fn vcycle(&mut self, l: usize) {
        if l + 1 == self.levels.len() {
            self.solve_coarsest();
            return;
        }
        {
            let lv = &mut self.levels[l];
            for x in lv.x.iter_mut() {
                *x = 0.0;
            }
            for _ in 0..self.sweeps {
                lv.gs_forward();
            }
            lv.residual();
        }
        {
            let (fine, coarse) = self.levels.split_at_mut(l + 1);
            let (f, c) = (&fine[l], &mut coarse[0]);
            for x in c.b.iter_mut() {
                *x = 0.0;
            }
            for i in 0..f.n {
                c.b[f.agg[i] as usize] += f.r[i];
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

    /// z = M^-1 r on level-0 vectors.
    pub fn apply(&mut self, r: &[f64], z: &mut [f64]) {
        self.levels[0].b.copy_from_slice(r);
        self.vcycle(0);
        z.copy_from_slice(&self.levels[0].x);
    }
}
