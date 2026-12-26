// Written for solidcorex. Apache-2.0.
//! Fixed-size research fixture. Linear, plane stress. Units mm and N.
mod field;
pub mod grid;
pub use field::external_plate;
mod fixture;
pub use fixture::{HEIGHT, WIDTH, idler};

use scx_num::{
    banded::{BandedError, solve_banded_many},
    budget::{Budget, Stop},
    fmath::powf,
};

const TARGET: f64 = 0.385;
const WEIGHTS: [f64; 3] = [0.5, 0.25, 0.25];
const FLOOR: f64 = 1e-5;
type Matrix = [[f64; 8]; 8];

#[derive(Debug)]
pub enum Failure {
    Fixture,
    Budget,
    Cancelled,
    Solve(BandedError),
    InvalidUpdate,
}

struct Cell {
    index: usize,
    pad: bool,
    dofs: [Option<usize>; 8],
}

pub struct Model {
    cells: Vec<Cell>,
    rhs: Vec<[f64; 3]>,
    band: usize,
    filter: Vec<Vec<(usize, f64)>>,
    dv: Vec<f64>,
    stiffness: Matrix,
}

pub struct State {
    pub penalty: f64,
    pub density: Vec<f64>,
    pub mean: f64,
    pub compliance: f64,
    pub next_change: f64,
}

// Four-node bilinear square in counterclockwise order. Engineering shear.
// Two Gauss points on each axis. The area Jacobian is 1/4.
fn q4() -> Matrix {
    let mut k = [[0.; 8]; 8];
    let nu = 0.33;
    let scale = 69000. * 6. / (4. * (1. - nu * nu));
    let t = 1. / 3_f64.sqrt();
    for a in [-t, t] {
        for b in [-t, t] {
            let x = [b - 1., 1. - b, 1. + b, -1. - b];
            let y = [a - 1., -1. - a, 1. + a, 1. - a];
            let strain = |i: usize| {
                let (u, v) = (0.5 * x[i / 2], 0.5 * y[i / 2]);
                if i.is_multiple_of(2) {
                    [u, 0., v]
                } else {
                    [0., v, u]
                }
            };
            for (i, row) in k.iter_mut().enumerate() {
                let [p, q, r] = strain(i);
                for (j, value) in row.iter_mut().enumerate() {
                    let [u, v, w] = strain(j);
                    *value +=
                        scale * (p * u + q * v + nu * (p * v + q * u) + (1. - nu) * 0.5 * r * w);
                }
            }
        }
    }
    k
}

// Normalized cone filter on the design domain only.
fn filters(cells: &[Cell]) -> Vec<Vec<(usize, f64)>> {
    let mut lookup = vec![None; WIDTH * HEIGHT];
    for (i, e) in cells.iter().enumerate() {
        lookup[e.index] = Some(i);
    }
    cells
        .iter()
        .map(|e| {
            let (x, y) = (e.index % WIDTH, e.index / WIDTH);
            let mut row = Vec::new();
            let mut sum = 0.;
            for j in y.saturating_sub(4)..=(y + 4).min(HEIGHT - 1) {
                for i in x.saturating_sub(4)..=(x + 4).min(WIDTH - 1) {
                    let w = 4.8 - ((x.abs_diff(i).pow(2) + y.abs_diff(j).pow(2)) as f64).sqrt();
                    if let Some(k) = lookup[j * WIDTH + i]
                        && w > 0.
                    {
                        row.push((k, w));
                        sum += w;
                    }
                }
            }
            for (_, w) in &mut row {
                *w /= sum;
            }
            row
        })
        .collect()
}

fn transpose(filter: &[Vec<(usize, f64)>], v: &[f64]) -> Vec<f64> {
    let mut out = vec![0.; filter.len()];
    for (row, value) in filter.iter().zip(v) {
        for &(j, w) in row {
            out[j] += w * value;
        }
    }
    out
}

impl Model {
    fn new(cells: Vec<Cell>, rhs: Vec<[f64; 3]>) -> Result<Self, Failure> {
        let n = rhs.len();
        let band = cells
            .iter()
            .filter_map(|e| {
                let it = e.dofs.iter().flatten();
                let lo = it.clone().min()?;
                Some(it.max()? - lo)
            })
            .max()
            .ok_or(Failure::Fixture)?;
        if n == 0 || n > 20000 || band > 180 || cells.len() > WIDTH * HEIGHT {
            return Err(Failure::Fixture);
        }
        let filter = filters(&cells);
        let active: Vec<_> = cells.iter().map(|e| if e.pad { 0. } else { 1. }).collect();
        let dv = transpose(&filter, &active);
        Ok(Self {
            cells,
            rhs,
            band,
            filter,
            dv,
            stiffness: q4(),
        })
    }

    fn analyze(
        &self,
        x: &[f64],
        p: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<f64>, f64, Vec<f64>), Failure> {
        let check = || stop.check().map_err(|_| Failure::Cancelled);
        check()?;
        let n = self.rhs.len();
        let width = 2 * self.band + 1;
        // Reserve the band work and cell passes before allocating the matrix.
        budget
            .charge((n * (self.band + 8).pow(2) + self.cells.len() * 1024) as u64)
            .map_err(|_| Failure::Budget)?;
        let mut rows = vec![0.; n * width];
        let mut rho = Vec::with_capacity(x.len());
        for (cell, row) in self.cells.iter().zip(&self.filter) {
            let r = if cell.pad {
                1.
            } else {
                row.iter().map(|&(j, w)| x[j] * w).sum()
            };
            rho.push(r);
            let scale = FLOOR + (1. - FLOOR) * powf(r, p);
            for (line, i) in self.stiffness.iter().zip(cell.dofs) {
                if let Some(a) = i {
                    for (&v, b) in line.iter().zip(cell.dofs) {
                        if let Some(b) = b {
                            rows[a * width + self.band + b - a] += scale * v;
                        }
                    }
                }
            }
        }
        check()?;
        let u = solve_banded_many(n, self.band, &rows, &self.rhs, 1e-14).map_err(Failure::Solve)?;
        check()?;
        let mut compliance = 0.;
        for (force, disp) in self.rhs.iter().zip(&u) {
            for j in 0..3 {
                compliance += WEIGHTS[j] * force[j] * disp[j];
            }
        }
        // Negative derivative of F^T u, first in physical space, then in design space.
        let dc: Vec<_> = self
            .cells
            .iter()
            .zip(&rho)
            .map(|(e, &r)| {
                if e.pad {
                    return 0.;
                }
                let local = e.dofs.map(|i| i.map_or([0.; 3], |i| u[i]));
                let mut energy = 0.;
                for (c, w) in WEIGHTS.into_iter().enumerate() {
                    for (a, line) in local.iter().zip(&self.stiffness) {
                        let force: f64 = line.iter().zip(&local).map(|(k, b)| k * b[c]).sum();
                        energy += w * a[c] * force;
                    }
                }
                p * (1. - FLOOR) * powf(r, p - 1.) * energy
            })
            .collect();
        Ok((rho, compliance, transpose(&self.filter, &dc)))
    }

    /// Return the evaluated states, including the initial design. Keep the
    /// unanalysed update after the last iteration out of the exported shape.
    pub fn solve(
        &self,
        count: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<State>, Failure> {
        if !(1..=100).contains(&count) {
            return Err(Failure::Fixture);
        }
        let n = self.cells.len() as f64;
        let pads = self.cells.iter().filter(|e| e.pad).count() as f64;
        let start = (TARGET * n - pads) / (n - pads);
        if !(0.0001..1.).contains(&start) {
            return Err(Failure::Fixture);
        }
        let mut x: Vec<_> = self
            .cells
            .iter()
            .map(|e| if e.pad { 1. } else { start })
            .collect();
        let mut states = Vec::new();
        for it in 0..count {
            let penalty = (1.7 + 0.04 * it as f64).min(3.3);
            let (rho, compliance, dc) = self.analyze(&x, penalty, budget, stop)?;
            let mut hi: f64 = 0.;
            let mut ratio = Vec::with_capacity(x.len());
            for (i, v) in dc.iter().enumerate() {
                let q = v / self.dv[i].max(1e-15);
                if !q.is_finite() {
                    return Err(Failure::InvalidUpdate);
                }
                if !self.cells[i].pad {
                    hi = hi.max(q * 10.);
                }
                ratio.push(q.max(0.));
            }
            if hi <= 0. || !hi.is_finite() || !compliance.is_finite() {
                return Err(Failure::InvalidUpdate);
            }
            // Optimality criteria with a 0.13 move limit. Volume includes fixed pads.
            let mut lo = 0.;
            let mut next = x.clone();
            for _ in 0..46 {
                let lambda = 0.5 * (lo + hi);
                let mut volume = pads;
                for (i, y) in next.iter_mut().enumerate() {
                    if !self.cells[i].pad {
                        *y = (x[i] * (ratio[i] / lambda).sqrt())
                            .clamp((x[i] - 0.13).max(0.0001), (x[i] + 0.13).min(1.));
                    }
                    volume += self.dv[i] * *y;
                }
                if volume > TARGET * n {
                    lo = lambda;
                } else {
                    hi = lambda;
                }
            }
            let next_change = next
                .iter()
                .zip(&x)
                .map(|(a, b)| (a - b).abs())
                .fold(0., f64::max);
            let mean = rho.iter().sum::<f64>() / n;
            let mut density = vec![0.; WIDTH * HEIGHT];
            for (e, r) in self.cells.iter().zip(rho) {
                density[e.index] = r;
            }
            states.push(State {
                penalty,
                density,
                mean,
                compliance,
                next_change,
            });
            x = next;
        }
        Ok(states)
    }
}

#[cfg(test)]
mod tests;
