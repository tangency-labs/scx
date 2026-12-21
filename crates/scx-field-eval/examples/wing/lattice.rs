// Written for solidcorex.
//! Linearized flat mean surface. See WING.md for signs, units and limits.
use super::{Design, HALF_SPAN, ROOT};
use scx_num::{
    fmath::{cos, hypot},
    matrix::Matrix,
};
use std::f64::consts::PI;

#[derive(Debug, Clone, Copy)]
pub(super) struct Estimate {
    pub cl: f64,
    pub cdi: f64,
    pub residual: f64,
}

#[derive(Clone, Copy)]
struct Panel {
    a: [f64; 2],
    b: [f64; 2],
    control: [f64; 2],
}

// Vertical velocity for unit circulation in the XY plane. Bound vortex
// from a to b, then a straight wake from b to +infinity and back to a.
fn influence(
    [x, y]: [f64; 2],
    Panel {
        a: [ax, ay],
        b: [bx, by],
        ..
    }: Panel,
) -> f64 {
    let (xa, ya, xb, yb) = (x - ax, y - ay, x - bx, y - by);
    let (ra, rb) = (hypot(xa, ya), hypot(xb, yb));
    let (dx, dy) = (bx - ax, by - ay);
    let bound = (dx * (xa / ra - xb / rb) + dy * (ya / ra - yb / rb)) / (dx * ya - dy * xa);
    let wake = (1. + xb / rb) / yb - (1. + xa / ra) / ya;
    (bound + wake) / (4. * PI)
}

fn panels(d: Design, rows: u32, strips: u32) -> Vec<Panel> {
    let edge = |i: u32| -HALF_SPAN * cos(PI * f64::from(i) / f64::from(strips));
    let point = |y: f64, u: f64| {
        let eta = y.abs() / HALF_SPAN;
        [d.sweep_mm * eta + u * (ROOT + (d.tip_mm - ROOT) * eta), y]
    };
    let mut out = Vec::new();
    for j in 0..strips {
        let (l, r) = (edge(j), edge(j + 1));
        for i in 0..rows {
            let u = |f: f64| (f64::from(i) + f) / f64::from(rows);
            out.push(Panel {
                a: point(l, u(0.25)),
                b: point(r, u(0.25)),
                control: point(l.midpoint(r), u(0.75)),
            });
        }
    }
    out
}

// Fourier analysis of the planar far wake. Project the piecewise constant
// Gamma/U on cosine-spaced strips onto the first N sine modes. Integrating
// mode one exactly preserves the strip-area lift integral. The sum of squares
// enforces CDi >= CL²/(pi AR), even on a coarse grid.
fn coefficients(load: &[f64], span: f64, area: f64) -> (f64, f64) {
    let aspect = span * span / area;
    let mut lift = 0.;
    let mut drag = 0.;
    for n in 1..=load.len() {
        let k = n as f64;
        let step = PI * k / load.len() as f64;
        let integral = load
            .iter()
            .enumerate()
            .map(|(j, g)| g * (cos(step * j as f64) - cos(step * (j + 1) as f64)) / k)
            .sum::<f64>();
        let mode = integral / (PI * span);
        if n == 1 {
            lift = PI * aspect * mode;
        }
        drag += k * mode * mode;
    }
    (lift, PI * aspect * drag)
}

pub(super) fn estimate(
    d: Design,
    alpha: f64,
    rows: u32,
    strips: u32,
) -> Result<Estimate, &'static str> {
    if !(1..=8).contains(&rows)
        || !(2..=32).contains(&strips)
        || !strips.is_multiple_of(2)
        || !(10.0..=ROOT).contains(&d.tip_mm)
        || !(0.0..=75.0).contains(&d.sweep_mm)
        || !alpha.is_finite()
        || !d.twist_rad.is_finite()
        || d.twist_rad.abs() > 0.08
        || alpha.abs().max((alpha - d.twist_rad).abs()) > 8_f64.to_radians()
    {
        return Err("outside lattice screening domain");
    }
    let mesh = panels(d, rows, strips);
    let n = mesh.len();
    let mut data = Vec::with_capacity(n * n);
    let mut rhs = Vec::with_capacity(n);
    for p in &mesh {
        data.extend(mesh.iter().map(|&src| influence(p.control, src)));
        // X points downstream. Positive geometric twist raises the trailing edge.
        rhs.push(d.twist_rad * p.control[1].abs() / HALF_SPAN - alpha);
    }
    if !data.iter().all(|x| x.is_finite()) {
        return Err("singular vortex geometry");
    }
    let matrix = Matrix::from_row_major(n, n, data).map_err(|_| "invalid lattice matrix")?;
    let solution = matrix
        .solve_linear_system(&rhs)
        .map_err(|_| "vortex solve failed")?;
    if solution.near_singular {
        return Err("near singular vortex solve");
    }
    let gamma = &solution.x;
    let mut residual = 0_f64;
    for (row, b) in matrix.as_slice().chunks_exact(n).zip(rhs) {
        let r = row.iter().zip(gamma).map(|(a, x)| a * x).sum::<f64>() - b;
        if !r.is_finite() {
            return Err("nonfinite flow residual");
        }
        residual = residual.max(r.abs());
    }
    let load: Vec<f64> = gamma
        .chunks_exact(rows as usize)
        .map(|g| g.iter().sum())
        .collect();
    let (cl, cdi) = coefficients(&load, 2. * HALF_SPAN, HALF_SPAN * (ROOT + d.tip_mm));
    if !(cl.is_finite() && cdi.is_finite() && cdi >= 0.) {
        return Err("invalid force coefficients");
    }
    Ok(Estimate { cl, cdi, residual })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn infinite_span_limit_recovers_thin_plate_slope() {
        let section = Panel {
            a: [0.25, -1e9],
            b: [0.25, 1e9],
            control: [0.75, 0.],
        };
        let slope = -2. / influence(section.control, section);
        assert!((slope - 2. * PI).abs() < 1e-8);
    }

    #[test]
    fn elliptic_loading_recovers_trefftz_reference() {
        // Unit half span, reference area 2, Gamma/U = sqrt(1-y²).
        // CL = pi/2, ideal CDi = CL²/(pi AR) with AR = 2.
        let drag_error = |n: i32| {
            let edge = |i: i32| -cos(PI * f64::from(i) / f64::from(n));
            let load: Vec<_> = (0..n)
                .map(|i| {
                    let y = edge(i).midpoint(edge(i + 1));
                    (1. - y * y).sqrt()
                })
                .collect();
            let (cl, cdi) = coefficients(&load, 2., 2.);
            assert!((cl - PI / 2.).abs() < 0.001);
            (cdi - PI / 8.).abs()
        };
        let coarse = drag_error(128);
        let fine = drag_error(512);
        assert!(fine < 0.000004 && fine < coarse * 0.1);
    }
}
