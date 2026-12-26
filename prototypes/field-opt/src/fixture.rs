// Written for solidcorex. Apache-2.0.
//! Idler plate, 1 mm square cells. All coordinates in mm and loads in N.
use crate::{Cell, Failure, Model};
pub const WIDTH: usize = 114;
pub const HEIGHT: usize = 84;
const CENTERS: [[f64; 2]; 3] = [[12., 12.], [12., 72.], [102., 54.]];
const FORCES: [[f64; 2]; 3] = [[0., -40.], [10., -40.], [-10., -40.]];

fn square(x: f64) -> f64 {
    x * x
}

fn distances(x: f64, y: f64) -> [f64; 3] {
    CENTERS.map(|[a, b]| (square(x - a) + square(y - b)).sqrt())
}

// Clockwise triangle dilated by a radius of 12.
fn inside(x: f64, y: f64) -> bool {
    let mut interior = true;
    for i in 0..3 {
        let [a, b] = CENTERS[i];
        let [c, d] = CENTERS[(i + 1) % 3];
        let (u, v) = (c - a, d - b);
        interior &= u * (y - b) <= v * (x - a);
        let t = (((x - a) * u + (y - b) * v) / (u * u + v * v)).clamp(0., 1.);
        if square(x - a - t * u) + square(y - b - t * v) < 144. {
            return true;
        }
    }
    interior
}

pub fn idler() -> Result<Model, Failure> {
    let mut cells = Vec::new();
    let mut nodes = vec![None; (WIDTH + 1) * (HEIGHT + 1)];
    let mut live = vec![false; nodes.len()];
    for y in 0..HEIGHT {
        for x in 0..WIDTH {
            let (a, b) = (x as f64 + 0.5, y as f64 + 0.5);
            let r = distances(a, b).into_iter().fold(f64::INFINITY, f64::min);
            if r <= 2.75 || !inside(a, b) {
                continue;
            }
            let i = y * (WIDTH + 1) + x;
            let corners = [i, i + 1, i + WIDTH + 2, i + WIDTH + 1];
            for j in corners {
                live[j] = true;
            }
            cells.push((x, y, r <= 9.8, corners));
        }
    }
    // Short columns first to keep the stiffness band narrow.
    let mut rhs = Vec::new();
    let mut loaded = 0;
    let mut anchored = 0;
    for x in 0..=WIDTH {
        for y in 0..=HEIGHT {
            let i = y * (WIDTH + 1) + x;
            if !live[i] {
                continue;
            }
            let [a, b, c] = distances(x as f64, y as f64);
            if a.min(b) <= 6. {
                anchored += 1;
                continue;
            }
            nodes[i] = Some(rhs.len());
            if c <= 6. {
                loaded += 1;
                rhs.push(FORCES.map(|f| f[0]));
                rhs.push(FORCES.map(|f| f[1]));
            } else {
                rhs.extend([[0.; 3]; 2]);
            }
        }
    }
    if loaded == 0 || anchored < 2 {
        return Err(Failure::Fixture);
    }
    for f in rhs.iter_mut().flatten() {
        *f /= loaded as f64;
    }
    let elements = cells
        .into_iter()
        .map(|(x, y, pad, corners)| Cell {
            index: y * WIDTH + x,
            pad,
            dofs: std::array::from_fn(|i| nodes[corners[i / 2]].map(|j| j + i % 2)),
        })
        .collect();
    Model::new(elements, rhs)
}
