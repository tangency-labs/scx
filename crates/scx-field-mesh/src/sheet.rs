// Written for solidcorex. Apache-2.0.
//! Certify a single graph along a coordinate axis in a closed box. Opposite signs on
//! the ends of a fibre and axis regularity imply one continuous root.
//! Inside each cell the extreme heights occur at corners. The triangle
//! mesh and the zero set project bijectively to the same rectangle.
use crate::Mesh;
use scx_field::{Aabb, Error, Field, charge};
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl,
    vector3d::Axis,
};

/// A height graph, including its boundary. No closure outside the box is implied.
#[derive(Debug)]
pub struct Sheet {
    axis: Axis,
    mesh: Mesh,
    columns: usize,
    roots: Vec<Ivl>,
    bound: f64,
    upward: bool,
}

impl Sheet {
    /// Height axis. The transverse coordinates are YZ for X, ZX for Y and XY for Z.
    #[must_use]
    pub const fn height_axis(&self) -> Axis {
        self.axis
    }

    /// The indexed graph in model coordinates, with triangles facing the positive side of the field.
    #[must_use]
    pub const fn mesh(&self) -> &Mesh {
        &self.mesh
    }

    /// Sample counts in transverse order, both odd. The second index varies fastest.
    #[must_use]
    pub fn shape(&self) -> [usize; 2] {
        [self.roots.len() / self.columns, self.columns]
    }

    /// Root height enclosures in mesh vertex order.
    #[must_use]
    pub fn brackets(&self) -> &[Ivl] {
        &self.roots
    }

    /// Maximum separation along the height axis in either direction, in model units.
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }

    /// True when the field is positive on the increasing-height side.
    #[must_use]
    pub const fn upward(&self) -> bool {
        self.upward
    }
}

fn middle(a: f64, b: f64) -> Result<f64, Error> {
    let m = a.midpoint(b);
    if a < m && m < b {
        Ok(m)
    } else {
        Err(Error::Unknown)
    }
}

// A provider may observe the stop as it returns inconclusive evidence.
// Keep hard provider errors, but never retry after cancellation.
fn checked<T>(r: Result<T, Error>, budget: &mut Budget, stop: &Stop) -> Result<T, Error> {
    if matches!(r, Ok(_) | Err(Error::Unknown | Error::Unsupported)) {
        charge(budget, stop, 0)?;
    }
    r
}

fn sign(
    field: &dyn Field,
    p: [f64; 3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, Error> {
    let r = field.bounds_with(Aabb { min: p, max: p }, budget, stop);
    let v = match checked(r, budget, stop) {
        Ok(v) => v,
        Err(Error::Unknown) => return Ok(None),
        Err(e) => return Err(e),
    };
    if v.lo.is_nan()
        || v.hi.is_nan()
        || v.lo > v.hi
        || v.lo == f64::INFINITY
        || v.hi == f64::NEG_INFINITY
    {
        return Err(Error::Invalid);
    }
    Ok(if v.lo > 0. {
        Some(true)
    } else if v.hi < 0. {
        Some(false)
    } else {
        None
    })
}

fn bracket(
    field: &dyn Field,
    axis: Axis,
    xy: [f64; 2],
    z: Ivl,
    width: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Ivl, bool), Error> {
    let mut sample = |h| {
        charge(budget, stop, 1)?;
        sign(
            field,
            axis.cyclic_from_last([xy[0], xy[1], h]),
            budget,
            stop,
        )
    };
    let (mut a, mut b) = (z.lo, z.hi);
    let low = sample(a)?.ok_or(Error::Unknown)?;
    if sample(b)? != Some(!low) {
        return Err(Error::Unknown);
    }
    for _ in 0..96 {
        if (b - a).next_up() <= width {
            return Ok((Ivl::new(a, b), !low));
        }
        let m = middle(a, b)?;
        // An exact zero at the midpoint is not a sign. Try both quarters.
        let mut advanced = false;
        for x in [m, a.midpoint(m), m.midpoint(b)] {
            if x > a
                && x < b
                && let Some(s) = sample(x)?
            {
                if s == low {
                    a = x;
                } else {
                    b = x;
                }
                advanced = true;
                break;
            }
        }
        if !advanced {
            return Err(Error::Unknown);
        }
    }
    Err(Error::Unknown)
}

fn refine(
    axis: &[f64],
    flags: &[bool],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, Error> {
    let mut out = vec![*axis.first().ok_or(Error::Defect)?];
    for (ab, &flag) in axis.windows(2).zip(flags) {
        charge(budget, stop, 1)?;
        let &[a, b] = ab else {
            return Err(Error::Defect);
        };
        if flag {
            out.push(middle(a, b)?);
        }
        out.push(b);
    }
    Ok(out)
}

/// Approximate the entire zero set in the box as one graph over XY.
/// The provider must honour its bound and axis-regularity contracts.
/// Refine entire rows and columns to preserve conformity. The cell limit
/// counts all attempted cells, including previous passes, up to 262144.
///
/// # Errors
///
/// Invalid input, provider errors, inconclusive signs or regularity,
/// unrepresentable splits, a work limit or cancellation. No partial result.
pub fn height_sheet(
    field: &dyn Field,
    domain: Aabb,
    tolerance: f64,
    max_cells: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Sheet, Error> {
    height_sheet_along(field, domain, Axis::Z, tolerance, max_cells, budget, stop)
}

/// Like [`height_sheet`], using the given axis for height. The field, box
/// and output mesh stay in model coordinates. The transverse order from
/// [`Axis::cyclic_to_last`] preserves orientation for all three axes.
///
/// # Errors
///
/// Same refusals as [`height_sheet`]. A graph in one direction need not
/// admit a graph over the full transverse rectangle in another.
pub fn height_sheet_along(
    field: &dyn Field,
    domain: Aabb,
    axis: Axis,
    tolerance: f64,
    max_cells: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Sheet, Error> {
    let [sheet] = solve([field], domain, axis, tolerance, max_cells, budget, stop)?;
    Ok(sheet)
}

/// Certify two height graphs on the same transverse grid, in input order.
/// A failed cell on either graph requests the same row and column splits
/// for both. Each graph retains its own sign, brackets and error bound.
/// The graphs can intersect. Check their separation before closing a solid.
///
/// The cell limit counts both fields on every pass, up to 262144 combined.
/// Both visit the same grid, so a limit of `n` leaves `n / 2` cells per field.
/// Each mesh records only its own visits. Both fields draw from one budget.
///
/// # Errors
///
/// Same as [`height_sheet_along`]. A failure on either field discards both.
/// The first field is sampled first in each pass. If both would fail, the
/// order decides which error is returned.
pub fn height_sheet_pair(
    fields: [&dyn Field; 2],
    domain: Aabb,
    axis: Axis,
    tolerance: f64,
    max_cells: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Sheet; 2], Error> {
    solve(fields, domain, axis, tolerance, max_cells, budget, stop)
}

fn solve<const N: usize>(
    fields: [&dyn Field; N],
    domain: Aabb,
    axis: Axis,
    tolerance: f64,
    max_cells: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Sheet; N], Error> {
    domain.validate()?;
    if !(tolerance.is_finite() && tolerance > 0.)
        || domain.min.iter().zip(domain.max).any(|(l, h)| *l >= h)
    {
        return Err(Error::Invalid);
    }
    // Local x and y span the transverse plane. Local z is height.
    let [x0, y0, z0] = axis.cyclic_to_last(domain.min);
    let [x1, y1, z1] = axis.cyclic_to_last(domain.max);
    let mut xs = vec![x0, x1];
    let mut ys = vec![y0, y1];
    let mut visited = 0usize;
    // Only instantiated for one or two fields. Each pass visits every field.
    let limit = max_cells.min(262_144) / N;
    for _ in 0..20 {
        charge(budget, stop, 0)?;
        let cells = (xs.len() - 1)
            .checked_mul(ys.len() - 1)
            .and_then(|v| v.checked_mul(4))
            .ok_or(Error::Limit)?;
        if cells > limit.saturating_sub(visited) {
            return Err(Error::Limit);
        }
        visited += cells;
        let grid_x = refine(&xs, &vec![true; xs.len() - 1], budget, stop)?;
        let grid_y = refine(&ys, &vec![true; ys.len() - 1], budget, stop)?;
        let mut pass = Pass {
            x: grid_x,
            y: grid_y,
            height: Ivl::new(z0, z1),
            tolerance,
            split_x: vec![false; xs.len() - 1],
            split_y: vec![false; ys.len() - 1],
        };
        let mut sheets = fields.map(|_| Sheet {
            axis,
            mesh: Mesh {
                visited_cells: visited,
                ..Mesh::default()
            },
            columns: pass.y.len(),
            roots: Vec::new(),
            bound: 0.,
            upward: false,
        });
        for (field, sheet) in fields.into_iter().zip(&mut sheets) {
            pass.sample(field, sheet, budget, stop)?;
        }
        if sheets.iter().all(|s| s.mesh.triangles.len() == cells * 2) {
            charge(budget, stop, 0)?;
            return Ok(sheets);
        }
        xs = refine(&xs, &pass.split_x, budget, stop)?;
        ys = refine(&ys, &pass.split_y, budget, stop)?;
    }
    Err(Error::Unknown)
}

struct Pass {
    x: Vec<f64>,
    y: Vec<f64>,
    height: Ivl,
    tolerance: f64,
    split_x: Vec<bool>,
    split_y: Vec<bool>,
}

impl Pass {
    // Only set flags here. The complete pass decides whether to refine.
    fn sample(
        &mut self,
        field: &dyn Field,
        sheet: &mut Sheet,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Error> {
        let axis = sheet.axis;
        let ny = sheet.columns;
        let mesh = &mut sheet.mesh;
        let roots = &mut sheet.roots;
        let mut direction = None;
        for &x in &self.x {
            for &y in &self.y {
                let (z, up) = bracket(
                    field,
                    axis,
                    [x, y],
                    self.height,
                    // Keep sampling noise well below the mesh allowance.
                    // The same brackets can also drive a spline fit.
                    self.tolerance / 1024.,
                    budget,
                    stop,
                )?;
                if direction.replace(up).is_some_and(|old| old != up) {
                    return Err(Error::Unknown);
                }
                mesh.vertices
                    .push(axis.cyclic_from_last([x, y, z.lo.midpoint(z.hi)]));
                roots.push(z);
            }
        }
        let upward = direction.ok_or(Error::Defect)?;
        let mut bound = 0_f64;
        for (i, x) in self.x.windows(2).enumerate() {
            let &[l, r] = x else {
                return Err(Error::Defect);
            };
            for (j, y) in self.y.windows(2).enumerate() {
                charge(budget, stop, 1)?;
                let &[s, t] = y else {
                    return Err(Error::Defect);
                };
                let cell = Aabb {
                    min: axis.cyclic_from_last([l, s, self.height.lo]),
                    max: axis.cyclic_from_last([r, t, self.height.hi]),
                };
                let a = i * ny + j;
                let [a, b, c, d] = [a, a + ny, a + ny + 1, a + 1];
                let mut h = *roots.get(a).ok_or(Error::Defect)?;
                for k in [b, c, d] {
                    h = h.hull(*roots.get(k).ok_or(Error::Defect)?);
                }
                let width = (h.hi - h.lo).next_up();
                let regular = field.axis_regular_with(cell, budget, stop);
                if !checked(regular, budget, stop)? || width > self.tolerance {
                    *self.split_x.get_mut(i / 2).ok_or(Error::Defect)? = true;
                    *self.split_y.get_mut(j / 2).ok_or(Error::Defect)? = true;
                    continue;
                }
                bound = bound.max(width);
                for mut tri in [[a, b, c], [a, c, d]] {
                    if !upward {
                        tri.swap(1, 2);
                    }
                    mesh.triangles.push(tri.map(|k| k as u32));
                }
            }
        }
        sheet.upward = upward;
        sheet.bound = bound;
        Ok(())
    }
}
