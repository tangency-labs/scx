// Written for solidcorex. Apache-2.0.
//! Preview Boolean creases by interpolating each scalar field separately.
//!
//! In each tetrahedron the zero plane of a branch cuts out a polygon. Split
//! that polygon by the other branches, then test the Boolean on its two
//! sides. Adjacent patches use the same index on their common crease.

use super::{Grid, MAX_OCTREE_DEPTH, Mesh, MeshError, Settings, Work, corner, mid, norm, sub};
use scx_field::{Aabb, Error, Field, Vec3};
use scx_num::budget::{Budget, Stop};
use std::collections::BTreeMap;

mod clip;
mod fit;
use clip::{Key, Point};

pub use scx_field::branch::Op;
use scx_field::branch::{FIELD_LIMIT, OP_LIMIT};

// Boolean interval. An unknown sign has possible=true and certain=false.
#[derive(Clone, Copy)]
struct Inside {
    possible: bool,
    certain: bool,
}

fn evaluate(program: &[Op], negative: u64, unknown: u64) -> Result<Inside, MeshError> {
    let mut stack = Vec::with_capacity(program.len().div_ceil(2));
    for &op in program {
        if let Op::Field(i) = op {
            let bit = 1u64 << i;
            stack.push(Inside {
                possible: (negative | unknown) & bit != 0,
                certain: negative & bit != 0,
            });
            continue;
        }
        let b = stack.pop().ok_or(MeshError::InvalidInput)?;
        let a = stack.pop().ok_or(MeshError::InvalidInput)?;
        stack.push(match op {
            Op::Union => Inside {
                possible: a.possible || b.possible,
                certain: a.certain || b.certain,
            },
            Op::Intersection => Inside {
                possible: a.possible && b.possible,
                certain: a.certain && b.certain,
            },
            Op::Difference => Inside {
                possible: a.possible && !b.certain,
                certain: a.certain && !b.possible,
            },
            Op::Field(_) => return Err(MeshError::InvalidInput),
        });
    }
    match stack.as_slice() {
        [result] => Ok(*result),
        _ => Err(MeshError::InvalidInput),
    }
}

struct Build<'a, 'b> {
    fields: &'a [&'a dyn Field],
    program: &'a [Op],
    work: Work<'b>,
    domain: Aabb,
    settings: Settings,
    mesh: Mesh,
    index: BTreeMap<Key, u32>,
}

/// Mesh the piecewise linear approximation of a Boolean combination. Each
/// of 1–64 stable fields must be used by the postfix program (at most 255
/// operations). Reuse field indices for repeated operands. Sample values
/// need not be Euclidean distances. Pass a box with clearance on every side,
/// uneven rather than round: a crossing that falls on another crossing of
/// the grid but for rounding is refused with [`MeshError::Precision`].
///
/// The maximum cell diagonal controls sampling, not geometric error. A
/// hidden feature or self-contact can escape sampling. Cells not excluded
/// by bounds that emit no patch remain in [`Mesh::unresolved`]. A nonempty
/// result passes the indexed link check independent of those cells.
///
/// # Errors
///
/// Refuses malformed programs, nonfinite samples, coincident zero patches,
/// open or pinched triangulations and insufficient precision. Work exhaustion,
/// provider failure and cancellation discard the whole preview.
pub fn mesh_with_budget(
    fields: &[&dyn Field],
    program: &[Op],
    bounds: Aabb,
    settings: Settings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, MeshError> {
    extract(
        fields,
        program,
        bounds,
        settings,
        Work::Shared(budget, stop),
        false,
    )
}

/// Clip as in [`mesh_with_budget`], then fit the resulting vertices to
/// the active zero surfaces. All patches share one position per vertex
/// throughout three fitting sweeps. Missing gradients or samples,
/// ill-conditioned constraints or a triangle reversal skip the proposed
/// move. This local adjustment does not certify residuals or rule out new
/// contacts: each surface moves by itself, so two walls much closer than a
/// cell can come to cross. [`mesh_with_budget`] cuts both from the same
/// simplices and keeps them apart, but for the rounding of coordinates.
/// [`Mesh::self_contact`] finds such a crossing.
///
/// # Errors
///
/// As for [`mesh_with_budget`], including failures during additional
/// field queries.
pub fn fitted_with_budget(
    fields: &[&dyn Field],
    program: &[Op],
    bounds: Aabb,
    settings: Settings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, MeshError> {
    extract(
        fields,
        program,
        bounds,
        settings,
        Work::Shared(budget, stop),
        true,
    )
}

fn extract(
    fields: &[&dyn Field],
    program: &[Op],
    bounds: Aabb,
    settings: Settings,
    mut work: Work<'_>,
    fit: bool,
) -> Result<Mesh, MeshError> {
    work.poll()?;
    let span = sub(bounds.max, bounds.min);
    if !(1..=FIELD_LIMIT).contains(&fields.len())
        || program.len() > OP_LIMIT
        || !settings.tolerance.is_finite()
        || settings.tolerance <= 0.
        || !span.iter().all(|d| d.is_finite() && *d > 0.)
    {
        return Err(MeshError::InvalidInput);
    }
    let mut used = 0u64;
    for &op in program {
        work.step()?;
        if let Op::Field(i) = op {
            if i >= fields.len() {
                return Err(MeshError::InvalidInput);
            }
            used |= 1u64 << i;
        }
    }
    if used.count_ones() as usize != fields.len() {
        return Err(MeshError::InvalidInput);
    }
    evaluate(program, 0, used)?;
    let mut depth = 0;
    let mut diagonal = norm(span);
    while diagonal > settings.tolerance {
        if depth == MAX_OCTREE_DEPTH {
            return Err(MeshError::Precision);
        }
        diagonal *= 0.5;
        depth += 1;
    }
    let mut build = Build {
        fields,
        program,
        work,
        domain: bounds,
        settings,
        mesh: Mesh::default(),
        index: BTreeMap::new(),
    };
    build.visit(bounds, [0; 3], depth)?;
    // The link audit is a topological test here. Uncertainty about the
    // original field must still be reported independently to the caller.
    if !build.mesh.triangles.is_empty() {
        if fit {
            build.fit_vertices(diagonal)?;
        }
        let unresolved = std::mem::take(&mut build.mesh.unresolved);
        build.mesh.check_closed(&mut build.work)?;
        build.mesh.unresolved = unresolved;
    }
    build.work.poll()?;
    Ok(build.mesh)
}

impl Build<'_, '_> {
    fn visit(&mut self, cell: Aabb, grid: Grid, depth: u32) -> Result<(), MeshError> {
        if self.mesh.visited_cells >= self.settings.max_cells {
            return Err(MeshError::Budget);
        }
        self.work.step()?;
        self.mesh.visited_cells += 1;
        let mut neg = 0;
        let mut unknown = 0;
        for (i, &f) in self.fields.iter().enumerate() {
            self.work.step()?;
            match self.work.bounds(f, cell) {
                Ok(r) if !(r.lo <= r.hi && r.lo < f64::INFINITY && r.hi > f64::NEG_INFINITY) => {
                    return Err(MeshError::InvalidInput);
                }
                Ok(r) if r.lo > 0. => (),
                Ok(r) if r.hi < 0. => neg |= 1 << i,
                Ok(_) | Err(Error::Unsupported | Error::Unknown) => unknown |= 1 << i,
                Err(e) => return Err(MeshError::Field(e)),
            }
        }
        let sign = evaluate(self.program, neg, unknown)?;
        if sign.certain || !sign.possible {
            return Ok(());
        }
        if depth == 0 {
            if norm(sub(cell.max, cell.min)) > self.settings.tolerance {
                return Err(MeshError::Precision);
            }
            return self.leaf(cell, grid);
        }
        let m = mid(cell.min, cell.max);
        if m.into_iter()
            .zip(cell.min)
            .zip(cell.max)
            .any(|((v, a), b)| v <= a || v >= b)
        {
            return Err(MeshError::Precision);
        }
        for i in 0..8 {
            let mut next = grid;
            for (k, v) in next.iter_mut().enumerate() {
                *v = 2 * *v + u32::from(i & (1 << k) != 0);
            }
            let child = Aabb {
                min: corner(
                    i,
                    Aabb {
                        min: cell.min,
                        max: m,
                    },
                ),
                max: corner(
                    i,
                    Aabb {
                        min: m,
                        max: cell.max,
                    },
                ),
            };
            self.visit(child, next, depth - 1)?;
        }
        Ok(())
    }

    fn leaf(&mut self, cell: Aabb, grid: Grid) -> Result<(), MeshError> {
        let mut samples = Vec::with_capacity(8);
        for i in 0..8 {
            let p = corner(i, cell);
            let mut values = Vec::with_capacity(self.fields.len());
            for &f in self.fields {
                self.work.step()?;
                values.push(self.work.sample(f, p).map_err(MeshError::Field)?);
            }
            samples.push(Point::new(p, values, 1 << i)?);
        }
        let count = self.mesh.triangles.len();
        let [a, b, c, d, e, f, g, h] = samples.as_slice() else {
            return Err(MeshError::InvalidInput);
        };
        // Six monotone corner paths from 000 to 111. Adjacent cells thereby
        // agree on the same diagonal of their shared square face.
        for (u, v) in [(b, d), (b, f), (c, d), (c, g), (e, f), (e, g)] {
            self.tetrahedron([a, u, v, h], grid)?;
        }
        if self.mesh.triangles.len() == count {
            self.mesh.unresolved.push(cell);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;
