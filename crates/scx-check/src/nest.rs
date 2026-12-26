// Written for solidcorex. Apache-2.0.
//! Test 6, **nested** (PT304): each shell of a region lies on that region's side of every
//! other shell of the region.
//!
//! The pin proves the same two ways (`AssertValid` tests 8 and 12): the infinite region is
//! the one `find_infinite_region` finds, and each inner shell of a bounded region
//! `is_inner_shell_of` that region's outer shell. One rule here covers both, and a region of
//! two skins besides:
//!
//! - in a bounded region, the inner shells (negative, test 5) lie inside the outer shell (the
//!   positive one) and outside each other: a cavity outside its solid's skin, or a cavity
//!   inside another cavity of the same region, is refused;
//! - in the outside region, every shell lies outside every other: a lump's skin recorded in
//!   the outside but lying inside another lump (or inside its cavity's lining) is refused;
//! - a bounded region of two positive shells has each inside the other, which no pair of
//!   closed shells that do not cross can be, so it is refused.
//!
//! **How.** A shell `x` lies wholly on one side of another `y` of its region (shells do not
//! cross: `check`'s faces-cross test owns that), so one point of `x` off `y` tells.
//! `scx_bodyq::shell_side` answers for a point of `x` against `y`'s faces alone, certified
//! by its rays (analytic and NURBS faces alike); a point it cannot decide (within
//! coincidence of `y`, where two shells touch at a vertex) is passed over for the next.
//! The points are `x`'s vertices by id, then its edges' middles, then a point inside each
//! of its faces, at most [`SAMPLES`] of each. `y`'s side `Unbounded` is its
//! region's side when `y` is negative (test 5's certified sign: its region surrounds it)
//! and not when `y` is positive.
//!
//! **Cost.** Only a region of two or more shells is read, so a body of one solid and no
//! cavity reads nothing. Two shells whose boxes do not meet are apart without a ray.
//! [`contract_since`](crate::contract_since) tests only the pairs with a shell an edit
//! touched, unless the shells or regions changed.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{ShellSide, shell_box, shell_side};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, ShellId, VertexId};
use scx_mass::{Sign, SignedVolume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;

use crate::error::{Breach, ContractError};

/// The most points of each kind (vertices, edge middles, face points) of a shell tried
/// against another before the side is undecided.
pub(crate) const SAMPLES: usize = 8;

/// Test 6 on `body`, `signs` test 5's certified volumes (every shell's); with `touched`,
/// only the pairs with a shell in it.
pub(crate) fn nested(
    body: &Brep,
    signs: &BTreeMap<ShellId, SignedVolume>,
    touched: Option<&BTreeSet<ShellId>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), ContractError> {
    for region in body.regions() {
        let shells: Vec<ShellId> = region.shells().map(scx_brep::Shell::id).collect();
        if shells.len() < 2 {
            continue;
        }
        let r = region.id();
        let mut boxes: BTreeMap<ShellId, Option<Extent3d>> = BTreeMap::new();
        for &s in &shells {
            boxes.insert(s, shell_box(body, s).map_err(ContractError::Nest)?);
        }
        for &y in &shells {
            let positive = signs.get(&y).is_some_and(|v| v.sign == Sign::Positive);
            for &x in &shells {
                if x == y || touched.is_some_and(|t| !t.contains(&x) && !t.contains(&y)) {
                    continue;
                }
                let apart = match (
                    boxes.get(&x).copied().flatten(),
                    boxes.get(&y).copied().flatten(),
                ) {
                    (Some(bx), Some(by)) => bx.intersect(by).is_none(),
                    _ => true,
                };
                let side = if apart {
                    ShellSide::Unbounded
                } else {
                    side_of(body, x, y, budget, stop)?
                };
                let on_its_side = match side {
                    ShellSide::Of(s) => s == r,
                    ShellSide::Unbounded => !positive,
                };
                if !on_its_side {
                    return Err(ContractError::Broken(Breach::NotNested {
                        shell: x,
                        other: y,
                    }));
                }
            }
        }
    }
    Ok(())
}

/// What [`shells_placed`] finds of the shells of a body.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Placed {
    /// Each lies on its region's side of the region's other shells.
    Well,
    /// This one is proved not to: a closed cavity left standing in a hole that grew past it, or
    /// outside the skin that shrank past it.
    Wrong(ShellId),
    /// None is proved wrong, and this one's side, or its region's skin, is not settled.
    Open(ShellId),
}

/// Whether each shell of `body` lies on its region's side of the region's other shells, as
/// [`contract`](crate::contract) asks. The faces of shells that do not are not beside each
/// other and need not cross, so no search of the pairs of faces finds it.
///
/// A ray that ends on the region's own side of a shell does not tell a skin from a cavity's
/// lining, seen from outside the cavity. So a bounded region's skin is found first ([`skin_of`])
/// and every other shell must be seen from inside it; of two linings a point of one only must
/// not be past the other.
///
/// Reads nothing of a region of one shell, and asks no side of a sheet, which has none.
///
/// # Errors
///
/// The budget spent and the stop flag. Any other failure leaves its pair [`Placed::Open`] and
/// the rest are asked.
pub fn shells_placed(
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Placed, ContractError> {
    let mut open = None;
    for region in body.regions() {
        // A shell of wires or a point alone has no side to lie on the wrong one of.
        let shells: Vec<ShellId> = region
            .shells()
            .filter(|s| s.faces().next().is_some())
            .map(scx_brep::Shell::id)
            .collect();
        if shells.len() < 2 {
            continue;
        }
        let skin = if region.is_outside() {
            None
        } else {
            let skin = skin_of(body, &shells, budget, cx)?;
            if skin.is_none() {
                open = open.or_else(|| shells.first().copied());
            }
            skin
        };
        let mut boxes: BTreeMap<ShellId, Option<Extent3d>> = BTreeMap::new();
        for &s in &shells {
            boxes.insert(
                s,
                settled(shell_box(body, s).map_err(ContractError::Nest))?.flatten(),
            );
        }
        for &y in shells.iter().filter(|&&y| parts(body, y)) {
            for &x in shells.iter().filter(|&&x| x != y) {
                let side = match (
                    boxes.get(&x).copied().flatten(),
                    boxes.get(&y).copied().flatten(),
                ) {
                    (Some(bx), Some(by)) if bx.intersect(by).is_none() => {
                        Some(ShellSide::Unbounded)
                    }
                    _ => settled(side_of(body, x, y, budget, cx.stop))?,
                };
                match side {
                    Some(ShellSide::Of(r)) if r != region.id() => return Ok(Placed::Wrong(x)),
                    Some(ShellSide::Unbounded) if skin == Some(y) => return Ok(Placed::Wrong(x)),
                    Some(_) => {}
                    None => open = open.or(Some(x)),
                }
            }
        }
    }
    Ok(open.map_or(Placed::Well, Placed::Open))
}

/// Whether shell `s` parts its region from another, as a sheet's does not.
fn parts(body: &Brep, s: ShellId) -> bool {
    body.shell(s).is_some_and(|s| {
        s.faces()
            .any(|(f, side)| f.shell(side.other()).region().id() != s.region().id())
    })
}

/// The skin of a bounded region of the shells `shells`: the one with the outside across it, as
/// the outside lies in no cavity; else the one whose certified volume is positive. `None` where
/// neither tells.
fn skin_of(
    body: &Brep,
    shells: &[ShellId],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<ShellId>, ContractError> {
    let outer = shells.iter().copied().find(|&s| {
        body.shell(s).is_some_and(|s| {
            s.faces()
                .any(|(f, side)| f.shell(side.other()).region().is_outside())
        })
    });
    if outer.is_some() {
        return Ok(outer);
    }
    for &s in shells {
        let sign = scx_mass::net_volume_sign(body, s, cx.scratch, budget, cx.stop);
        if settled(sign.map_err(ContractError::Mass))? == Some(Sign::Positive) {
            return Ok(Some(s));
        }
    }
    Ok(None)
}

/// `read`, `None` where it failed for a reason of its own: the budget and the stop flag end the
/// caller's search too.
fn settled<T>(read: Result<T, ContractError>) -> Result<Option<T>, ContractError> {
    match read {
        Ok(t) => Ok(Some(t)),
        Err(e) if matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled) => Err(e),
        Err(_) => Ok(None),
    }
}

/// The side of `y` that shell `x` lies on, from the first of `x`'s points that decides.
fn side_of(
    body: &Brep,
    x: ShellId,
    y: ShellId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ShellSide, ContractError> {
    for p in samples(body, x, y) {
        if let Some(side) = shell_side(body, y, p, budget, stop).map_err(ContractError::Nest)? {
            return Ok(side);
        }
    }
    Err(ContractError::NestUndecided { shell: x, other: y })
}

/// Points on shell `x`, at most [`SAMPLES`] of each kind in turn: its vertices by id, the
/// middles of its edges by id, then a point of each face by id ([`scx_brep::Face::inner_point`];
/// any uv of a face with no loop). A shell touching another at a
/// vertex (a sphere cavity at a box's face, `seam-box-minus-sphere`) has its other points.
/// A vertex or edge `y` uses too lies on `y` and is left out: it stands within its own record
/// of `y`'s faces, which may be past the coincidence `shell_side` reads, and a side read
/// there would be the record's slack, not the shell's (PF4244: a block's corner recording
/// `1e-4` and standing `2e-5` inside its faces' planes, a small block's corner merged with it).
fn samples(body: &Brep, x: ShellId, y: ShellId) -> Vec<Point3> {
    let (Some(shell), Some(other)) = (body.shell(x), body.shell(y)) else {
        return Vec::new();
    };
    let mut shared_vertices: BTreeSet<VertexId> = BTreeSet::new();
    let mut shared_edges: BTreeSet<EdgeId> = BTreeSet::new();
    for (f, _) in other.faces() {
        for u in f.uses() {
            let e = u.edge();
            shared_edges.insert(e.id());
            shared_vertices.extend(e.ends());
        }
    }
    let mut vertices: BTreeSet<VertexId> = BTreeSet::new();
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    for (f, _) in shell.faces() {
        for u in f.uses() {
            let e = u.edge();
            if !shared_edges.contains(&e.id()) {
                edges.insert(e.id());
            }
            vertices.extend(
                e.ends()
                    .into_iter()
                    .filter(|v| !shared_vertices.contains(v)),
            );
        }
    }
    let mut out: Vec<Point3> = vertices
        .iter()
        .filter_map(|&v| body.vertex(v).map(scx_brep::Vertex::point))
        .take(SAMPLES)
        .collect();
    out.extend(
        edges
            .iter()
            .filter_map(|&e| match body.edge(e)?.shape() {
                EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
                EdgeShape::Collapsed => None,
            })
            .take(SAMPLES),
    );
    out.extend(
        shell
            .faces()
            .filter_map(|(f, _)| {
                if f.loops().len() == 0 {
                    Some(f.surface().point(f.uv_box()?.mid()))
                } else {
                    f.inner_point()
                }
            })
            .take(SAMPLES),
    );
    out
}
