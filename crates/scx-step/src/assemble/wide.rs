// Written for solidcorex. Apache-2.0.
//! Edges a solid keeps though they lie farther off their faces than a thousandth of its size.
//!
//! Some programs write a closed solid whose faces do not quite reach the edges between them. Such
//! a part comes in as a solid ([`Assembler::gaps`]): the gap is the accuracy of the edge it was
//! measured on, a [`Raise`](crate::Raise) and a [`Note::WideGap`](crate::Note::WideGap) name it, and
//! no surface is moved. The volume is then known to about the gap times the area of the faces that
//! lie off.
//!
//! What it may not do is hide a face or join two that do not belong together, so an edge is kept
//! only where
//!
//! - its gap is at most the body's size over [`WIDEST`];
//! - it and every other edge of its faces are longer than the gap (each one's box is, so a small
//!   closed circle is as short as it is wide);
//! - its faces' surfaces come together there: two planes, or two round ones of one kind, cross
//!   within the widest gap of it, as the floor of a pocket and the face above it do not;
//! - the import's check of the whole body is then clean (`blocked` in `build.rs`): the edge, that
//!   wide, runs into nothing else.
//!
//! Any other such edge refuses the body as [`BuildError::GapPastBody`](crate::BuildError::GapPastBody).

use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Assembler, SolidOrSheet, edge_in_box};

/// The body's size over the widest gap an edge of a solid is kept with.
pub(super) const WIDEST: f64 = 50.0;

impl Assembler<'_> {
    /// Whether an edge between the faces of `per`, each with the edge's gap from it past the zone,
    /// is kept though `gap`, the widest of them, is past a thousandth of the body's `size`.
    pub(super) fn keeps_wide(&self, per: &[(usize, Option<f64>)], gap: f64, size: f64) -> bool {
        let widest = size / WIDEST;
        if self.kind != SolidOrSheet::Solid || per.len() < 2 || gap > widest {
            return false;
        }
        let faces: Option<Vec<_>> = per
            .iter()
            .map(|&(fi, g)| self.faces.get(fi).map(|f| (f, g.unwrap_or(0.0))))
            .collect();
        let Some(faces) = faces else {
            return false;
        };
        let long = |e| {
            self.edges
                .by_id(e)
                .and_then(edge_in_box)
                .map(|b| b.size())
                .is_some_and(|s| s.x.max(s.y).max(s.z) > gap)
        };
        let uses = |f: &super::FaceIn| f.loops.iter().flatten().all(|&(e, _)| long(e));
        faces.iter().all(|&(f, _)| uses(f))
            && faces.iter().enumerate().all(|(k, &(f, g))| {
                faces
                    .iter()
                    .skip(k + 1)
                    .all(|&(o, h)| come_together(&f.surface, &o.surface, g + h, size))
            })
    }
}

/// Whether `a` and `b`, whose distances from one edge are `gaps` together, can meet beside it. Two
/// planes meet no farther from it than `gaps` over the sine of their angle, and that must be within the
/// widest gap of a body of `size`. So must two round surfaces of one kind, by the widest angle they can
/// cross at, and neither may lie inside the other ([`rounds_meet`]). Other pairs are taken to
/// meet: a round that runs into a plane smoothly is off it by the gap as often as it cuts it.
fn come_together(a: &Surface, b: &Surface, gaps: f64, size: f64) -> bool {
    let widest = size / WIDEST;
    let sine = |u: Vec3, v: Vec3| u.cross(v).length();
    // How far `q` is from the line through `p` along the unit `u`.
    let off = |p: Point3, u: Vec3, q: Point3| (q - p).cross(u).length();
    match (a, b) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            gaps <= widest * sine(*p.frame().z(), *q.frame().z())
        }
        (Surface::Cylinder(p), Surface::Cylinder(q)) => {
            let (f, g) = (p.frame(), q.frame());
            // Axes at an angle part along the body.
            let apart = off(f.origin(), *f.z(), g.origin()) + sine(*f.z(), *g.z()) * size;
            rounds_meet(apart, [p.radius().mm(), q.radius().mm()], gaps, widest)
        }
        (Surface::Sphere(p), Surface::Sphere(q)) => {
            let apart = (p.frame().origin() - q.frame().origin()).length();
            rounds_meet(apart, [p.radius().mm(), q.radius().mm()], gaps, widest)
        }
        (Surface::Cone(p), Surface::Cone(q)) => {
            let (f, g) = (p.frame(), q.frame());
            // The angle between their sides, both read along the first's axis, and what their axes'
            // distance adds to it across the body.
            let along = f.z().dot(*g.z()).signum();
            let turn = sine(*f.z(), *g.z()) + (p.half_angle() - along * q.half_angle()).abs();
            let across = off(f.origin(), *f.z(), g.origin()) / size;
            gaps <= widest * (turn + across)
        }
        (Surface::Torus(p), Surface::Torus(q)) => {
            let (f, g) = (p.frame(), q.frame());
            // How far the middles of their tubes part at most.
            let apart = (f.origin() - g.origin()).length()
                + (p.major().mm() - q.major().mm()).abs()
                + sine(*f.z(), *g.z()) * p.major().mm();
            rounds_meet(apart, [p.minor().mm(), q.minor().mm()], gaps, widest)
        }
        _ => true,
    }
}

/// Whether two rounds of `radii` with their middles `apart` at most can meet within `widest` of an edge
/// that is `gaps` from them together: neither lies inside the other by more than the gaps, and at the
/// widest angle they can cross at, whose sine is `apart` over the larger radius, they do so within
/// `widest`. Two all but equal rounds touch at next to no angle, and a band stays open beside the edge.
fn rounds_meet(apart: f64, [r, s]: [f64; 2], gaps: f64, widest: f64) -> bool {
    apart + gaps >= (r - s).abs() && gaps * r.max(s) <= widest * apart
}
