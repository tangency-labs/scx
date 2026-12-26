// Written for solidcorex. Apache-2.0.
//! Which cylinder faces come nearest another cylinder at their edges alone (row PF8277).
//!
//! A tube coped round another with a small gap ends in a rim that runs along the other tube, a gap off it all the way
//! round. The walls the rim bounds reach past it, into the other tube, as surfaces do, so their cells astride the rim
//! come as near as the rim does, and [`super::no_inner_least`] sets such a cell aside only once it and the other's cell
//! are smaller than the gap: too many pairs at a gap of 0.01 about a tube of radius 20. What is proved here holds for
//! the two faces whole, whatever the gap.
//!
//! Let `F` and `G` be cylinder faces, `w` the unit along `F`'s axis, and `o`, `d` a point and the unit along `G`'s
//! axis. For a point `p`, `rho(p)` is its distance from `G`'s axis, and half the derivative of `rho^2` along `w` is
//! `g(p) = (p - o) . m`, `m = w - (w . d) d`.
//!
//! 1. `g` is linear, so linear along `F`'s rulings, and its extremes over `F` are on `F`'s boundary.
//! 2. Where `g` keeps one sign over `F`, `rho` grows one way along every ruling, so its extremes over `F` are on the
//!    boundary too. Where these are all more than `G`'s radius, or all less, `F` does not meet `G`'s cylinder.
//! 3. Let `p` inside `F` and `q` inside `G` (or on a seam, over which a point moves as freely) be nearest to each
//!    other. Then `p - q` is square to `G` at `q`, so it lies along the way from `G`'s axis to `p`:
//!    `p - q = k (p - foot of p)`, and `k` is not 0 by 2. It is square to `F` at `p` too, so to `w`: `k g(p) = 0`. That
//!    is against 1.
//!
//! So the nearest pair of `F` and `G` has a point on an edge of one of them, and both faces' edges in the search stand
//! for the pair.

use std::collections::BTreeMap;

use scx_brep::{EdgeShape, Face, FaceId, Use};
use scx_curve::Curve;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Of, Part, ROUND, hulled, part_reach, range, scale, trims_gap};

/// The most pieces a face's edges are cut into for one pair of faces. A rim that comes nearer the points where `g` is 0
/// than so many pieces show leaves the pair to the search's own cells.
const PIECES: usize = 2048;

/// The answers of [`edges_nearest`], one for each two faces a search meets. The ids are two bodies', so a search has
/// one of these for each order.
#[derive(Default)]
pub(super) struct Ruled(BTreeMap<(FaceId, FaceId), bool>);

impl Ruled {
    /// [`edges_nearest`] of `f` against `g`, worked out once.
    pub(super) fn edges_nearest(&mut self, f: Face<'_>, g: Face<'_>) -> bool {
        *self
            .0
            .entry((f.id(), g.id()))
            .or_insert_with(|| edges_nearest(f, g))
    }
}

/// Whether no point inside the cylinder face `f` is nearest to a point inside the cylinder face `g` (module docs).
/// `false` where that is not proved.
// perf: up to `PIECES` pieces of `f`'s edges bounded, once for two faces of a search, ended by the first piece whose
// middle shows that it does not hold
fn edges_nearest(f: Face<'_>, g: Face<'_>) -> bool {
    let (Surface::Cylinder(s), Surface::Cylinder(t)) = (f.surface(), g.surface()) else {
        return false;
    };
    // (a bounded face, so that every ruling reaches its boundary)
    let (Some(_), Some(off)) = (f.uv_box(), trims_gap(f)) else {
        return false;
    };
    let w = s.frame().z().as_vec();
    let (o, d) = (t.frame().origin(), t.frame().z().as_vec());
    let m = w - d * w.dot(d);
    let long = m.length();
    // (parallel axes: `g` is 0 along them, to rounding)
    if long <= ROUND.sqrt() {
        return false;
    }
    let r = t.radius().mm();
    let about = About {
        o,
        d,
        m,
        long,
        r,
        off,
    };
    let (mut ways, mut left) = (None, PIECES);
    f.uses().all(|u| about.clear(u, &mut ways, &mut left))
}

/// `G`'s axis and radius, `m` and its length, and how far `F`'s trims may stand off its edges.
struct About {
    o: Point3,
    d: Vec3,
    m: Vec3,
    long: f64,
    r: f64,
    off: f64,
}

impl About {
    /// Whether, along the edge of `u`, `g` is proved to keep one sign and `rho` one side of the radius: those of `ways`,
    /// set by the first edge asked.
    fn clear(&self, u: Use<'_>, ways: &mut Option<[bool; 2]>, left: &mut usize) -> bool {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return false;
        };
        let mut todo = vec![(interval.min(), interval.max())];
        while let Some((t0, t1)) = todo.pop() {
            let mid = 0.5 * (t0 + t1);
            if *left == 0 || !(t0 < mid && mid < t1) {
                return false;
            }
            *left -= 1;
            let here = self.ways_at(curve, mid);
            if here != *ways.get_or_insert(here) {
                return false;
            }
            if !self.piece_clear(u, (curve, t0, t1), here) {
                todo.extend([(t0, mid), (mid, t1)]);
            }
        }
        true
    }

    /// Whether `g` is above 0 at `t`, and `rho` above the radius.
    fn ways_at(&self, curve: &Curve, t: f64) -> [bool; 2] {
        let p = curve.point(t) - self.o;
        let across = p - self.d * p.dot(self.d);
        [p.dot(self.m) > 0.0, across.length() > self.r]
    }

    /// Whether both are proved over a whole piece and as far round it as a trim may stand.
    fn piece_clear(&self, u: Use<'_>, span: (&Curve, f64, f64), [up, out]: [bool; 2]) -> bool {
        let Some(piece) = hulled(Of::Edge(u.edge()), span) else {
            return false;
        };
        let (bx, part) = (piece.bx, Part::Piece(piece));
        let round = ROUND * (scale(&bx) + self.o.to_vec().max_dimension() + self.r);
        let (Some((r0, r1)), Some(along)) =
            (part_reach(&part, &bx, self.o, self.d), range(&part, self.m))
        else {
            return false;
        };
        let pad = self.off + round;
        let beside = if out {
            r0 - pad > self.r
        } else {
            r1 + pad < self.r
        };
        let at = self.m.dot(self.o.to_vec());
        let pad = self.off * self.long + round;
        beside
            && if up {
                along.lo - at > pad
            } else {
                along.hi - at < -pad
            }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::edges_nearest;
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::cylinder;

    /// Whether the wall of a rod of radius 5 from `base`, 10 long along `axis`, is proved nearest at its edges to the wall of
    /// a post of radius 20 about x.
    fn proved(base: [f64; 3], axis: Vec3) -> bool {
        let made = |o: Point3, z: Vec3, x: Vec3, r: f64, h: f64| {
            let (r, h) = (Length::from_mm(r), Length::from_mm(h));
            cylinder(&Frame::new(o, z, x).unwrap(), r, h, &Document::default()).unwrap()
        };
        let [x, y, z] = base;
        let rod = made(Point3::new(x, y, z), axis, Vec3::Z, 5.0, 10.0);
        let post = made(Point3::new(-50.0, 0.0, 0.0), Vec3::X, Vec3::Z, 20.0, 100.0);
        edges_nearest(
            rod.body.face(rod.faces.wall).unwrap(),
            post.body.face(post.faces.wall).unwrap(),
        )
    }

    /// Held for a rod that points away from the post's axis and lies wholly outside its cylinder or wholly inside it;
    /// not for one through the cylinder, one across the plane where the rod's own direction comes nearest the axis,
    /// one along the post, nor one whose end touches it.
    #[test]
    fn a_wall_is_nearest_at_its_edges_where_it_leaves_the_axis_clear_of_the_cylinder() {
        assert!(proved([0.0, 21.0, 0.0], Vec3::Y));
        assert!(proved([0.0, -21.0, 0.0], -Vec3::Y));
        assert!(proved([0.0, 25.0, 0.0], Vec3::new(0.6, 0.8, 0.0)));
        assert!(proved([0.0, 2.0, 0.0], Vec3::Y));
        assert!(!proved([0.0, 15.0, 0.0], Vec3::Y));
        assert!(!proved([0.0, -5.0, 0.0], Vec3::Y));
        assert!(!proved([0.0, -5.0, 30.0], Vec3::Y));
        assert!(!proved([0.0, 30.0, 0.0], Vec3::X));
        assert!(!proved([0.0, 20.0, 0.0], Vec3::Y));
    }
}
