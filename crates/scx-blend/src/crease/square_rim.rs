// Written for solidcorex. Apache-2.0.
//! A rim a concave line round's rail crosses on a face it stands on, where the face across the
//! rim is a hollow cylinder about that face's normal: a wall's dished top (row `PF7802`,
//! solidcore #37816). A rim that slopes is not read here: the round is refused past it, naming
//! the size whose rail stays on the face, as solidcore does.
//!
//! The rail leaves the face over the rim and may come back. What the round adds there is kept
//! behind the face across, carried on over the round ([`super::region`]), as past a rim along
//! the whole edge ([`super::line_fill_walls`]). That is right only where the carried-on face
//! takes nothing the round keeps: the edge and the other rail lie behind it, and the rim itself
//! runs along all of its trace between the edge and the rail. Both are read in closed form on
//! the face, where the cylinder's trace is a circle.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Continued, FillWall, Round, at_ends, unit};

/// What such a rim is to the round.
pub(super) enum SquareRim {
    /// The rail does not go past it.
    Clear,
    /// The rail goes past it, and the round is kept behind the wall.
    Wall(FillWall),
}

/// The rim `e` of the face the round `r` has its rail `k` on, `g` the face across it (module
/// docs). `None` where `g` is no hollow cylinder square to that face, or carried on would take
/// more than the rim bounds.
pub(super) fn square_rim(
    body: &Brep,
    r: &Round,
    k: usize,
    (e, g): (EdgeId, FaceId),
    tol: f64,
) -> Option<SquareRim> {
    let on = Seen::of(body, r, k)?;
    let wall = Continued::of(body, g, on.out)?;
    let Continued::Cone {
        origin,
        radius,
        inside: false,
        ..
    } = wall
    else {
        return None;
    };
    if !wall.ruled() || at_ends(body, r, e) {
        return None;
    }
    let edge = body.edge(e)?;
    let mut ends = [edge.start().point(), edge.end().point()].map(|p| on.at(p));
    let other = r.start + r.feet.get(1 - k).copied()?;
    let (s, h) = on.at(origin);
    // below its middle a circle has one height at each place along the edge
    if h < on.rail {
        return None;
    }
    let half = radius * radius - (h - on.rail) * (h - on.rail);
    if h - radius >= on.rail - tol || half <= 0.0 {
        return Some(SquareRim::Clear);
    }
    // the part of the rail past the wall, as places along the edge
    let half = half.sqrt();
    let (lo, hi) = ((s - half).max(0.0), (s + half).min(on.len));
    if hi - lo <= tol {
        return Some(SquareRim::Clear);
    }
    // the points of the edge and of the other rail nearest the axis
    for p in [r.start, other] {
        let nearest = p + r.dir * s.clamp(0.0, on.len);
        if !wall.behind(nearest, 0.0, on.out, tol) {
            return None;
        }
    }
    // the rim is the lower part of its circle, an end above the middle past any place
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let mid = curve.point(0.5 * (interval.min() + interval.max()));
    if on.at(mid).1 >= h || edge.start().id() == edge.end().id() {
        return None;
    }
    for (at, height) in &mut ends {
        if *height >= h {
            *at = s + radius * (*at - s).signum();
        }
    }
    let [(a, _), (b, _)] = ends;
    let covered = a.min(b) <= lo + tol && a.max(b) >= hi - tol;
    covered.then_some(SquareRim::Wall(FillWall {
        wall,
        face: g,
        within: None,
    }))
}

/// A planar face of the round seen from its edge: along the edge, and up to the rail.
struct Seen {
    start: Point3,
    dir: Vec3,
    /// The unit direction on the face from the edge to the rail, square to the edge.
    up: Vec3,
    /// The face's unit normal.
    out: Vec3,
    /// The edge's length.
    len: f64,
    /// How far up the rail lies.
    rail: f64,
}

impl Seen {
    fn of(body: &Brep, r: &Round, k: usize) -> Option<Self> {
        let Surface::Plane(p) = body.face(*r.faces.get(k)?)?.surface() else {
            return None;
        };
        let foot = *r.feet.get(k)?;
        let foot = foot - r.dir * foot.dot(r.dir);
        Some(Self {
            start: r.start,
            dir: r.dir,
            up: unit(foot)?,
            out: p.frame().z().into(),
            len: (body.vertex(r.ends[1])?.point() - r.start).dot(r.dir),
            rail: foot.length(),
        })
    }

    /// `p`'s place along the edge and its height over it.
    fn at(&self, p: Point3) -> (f64, f64) {
        let w = p - self.start;
        (w.dot(self.dir), w.dot(self.up))
    }
}
