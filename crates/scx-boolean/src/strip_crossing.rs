// Written for solidcorex. Apache-2.0.
//! The crossing of two planar faces inside a coincident pair: no event (the pin's
//! `coincident_strip::crossing_inside_coincident_pair`, #15718, tangency-labs/solidcore#1794).
//!
//! Two planes crossing at a small angle meet in a line fixed only to the reach over the
//! sine. The signed distance to a plane is affine in the point: zero on the crossing, growing
//! linearly to either side. Take each side of the crossing. When on both sides one of the two
//! faces lies, over the whole of its part there, within the reach of the other's plane, every
//! point where both faces exist beside the crossing is within the reach of the other face: the
//! two pieces are one coincident pair and the crossing is where they cross within it, not a
//! feature. The pair then makes no section. Where both faces go on past the reach on one side,
//! the crossing is an exit and stays.
//!
//! The decision is over the whole face, not a sample. A face is compact, so an affine
//! function's largest value over it is on its boundary (holes included). Each boundary edge
//! lies in the convex hull of its hull points (`Curve::hull_points`: a line's ends, a conic
//! piece's ends and tangent corner, a NURBS curve's enclosed control points), so when every
//! hull point of every edge, its rounding and slack added, is closer to the other plane than
//! the reach on a side, the face's whole part on that side is. On a face, the side of the
//! crossing a point lies on is the sign of its distance above the other face's plane (the
//! normals turned alike; on the second face the sign is turned, as it rises above the first
//! exactly where the first lies below it). The rule is for a crossing through both faces:
//! each has an edge end strictly above the other's plane and one strictly below, past the
//! end's slack and the distance's rounding (two faces meeting only along their boundaries
//! have no pieces beside the line to pair). A face with an edge without a hull never
//! qualifies.
//!
//! The face is the region of its own plane its edges bound; an edge with a recorded accuracy
//! follows it only to that accuracy, and a hull point may stand off the face's plane. Both
//! widen the point's slack (the pin's `boundary_slack`): the offset `h` from the own plane and
//! the accuracy times the planes' sine, as the other plane's normal has a part of length
//! `sine` in the own plane. An edge with no recorded accuracy is its face's boundary as built
//! (the slack is its offset and rounding only), as before; the pin's default edge zone is
//! likewise far below its tolerance.
//!
//! | scx | pin |
//! |-----|-----|
//! | [`inside_coincident_pair`] | `crossing_inside_coincident_pair` |
//! | `Plane::signed_distance` | `PlanePos::signed_distance` |
//! | `Boundary::of` | `plane_pos`, `boundary_hulls` |
//! | `slack` | `boundary_slack` |
//! | `Boundary::crosses` | `crosses_plane`, `beside` |
//! | `Boundary::within` | `hull_within_band_on_side` |

use scx_brep::{EdgeShape, Face};
use scx_curve::Curve;
use scx_num::certified::gamma;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

/// A plane as the rule reads it: a point and the unit normal.
#[derive(Clone, Copy)]
struct Plane {
    origin: Point3,
    normal: Vec3,
}

impl Plane {
    /// The signed distance of `x` from the plane, and a bound on its rounding: the
    /// difference, the dot product and the normal's own normalisation, each a few rounded
    /// operations on coordinates no larger than `|x| + |origin|` (the pin's bound).
    fn signed_distance(self, x: Point3) -> (f64, f64) {
        let rounding = gamma(16) * (x.to_vec().length() + self.origin.to_vec().length());
        ((x - self.origin).dot(self.normal), rounding)
    }
}

/// How far, in the distance to the other plane, the face's own boundary can be from the
/// point `q` of one of its edges, `q` within `e` of its exact place (Euclidean): the face is
/// the region of its own plane `own` its edges bound, the edge within `zone` of it (its
/// recorded accuracy), so a boundary point near `q` differs from `q` by `-h` along `own`'s
/// normal (`h` the signed distance of `q` from `own`, with its rounding) and in-plane by at
/// most `zone + e`. The other plane's unit normal has a part of length `sine` in `own`'s
/// plane and at most 1 along its normal, so the distance changes by at most
/// `|h| + sine (zone + e)`; with `q`'s own `e`, that is the slack (the pin's
/// `boundary_slack`). NaN propagates, and refuses where it is compared.
fn slack(own: Plane, sine: f64, zone: f64, q: Point3, e: f64) -> f64 {
    let (h, h_rounding) = own.signed_distance(q);
    (e + h.abs() + h_rounding + sine * (zone + e)) * (1.0 + gamma(4))
}

/// One boundary edge as the rule reads it: its accuracy (0 within the body's resolution),
/// its curve and interval, and its curve's ends.
struct EdgeRead<'a> {
    zone: f64,
    curve: &'a Curve,
    over: [f64; 2],
    ends: [Point3; 2],
}

impl EdgeRead<'_> {
    /// The hull points with their Euclidean error (`hull_points` bounds each coordinate);
    /// `None` without a hull. Found only for a face that crosses the other's plane.
    fn hull(&self) -> Option<impl Iterator<Item = (Point3, f64)>> {
        let (pts, e) = self.curve.hull_points(self.over[0], self.over[1])?;
        let e = 3.0_f64.sqrt() * e;
        Some(pts.into_iter().map(move |q| (q, e)))
    }
}

/// A planar face as the rule reads it: its plane and its boundary edges; `None` where it is
/// not a plane or has no edge with a curve.
struct Boundary<'a> {
    plane: Plane,
    edges: Vec<EdgeRead<'a>>,
}

impl<'a> Boundary<'a> {
    fn of(face: Face<'a>) -> Option<Self> {
        let Surface::Plane(plane) = face.surface() else {
            return None;
        };
        let frame = plane.frame();
        let mut edges = Vec::new();
        for lp in face.loops() {
            for u in lp.uses() {
                let edge = u.edge();
                // A collapsed edge is a point at its neighbours' ends.
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                let (a, b) = (interval.min(), interval.max());
                edges.push(EdgeRead {
                    zone: edge.accuracy().map_or(0.0, |r| r.acc.reveal_length().mm()),
                    curve,
                    over: [a, b],
                    ends: [curve.point(a), curve.point(b)],
                });
            }
        }
        (!edges.is_empty()).then(|| Self {
            plane: Plane {
                origin: frame.origin(),
                normal: frame.z().as_vec(),
            },
            edges,
        })
    }

    /// Whether the face reaches strictly above `other` and strictly below, judged at its edge
    /// ends: each end counts on a side only past its [`slack`] (an evaluated point, within a
    /// few units in the last place of `|q|`) and the distance's rounding, so an end on the
    /// other plane within its edge's accuracy, as along an edge two faces share, counts on
    /// neither. The face's interior, connected, then reaches both sides (the pin's
    /// `crosses_plane`, `beside`).
    fn crosses(&self, other: Plane, sine: f64) -> bool {
        let (mut above, mut below) = (false, false);
        for ed in &self.edges {
            for q in ed.ends {
                let (up, down) = beside(self.plane, other, sine, ed.zone, q);
                above |= up;
                below |= down;
            }
        }
        above && below
    }

    /// Whether every hull point of every edge lies below `reach` in the signed distance
    /// `sense` times its distance from `other`, with its slack and the rounding: the face's
    /// whole part on that side is then within the reach of `other`. `false` for an edge
    /// without a hull. Written so that a NaN refuses.
    fn within(&self, other: Plane, sine: f64, sense: f64, reach: f64) -> bool {
        self.edges.iter().all(|ed| {
            ed.hull().is_some_and(|mut hull| {
                hull.all(|(q, e)| {
                    let s = slack(self.plane, sine, ed.zone, q, e);
                    within_band(q, s, other, sense, reach)
                })
            })
        })
    }
}

/// Whether the face near its edge end `q` (an edge of accuracy `zone`, the face on `own`)
/// lies strictly above `other`, and whether strictly below. NaN counts on neither side.
fn beside(own: Plane, other: Plane, sine: f64, zone: f64, q: Point3) -> (bool, bool) {
    let (g, rounding) = other.signed_distance(q);
    let margin = slack(own, sine, zone, q, gamma(8) * q.to_vec().length()) + rounding;
    (g > margin, g < -margin)
}

/// Whether `q`, with its slack `s`, lies below `reach` in `sense` times its signed distance
/// from `plane`, with the rounding. Written so that a NaN refuses (the pin's
/// `hull_within_band_on_side`, one point).
fn within_band(q: Point3, s: f64, plane: Plane, sense: f64, reach: f64) -> bool {
    let (g, rounding) = plane.signed_distance(q);
    sense * g + s + rounding < reach
}

/// Whether the crossing of the planar faces `a` and `b` lies inside a coincident pair within
/// `reach` (the module's rule): the pair then makes no section.
pub(crate) fn inside_coincident_pair(a: Face<'_>, b: Face<'_>, reach: f64) -> bool {
    let (Some(fa), Some(mut fb)) = (Boundary::of(a), Boundary::of(b)) else {
        return false;
    };
    // The other plane's normal turned toward the first's, so both measure "above" alike.
    if fa.plane.normal.dot(fb.plane.normal) < 0.0 {
        fb.plane.normal = -fb.plane.normal;
    }
    let cross = fa.plane.normal.cross(fb.plane.normal);
    if cross.normalized().is_none() {
        return false;
    }
    let sine = cross.length();
    if !fa.crosses(fb.plane, sine) || !fb.crosses(fa.plane, sine) {
        return false;
    }
    // On a side, one face's part within the reach of the other's plane.
    [1.0, -1.0].into_iter().all(|sigma| {
        fa.within(fb.plane, sine, sigma, reach) || fb.within(fa.plane, sine, -sigma, reach)
    })
}

#[cfg(test)]
mod tests;
