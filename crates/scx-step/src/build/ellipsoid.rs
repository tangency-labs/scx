// Written for solidcorex. Apache-2.0.
//! The ellipsoid a whole circle or ellipse turned about its own axis sweeps, and what lies in
//! it and on it, for the half of the conic a face is on ([`Reading::ellipsoid_half`]).
//!
//! An edge is on a surface here where each point of it is within the allowance of it, decided
//! on the Bezier pieces of its NURBS form ([`beziers`]): on an ellipsoid, a cylinder or a cone a point's share of the
//! surface's size squared (1 on it) is a ratio of two polynomials along a Bezier piece, the
//! lower positive, so between the least and the greatest ratio of their Bernstein coefficients
//! ([`shares`]). For a circle or an ellipse written about the surface's axis the ratios are all
//! one, so the bound is the distance itself. The square knows nothing of its root's sign, so a
//! cone's wall radius is proved positive first, and its tip is told by the distance to it
//! ([`Ruled::holds_pieces`]).
//!
//! All of it is in intervals rounded outward, from the form's own knots and control points on:
//! the edge's ends and the form's knots are cut at without rounding a point to a number. What
//! the form of a line or a conic may be off its curve by ([`rounding`]) comes off the allowance; a
//! spline is its own form. So a gap the arithmetic cannot tell from the allowance
//! is not within it.
//!
//! [`Reading::ellipsoid_half`]: super::Reading::ellipsoid_half

use std::sync::Arc;

use scx_brep::EdgeId;
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::arc_length::point_rounding;
use scx_nurbs::bezier::product_matrix;
use scx_nurbs::piece_bounds::enclosed_piece;
use scx_surface::Surface;

use crate::assemble::Assembler;

/// The most times a Bezier piece is halved to bring its control points close to it.
const HALVINGS: u32 = 5;

/// The most times a piece that reaches a cone's tip is halved: past the digits of its
/// parameter there is nothing left to halve.
const TIP_HALVINGS: u32 = f64::MANTISSA_DIGITS;

/// The ellipsoid a whole revolved circle or ellipse sweeps.
#[derive(Clone, Copy, Debug)]
pub(super) struct Ellipsoid {
    /// On the axis.
    pub(super) centre: Point3,
    pub(super) axis: Vec3,
    /// Its reach along the axis and off it.
    reach: [f64; 2],
    /// How far a point off it still counts as on the surface swept: the allowance less how far
    /// that is off the ellipsoid itself.
    within: f64,
}

/// A surface of straight lines: a bounded face on one is inside the hull of its edges, and of
/// the tip of a cone.
#[derive(Clone, Copy, Debug)]
pub(super) struct Ruled {
    /// A point of the plane, or of the axis where the radius is `radius`.
    origin: Point3,
    /// The plane's normal, or the axis.
    axis: Vec3,
    /// The radius at the origin and its growth along the axis; `None` on a plane.
    round: Option<[f64; 2]>,
    /// A cone's tip, and how far its point as computed may be off it.
    tip: Option<(Point3, f64)>,
}

/// A homogeneous control point `(w P, w)`, enclosed.
type Control = [Ivl; 4];

/// A homogeneous control point about an origin and an axis: its height, its offset from the
/// axis and its weight, each times the weight, enclosed.
#[derive(Clone, Copy, Debug)]
struct Placed {
    height: Ivl,
    off: Vec3<Ivl>,
    weight: Ivl,
}

/// The unit vector `v` is, to the rounding of its components.
fn unit(v: Vec3) -> Vec3<Ivl> {
    v.map(|c| Ivl::new(c - f64::EPSILON, c + f64::EPSILON))
}

/// `a - b` rounded down: what of `a` is left.
fn less(a: f64, b: f64) -> f64 {
    (Ivl::from(a) - Ivl::from(b)).lo
}

fn placed(&[x, y, z, weight]: &Control, origin: Point3, axis: Vec3) -> Placed {
    let axis = unit(axis);
    let d = Vec3::new(x, y, z) - origin.to_vec().map(|c| weight * Ivl::from(c));
    let height = d.dot(axis);
    Placed {
        height,
        off: d - axis.map(|c| c * height),
        weight,
    }
}

/// A point as a homogeneous control point.
fn point(p: Point3) -> Control {
    [p.x, p.y, p.z, 1.0].map(Ivl::from)
}

/// The two halves of a Bezier piece (de Casteljau's midpoints).
fn halves(piece: &[Placed]) -> [Vec<Placed>; 2] {
    let half = Ivl::from(0.5);
    let mid = |a: Ivl, b: Ivl| (a + b) * half;
    let mut row = piece.to_vec();
    let (mut lo, mut hi) = (Vec::new(), Vec::new());
    while let (Some(&first), Some(&last)) = (row.first(), row.last()) {
        lo.push(first);
        hi.push(last);
        row = row
            .windows(2)
            .filter_map(|w| match w {
                [a, b] => Some(Placed {
                    height: mid(a.height, b.height),
                    off: (a.off + b.off).map(|c| c * half),
                    weight: mid(a.weight, b.weight),
                }),
                _ => None,
            })
            .collect();
    }
    hi.reverse();
    [lo, hi]
}

/// The least and the greatest of `upper / lower` over a Bezier piece, each a sum of squares of
/// the piece's coordinates given by `upper(a, b)` and `lower(a, b)`, the products of two control
/// points' parts: over the Bernstein coefficients of the two polynomials. `None` where a
/// coefficient of `lower` is not proved positive.
fn shares(
    piece: &[Placed],
    upper: impl Fn(&Placed, &Placed) -> Ivl,
    lower: impl Fn(&Placed, &Placed) -> Ivl,
) -> Option<Ivl> {
    let p = piece.len().checked_sub(1)?;
    let m = product_matrix(p, p).ok()?;
    let mut range: Option<Ivl> = None;
    for (k, row) in m.iter().enumerate() {
        let sum = |f: &dyn Fn(&Placed, &Placed) -> Ivl| -> Ivl {
            row.iter()
                .zip(piece)
                .enumerate()
                .filter_map(|(i, (&c, a))| {
                    // Two products and a quotient of whole numbers, each rounded.
                    let c = Ivl::new(
                        c * (1.0 - 4.0 * f64::EPSILON),
                        c * (1.0 + 4.0 * f64::EPSILON),
                    );
                    Some(c * f(a, piece.get(k.checked_sub(i)?)?))
                })
                .fold(Ivl::from(0.0), |sum, term| sum + term)
        };
        let below = sum(&lower);
        if !below.is_positive() {
            return None;
        }
        let share = sum(&upper) / below;
        range = Some(range.map_or(share, |r| r.hull(share)));
    }
    range
}

/// Whether points whose squared share of a surface's size is in `share`, that size nowhere more
/// than `size`, are within `within` of the surface: the point at share 1 on the same line from
/// what the size is measured from is `size |sqrt(share) - 1|` away.
fn near(share: Ivl, size: f64, within: f64) -> bool {
    share.lo >= 0.0 && (Ivl::from(size) * (share.sqrt() - Ivl::from(1.0))).mag() <= within
}

/// The Bezier pieces of `curve`'s NURBS form over `over`, one a knot span, their weights proved
/// positive. Each control point encloses the exact one, read off the control points and knots
/// of the whole form ([`enclosed_piece`]): a spline is not cut to `over` first, for how far that
/// rounds a point cannot be told from the piece it leaves. `None` where the curve has no form
/// over `over`.
fn beziers(curve: &Curve, over: Extent1d) -> Option<Vec<Vec<Control>>> {
    let (form, over) = if let Curve::Nurbs(c) = curve {
        (Arc::clone(c), over)
    } else {
        let form = curve.nurbs_form(over).ok()?.curve;
        let over = form.domain();
        (form, over)
    };
    let (lo, hi) = (over.min(), over.max());
    if lo < form.domain().min() || hi > form.domain().max() {
        return None;
    }
    let one = Ivl::from(1.0);
    let points: Vec<Control> = match form.weights().zip(form.weighted_points()) {
        // The numbers `P`, `w` and `w P` of a rational form agree to a rounding: all are held.
        Some((weights, weighted)) => form
            .points()
            .iter()
            .zip(weights)
            .zip(weighted)
            .map(|((&[x, y, z], &w), &[wx, wy, wz])| {
                let w = Ivl::from(w);
                let held = |c: f64, wc: f64| (w * Ivl::from(c)).hull(Ivl::from(wc));
                [held(x, wx), held(y, wy), held(z, wz), w]
            })
            .collect(),
        None => form
            .points()
            .iter()
            .map(|&[x, y, z]| [Ivl::from(x), Ivl::from(y), Ivl::from(z), one])
            .collect(),
    };
    let knots = form.knot_vector();
    let mut cuts = vec![lo];
    cuts.extend(
        knots
            .breakpoints()
            .map(|(k, _)| k)
            .filter(|&k| k > lo && k < hi),
    );
    cuts.push(hi);
    cuts.windows(2)
        .map(|w| match *w {
            [a, b] => enclosed_piece(knots, &points, a, b)
                .filter(|piece| piece.iter().all(|h| h[3].is_positive())),
            _ => None,
        })
        .collect()
}

/// How far the control points `pieces` of `curve`'s form over `over` may be off the exact
/// ones': the rounding of points of their degree and of the size of what they are made from.
/// Nothing for a spline, whose own [`beziers`] encloses.
fn rounding(curve: &Curve, over: Extent1d, pieces: &[Vec<Control>]) -> f64 {
    let made_from = match curve {
        Curve::Line(l) => {
            norm3_upper(l.point(0.0).to_array())
                + l.direction().length() * over.min().abs().max(over.max().abs())
        }
        Curve::Circle(k) => norm3_upper(k.frame().origin().to_array()) + k.radius().mm(),
        Curve::Ellipse(k) => {
            norm3_upper(k.frame().origin().to_array()) + k.semi_x().mm() + k.semi_y().mm()
        }
        Curve::Parabola(k) => norm3_upper(k.frame().origin().to_array()),
        Curve::Hyperbola(k) => {
            norm3_upper(k.frame().origin().to_array()) + k.semi_x().mm() + k.semi_y().mm()
        }
        Curve::Nurbs(_) => return 0.0,
        _ => return f64::INFINITY,
    };
    let reach = pieces
        .iter()
        .flatten()
        .flat_map(|h| [h[0], h[1], h[2]].map(|c| (c / h[3]).mag()))
        .fold(0.0, f64::max);
    let degree = pieces.iter().map(Vec::len).max().unwrap_or(0);
    point_rounding(degree, made_from + reach)
}

impl Ellipsoid {
    /// The ellipsoid the surface `conic` sweeps about the axis along the unit `axis`, its centre
    /// `off` from it, comes to, where the conic is centred on the axis with one of its own axes
    /// along it, or nearly: turned by its lean and moved by its offset it is, and that takes no
    /// point farther than the offset and the turn of its longer reach, which its `within` is
    /// less by. `None` where nothing is left of the allowance `within`.
    pub(super) fn of(
        conic: &Curve,
        (centre, off, axis): (Point3, Vec3, Vec3),
        within: f64,
    ) -> Option<Self> {
        let (frame, [a, b]) = match conic {
            Curve::Circle(k) => (*k.frame(), [k.radius().mm(); 2]),
            Curve::Ellipse(k) => (*k.frame(), [k.semi_x().mm(), k.semi_y().mm()]),
            _ => return None,
        };
        let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
        // Its plane holds the axis, and unless it is a circle so does one of its own axes.
        let (along, across, own) = if x.dot(axis).abs() >= y.dot(axis).abs() {
            (a, b, x)
        } else {
            (b, a, y)
        };
        let v = unit(axis);
        // The sine of the angle it leans by.
        let lean = if a == b {
            unit(frame.z().as_vec()).dot(v)
        } else {
            unit(own).cross(v).norm()
        };
        let lean = Ivl::from(lean.mag());
        // The chord of an angle of sine `s` up to a right one is at most `s (1 + s^2)`.
        let turned = Ivl::from(a.max(b)) * lean * (Ivl::from(1.0) + lean.square());
        let foot = centre - off;
        let size = norm3_upper(centre.to_array()) + norm3_upper(off.to_array());
        let moved = Ivl::from(norm3_upper(off.to_array())) + Ivl::from(point_rounding(1, size));
        let within = less(within, (turned + moved).hi);
        (within > 0.0 && along > 0.0 && across > 0.0).then_some(Self {
            centre: foot,
            axis,
            reach: [along, across],
            within,
        })
    }

    /// The square of `p`'s share of the ellipsoid's size, times its weight squared: the weight
    /// squared on it, less inside.
    fn share(&self, p: &Placed, q: &Placed) -> Ivl {
        let [along, across] = self.reach.map(|r| Ivl::from(r) * Ivl::from(r));
        p.height * q.height / along + p.off.dot(q.off) / across
    }

    /// Whether a point is within `within` of it or inside it: past it by no more, along the line
    /// to its centre. Never where less than nothing is left of the allowance: a point inside may
    /// be out by what was spent past it.
    fn holds_placed(&self, p: &Placed, within: f64) -> bool {
        if within.is_nan() || within < 0.0 {
            return false;
        }
        let share = self.share(p, p) / p.weight.square();
        let far = (p.height.square() + p.off.norm_squared()).sqrt() / p.weight;
        share.hi <= 1.0 || (far - far / share.sqrt()).hi <= within
    }

    /// Whether it holds the tip of `on`, where that has one.
    pub(super) fn holds_tip(&self, on: &Ruled) -> bool {
        on.tip.is_none_or(|(p, off)| {
            let p = placed(&point(p), self.centre, self.axis);
            self.holds_placed(&p, less(self.within, off))
        })
    }

    /// Whether it holds edge `e`, to its `within`.
    pub(super) fn holds_edge(&self, asm: &Assembler<'_>, e: EdgeId) -> bool {
        asm.edge_run(e)
            .is_some_and(|(curve, over)| self.holds_curve(curve, over))
    }

    /// Whether it holds `curve` over `over`: its Bezier pieces' control points, whose hull holds
    /// the curve, a piece they reach out of halved.
    fn holds_curve(&self, curve: &Curve, over: Extent1d) -> bool {
        let Some((pieces, within)) = read(curve, over, self.within) else {
            return false;
        };
        let mut todo: Vec<(Vec<Placed>, u32)> =
            pieces.iter().map(|piece| (self.placed(piece), 0)).collect();
        while let Some((piece, halvings)) = todo.pop() {
            if piece.iter().all(|p| self.holds_placed(p, within)) {
                continue;
            }
            if halvings == HALVINGS {
                return false;
            }
            todo.extend(halves(&piece).map(|half| (half, halvings + 1)));
        }
        true
    }

    /// Whether edge `e` and its written ends are on it, to its `within`.
    pub(super) fn has_on_it(&self, asm: &Assembler<'_>, e: EdgeId) -> bool {
        on_it(asm, e, self.within, |piece, within| {
            self.has_piece(piece, within)
        })
    }

    /// Whether every point of a Bezier piece is within `within` of it.
    fn has_piece(&self, piece: &[Control], within: f64) -> bool {
        shares(
            &self.placed(piece),
            |p, q| self.share(p, q),
            |p, q| p.weight * q.weight,
        )
        // No point of it is farther from its centre than its longer reach.
        .is_some_and(|share| near(share, self.reach[0].max(self.reach[1]), within))
    }

    fn placed(&self, piece: &[Control]) -> Vec<Placed> {
        piece
            .iter()
            .map(|h| placed(h, self.centre, self.axis))
            .collect()
    }
}

/// The [`beziers`] of `curve` over `over`, and what their [`rounding`] leaves of `within`.
fn read(curve: &Curve, over: Extent1d, within: f64) -> Option<(Vec<Vec<Control>>, f64)> {
    let pieces = beziers(curve, over)?;
    let within = less(within, rounding(curve, over, &pieces));
    Some((pieces, within))
}

/// Whether edge `e` and its written ends are on a surface to `within`, where `has_piece` tells
/// whether a Bezier piece is, to what it is given.
fn on_it(
    asm: &Assembler<'_>,
    e: EdgeId,
    within: f64,
    has_piece: impl Fn(&[Control], f64) -> bool,
) -> bool {
    let (Some((curve, over)), Some(ends)) = (asm.edge_run(e), asm.edge_ends(e)) else {
        return false;
    };
    ends.iter().all(|&p| has_piece(&[point(p)], within))
        && read(curve, over, within)
            .is_some_and(|(pieces, within)| pieces.iter().all(|piece| has_piece(piece, within)))
}

impl Ruled {
    /// `surface`, a plane, a cylinder or a cone.
    pub(super) fn of(surface: &Surface) -> Option<Self> {
        let of = |f: &scx_num::frame::Frame, round, tip| Self {
            origin: f.origin(),
            axis: f.z().as_vec(),
            round: Some(round),
            tip,
        };
        match surface {
            Surface::Plane(p) => {
                let uv = scx_num::vector2d::Point2::ORIGIN;
                Some(Self {
                    origin: p.point(uv),
                    axis: p.normal(uv).as_vec(),
                    round: None,
                    tip: None,
                })
            }
            Surface::Cylinder(c) => Some(of(c.frame(), [c.radius().mm(), 0.0], None)),
            Surface::Cone(c) => {
                // `r + k v` at the height `v` up the cone's own axis, its frame's z by its sense.
                let grows = c.slope() * c.sense().sign();
                let tip = c.pole();
                let size = norm3_upper(c.frame().origin().to_array()) + tip.v.abs();
                Some(of(
                    c.frame(),
                    [c.radius().mm(), grows],
                    Some((tip.point, point_rounding(1, size))),
                ))
            }
            _ => None,
        }
    }

    /// Whether edge `e` and its written ends are on it, to the assembler's allowance.
    pub(super) fn has_on_it(&self, asm: &Assembler<'_>, e: EdgeId) -> bool {
        on_it(asm, e, asm.allowance(), |piece, within| {
            self.has_piece(piece, within)
        })
    }

    /// Whether every point of a Bezier piece is within `within` of it.
    ///
    /// Beside a cylinder or a cone the wall's own radius is the size a point's offset from the
    /// axis is a share of, so it is proved positive over the piece: past a cone's tip it is
    /// not, and the squares of the two say nothing there. A piece whose control points are all
    /// near the tip is on the cone. One that is neither is halved, towards the tip, while both
    /// its ends are on the cone by the same two rules; else it is not on it, or not proved so.
    fn has_piece(&self, piece: &[Control], within: f64) -> bool {
        let piece: Vec<Placed> = piece
            .iter()
            .map(|h| placed(h, self.origin, self.axis))
            .collect();
        let Some([r, k]) = self.round else {
            return piece.iter().all(|p| (p.height / p.weight).mag() <= within);
        };
        let (r, k) = (Ivl::from(r), Ivl::from(k));
        let wall = |p: &Placed| r * p.weight + k * p.height;
        // `None` where the wall's radius is not proved positive beside the piece.
        let beside = |piece: &[Placed]| {
            piece.iter().all(|p| wall(p).is_positive()).then(|| {
                // The wall's radius, at most: over the control points.
                let size = piece
                    .iter()
                    .map(|p| (wall(p) / p.weight).hi)
                    .fold(0.0, f64::max);
                shares(piece, |p, q| p.off.dot(q.off), |p, q| wall(p) * wall(q))
                    .is_some_and(|share| near(share, size, within))
            })
        };
        // The tip is at the height `-r / k`.
        let at_tip = |piece: &[Placed]| {
            self.tip.is_some()
                && piece.iter().all(|p| {
                    let up = p.height / p.weight + r / k;
                    let off = p.off.norm() / p.weight;
                    (up.square() + off.square()).sqrt().hi <= within
                })
        };
        let on = |piece: &[Placed]| at_tip(piece) || beside(piece) == Some(true);
        let mut todo = vec![(piece, 0)];
        while let Some((piece, halvings)) = todo.pop() {
            if at_tip(&piece) {
                continue;
            }
            match beside(&piece) {
                Some(true) => continue,
                Some(false) => return false,
                None => {}
            }
            let ends = [piece.first(), piece.last()];
            let on_it = ends
                .into_iter()
                .all(|p| p.is_some_and(|p| on(core::slice::from_ref(p))));
            if !on_it || halvings == TIP_HALVINGS {
                return false;
            }
            todo.extend(halves(&piece).map(|half| (half, halvings + 1)));
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::{Control, Ellipsoid, Placed, Ruled, beziers, near, placed, read, shares};
    use scx_curve::{Circle, Curve, Ellipse};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::interval::Ivl;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;

    /// The rational quadratic Bezier of a quarter circle of `radius` at height `h` about z.
    fn arc(radius: f64, h: f64) -> Vec<Control> {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        vec![
            [radius, 0.0, h, 1.0],
            [radius * w, radius * w, h * w, w],
            [0.0, radius, h, 1.0],
        ]
        .into_iter()
        .map(|h| h.map(Ivl::from))
        .collect()
    }

    fn line(a: [f64; 3], b: [f64; 3]) -> Vec<Control> {
        [a, b]
            .map(|[x, y, z]| [x, y, z, 1.0].map(Ivl::from))
            .to_vec()
    }

    /// About z, of radius `r` at z = 0, growing by `k`.
    fn wall(r: f64, k: f64) -> Ruled {
        Ruled {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            round: Some([r, k]),
            tip: (k != 0.0).then(|| (Point3::new(0.0, 0.0, -r / k), 0.0)),
        }
    }

    /// A circle about the axis is as far off a cylinder as the two radii differ, and the bound
    /// is that distance: 1e-5 less a billionth of a millimetre is on it, 1e-5 more is not.
    #[test]
    fn a_circle_off_a_wall_is_told_to_a_billionth() {
        for (gap, on) in [(0.0, true), (1e-5 - 1e-9, true), (1e-5 + 1e-9, false)] {
            for r in [5.0 + gap, 5.0 - gap] {
                assert_eq!(wall(5.0, 0.0).has_piece(&arc(r, 2.0), 1e-5), on, "{r}");
                let piece: Vec<Placed> = arc(r, 2.0)
                    .iter()
                    .map(|p| placed(p, Point3::ORIGIN, Vec3::Z))
                    .collect();
                let share = shares(
                    &piece,
                    |p, q| p.off.dot(q.off),
                    |p, q| Ivl::from(25.0) * p.weight * q.weight,
                )
                .unwrap();
                assert_eq!(near(share, 5.0, 1e-5), on, "{r}: {share:?}");
            }
        }
    }

    /// A line up a cylinder of radius 3 whose stored distance from it is over 1e-5 by 6.5e-17
    /// is not within 1e-5 of it, by whatever rounding (t2 1236L: a ratio rounded to the nearest
    /// gave 9.99999999995e-6).
    #[test]
    fn a_gap_past_the_allowance_by_a_rounding_is_past_it() {
        let x = 3.00001;
        assert!(x - 3.0 > 1e-5);
        for (x, on) in [(x, false), (3.0 + 0.999_999_9e-5, true), (3.0, true)] {
            for turned in [[x, 0.0], [0.0, x], [-x, 0.0]] {
                let [a, b] = turned;
                let up = line([a, b, -2.0], [a, b, 2.0]);
                assert_eq!(wall(3.0, 0.0).has_piece(&up, 1e-5), on, "{turned:?}");
            }
        }
    }

    /// A cone of radius 1 at z = 0 that grows by 1, its tip at z = -1. A line at z = -2 is
    /// beyond the tip, where the wall's radius would be -1 and its square is as good as
    /// another's (t2 1236L).
    #[test]
    fn a_cone_ends_at_its_tip() {
        let slant = |z: f64| [1.0 + z, 0.0, z];
        let half = 0.5_f64.sqrt();
        let leaning = |z: f64| [(1.0 + z) * half, (1.0 + z) * half, z];
        for (case, piece, on) in [
            (
                "beyond the tip",
                line([2.0, 0.0, -2.0], [3.0, 0.0, -2.0]),
                false,
            ),
            (
                "a generator's other half",
                line(slant(-3.0), slant(-1.5)),
                false,
            ),
            ("a generator", line(slant(-0.5), slant(2.0)), true),
            ("another", line(leaning(-0.5), leaning(2.0)), true),
            ("one from the tip", line(slant(-1.0), slant(2.0)), true),
            ("one to the tip", line(leaning(2.0), leaning(-1.0)), true),
            ("one through the tip", line(slant(2.0), slant(-3.0)), false),
            (
                "one that stops 5e-6 past the tip",
                line(slant(2.0), slant(-1.000_005)),
                true,
            ),
            (
                "one that stops 2e-5 past the tip",
                line(slant(2.0), slant(-1.000_02)),
                false,
            ),
            (
                "from the tip, off the wall",
                line(slant(-1.0), [2.9, 0.0, 2.0]),
                false,
            ),
            (
                "square to the axis at the tip",
                line([0.0, 0.0, -1.0], [1.0, 0.0, -1.0]),
                false,
            ),
            ("a circle on it", arc(3.0, 2.0), true),
            ("a circle as wide, beyond the tip", arc(3.0, -4.0), false),
            ("the tip", vec![[0.0, 0.0, -1.0, 1.0].map(Ivl::from)], true),
        ] {
            assert_eq!(wall(1.0, 1.0).has_piece(&piece, 1e-5), on, "{case}");
        }
    }

    /// An ellipse of reach 3 along z and 5 off it, its centre `off` from the axis and leaning
    /// by `lean`: what those take of the allowance is not there for the rim, which is `gap`
    /// outside. Each alone is within it.
    #[test]
    fn offset_lean_and_gap_share_one_allowance() {
        let on = |off: f64, lean: f64, gap: f64| {
            let x = Vec3::new(lean, 0.0, 1.0);
            let frame = Frame::new(Point3::new(off, 0.0, 0.0), Vec3::Y, x).unwrap();
            let conic = Ellipse::new(
                frame,
                Length::from_mm(3.0),
                Length::from_mm(5.0),
                Sense::Forward,
            )
            .unwrap();
            let axis = (frame.origin(), Vec3::new(off, 0.0, 0.0), Vec3::Z);
            Ellipsoid::of(&Curve::Ellipse(conic), axis, 1e-5)
                .is_some_and(|ball| ball.has_piece(&arc(5.0 + gap, 0.0), ball.within))
        };
        // The lean moves a point by at most five times itself.
        for (off, lean, gap, want) in [
            (0.0, 0.0, 0.0, true),
            (6e-6, 0.0, 0.0, true),
            (0.0, 1.2e-6, 0.0, true),
            (0.0, 0.0, 6e-6, true),
            (6e-6, 0.0, 6e-6, false),
            (0.0, 1.2e-6, 6e-6, false),
            (6e-6, 1.2e-6, 0.0, false),
            (3e-6, 0.6e-6, 3e-6, true),
        ] {
            assert_eq!(on(off, lean, gap), want, "{off} {lean} {gap}");
        }
    }

    /// 2^-`k`.
    fn half_to(k: i32) -> f64 {
        scx_num::fmath::powi(0.5, k)
    }

    fn spline(degree: usize, knots: Vec<f64>, points: Vec<[f64; 3]>) -> Curve {
        let knots = KnotVector::new(degree, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    /// The parameter `1 - 2^-35 - 2^-53`: of [-1, 1], exactly `2^-36 + 2^-54` is left past it.
    /// Its distance from -1 is a tie, and rounds to leave `2^-36`.
    fn late() -> f64 {
        1.0 - half_to(35) - half_to(53)
    }

    /// A spline from far off a plane to a point of it, cut 2.7e-11 past the allowance from the
    /// plane. Cutting it rounds its new end to 1.1e-11 inside the allowance, and nothing of the
    /// short piece left says how large what it was cut from was (t2 1240C).
    #[test]
    fn a_spline_is_as_far_off_as_before_it_was_cut() {
        let plane = Ruled {
            origin: Point3::ORIGIN,
            axis: Vec3::Z,
            round: None,
            tip: None,
        };
        let over = Extent1d::new(late(), 1.0).unwrap();
        for (height, cut_reads, on) in [(687_194.0, true, false), (687_190.0, true, true)] {
            let far = [half_to(-27), 0.0, height];
            let curve = spline(1, vec![-1.0, -1.0, 1.0, 1.0], vec![far, [0.0; 3]]);
            let cut = curve.nurbs_form(over).unwrap().curve;
            assert_eq!(cut.points()[0][2] < 1e-5, cut_reads, "{height}");
            let (pieces, within) = read(&curve, over, 1e-5).unwrap();
            assert_eq!(pieces.len(), 1);
            assert_eq!(plane.has_piece(&pieces[0], within), on, "{height}");
        }
    }

    /// The same rounding where a spline is split at a knot of its own: the point of a quadratic
    /// at its simple knot, `2^-36 + 2^-54` of the way back to a control point 687194 up, is
    /// enclosed in both pieces that meet there, polynomial or with weights of a half.
    #[test]
    fn a_knot_is_split_at_with_its_rounding_enclosed() {
        let far = [half_to(-27), 0.0, 687_194.0];
        let u = late();
        let knots = vec![-1.0, -1.0, -1.0, u, 1.0, 1.0, 1.0];
        let curve = spline(2, knots.clone(), vec![far, far, [0.0; 3], [0.0; 3]]);
        let Curve::Nurbs(plain) = &curve else {
            unreachable!()
        };
        let knots = KnotVector::new(2, knots).unwrap();
        let halved = NurbsCurve::new(knots, plain.points().to_vec(), Some(vec![0.5; 4])).unwrap();
        let halved = Curve::Nurbs(Arc::new(halved));
        for (curve, weight) in [(&curve, 1.0), (&halved, 0.5)] {
            let pieces = beziers(curve, Extent1d::new(-1.0, 1.0).unwrap()).unwrap();
            assert_eq!(pieces.len(), 2);
            // The exact height is the sum of these two.
            let (most, rest) = (687_194.0 * half_to(36), 687_194.0 * half_to(54));
            for h in [pieces[0][2], pieces[1][0]] {
                let left = h[2] / h[3] - Ivl::from(most);
                assert!(left.lo <= rest && rest <= left.hi, "{h:?}");
                assert!(left.lo > 0.99 * rest, "{h:?}");
                assert!(h[3].lo <= weight && weight <= h[3].hi, "{h:?}");
            }
        }
    }

    /// Where rounding may have taken more than the allowance, nothing is proved inside the
    /// ellipsoid by its computed place alone: not a cone's tip, nor an arc a ten-thousandth of a
    /// micron in.
    #[test]
    fn a_spent_allowance_holds_nothing() {
        let ball = |within: f64| Ellipsoid {
            centre: Point3::ORIGIN,
            axis: Vec3::Z,
            reach: [5.0, 5.0],
            within,
        };
        let mut cone = wall(1.0, 1.0);
        for (off, held) in [(0.0, true), (5e-6, true), (2e-5, false)] {
            cone.tip = Some((Point3::new(4.999_999, 0.0, 0.0), off));
            assert_eq!(ball(1e-5).holds_tip(&cone), held, "{off}");
        }
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let inside = Length::from_mm(5.0 - 1e-7);
        let circle = Curve::Circle(Circle::new(frame, inside, Sense::Forward).unwrap());
        let over = Extent1d::new(0.0, 0.01).unwrap();
        for (within, held) in [(1e-5, true), (1e-17, false)] {
            assert_eq!(ball(within).holds_curve(&circle, over), held, "{within}");
        }
    }
}
