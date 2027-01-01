// Written for solidcorex. Apache-2.0.
//! The station in closed form where a constant round runs between a plane and a wall swept
//! square to it (row `PF1126`): the top edge of an extruded profile rounded.
//!
//! With `n` the plane's unit normal, the wall a NURBS net extruded along `n`
//! ([`NurbsSurface::extrusion_axis`]) and the spine in the plane, the station square to the
//! spine at `c(t)` holds the wall's line through `c(t)` along `n` and the plane's line
//! through it along `N = n x c' / |n x c'|`. The ball of radius `r` touching both is centred
//! at `c + a r n + b r N` (`a`, `b` each `+-1`, the corner the ball sits in), its foot on the
//! wall `c + a r n` and on the plane `c + b r N`. So the feet are the spine moved, and their
//! series over a span are the spine's series composed with one square root: no feet system
//! is solved and no box is proved, which over a long span widens the general series' fourth
//! coefficient far past what the round needs.
//!
//! The wall foot is the spine moved by `a r n`: a cubic spine's foot is cubic, so the net's
//! row on the wall is the spine's own curve under the spans' knots, and the plane foot's
//! row alone sets how many spans the net needs.
//!
//! The arc's middle control point is read in closed form too: the tangents at the feet meet
//! on the edge, so the apex is the spine point itself, and the quarter turn's weight is the
//! constant `sqrt(2) / 2`. The general layout reads both from the feet (a dot product, a
//! root, a quotient), each of which, run on series over a span, wraps the coefficients
//! below it again: over the PF1126 cubic that widened the fourth coefficient the
//! certificate reads a hundred times past the true one (about 20), and the net laid four
//! times the spans it needed. In closed form only `N` (one root, one quotient) is not
//! polynomial in the spine's series, and the certified fourth is within a few times the
//! true one.
//!
//! The form is chosen from the supports, the size and the spine before any span is laid
//! ([`square`]); the corner `(a, b)` is read from the solved station at the span's middle,
//! and the closed form's control points must agree with the solved stations' at the span's
//! two ends and middle within the span's allowance, else the general series is used.

use scx_curve::Curve;
use scx_num::certified::gamma;
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use super::ser::Ser;
use super::{Hom, SpineSer, lifted, spine_series};
use crate::Surface;
use crate::blend::{Blend, Section, Size};

/// A constant round between a plane and a wall swept square to it (module docs,
/// [`Blend::extrusion_round`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExtrusionRound {
    /// Which support is the plane.
    plane: usize,
    /// The plane's unit normal.
    n: Vec3,
    /// The ball's radius.
    r: f64,
}

impl Blend {
    /// The round's closed form (row `PF1126`), where it is a constant circular round between
    /// a plane and a NURBS wall extruded along the plane's normal, its spine a NURBS curve in
    /// the plane: the top edge of an extruded profile rounded. `None` otherwise. Read from
    /// the supports, the size and the spine alone, before any station is solved.
    #[must_use]
    pub fn extrusion_round(&self) -> Option<ExtrusionRound> {
        square(self)
    }
}

fn square(blend: &Blend) -> Option<ExtrusionRound> {
    if !blend.two_sided() {
        return None;
    }
    let (Section::Circle, Size::Constant(r)) = (blend.section(), blend.size()) else {
        return None;
    };
    let [s0, s1] = blend.supports();
    let (plane, frame, wall) = match (s0.surface(), s1.surface()) {
        (Surface::Plane(p), Surface::Nurbs(w)) => (0, p.frame(), w),
        (Surface::Nurbs(w), Surface::Plane(p)) => (1, p.frame(), w),
        _ => return None,
    };
    let n = frame.z().as_vec();
    let axis = wall.extrusion_axis()?;
    // Both are unit vectors read to rounding: square to each other past it, no closed form.
    if !(axis.cross(n).length() <= gamma(16)) {
        return None;
    }
    let Some(Curve::Nurbs(spine)) = blend.spine().single() else {
        return None;
    };
    let o = frame.origin();
    let on_plane = spine.points().iter().all(|&[x, y, z]| {
        let d = Vec3::new(x - o.x, y - o.y, z - o.z);
        let size = x.abs() + y.abs() + z.abs() + o.x.abs() + o.y.abs() + o.z.abs();
        d.dot(n).abs() <= gamma(16) * size
    });
    on_plane.then_some(ExtrusionRound {
        plane,
        n,
        r: r.mm(),
    })
}

impl ExtrusionRound {
    /// Which support is the wall.
    #[must_use]
    pub const fn wall(&self) -> usize {
        1 - self.plane
    }

    /// The plane's unit normal, along which the wall is swept.
    #[must_use]
    pub const fn normal(&self) -> Vec3 {
        self.n
    }

    /// The ball's radius.
    #[must_use]
    pub const fn radius(&self) -> f64 {
        self.r
    }

    /// The section's homogeneous control points over `spine`'s series, about `o`, the ball
    /// in the corner `(a, b)` (module docs): the wall foot `c + a r n`, the spine itself (the
    /// tangents at the feet meet on the edge) with the quarter turn's weight `sqrt(2) / 2`,
    /// and the plane foot `c + b r N`. The arc layout's form with its apex and weight read
    /// in closed form, so the only series not polynomial in the spine's is `N`'s.
    fn controls(&self, spine: &SpineSer, [a, b]: [f64; 2], o: Vec3) -> Vec<Hom<Ser>> {
        let (c, d, _) = *spine;
        let c = c - lifted::<Ser>(o);
        let n = lifted::<Ser>(self.n);
        let across = n.cross(d);
        let big_n = across * (Ser::lift(1.0) / across.dot(across).sqrt());
        let wall = c + n * Ser::lift(a * self.r);
        let flat = c + big_n * Ser::lift(b * self.r);
        let one = Ser::lift(1.0);
        let w = Ser::constant(Ivl::from(2.0).sqrt() / Ivl::from(2.0));
        let hom = |p: Vec3<Ser>, w: Ser| [p.x * w, p.y * w, p.z * w, w];
        let (f1, f2) = if self.plane == 0 {
            (flat, wall)
        } else {
            (wall, flat)
        };
        vec![hom(f1, one), hom(c, w), hom(f2, one)]
    }

    /// The corner `(a, b)` the ball at `centre` sits in, read at spine parameter `t`.
    pub(super) fn corner(&self, blend: &Blend, t: f64, centre: Vec3) -> Option<[f64; 2]> {
        let (c, d, _) = spine_series(blend, Ivl::from(t), Approach::Above);
        let mid = |s: Ser| s.value().mid();
        let p = Vec3::new(mid(c.x), mid(c.y), mid(c.z));
        let tangent = Vec3::new(mid(d.x), mid(d.y), mid(d.z));
        let across = self.n.cross(tangent);
        let to = centre - p;
        let (a, b) = (to.dot(self.n), to.dot(across));
        let sign = |x: f64| (x != 0.0 && x.is_finite()).then(|| x.signum());
        Some([sign(a)?, sign(b)?])
    }

    /// The section's control points over the spine parameters `ts`, about `o`, the ball in
    /// `corner`.
    pub(super) fn controls_over(
        &self,
        blend: &Blend,
        ts: Ivl,
        corner: [f64; 2],
        o: Vec3,
    ) -> Vec<Hom<Ser>> {
        let spine = spine_series(blend, ts, Approach::Above);
        self.controls(&spine, corner, o)
    }

    /// Whether the closed form's control points at `t` (about the world origin) are within
    /// `within` of `q`, the solved station's.
    pub(super) fn agrees(
        &self,
        blend: &Blend,
        t: f64,
        corner: [f64; 2],
        q: &[Hom<f64>],
        within: f64,
    ) -> bool {
        let c = self.controls_over(blend, Ivl::from(t), corner, Vec3::new(0.0, 0.0, 0.0));
        c.len() == q.len()
            && c.iter().zip(q).all(|(c, q)| {
                let p = |h: [f64; 4]| Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
                let ours = c.map(|s| s.value().mid());
                (p(ours) - p(*q)).length() <= within
            })
    }
}
