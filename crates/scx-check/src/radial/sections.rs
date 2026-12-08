// Written for solidcorex. Apache-2.0.
//! A tie among three or more fins round a line edge whose faces are all planes and
//! cylinders along it, read past the band in which tangent faces are within the contact
//! tolerance of each other (the pin's `assert_valid::tangent_sections`, #18639, #24264).
//!
//! **Why.** Two fins whose faces leave the edge in one direction (within their spread) tie
//! at the edge: [`super::Edgewise`] cannot order them there. Where every face round a line
//! edge is a plane or a cylinder whose axis is the edge's direction, the faces' sections in
//! the plane square to the edge are lines and circles, the same at every point of the edge.
//! A step `sigma` into the faces is then decided in closed form at which every tangent pair
//! is more than the contact tolerance apart along the normal, with no two neighbouring
//! faces, tangent or not, ever more than it apart on both sides of each other from the
//! edge out to that step ([`choose_step`]); the step stays inside a ball round the edge
//! point that no other boundary of the faces enters ([`clearance`]). Where no such step
//! exists inside the ball (a wall thinner than the band), the sections are moved onto the
//! edge point and read as touching, by their curvatures ([`touch_reading`]). The fins are
//! ordered by their points at that step. Every other edge, and every edge where one of
//! those conditions fails, stays [`crate::findings::Why::Tangent`]. No recursion, and a
//! fixed amount of work per fin.
//!
//! **Rounding.** Every gap here is a handful of products, sums, one square root and, for a
//! circle, a sine, cosine and arcsine, on coordinates at most `size`; their error is far
//! below `slack = gamma(32) size`, the rounding the contact rule allows
//! ([`within_contact_tol`]).
//!
//! **Extruded curves (PF2061, not the pin's).** A NURBS face that is an extrusion along the
//! edge's direction ([`NurbsSurface::extrusion_spread`]: an extruded or swept ellipse,
//! conic or spline wall, to within the spread of its translations, which joins the bound; a
//! procedural extrusion through its net, which lies within its certified bound of it, that
//! bound joining it too) has as its section the generator carried along the axis onto the
//! section plane, exactly: an affine image of a rational curve is the curve of the images of its control
//! points, weights kept ([`SectionCurve`]). Its gaps have no closed form, so the reading
//! takes the section's osculating circle at the foot (a line where the curvature is zero) in
//! its place, with a certified bound `err` on how far the true section lies from it over the
//! stretch read ([`deviation`]: a mean-value enclosure of the circle's gap along the curve,
//! over pieces halved while wider than the edge's reach). Every gap the reading compares
//! with the contact tolerance then carries `err` for the pair (twice the largest bound, the
//! two faces' together): a crossing is ruled out, a tangent pair is apart, and a sign is
//! read, only where it holds for every section within `err` of the circles ([`Contact`]).
//! The stretch is set before the bound is taken: twice the step at which the circles alone
//! are read (the band widened by `err` moves the step by `sqrt(1 + 2 err / tol)`, under twice
//! while `err` is under 1.5 times the tolerance, past which the read fails anyway); the read
//! with `err` is then made once, inside the stretch the bound covers, and stays undecided if
//! it fails. The pin reads these edges by WR-540's sampled directions at 20 edge tolerances,
//! which is not ported.

use core::cmp::Ordering;
use core::f64::consts::PI;

use scx_brep::{Edge, EdgeShape};
use scx_curve::Curve;
use scx_num::cert::Recorded;
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::tol::within_contact_tol;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3, sqrt};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Definition, NetProof, Surface};

use super::{Edgewise, MAX_PIECES, NARROW};

/// A cylinder's axis may lean off the edge's direction by at most this sine (the pin's):
/// its section then differs from the circle of its radius by `r (1 / cos a - 1) < 1e-18 r`,
/// far under one rounding of `r`, so inside the rounding allowance of the contact rule.
const AXIS_LEAN: f64 = 1e-9;

/// The largest turn round a circle a step may take (the pin's 60 degrees: the chord is at
/// most the radius), so a step and its angle determine each other.
const MAX_TURN: f64 = PI / 3.0;

/// The first step read, in edge reaches (the pin's 20 edge tolerances into the face,
/// WR-540).
const FIRST_STEP: f64 = 20.0;

/// The most pieces [`curve_clearance`] splits one curve's interval into (the pin's).
const CLEARANCE_PIECES: usize = 64;

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

fn unit_angle(a: f64) -> Vec2 {
    Vec2::new(fmath::cos(a), fmath::sin(a))
}

/// A face's section by the plane square to the edge at the edge point `P` (the origin), in
/// the frame `e1`, `e2` with `e1 x e2` the edge's direction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Section {
    /// A plane: the signed distance of a point `X` of the section plane from it is
    /// `n . X - c`. Its points a step `s` into the face are `foot + s dir`.
    Line {
        /// The plane's normal projected into the section plane.
        n: Vec2,
        /// The plane's offset: `n3 . (origin - P)`.
        c: f64,
        /// The point of the line nearest `P`.
        foot: Vec2,
        /// The unit direction of the line into the face.
        dir: Vec2,
    },
    /// A cylinder along the edge: the signed distance of `X` from it is `|X - centre| - r`.
    /// Its point a step `s` into the face is on the circle at chord `s` from the foot,
    /// turning by `sense` (+1 counterclockwise).
    Circle {
        /// The axis's point in the section plane.
        centre: Vec2,
        /// The radius.
        r: f64,
        /// The angle of the point of the circle nearest `P`.
        foot_angle: f64,
        /// `+1.0` when the face leaves the foot counterclockwise, else `-1.0`.
        sense: f64,
    },
}

impl Section {
    /// The point a step `s` into the face.
    pub(super) fn point(&self, s: f64) -> Vec2 {
        match *self {
            Self::Line { foot, dir, .. } => foot + s * dir,
            Self::Circle {
                centre,
                r,
                foot_angle,
                sense,
            } => {
                let theta = foot_angle + sense * 2.0 * fmath::asin(s / (2.0 * r));
                centre + r * unit_angle(theta)
            }
        }
    }

    /// The signed distance of `x` from this face's surface.
    fn gap(&self, x: Vec2) -> f64 {
        match *self {
            Self::Line { n, c, .. } => n.dot(x) - c,
            Self::Circle { centre, r, .. } => (x - centre).length() - r,
        }
    }

    /// The unit direction in which [`Section::gap`] grows at `x`.
    fn gradient(&self, x: Vec2) -> Option<Vec2> {
        let g = match *self {
            Self::Line { n, .. } => n,
            Self::Circle { centre, .. } => x - centre,
        };
        let l = g.length();
        (l > 0.0).then(|| (1.0 / l) * g)
    }

    /// The point of the section nearest `P`.
    fn foot(&self) -> Vec2 {
        match *self {
            Self::Line { foot, .. } => foot,
            Self::Circle {
                centre,
                r,
                foot_angle,
                ..
            } => centre + r * unit_angle(foot_angle),
        }
    }

    /// This section moved by its foot's offset, so its foot is the edge point `P`.
    fn moved_onto_edge(&self) -> Self {
        let foot = self.foot();
        match *self {
            Self::Line { n, c, dir, .. } => Self::Line {
                n,
                c: c - n.dot(foot),
                foot: Vec2::new(0.0, 0.0),
                dir,
            },
            Self::Circle {
                centre,
                r,
                foot_angle,
                sense,
            } => Self::Circle {
                centre: centre - foot,
                r,
                foot_angle,
                sense,
            },
        }
    }

    /// The unit direction in which the face leaves its foot.
    fn tangent(&self) -> Vec2 {
        match *self {
            Self::Line { dir, .. } => dir,
            Self::Circle {
                foot_angle, sense, ..
            } => sense * Vec2::new(-fmath::sin(foot_angle), fmath::cos(foot_angle)),
        }
    }

    /// The longest step this section is read at.
    const fn max_step(&self) -> f64 {
        match *self {
            Self::Line { .. } => f64::INFINITY,
            Self::Circle { r, .. } => r,
        }
    }

    /// A bound on the angle between the direction from `P` to the point a step `s` in and
    /// [`Section::tangent`]: the foot's offset from `P` turns it by at most
    /// `asin(|foot| / s)`, and a circle's chord turns from its tangent by `asin(s / 2r)`.
    fn drift(&self, s: f64) -> Option<f64> {
        let f = self.foot().length();
        if f.partial_cmp(&s) != Some(Ordering::Less) {
            return None;
        }
        let turn = match *self {
            Self::Line { .. } => 0.0,
            Self::Circle { r, .. } => fmath::asin(s / (2.0 * r)),
        };
        Some(fmath::asin(f / s) + turn)
    }

    /// The step at which a circle reaches angle `theta`, if it does within [`MAX_TURN`].
    fn step_at_angle(&self, theta: f64) -> Option<f64> {
        let Self::Circle {
            r,
            foot_angle,
            sense,
            ..
        } = *self
        else {
            return None;
        };
        let mut d = sense * (theta - foot_angle);
        d -= 2.0 * PI * (d / (2.0 * PI)).round();
        (0.0..=MAX_TURN)
            .contains(&d)
            .then(|| 2.0 * r * fmath::sin(d / 2.0))
    }
}

/// The phase of the cosine in which the gap of `b` at the points of the circle `a` is
/// increasing; `None` when the gap is constant round `a` or `a` is not a circle.
fn circle_phase(a: &Section, b: &Section) -> Option<f64> {
    let Section::Circle { centre: ca, .. } = *a else {
        return None;
    };
    let v = match *b {
        Section::Line { n, .. } => n,
        Section::Circle { centre: cb, .. } => ca - cb,
    };
    (v.length() > 0.0).then(|| fmath::atan2(v.y, v.x))
}

/// The steps at which the gap of `b` at the points of `a` equals `v` (closed form; only
/// candidates, each is checked where it is used).
fn roots(a: &Section, b: &Section, v: f64) -> Vec<f64> {
    let mut out = Vec::new();
    match (*a, *b) {
        (Section::Line { foot, dir, .. }, Section::Line { n, c, .. }) => {
            let slope = n.dot(dir);
            if slope != 0.0 {
                out.push((v - (n.dot(foot) - c)) / slope);
            }
        }
        (Section::Line { foot, dir, .. }, Section::Circle { centre, r, .. }) => {
            let big = r + v;
            if big > 0.0 {
                let w = foot - centre;
                let half = w.dot(dir);
                let disc = half * half - (w.dot(w) - big * big);
                if disc >= 0.0 {
                    let root = sqrt(disc);
                    out.push(-half - root);
                    out.push(-half + root);
                }
            }
        }
        (
            Section::Circle {
                centre: ca, r: ra, ..
            },
            _,
        ) => {
            let Some(phase) = circle_phase(a, b) else {
                return out;
            };
            let cosine = match *b {
                Section::Line { n, c, .. } => (v - (n.dot(ca) - c)) / (ra * n.length()),
                Section::Circle {
                    centre: cb, r: rb, ..
                } => {
                    let d = (ca - cb).length();
                    let big = rb + v;
                    if big <= 0.0 {
                        return out;
                    }
                    (big * big - d * d - ra * ra) / (2.0 * ra * d)
                }
            };
            if (-1.0..=1.0).contains(&cosine) {
                let turn = fmath::acos(cosine);
                out.extend(
                    [phase + turn, phase - turn]
                        .into_iter()
                        .filter_map(|t| a.step_at_angle(t)),
                );
            }
        }
    }
    out
}

/// The least and greatest gap of `b` at the points of `a` over the steps `lo..=hi`: the
/// gap at the ends and at the gap's stationary points inside, which are where its extremes
/// lie. `None` when a value is not finite.
fn extremes(a: &Section, b: &Section, lo: f64, hi: f64) -> Option<(f64, f64)> {
    let mut steps = vec![lo, hi];
    match (*a, *b) {
        (Section::Line { foot, dir, .. }, Section::Circle { centre, .. }) => {
            steps.push(dir.dot(centre - foot));
        }
        (Section::Circle { .. }, _) => {
            if let Some(phase) = circle_phase(a, b) {
                steps.extend(
                    [phase, phase + PI]
                        .into_iter()
                        .filter_map(|t| a.step_at_angle(t)),
                );
            }
        }
        (Section::Line { .. }, Section::Line { .. }) => {}
    }
    let mut out: Option<(f64, f64)> = None;
    for s in steps.into_iter().filter(|s| (lo..=hi).contains(s)) {
        let g = b.gap(a.point(s));
        if !g.is_finite() {
            return None;
        }
        out = Some(out.map_or((g, g), |(l, h)| (l.min(g), h.max(g))));
    }
    out
}

/// One sector round the edge: its two fins' sections and whether they tie at the edge.
#[derive(Clone, Copy, Debug)]
pub(super) struct Sector {
    pub(super) a: usize,
    pub(super) b: usize,
    pub(super) tangent: bool,
}

/// What the tangent faces are read by: the contact tolerance, `size`, the largest
/// coordinate in play (for the rounding allowance), and `err`, how far a pair's true
/// sections may lie from the ones read, together (`0` for planes and cylinders, whose
/// sections are exact; see the module doc on extruded curves).
#[derive(Clone, Copy)]
pub(super) struct Contact {
    pub(super) tol: Length,
    pub(super) size: f64,
    pub(super) err: f64,
}

impl Contact {
    fn within(self, d: f64) -> bool {
        within_contact_tol(d, self.tol, self.size)
    }

    fn slack(self) -> f64 {
        gamma(32) * self.size
    }
}

/// The step in `(s0, s_max]` at which the fins are read, or `None` to leave the tie
/// undecided (the pin's `choose_step`). A step `sigma` is taken when, for every pair,
/// tangent or not, and each of its faces against the other, over `0..=sigma`, the gap is
/// never past the contact tolerance on both sides (else the faces cross each other and the
/// order depends on the step); every tangent pair's gap at `sigma` is past it; and the
/// pairs read in order there ([`reads_in_order`]). The candidates are `s0` and the
/// closed-form steps at which a gap reaches the tolerance plus twice the rounding
/// allowance; `sigma` is the least that passes.
pub(super) fn choose_step(
    sections: &[Section],
    pairs: &[Sector],
    s0: f64,
    s_max: f64,
    contact: Contact,
) -> Option<f64> {
    if !(s0 > 0.0 && s0 < s_max && contact.tol.mm() > 0.0) {
        return None;
    }
    let slack = contact.slack();
    let mut faces = Vec::new();
    let mut crossing = Vec::new();
    for p in pairs {
        let (a, b) = (sections.get(p.a)?, sections.get(p.b)?);
        crossing.push((a, b));
        crossing.push((b, a));
        if p.tangent {
            faces.push((a, b));
            faces.push((b, a));
        }
    }
    let err = contact.err;
    let band = contact.tol.mm() + 2.0 * slack + err;
    let mut candidates = vec![s0];
    for &(x, y) in &faces {
        for v in [band, -band] {
            candidates.extend(roots(x, y, v).into_iter().filter(|&s| s > s0 && s <= s_max));
        }
    }
    candidates.sort_by(f64::total_cmp);
    candidates.dedup();
    let mut chosen = None;
    for &sigma in &candidates {
        for &(x, y) in &crossing {
            let (lo, hi) = extremes(x, y, 0.0, sigma)?;
            if !contact.within(hi + err) && !contact.within(err - lo) {
                return None;
            }
        }
        let mut apart = true;
        for &(x, y) in &faces {
            let g = y.gap(x.point(sigma));
            if !g.is_finite() {
                return None;
            }
            if contact.within(g.abs() - err) {
                apart = false;
            }
        }
        if apart {
            chosen = Some(sigma);
            break;
        }
    }
    let sigma = chosen?;
    if sigma <= s0 {
        return None;
    }
    reads_in_order(sections, pairs, sigma, slack, err).map(|()| sigma)
}

/// Where [`choose_step`] finds no step past the band inside the ball (a wall thinner than
/// the band, #24264): the sections read as touching, as the Boolean that made the faces
/// tangent along the edge reads them (the pin's `touch_reading`). Every tangent pair must
/// dip into, or stand off, each other at their feet by no more than the contact tolerance;
/// then every section is moved by its foot's offset onto the edge point, so the tangent
/// faces leave it together and part at second order, by their curvatures. The moved
/// sections are read at `s0` with [`reads_in_order`]'s checks, the crossing check over
/// `0..=s0` included. `None` leaves the tie undecided.
pub(super) fn touch_reading(
    sections: &[Section],
    pairs: &[Sector],
    s0: f64,
    s_max: f64,
    contact: Contact,
) -> Option<Vec<Section>> {
    if !(s0 > 0.0 && s0 < s_max && contact.tol.mm() > 0.0) {
        return None;
    }
    for p in pairs.iter().filter(|p| p.tangent) {
        let (a, b) = (sections.get(p.a)?, sections.get(p.b)?);
        for (x, y) in [(a, b), (b, a)] {
            let dip = y.gap(x.foot());
            if !(dip.is_finite() && contact.within(dip.abs() + contact.err)) {
                return None;
            }
        }
    }
    let moved: Vec<Section> = sections.iter().map(Section::moved_onto_edge).collect();
    for p in pairs {
        let (a, b) = (moved.get(p.a)?, moved.get(p.b)?);
        for (x, y) in [(a, b), (b, a)] {
            let (lo, hi) = extremes(x, y, 0.0, s0)?;
            if !contact.within(hi + contact.err) && !contact.within(contact.err - lo) {
                return None;
            }
        }
    }
    reads_in_order(&moved, pairs, s0, contact.slack(), contact.err).map(|()| moved)
}

/// Whether every pair reads its order at the step `sigma` (the pin's `reads_in_order`): for
/// a tangent pair, the turn from one face's direction to the other's is past rounding and
/// has the sign the gap gives; for every other pair, the angle between their directions is
/// within the drift bound of their angle at the edge, which is that far from 0 and 360
/// degrees. `slack` bounds the rounding of a point's coordinates; an angle read off two
/// points carries it as `asin(slack / |p|)` for each point. With `err` (a pair's true
/// sections within `err` of these, together) each point may lie `err` farther off, so it
/// joins `slack`, and a tangent pair's gap must be past `err` for its sign to be read.
fn reads_in_order(
    sections: &[Section],
    pairs: &[Sector],
    sigma: f64,
    slack: f64,
    err: f64,
) -> Option<()> {
    let slack = slack + err;
    for p in pairs {
        let (a, b) = (sections.get(p.a)?, sections.get(p.b)?);
        let (pa, pb) = (a.point(sigma), b.point(sigma));
        let turn = cross(pa, pb);
        if p.tangent {
            if turn
                .abs()
                .partial_cmp(&(slack * (pa.length() + pb.length())))
                != Some(Ordering::Greater)
            {
                return None;
            }
            for (x, px, py, sign) in [(a, pa, pb, 1.0), (b, pb, pa, -1.0)] {
                let grad = x.gradient(px)?;
                let lean = cross(px, grad) / px.length();
                if !matches!(
                    lean.abs().partial_cmp(&0.5),
                    Some(Ordering::Greater | Ordering::Equal)
                ) {
                    return None;
                }
                let gap = x.gap(py);
                // Planes and cylinders (`err` 0) read the sign as the pin does.
                if err > 0.0 && gap.abs().partial_cmp(&err) != Some(Ordering::Greater) {
                    return None;
                }
                let want = gap.signum() * lean.signum();
                if want.total_cmp(&(sign * turn).signum()) != Ordering::Equal {
                    return None;
                }
            }
        } else {
            let (ta, tb) = (a.tangent(), b.tangent());
            let mut at_edge = fmath::atan2(cross(ta, tb), ta.dot(tb));
            if at_edge < 0.0 {
                at_edge += 2.0 * PI;
            }
            let (la, lb) = (pa.length(), pb.length());
            if !(la > slack && lb > slack) {
                return None;
            }
            let rounding = fmath::asin(slack / la) + fmath::asin(slack / lb);
            // The pin's allowance for the angles' own rounding.
            let drift = a.drift(sigma)? + b.drift(sigma)? + rounding + 64.0 * f64::EPSILON;
            if !(at_edge > drift && 2.0 * PI - at_edge > drift) {
                return None;
            }
            let mut read = fmath::atan2(turn, pa.dot(pb));
            if read < 0.0 {
                read += 2.0 * PI;
            }
            if !matches!(
                (read - at_edge).abs().partial_cmp(&drift),
                Some(Ordering::Less | Ordering::Equal)
            ) {
                return None;
            }
        }
    }
    Some(())
}

/// The largest absolute coordinate of `p`.
fn max_dimension(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// A face's section that is an extruded curve (see the module doc): the generator carried
/// along the extrusion onto the section plane, in the frame `e1`, `e2` about the edge point
/// `P`, exact up to the rounding of its control points (a few units in the last place of
/// `size`, inside `slack`).
#[derive(Clone, Debug)]
pub(super) struct SectionCurve {
    /// The section, a plane rational curve.
    curve: NurbsCurve<2>,
    /// The parameter of its foot, the point on the edge.
    u: f64,
    /// The side the face leaves the foot on: [`Approach::Above`] towards larger `u`.
    side: Approach,
    /// How far the face lies from the surface the section was taken of: `0` for a NURBS
    /// face, a procedural extrusion's certified net bound ([`NetProof::Certified`]) for one
    /// read through its net.
    off: f64,
}

impl SectionCurve {
    fn at(&self, u: f64) -> Option<Vec2> {
        let [x, y] = self.curve.point(u, self.side).ok()?;
        Some(Vec2::new(x, y))
    }

    /// The end of the curve's domain on the side the face leaves to.
    fn far_end(&self) -> f64 {
        let d = self.curve.domain();
        if self.side == Approach::Above {
            d.max()
        } else {
            d.min()
        }
    }
}

/// A plane's, cylinder's or extruded curve's section, with the largest coordinate of its
/// definition and, for a curve, the curve whose osculating circle `section` is.
pub(super) struct Cut {
    pub(super) section: Section,
    pub(super) scale: f64,
    pub(super) curve: Option<SectionCurve>,
}

/// The circle of radius `r` about `centre` read as a section (its foot the point nearest
/// `P`), on the side `side` gives its tangent there.
fn circle(centre: Vec2, r: f64, side: impl Fn(Vec2) -> Option<f64>) -> Option<Section> {
    if centre.length().partial_cmp(&0.0) != Some(Ordering::Greater) {
        return None;
    }
    let foot_angle = fmath::atan2(-centre.y, -centre.x);
    let tangent = Vec2::new(-fmath::sin(foot_angle), fmath::cos(foot_angle));
    let sense = side(tangent)?;
    Some(Section::Circle {
        centre,
        r,
        foot_angle,
        sense,
    })
}

/// The section of `surface` by the plane through `p` square to `t`, in the frame `e1`,
/// `e2`, with its side chosen by the fin's leaving direction `leave`, at the fin's surface
/// point `uv`. `None` for a surface that is not a plane or a cylinder along `t` or a NURBS
/// extrusion along it ([`curve_section`]), or a leaving direction that does not lie along
/// the section.
pub(super) fn section(
    surface: &Surface,
    p: Point3,
    [t, e1, e2]: [Vec3; 3],
    leave: Vec3,
    uv: Point2,
) -> Option<Cut> {
    let b2 = Vec2::new(leave.dot(e1), leave.dot(e2));
    let bl = b2.length();
    if bl.partial_cmp(&0.0) != Some(Ordering::Greater) {
        return None;
    }
    let side = |tangent: Vec2| {
        let along = tangent.dot(b2) / bl;
        (along.abs() >= 0.5).then_some(along.signum())
    };
    let exact = |section, scale| {
        Some(Cut {
            section,
            scale,
            curve: None,
        })
    };
    match surface {
        Surface::Plane(plane) => {
            let frame = plane.frame();
            let (n3, o) = (frame.z().as_vec(), frame.origin());
            let n = Vec2::new(n3.dot(e1), n3.dot(e2));
            let nl = n.length();
            if !matches!(
                nl.partial_cmp(&0.5),
                Some(Ordering::Greater | Ordering::Equal)
            ) {
                return None;
            }
            let c = n3.dot(o - p);
            let tangent = Vec2::new(-n.y / nl, n.x / nl);
            let s = side(tangent)?;
            exact(
                Section::Line {
                    n,
                    c,
                    foot: (c / (nl * nl)) * n,
                    dir: s * tangent,
                },
                max_dimension(o),
            )
        }
        Surface::Cylinder(cyl) => {
            let frame = cyl.frame();
            let (a, o) = (frame.z().as_vec(), frame.origin());
            let r = cyl.radius().mm().abs();
            if !(r > 0.0 && a.cross(t).length() <= AXIS_LEAN) {
                return None;
            }
            let w = o + a * (t.dot(p - o) / t.dot(a)) - p;
            let centre = Vec2::new(w.dot(e1), w.dot(e2));
            exact(circle(centre, r, side)?, max_dimension(o) + r)
        }
        Surface::Nurbs(n) => curve_section(n, 0.0, p, [t, e1, e2], uv, side),
        // A procedural extrusion is read through its net, at the same `uv`, which lies within
        // the certified bound of it (an unproven net is not read).
        Surface::Procedural(q) => match (q.definition(), q.proof()) {
            (Definition::Extrusion(_), NetProof::Certified { bound }) if bound.is_finite() => {
                curve_section(q.net(), bound, p, [t, e1, e2], uv, side)
            }
            _ => None,
        },
        _ => None,
    }
}

/// The section of a NURBS surface that is an extrusion along `t` (to [`AXIS_LEAN`], as a
/// cylinder's axis), to within its pairs' spread ([`NurbsSurface::extrusion_spread`]: a
/// swept or lofted net's translations differ by rounding): its generator, the iso curve
/// across the rulings at their first parameter, each control point carried along the
/// first translation onto the plane through `p`
/// square to `t` (weights kept), its foot at the fin's `uv`; read by its osculating circle
/// there, or the tangent line where the curvature is zero. `off` is how far the face lies
/// from `n` (a procedural extrusion's net bound, `0` for a NURBS face); with the spread it
/// is carried into the bound ([`deviation`]). `None` where the surface is no such extrusion, the foot is at the
/// end the face would leave past, or the curve has no tangent there.
fn curve_section(
    n: &NurbsSurface<3>,
    off: f64,
    p: Point3,
    [t, e1, e2]: [Vec3; 3],
    uv: Point2,
    side: impl Fn(Vec2) -> Option<f64>,
) -> Option<Cut> {
    // The net lies within `spread` of its first row swept by its first translation `d`.
    let (d, spread) = n.extrusion_spread()?;
    let a = d.normalized()?.as_vec();
    if a.cross(t).length() > AXIS_LEAN {
        return None;
    }
    // The rulings run along the net's degree-1 direction of two lines (`ruling_pairs`).
    let rulings = if n.degree(ParamAxis::U) == 1 && n.points().nrows() == 2 {
        ParamAxis::U
    } else {
        ParamAxis::V
    };
    let u = match rulings {
        ParamAxis::U => uv.y,
        ParamAxis::V => uv.x,
    };
    let generator = n.iso(rulings, n.knot_vector(rulings).ends().0).ok()?;
    let ta = t.dot(a);
    let mut scale = 0.0_f64;
    let points: Vec<[f64; 2]> = generator
        .points()
        .iter()
        .map(|&[x, y, z]| {
            let q = Point3::new(x, y, z);
            scale = scale.max(max_dimension(q));
            let w = q + a * (t.dot(p - q) / ta) - p;
            [w.dot(e1), w.dot(e2)]
        })
        .collect();
    let curve = NurbsCurve::new(
        generator.knot_vector().clone(),
        points,
        generator.weights().map(<[f64]>::to_vec),
    )
    .ok()?;
    let d = curve.domain();
    if !(d.min()..=d.max()).contains(&u) {
        return None;
    }
    let jet = |side| {
        let ([x, y], [d1, d2]) = curve.jet::<2>(u, side).ok()?;
        Some((
            Vec2::new(x, y),
            Vec2::new(d1[0], d1[1]),
            Vec2::new(d2[0], d2[1]),
        ))
    };
    // The tangent the side is chosen by: from inside the domain at its ends.
    let inward = if u >= d.max() {
        Approach::Below
    } else {
        Approach::Above
    };
    let (_, d1, _) = jet(inward)?;
    let sign = side((1.0 / d1.length()) * d1)?;
    let leaving = if sign > 0.0 {
        Approach::Above
    } else {
        Approach::Below
    };
    if (leaving == Approach::Above && u >= d.max()) || (leaving == Approach::Below && u <= d.min())
    {
        return None;
    }
    let (foot, d1, d2) = jet(leaving)?;
    let speed = d1.length();
    let unit = (1.0 / speed) * d1;
    let left = Vec2::new(-unit.y, unit.x);
    let kappa = cross(d1, d2) / (speed * speed * speed);
    let r = 1.0 / kappa.abs();
    let section = if kappa != 0.0 && r.is_finite() {
        scale += r;
        circle(foot + (1.0 / kappa) * left, r, side)?
    } else {
        let c = left.dot(foot);
        Section::Line {
            n: left,
            c,
            foot: c * left,
            dir: sign * unit,
        }
    };
    Some(Cut {
        section,
        scale,
        curve: Some(SectionCurve {
            curve,
            u,
            side: leaving,
            off: off + spread,
        }),
    })
}

/// The gap of `a` along the curve over `[lo, hi]` from `side`, enclosed in mean-value form:
/// the gap at the middle point plus the enclosed derivative times the half-widths.
fn gap_over(a: &Section, c: &SectionCurve, lo: f64, hi: f64) -> Ivl {
    let m = 0.5 * (lo + hi);
    let (at, _) = c.curve.jet_over::<Ivl, 1>(Ivl::from(m), c.side);
    let (pt, [d]) = c.curve.jet_over::<Ivl, 1>(Ivl::new(lo, hi), c.side);
    let (value, slope) = match *a {
        Section::Line { n, c, .. } => {
            let along = |x: [Ivl; 2]| x[0].times_point(n.x) + x[1].times_point(n.y);
            (along(at) - Ivl::from(c), along(d))
        }
        Section::Circle { centre, r, .. } => {
            let off = |x: [Ivl; 2]| [x[0] - Ivl::from(centre.x), x[1] - Ivl::from(centre.y)];
            let len = |o: [Ivl; 2]| (o[0] * o[0] + o[1] * o[1]).sqrt();
            let (o, q) = (off(at), off(pt));
            (len(o) - Ivl::from(r), (q[0] * d[0] + q[1] * d[1]) / len(q))
        }
    };
    value + slope * Ivl::new(lo - m, hi - m)
}

/// How far the curve `c` lies from its reading `a` (its osculating circle or tangent line)
/// over the stretch from its foot out to `stretch` (chord from the foot), and the step on
/// `a` the stretch is known to cover: `(err, covered)`. The stretch ends at a parameter
/// whose chord is at least `stretch`, found by halving (at most [`NARROW`] times) inside
/// the first knot span that reaches it, or at the curve's end. Its pieces are halved while their enclosure ([`gap_over`]) is wider
/// than `reach`, up to [`MAX_PIECES`] pieces; a wide enclosure only makes `err` larger.
/// Every point of the stretch is within `err` of `a`, and, the curve's projection onto `a`
/// being continuous, every point of `a` from its foot out to `covered` is within `err` of
/// the stretch. `err` includes the curve's `off`, the face's own distance from the surface
/// the curve was read from. `None` where a point or bound is not finite.
fn deviation(a: &Section, c: &SectionCurve, stretch: f64, reach: f64) -> Option<(f64, f64)> {
    let foot = c.at(c.u)?;
    let chord = |u: f64| c.at(u).map(|q| (q - foot).length());
    // The bracket: the first knot past the foot on the leaving side (then the domain's
    // end) whose chord reaches the stretch; a closed curve comes back to its foot at its end.
    let ahead = |k: f64| {
        if c.side == Approach::Above {
            k > c.u
        } else {
            k < c.u
        }
    };
    let mut marks: Vec<f64> = c
        .curve
        .knots()
        .iter()
        .copied()
        .filter(|&k| ahead(k))
        .collect();
    if c.side == Approach::Below {
        marks.reverse();
    }
    marks.dedup();
    let (mut before, mut end) = (c.u, c.far_end());
    let mut reached = false;
    for k in marks {
        if chord(k)? >= stretch {
            end = k;
            reached = true;
            break;
        }
        before = k;
    }
    if reached {
        let (mut near, mut far) = (before, end);
        for _ in 0..NARROW {
            let mid = 0.5 * (near + far);
            if mid == near || mid == far {
                break;
            }
            if chord(mid)? >= stretch {
                far = mid;
            } else {
                near = mid;
            }
        }
        end = far;
    }
    let (lo, hi) = if c.u <= end { (c.u, end) } else { (end, c.u) };
    let mut open = vec![(lo, hi)];
    let mut pieces = 1;
    let mut err = 0.0_f64;
    while let Some((x, y)) = open.pop() {
        let g = gap_over(a, c, x, y);
        if !g.is_finite() {
            return None;
        }
        let mid = 0.5 * (x + y);
        if g.hi - g.lo > reach && pieces < MAX_PIECES && x < mid && mid < y {
            pieces += 1;
            open.push((x, mid));
            open.push((mid, y));
        } else {
            err = err.max(g.mag());
        }
    }
    // The face itself lies `off` farther (a procedural extrusion's net bound).
    let err = err + c.off;
    let covered = chord(end)? - err - (a.foot() - foot).length();
    (err.is_finite() && covered.is_finite()).then_some((err, covered))
}

/// The distance from `p` of a box.
fn box_distance(b: &Point3<Ivl>, p: Point3) -> f64 {
    let gap = |i: Ivl, x: f64| (i.lo - x).max(x - i.hi).max(0.0);
    Vec3::new(gap(b.x, p.x), gap(b.y, p.y), gap(b.z, p.z)).length()
}

/// A lower bound on the distance of the curve of `edge` from `p`, from enclosures of its
/// pieces: a piece whose box comes nearer `p` than the box's own size is halved, up to
/// [`CLEARANCE_PIECES`] pieces (the pin's `curve_clearance`). `None` for a collapsed
/// edge, which has no curve (the pin's).
fn curve_clearance(edge: Edge<'_>, p: Point3) -> Option<f64> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (lo, hi) = (interval.min(), interval.max());
    let size =
        |b: &Point3<Ivl>| Vec3::new(b.x.hi - b.x.lo, b.y.hi - b.y.lo, b.z.hi - b.z.lo).length();
    let mut open = vec![(lo, hi, curve.enclose_over(lo, hi))];
    let mut pieces = 1;
    let mut best = f64::INFINITY;
    while let Some((a, b, bx)) = open.pop() {
        let d = box_distance(&bx, p);
        if !d.is_finite() {
            return None;
        }
        if d >= best {
            continue;
        }
        let mid = 0.5 * (a + b);
        if d >= size(&bx) || pieces + 1 > CLEARANCE_PIECES || !(a < mid && mid < b) {
            best = d;
            continue;
        }
        pieces += 1;
        open.push((a, mid, curve.enclose_over(a, mid)));
        open.push((mid, b, curve.enclose_over(mid, b)));
    }
    Some(best)
}

/// How far from `p` the boundaries of the fins' faces other than `edge` stay, each less its
/// reach (its recorded accuracy, at least `zone`), and `edge`'s own vertices: the ball no
/// other boundary of the faces enters (the pin's `clearance`). `None` where a distance is
/// not finite.
pub(super) fn clearance(edge: Edge<'_>, p: Point3, zone: f64) -> Option<f64> {
    let reach = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.reveal_length().mm().max(zone));
    let vertex = |e: Edge<'_>| {
        [e.start(), e.end()]
            .into_iter()
            .map(|v| v.point().distance(p) - reach(v.accuracy()))
            .fold(f64::INFINITY, f64::min)
    };
    let mut free = vertex(edge);
    let mut faces = Vec::new();
    for u in edge.uses() {
        let face = u.face();
        if faces.contains(&face.id()) {
            continue;
        }
        faces.push(face.id());
        for lp in face.loops() {
            for other in lp.uses() {
                let e = other.edge();
                if e.id() == edge.id() {
                    continue;
                }
                free = free
                    .min(curve_clearance(e, p)? - reach(e.accuracy()))
                    .min(vertex(e));
            }
        }
    }
    free.is_finite().then_some(free)
}

/// The step the fins of a tied line edge are read at, and each section there: the first
/// step `s0` is [`FIRST_STEP`] edge reaches (`reach`), and every step stays inside the
/// ball [`clearance`] finds less the farthest foot. Where a section is an extruded curve,
/// the circles are read first only to set the stretch (twice their step), the curves'
/// bound `err` is taken over it ([`deviation`]), and the one read that decides is made with
/// `err`, inside the stretch covered (see the module doc). `None` leaves the tie undecided.
pub(super) fn read(
    cuts: &[Cut],
    sizes: f64,
    pairs: &[Sector],
    free: f64,
    reach: f64,
    contact: Length,
) -> Option<(Vec<Section>, f64)> {
    let sections: Vec<Section> = cuts.iter().map(|c| c.section).collect();
    let far = sections
        .iter()
        .fold(0.0_f64, |m, s| m.max(s.foot().length()));
    let cap = sections.iter().fold(free - far, |m, s| m.min(s.max_step()));
    let curves = cuts.iter().any(|c| c.curve.is_some());
    // Planes and cylinders are read once; with a curve this read sets the stretch only.
    let first = read_within(&sections, sizes, pairs, cap, reach, contact, 0.0)?;
    if !curves {
        return Some(first);
    }
    let stretch = 2.0 * first.1;
    let (mut most, mut cover) = (0.0_f64, cap);
    for cut in cuts {
        if let Some(curve) = &cut.curve {
            let (e, covered) = deviation(&cut.section, curve, stretch, reach)?;
            most = most.max(e);
            cover = cover.min(covered);
        }
    }
    read_within(&sections, sizes, pairs, cover, reach, contact, 2.0 * most)
}

/// [`read`] with the steps capped at `cap` and the pair bound `err`.
fn read_within(
    sections: &[Section],
    sizes: f64,
    pairs: &[Sector],
    cap: f64,
    reach: f64,
    contact: Length,
    err: f64,
) -> Option<(Vec<Section>, f64)> {
    if !cap.is_finite() {
        return None;
    }
    let size = sizes + cap.abs();
    let contact = Contact {
        tol: contact,
        size,
        err,
    };
    let s_max = cap - contact.slack();
    let s0 = FIRST_STEP * reach;
    match choose_step(sections, pairs, s0, s_max, contact) {
        Some(sigma) => Some((sections.to_vec(), sigma)),
        None => touch_reading(sections, pairs, s0, s_max, contact).map(|moved| (moved, s0)),
    }
}

/// The angles of `w`'s pairs round `edge`, read at the step past the tangent faces' band
/// (the pin's `tangent_directions`): `None` keeps the tie undecided, where the edge is not a
/// line, a face is not a plane, a cylinder or a NURBS extrusion along it, a leaving
/// direction or a section
/// fails, or no step is read. `zone` is the body's resolution, `contact` its contact
/// tolerance.
pub(super) fn tie_angles(
    w: &Edgewise<'_>,
    edge: Edge<'_>,
    zone: f64,
    contact: Length,
) -> Option<Vec<f64>> {
    if !matches!(w.curve, Curve::Line(_)) {
        return None;
    }
    let s = 0.5 * (w.lo + w.hi);
    let p = w.curve.point(s);
    let tan = w.curve.tangent_dir(s, Approach::Above)?.as_vec();
    // The pin's frame: the axis least along the edge, crossed with it.
    let helper = if tan.x.abs() <= tan.y.abs() && tan.x.abs() <= tan.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if tan.y.abs() <= tan.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let e1 = tan.cross(helper).normalized()?.as_vec();
    let e2 = tan.cross(e1);
    let mut cuts = Vec::with_capacity(w.legs.len());
    let mut size = max_dimension(p);
    for leg in &w.legs {
        let uv = leg.pc.point(s);
        let n = leg.surface.normal(uv, [Approach::Above; 2])?.as_vec();
        let leave = n.cross(tan) * leg.sense.lo;
        let cut = section(leg.surface, p, [tan, e1, e2], leave, uv)?;
        size = size.max(cut.scale);
        cuts.push(cut);
    }
    let sectors: Vec<Sector> = w
        .pairs
        .iter()
        .map(|q| Sector {
            a: q.a,
            b: q.b,
            tangent: q.tied(),
        })
        .collect();
    let free = clearance(edge, p, zone)?;
    let reach = edge
        .accuracy()
        .map_or(zone, |r| r.acc.reveal_length().mm().max(zone));
    let (sections, sigma) = read(&cuts, size, &sectors, free, reach, contact)?;
    let dirs = sections
        .iter()
        .map(|x| {
            let q = x.point(sigma);
            (e1 * q.x + e2 * q.y).normalized().map(UnitVec3::as_vec)
        })
        .collect::<Option<Vec<Vec3>>>()?;
    w.pairs
        .iter()
        .map(|q| {
            let (da, db) = (*dirs.get(q.a)?, *dirs.get(q.b)?);
            Some(fmath::atan2(da.cross(db).dot(tan), da.dot(db)))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;

    const L: f64 = 1e-5;

    fn contact(size: f64) -> Contact {
        Contact {
            tol: Length::from_mm(L),
            size,
            err: 0.0,
        }
    }

    fn tangent() -> [Sector; 1] {
        [Sector {
            a: 0,
            b: 1,
            tangent: true,
        }]
    }

    /// The #18639 sections at the edge point `(1, 0)`: the plane `x = 1 - d` leaving
    /// towards `+y` (`Line`) and the cylinder of radius 1 about the origin leaving
    /// towards `+y` (`Circle`), in the frame `e1 = x`, `e2 = y`.
    fn issue(d: f64) -> [Section; 2] {
        [
            Section::Line {
                n: Vec2::new(1.0, 0.0),
                c: -d,
                foot: Vec2::new(-d, 0.0),
                dir: Vec2::new(0.0, 1.0),
            },
            Section::Circle {
                centre: Vec2::new(-1.0, 0.0),
                r: 1.0,
                foot_angle: 0.0,
                sense: 1.0,
            },
        ]
    }

    fn step(d: f64) -> Option<f64> {
        choose_step(&issue(d), &tangent(), 20.0 * L, 0.4, contact(1.4))
    }

    /// Within the contact tolerance the step is the closed-form one where both gaps
    /// first pass the tolerance plus twice the rounding allowance: the plane's points
    /// reach `|X| - 1 = v` at `s = sqrt((1 + v)^2 - (1 - d)^2)` and the cylinder's points
    /// reach `cos(theta) - (1 - d) = -v` at the chord `sqrt(2 (d + v))`.
    #[test]
    fn a_plane_within_the_contact_tolerance_of_a_cylinder_is_read_past_its_band() {
        let v = L + 2.0 * gamma(32) * 1.4;
        // `L` itself is a touch by the contact rule (#21104).
        for d in [0.0, 1e-6, 5e-6, 9e-6, L] {
            let want = sqrt((1.0 + v) * (1.0 + v) - (1.0 - d) * (1.0 - d)).max(sqrt(2.0 * (d + v)));
            let got = step(d).unwrap();
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "d {d:e}: {got} against {want}"
            );
        }
    }

    /// Past the contact tolerance the faces lie apart on one side at the first step and
    /// on the other side farther out: they cross, so the reading stays at the first step,
    /// where the plane reads inside the cylinder. `L + 1e-12` is past the tolerance by
    /// more than the contact rule's rounding allowance (`gamma(32) 1.4`, about 5e-15).
    #[test]
    fn a_plane_dipping_past_the_contact_tolerance_keeps_the_first_step() {
        for d in [L + 1e-12, 1.1e-5, 2e-5, 3.5e-5, 4e-5] {
            assert_eq!(step(d), None, "d {d:e}");
        }
    }

    /// Faces that never part within the reach keep the first step: one plane twice, and
    /// a reach too short for the band.
    #[test]
    fn faces_that_never_part_keep_the_first_step() {
        let [plane, cylinder] = issue(0.0);
        assert_eq!(
            choose_step(&[plane, plane], &tangent(), 20.0 * L, 0.4, contact(1.4)),
            None
        );
        assert_eq!(
            choose_step(&[plane, cylinder], &tangent(), 20.0 * L, 1e-3, contact(1.4)),
            None
        );
    }

    /// The plane `x = -dp` leaving towards `+y` and the cylinder of radius `r` whose wall
    /// lies `h` out from the edge point, `(h, 0)`, leaving towards `+y`: the faces overlap
    /// by `dp + h` at the edge, the plane `dp` and the cylinder `h` from the edge point.
    fn split(r: f64, dp: f64, h: f64) -> [Section; 2] {
        [
            Section::Line {
                n: Vec2::new(1.0, 0.0),
                c: -dp,
                foot: Vec2::new(-dp, 0.0),
                dir: Vec2::new(0.0, 1.0),
            },
            Section::Circle {
                centre: Vec2::new(h - r, 0.0),
                r,
                foot_angle: 0.0,
                sense: 1.0,
            },
        ]
    }

    fn split_step(r: f64, dp: f64, h: f64) -> Option<f64> {
        choose_step(
            &split(r, dp, h),
            &tangent(),
            20.0 * L,
            0.4 * r,
            contact(1.4),
        )
    }

    /// Small cylinders, and overlaps split between the plane and the cylinder, within the
    /// contact tolerance are still read past their band, at the closed-form step: with
    /// `o = dp + h`, the plane's points reach the cylinder's gap `v` at
    /// `s = sqrt((r + v)^2 - (r - o)^2)` and the cylinder's points (`1 - cos(theta) =
    /// (o + v) / r`) reach the plane's gap `-v` at the chord `sqrt(2 r (o + v))`.
    #[test]
    fn small_cylinders_and_split_overlaps_within_the_contact_tolerance_are_read_past_their_band() {
        let v = L + 2.0 * gamma(32) * 1.4;
        for r in [1.0, 0.01, 0.002] {
            for o in [0.0, 1e-6, 5e-6, 9e-6] {
                for (dp, h) in [(o, 0.0), (0.5 * o, 0.5 * o), (0.0, o)] {
                    let want =
                        sqrt((r + v) * (r + v) - (r - o) * (r - o)).max(sqrt(2.0 * r * (o + v)));
                    let got = split_step(r, dp, h).unwrap();
                    assert!(
                        (got - want).abs() <= 1e-9 * want,
                        "r {r}, plane {dp:e}, cylinder {h:e}: {got} against {want}"
                    );
                }
            }
        }
    }

    /// Real defects at small radii and split between the faces: the faces overlap past
    /// the contact tolerance at the edge and lie more than the tolerance apart the other
    /// way round within the reach. They cross, so no step is read, whatever the radius.
    #[test]
    fn small_cylinders_and_split_overlaps_past_the_contact_tolerance_keep_the_first_step() {
        for r in [1.0, 0.01, 0.002] {
            for o in [1.001e-5, 1.1e-5, 1.5e-5, 1.9e-5, 2e-5, 3.5e-5] {
                for (dp, h) in [(o, 0.0), (0.5 * o, 0.5 * o), (0.0, o)] {
                    let case = format!("r {r}, plane {dp:e}, cylinder {h:e}");
                    let [plane, cylinder] = split(r, dp, h);
                    // The premises: past the tolerance one way at the edge, the other way
                    // within the reach.
                    assert!(cylinder.gap(plane.point(0.0)) < -L, "{case}");
                    assert!(cylinder.gap(plane.point(0.4 * r)) > L, "{case}");
                    assert_eq!(split_step(r, dp, h), None, "{case}");
                }
            }
        }
    }

    /// The #18639 plane and cylinder (`d = 5e-6`) with a third face, a plane leaving the
    /// edge `1.15` degrees counterclockwise of them whose foot lies `f` out from the edge
    /// point along its normal; the sectors are plane to cylinder (tangent), cylinder to
    /// third plane and third plane to plane.
    fn with_neighbour(f: f64) -> ([Section; 3], [Sector; 3]) {
        let [plane, cylinder] = issue(5e-6);
        let a = 1.15_f64.to_radians();
        let n = Vec2::new(fmath::cos(a), fmath::sin(a));
        let third = Section::Line {
            n,
            c: f,
            foot: f * n,
            dir: Vec2::new(-fmath::sin(a), fmath::cos(a)),
        };
        let sector = |a, b, tangent| Sector { a, b, tangent };
        (
            [plane, cylinder, third],
            [sector(0, 1, true), sector(1, 2, false), sector(2, 0, false)],
        )
    }

    /// A face not tangent to its neighbour that crosses it past the contact tolerance on
    /// both sides between the edge and the step reads one way round at the first step and
    /// the other at the step: the order would depend on the step, so none is read. The
    /// same face through the edge point does not cross, and the step is the tangent
    /// pair's alone.
    #[test]
    fn a_face_crossing_a_non_tangent_neighbour_keeps_the_first_step() {
        let s0 = 20.0 * L;
        let ([plane, cylinder, third], sectors) = with_neighbour(1.9e-5);
        let sigma = step(5e-6).unwrap();
        assert!(third.gap(plane.point(0.0)) < -L);
        assert!(third.gap(plane.point(sigma)) > L);
        assert!(cross(plane.point(s0), third.point(s0)) < 0.0);
        assert!(cross(plane.point(sigma), third.point(sigma)) > 0.0);
        assert_eq!(
            choose_step(&[plane, cylinder, third], &sectors, s0, 0.4, contact(1.4)),
            None
        );

        let (sections, sectors) = with_neighbour(0.0);
        assert_eq!(
            choose_step(&sections, &sectors, s0, 0.4, contact(1.4)),
            Some(sigma)
        );
    }

    /// The tangent pair's order at the chosen step is the side the gaps give: the plane
    /// lies outside the cylinder, so the cylinder's direction is counterclockwise of the
    /// plane's (a positive turn from the plane to the cylinder about `e1 x e2`).
    #[test]
    fn the_order_read_is_the_side_past_the_band() {
        let [plane, cylinder] = issue(5e-6);
        let sigma = step(5e-6).unwrap();
        assert!(cylinder.gap(plane.point(sigma)) > L);
        assert!(plane.gap(cylinder.point(sigma)) < -L);
        assert!(cross(plane.point(sigma), cylinder.point(sigma)) > 0.0);
    }

    /// Not the pin's (scx's own, for [`touch_reading`], which the pin's tests reach only
    /// through bodies): a plane `1e-8` inside the cylinder whose band reaches past `s_max`
    /// reads as touching, the plane outside (it does not curve), at the first step; a dip
    /// past the tolerance at the feet does not.
    #[test]
    fn a_wall_thinner_than_the_band_is_read_touching() {
        let s0 = 20.0 * L;
        let s_max = 1e-3;
        let sections = issue(1e-8);
        assert_eq!(
            choose_step(&sections, &tangent(), s0, s_max, contact(1.4)),
            None
        );
        let moved = touch_reading(&sections, &tangent(), s0, s_max, contact(1.4)).unwrap();
        assert!(moved[1].gap(moved[0].point(s0)) > 0.0);
        assert_eq!(
            touch_reading(&issue(2.0 * L), &tangent(), s0, s_max, contact(1.4)),
            None
        );
    }

    /// A band widened by a bound `err` on the sections moves the step to where the gaps
    /// pass the tolerance, twice the rounding allowance and `err`: the #18639 plane through
    /// the edge point reaches the cylinder's gap `v` at `sqrt((1 + v)^2 - 1)`. A bound as
    /// wide as the reach leaves no step.
    #[test]
    fn a_bound_on_the_sections_widens_the_band_by_itself() {
        for err in [0.0, 1e-7, 2e-6] {
            let v = L + 2.0 * gamma(32) * 1.4 + err;
            let want = sqrt((1.0 + v) * (1.0 + v) - 1.0);
            let c = Contact {
                err,
                ..contact(1.4)
            };
            let got = choose_step(&issue(0.0), &tangent(), 20.0 * L, 0.4, c).unwrap();
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "{err:e}: {got} against {want}"
            );
        }
        let c = Contact {
            err: 0.5,
            ..contact(1.4)
        };
        assert_eq!(choose_step(&issue(0.0), &tangent(), 20.0 * L, 0.4, c), None);
    }

    /// The wall of the quarter ellipse from `(2, 0)` to `(0.5, 1)` about `(2, 1)` (semi-axes
    /// 1.5 and 1, a rational quadratic, middle weight `1 / sqrt 2`) extruded along `z` from
    /// 0 to 1, as `ruled_net` builds an extruded profile's wall: rulings along `v`.
    fn elliptic_wall() -> NurbsSurface<3> {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut points = Vec::new();
        for [x, y] in [[2.0, 0.0], [0.5, 0.0], [0.5, 1.0]] {
            points.extend([[x, y, 0.0], [x, y, 1.0]]);
        }
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let weights = Net::new(3, 2, vec![1.0, 1.0, h, h, 1.0, 1.0]).unwrap();
        NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), Some(weights)).unwrap()
    }

    /// The elliptic wall's section at `(2, 0, 0.5)`, in the frame `e1 = x`, `e2 = y`,
    /// leaving towards `-x`.
    fn elliptic_cut() -> Cut {
        let frame = [
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        ];
        let p = Point3::new(2.0, 0.0, 0.5);
        section(
            &Surface::Nurbs(std::sync::Arc::new(elliptic_wall())),
            p,
            frame,
            Vec3::new(-1.0, 0.0, 0.0),
            Point2::new(0.0, 0.5),
        )
        .unwrap()
    }

    /// The section of an extruded ellipse is read by its osculating circle at the vertex:
    /// radius `a^2 / b = 2.25`, centre `2.25` above the edge point, leaving clockwise
    /// (towards `-x` from the bottom of the circle).
    #[test]
    fn an_extruded_ellipse_is_read_by_its_osculating_circle() {
        let cut = elliptic_cut();
        assert!(cut.curve.is_some());
        let Section::Circle {
            centre, r, sense, ..
        } = cut.section
        else {
            panic!("{:?}", cut.section);
        };
        assert!((r - 2.25).abs() <= 1e-12, "{r}");
        assert!(
            centre.x.abs() <= 1e-12 && (centre.y - 2.25).abs() <= 1e-12,
            "{centre:?}"
        );
        assert!(sense < 0.0);
    }

    /// The bound on an extruded ellipse's section is at least its gap from the osculating
    /// circle at every point sampled along the stretch (direct evaluation), far under the
    /// contact tolerance, and covers the stretch less itself.
    #[test]
    fn the_bound_on_an_extruded_ellipse_holds_its_points() {
        let cut = elliptic_cut();
        let curve = cut.curve.as_ref().unwrap();
        let stretch = 0.02;
        let (err, covered) = deviation(&cut.section, curve, stretch, 1e-9).unwrap();
        assert!(err < 1e-8, "{err:e}");
        assert!(
            covered > stretch - 1e-8 && covered <= stretch + 1e-9,
            "{covered}"
        );
        let mut most = 0.0_f64;
        for k in 0..=400 {
            let u = 0.02 * f64::from(k) / 400.0;
            let q = curve.at(u).unwrap();
            if q.length() > stretch {
                break;
            }
            most = most.max(cut.section.gap(q).abs());
        }
        assert!(most > 0.0 && most <= err, "{most:e} against {err:e}");
    }

    /// The elliptic wall's section at `(2, 0, 0.5)` leaving towards `-x`, of `surface`.
    fn cut_of(surface: &Surface) -> Option<Cut> {
        let frame = [
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        ];
        section(
            surface,
            Point3::new(2.0, 0.0, 0.5),
            frame,
            Vec3::new(-1.0, 0.0, 0.0),
            Point2::new(0.0, 0.5),
        )
    }

    /// The quarter ellipse of [`elliptic_wall`] as a procedural extrusion, its generator a
    /// NURBS curve and a conic (`(2, 1) + a cos t + b sin t`, `a = (0, -1)`, `b = (-1.5, 0)`,
    /// one quarter arc): read through its net like the NURBS wall, by the osculating circle
    /// of radius `a^2 / b = 2.25` above the edge point, the net's certified bound carried as
    /// the face's own distance and into the deviation bound.
    #[test]
    fn a_procedural_extrusion_is_read_through_its_net() {
        use scx_surface::{Extrusion, Generator, Procedural};
        let wall = elliptic_wall();
        let generator = wall.iso(ParamAxis::V, 0.0).unwrap();
        let unit = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let nurbs = Extrusion::from_generator(
            &Generator::Nurbs(std::sync::Arc::new(generator)),
            unit,
            z,
            unit,
        )
        .unwrap();
        let conic = Extrusion::from_generator(
            &Generator::Conic {
                origin: Point3::new(2.0, 1.0, 0.0),
                a: Vec3::new(0.0, -1.0, 0.0),
                b: Vec3::new(-1.5, 0.0, 0.0),
            },
            unit,
            z,
            unit,
        )
        .unwrap();
        for ext in [nurbs, conic] {
            let q = Procedural::new(ext).unwrap();
            let NetProof::Certified { bound } = q.proof() else {
                panic!("{:?}", q.proof());
            };
            let cut = cut_of(&Surface::Procedural(std::sync::Arc::new(q))).unwrap();
            let curve = cut.curve.as_ref().unwrap();
            assert_eq!(curve.off, bound);
            let Section::Circle { centre, r, .. } = cut.section else {
                panic!("{:?}", cut.section);
            };
            assert!((r - 2.25).abs() <= 1e-9, "{r}");
            assert!(
                centre.x.abs() <= 1e-9 && (centre.y - 2.25).abs() <= 1e-9,
                "{centre:?}"
            );
            let (err, _) = deviation(&cut.section, curve, 0.02, 1e-9).unwrap();
            assert!(err >= bound && err < 1e-8 + bound, "{err:e} {bound:e}");
        }
    }
}
