// Written for solidcorex. Apache-2.0.
//! A rib traced from one rail end to the other (row `BL7r`, research 80 `BL7r as built`).
//!
//! The pin cuts a round by its end face, where the closed forms and its general
//! intersector decline, by marching the two surfaces' intersection from the rib's start
//! point to its end point (its two-point surface intersection). This is that march in
//! scx's terms: a predictor along `n_A x n_B`, a Newton corrector onto both surfaces in the
//! plane across the step, and the step halved until the cubic Hermite span from the last
//! state to the new one, on the chord-length parameter with each end's unit tangent and
//! each surface's parameter rates along it ([`Rate`]), stays within [`FIT`] of the tolerance
//! of the cut, and its pcurves of it ([`Pair::span`]). The rib is the C1 cubic through the
//! states ([`cubic_rib`]); a tangent end is closed on by a chord ([`close`]): within the
//! tolerance of it the two surfaces stand closer than the tolerance, so the cut is not
//! resolved there and may not lead in (a hair's standoff moves it off the end), and the march's
//! branch must be shown to be the one meant ([`Pair::leads_to`]).
//! The pin's rib here is a cubic too (its two-point intersection fits one at its tolerance);
//! the spans are scx's, fitted to corrected states and their rates. It answers only
//! where the certified cut (closed form, then [`scx_ssi::general::intersect`]) does not,
//! and its rib is sampled, not proved: the caller records it as owed its certificate (the
//! march's enclosure of each span, the step that lands on this path).
//!
//! The march keeps no box of its own beyond the surfaces' bounded domains: a concave
//! round's cut can leave the end face's box (row `BL7q`), and the rail ends fix which
//! piece is meant. It refuses where the surfaces are tangent along the way (no direction),
//! where the corrector does not converge on a step as short as the tolerance, and where it
//! runs past [`LONG`] times the chord without reaching the far end (another piece).

use std::sync::Arc;

use scx_algo::bernstein::{RootLimits, bernstein_roots};

use scx_curve::{Curve, Curve2, INNER_POLE_ZONE};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::eft::two_sum;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::math::{Affine, EFF_ZERO, EFF_ZERO_SQRT};
use scx_num::tol::{rounding_of_copies, within_contact_tol};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::bezier::{Patch as Piece, patch_at};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::patch::Patch;
use scx_surface::{Surface, UvMap};

use crate::plan::Fin;

/// The largest turn of a closing chord's pieces ([`close`]), in radians: 0.9 degree, so the
/// corner of a close's straight piece stays within Full's one degree (PF2117).
const TURN: f64 = 0.015_707_963_267_948_967;

/// The most a chord closing on a tangent end may leave the march's tangent ([`close`]), in
/// radians: the step's old bound, kept there, where the surfaces' normals close up, and the
/// most a cubic span's tangent turns over it (a step's bound before the polyline's corners
/// asked for [`TURN`], PF2117).
const CLOSE_TURN: f64 = 0.1;

/// The most steps the cut is followed past a close ([`Pair::runs_into`]): each about halves the
/// way left, so 64 take any length to the last bit.
const FOLLOWED: u32 = 64;

/// How many chords long the march may run before it is taken to be on another piece.
const LONG: f64 = 8.0;

/// The most steps one march takes.
const STEPS: u64 = 20_000;

/// How many equal parts a step or a span is read at: a closing chord onto a tangent end, a
/// span of a rib solved from one ([`from_tangent_end`]), and the quartic of a marched step
/// ([`Pair::chord`]).
const PARTS: u32 = 32;

/// The room a reading at [`PARTS`] parts is given, since the largest distance is between the
/// places read. Of the vectors of polynomials up to degree 5 that vanish at both ends, the
/// worst found in a search reads 2.1 % low (0.9 % up to degree 4). It is no bound: a surface's
/// own knot inside the span, or a difference of higher order, is not covered.
const ROOM: f64 = 1.0 + 1.0 / 32.0;

/// The share of the tolerance a cubic span may stand off the cut, or its pcurves off it
/// ([`Pair::span`]): [`TANGENT_SAG`]'s share taken again. A span is long, so what it misses
/// runs along the whole rib (as a chord's sag does toward a tangent end) and the area and
/// volume of the faces it bounds move by it times the rib's length.
const FIT: f64 = TANGENT_SAG * TANGENT_SAG;

/// The share of the tolerance under which a correction's step has settled ([`Pair::correct`]).
const STILL: f64 = 1e-4;

/// The share of the tolerance a chord toward a tangent end may sag. The face the rib
/// bounds thins to nothing at that end, so the area it loses is the sag along the whole
/// rib, not a band at the tolerance; at the full tolerance a closed shoulder's volume
/// (`12060-round-closed-shoulder-at-tangent-seam`, truth to 1e-5 mm^3) missed by 3.3e-5.
const TANGENT_SAG: f64 = 0.1;

/// Why a march gave no rib.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Miss {
    /// The work budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the work.
    Stopped,
    /// No rib between the ends: the caller keeps its own refusal.
    Declined,
}

impl From<Exhausted> for Miss {
    fn from(x: Exhausted) -> Self {
        Self::Exhausted(x)
    }
}

impl From<Stopped> for Miss {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

/// A marched rib: a C1 cubic through points on both surfaces, its pcurves on the same
/// parameter (chord length), and the largest gap the march sampled.
#[derive(Debug, Clone)]
pub(crate) struct Marched {
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
    pub(crate) on: [Curve2; 2],
    /// The largest sampled distance of the curve from either pcurve on its surface at the same
    /// parameter, and so from both surfaces, and of the curve from the cut, in mm. A chord
    /// closing on a tangent end is read against the surfaces alone: beside that end points on
    /// both to the tolerance are far from where they cross (what
    /// [`RibTangentEnd`](scx_num::cert::Owed::RibTangentEnd) owes there).
    pub(crate) gap: f64,
    /// Whether one end is a tangent end, closed by a chord (row `BL7s`).
    pub(crate) tangent_end: bool,
    /// [`Owed::ScxRetry`](scx_num::cert::Owed::ScxRetry) where the march closed on its
    /// tangent end after a step failed (RD53), for the caller's record.
    pub(crate) owed: Option<scx_num::cert::Owed>,
    /// The end surface's standoff `lambda0` from the tangent end the rib was solved with
    /// ([`Standoff`]), `None` for the rib of the surfaces as they are. [`Self::gap`] then
    /// holds it: the pcurve on the end surface is up to `|lambda0|` from the curve.
    pub(crate) standoff: Option<f64>,
    /// Where the rib turns a corner, a knot of full multiplicity: a [`Touch`]'s rib's `M`
    /// ([`between_touching`]), which the caller makes two edges. `None` elsewhere.
    pub(crate) corner: Option<f64>,
}

/// The standoff of the end surface at a tangent end whose seam the model holds as a touch
/// (the pin's `tangent_end_rib::Standoff`, #20421).
///
/// Where the end face stands off the support's face by up to what the model allows between
/// their seam and the end face (a side a hair inside or outside a cylinder's tangent plane,
/// joined along one line at the touch), the tangent end `P` is on the round and `lambda0`
/// off the end surface along its unit normal `n` at `P`'s foot. The round then meets the end
/// surface on a curve that misses `P`: no curve from `P` lies on both near `P`. The rib of
/// such an end is the round's against the end surface moved to the touch, the move taken
/// off toward the far rail: at the rib's parameter `t` the point `X` of the round's section
/// with `X + lambda(t) n` on the end surface, `lambda(t) = lambda0 (1 - t^power)`. It passes
/// through `P`, where it is a true tangent end, and ends on both surfaces at the far rail;
/// every point of it is within `|lambda0|` of the end surface.
#[derive(Debug, Clone, Copy)]
struct Standoff {
    /// The end surface's unit normal at the tangent end's foot.
    n: Vec3,
    /// The end surface's foot less the tangent end, along `n`.
    lambda0: f64,
    /// The contact order, twice it where the section runs as `t^2` (an odd order): `q` at
    /// least the order keeps the along offset's law `alpha ~ s^(k/2)` at `P`.
    power: i32,
}

impl Standoff {
    /// `lambda(t) n`, the move of the end surface at the rib's parameter `t`.
    fn shift(&self, t: f64) -> Vec3 {
        self.n * (self.lambda0 * (1.0 - fmath::powi(t, self.power)))
    }

    /// The standoff of the end surface (the pair's second) at the tangent end `p`, its foot
    /// `foot` there (the pin's `standoff_at`): where it is past what two copies of one point
    /// differ by in rounding and within `allow`, what the model allows between the seam and
    /// the end face; `None` otherwise, or where the end surface has no normal there or the
    /// order has no power.
    fn at(pair: &Pair<'_>, order: u32, p: Point3, foot: Point2, allow: f64) -> Option<Self> {
        if allow.is_nan() || allow <= 0.0 {
            return None;
        }
        let e = pair.eval(1, foot)?;
        let normal = e.su.cross(e.sv);
        let length = normal.length();
        if length.is_nan() || length <= 0.0 {
            return None;
        }
        let n = normal * (1.0 / length);
        let lambda0 = (e.p - p).dot(n);
        let size = e.p.max_dimension().max(p.max_dimension());
        let odd = order % 2 == 1;
        let power = i32::try_from(order)
            .ok()?
            .checked_mul(if odd { 2 } else { 1 })?;
        let allow = Length::from_mm(allow);
        let held = !within_contact_tol(lambda0.abs(), Length::ZERO, size)
            && within_contact_tol(lambda0.abs(), allow, size);
        held.then_some(Self { n, lambda0, power })
    }
}

/// The sine of the angle two surfaces cross at up to which an end of their cut is a tangent end
/// ([`State::tangent`]).
const TOUCH: f64 = 1e-3;

/// A point of both surfaces: its parameters on each, its place, and the surfaces there.
#[derive(Debug, Clone, Copy)]
struct State {
    uv: [Point2; 2],
    p: Point3,
    at: [Eval; 2],
}

impl State {
    /// The cross product of the two unit normals; `None` where a surface has none.
    fn turn(&self) -> Option<Vec3> {
        let [a, b] = self.at;
        let (na, nb) = (a.su.cross(a.sv), b.su.cross(b.sv));
        let (la, lb) = (na.length(), nb.length());
        (la > 0.0 && lb > 0.0).then(|| na.cross(nb) * (1.0 / (la * lb)))
    }

    /// The unit tangent here, along `along`'s side; `None` where the surfaces touch.
    fn tangent(&self, along: Vec3) -> Option<Vec3> {
        self.direction(along, TOUCH)
    }

    /// The angle classifies the two ends of the run. In the interior
    /// the corrected step supplies the point and the previous tangent its
    /// side. Require the normals to resolve a direction there.
    fn direction(&self, along: Vec3, least: f64) -> Option<Vec3> {
        let d = self.turn()?;
        let len = d.length();
        if !(len > least && len.is_finite()) {
            return None;
        }
        let d = d * (1.0 / len);
        Some(if d.dot(along) < 0.0 { d * -1.0 } else { d })
    }

    /// The rates here, along `c` and along `v`, of the first surface's height along `n` less the
    /// second's.
    fn rise(&self, [c, v, n]: [Vec3; 3]) -> Option<[f64; 2]> {
        let one = |e: Eval| {
            let k = unit(e.su.cross(e.sv))?;
            let up = k.dot(n);
            (up.abs() > 0.5).then(|| [-k.dot(c) / up, -k.dot(v) / up])
        };
        let [a, b] = self.at;
        let ([ac, av], [bc, bv]) = (one(a)?, one(b)?);
        Some([ac - bc, av - bv])
    }

    /// The axes `[c, v, n]` the cut from here to `to` is read in ([`Branch`]): `n` the first
    /// surface's normal here, `v` along the smaller of the two ends' [`Self::rise`]s, `c` across
    /// both, on `to`'s side.
    fn cut_axes(&self, to: &Self) -> Option<[Vec3; 3]> {
        let chord = to.p - self.p;
        let [a, _] = self.at;
        let n = unit(a.su.cross(a.sv))?;
        let x = unit(chord - n * chord.dot(n))?;
        let y = n.cross(x);
        let rise = |st: &Self| {
            let [p, q] = st.rise([x, y, n])?;
            Some(x * p + y * q)
        };
        let (here, there) = (rise(self)?, rise(to)?);
        let v = unit(if here.length() <= there.length() {
            here
        } else {
            there
        })?;
        let c = v.cross(n);
        Some([if c.dot(chord) < 0.0 { c * -1.0 } else { c }, v, n])
    }
}

/// One surface's point and first partials.
#[derive(Debug, Clone, Copy)]
struct Eval {
    p: Point3,
    su: Vec3,
    sv: Vec3,
}

impl Eval {
    /// The parameters' rates along `t` here (least squares).
    fn rates(&self, t: Vec3) -> Option<Point2> {
        let (g11, g12, g22) = (
            self.su.dot(self.su),
            self.su.dot(self.sv),
            self.sv.dot(self.sv),
        );
        let det = g11 * g22 - g12 * g12;
        if det.is_nan() || det.abs() <= 0.0 {
            return None;
        }
        let (r1, r2) = (self.su.dot(t), self.sv.dot(t));
        Some(Point2::new(
            (g22 * r1 - g12 * r2) / det,
            (g11 * r2 - g12 * r1) / det,
        ))
    }
}

/// Whether the surface is one piece everywhere: a plane, a quadric or a torus, or a net of a
/// single span each way that does not repeat.
fn one_piece(s: &Surface) -> bool {
    let net = match s {
        Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_) => return true,
        Surface::Nurbs(n) => n,
        Surface::Procedural(p) => p.net(),
        // a kind not known here is not shown to be one piece
        _ => return false,
    };
    [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .all(|axis| net.period(axis).is_none() && net.knot_vector(axis).span_count() == 1)
}

/// The point and first partials of `s` at `uv`.
fn eval(s: &Surface, uv: Point2) -> Option<Eval> {
    let j = s.jet::<1>(uv, [Approach::Above; 2]);
    let e = Eval {
        p: j.point().to_point(),
        su: j.get(1, 0)?,
        sv: j.get(0, 1)?,
    };
    (e.p.is_finite() && e.su.is_finite() && e.sv.is_finite()).then_some(e)
}

/// A place near `q` that a surface's frame there still has an exact move to ([`moved_to`]).
fn place_by(q: Point3) -> Point3 {
    let size = q.max_dimension();
    // Whole steps of about a millionth of the largest coordinate; a coordinate a thousand
    // times finer than that one stays, so a frame at a small one still moves exactly.
    let step = fmath::powi(2.0, fmath::log2(size).floor() as i32 - 20);
    let to = |x: f64| {
        if x.abs() < size / 1024.0 {
            0.0
        } else {
            (x / step).round() * step
        }
    };
    Point3::new(to(q.x), to(q.y), to(q.z))
}

/// The analytic surface `s` less `place`, `None` where that is not exact, and for any other.
fn moved_to(s: &Surface, place: Point3) -> Option<Surface> {
    let o = match s {
        Surface::Plane(p) => p.frame().origin(),
        Surface::Cylinder(c) => c.frame().origin(),
        Surface::Cone(c) => c.frame().origin(),
        Surface::Sphere(b) => b.frame().origin(),
        Surface::Torus(t) => t.frame().origin(),
        _ => return None,
    };
    let exact = |a: f64, b: f64| two_sum(a, -b).1 == 0.0;
    if !(exact(o.x, place.x) && exact(o.y, place.y) && exact(o.z, place.z)) {
        return None;
    }
    let by = Affine::translation(Point3::ORIGIN - place);
    let (near, map) = s.transformed(&by).ok()?;
    (map == UvMap::IDENTITY).then_some(near)
}

/// The pair being marched.
struct Pair<'a> {
    s: [&'a Surface; 2],
    /// Bounded domains the march stays inside, with `slack` in parameter.
    dom: [Option<Extent2d>; 2],
    tol: f64,
    /// The fin the round runs on over past the tangent end ([`between_past_fin`]).
    fin: Option<Fin>,
    /// Where the caller's construction has the two surfaces touch ([`between_rounds_touching`]).
    touch: Option<Point3>,
}

impl Pair<'_> {
    fn eval(&self, k: usize, uv: Point2) -> Option<Eval> {
        eval(self.s.get(k)?, uv)
    }

    /// Whether surface `k`'s domain ends along `axis`: not where the net repeats and the domain
    /// holds its whole turn, for the net's cut is no side of it (row `PF5973`).
    fn ends_along(&self, k: usize, axis: ParamAxis) -> bool {
        let (Some(Surface::Nurbs(n)), Some(Some(d))) = (self.s.get(k), self.dom.get(k)) else {
            return true;
        };
        let (lo, hi) = n.knot_vector(axis).ends();
        let over = match axis {
            ParamAxis::U => d.x_interval(),
            ParamAxis::V => d.y_interval(),
        };
        n.period(axis).is_none() || over.min() > lo || over.max() < hi
    }

    fn inside(&self, k: usize, uv: Point2) -> bool {
        let Some(Some(d)) = self.dom.get(k) else {
            return true;
        };
        let within = |axis, x: f64, lo: f64, hi: f64| {
            let slack = 1e-6 * (hi - lo);
            (x >= lo - slack && x <= hi + slack) || !self.ends_along(k, axis)
        };
        within(ParamAxis::U, uv.x, d.x_min(), d.x_max())
            && within(ParamAxis::V, uv.y, d.y_min(), d.y_max())
    }

    /// Whether the move `by` from `st` leaves surface `k`'s bounded domain through a side `st`
    /// is on, by more than the slack of [`Pair::inside`].
    fn leaves_by_side(&self, k: usize, st: &State, by: Vec3) -> bool {
        let (Some(Some(d)), Some(uv), Some(r)) = (
            self.dom.get(k),
            st.uv.get(k),
            st.at.get(k).and_then(|e| e.rates(by)),
        ) else {
            return false;
        };
        let out = |axis, x: f64, dx: f64, lo: f64, hi: f64| {
            let slack = 1e-6 * (hi - lo);
            ((x >= hi - slack && dx > slack) || (x <= lo + slack && dx < -slack))
                && self.ends_along(k, axis)
        };
        out(ParamAxis::U, uv.x, r.x, d.x_min(), d.x_max())
            || out(ParamAxis::V, uv.y, r.y, d.y_min(), d.y_max())
    }

    /// Whether the step of `h` from `cur` along `t`, refused in the domains, holds without them and
    /// comes out past a side of one: the surfaces go on meeting there and the domain ends. A side
    /// across a net's period is none: the net goes on past it.
    fn steps_out(&self, cur: &State, t: Vec3, h: f64) -> bool {
        let free = Pair {
            s: self.s,
            dom: [None; 2],
            tol: self.tol,
            fin: self.fin,
            touch: self.touch,
        };
        let Some((st, ..)) =
            Rate::along(cur, t).and_then(|lead| free.stepped(cur, &lead, t, h, |st| st.tangent(t)))
        else {
            return false;
        };
        (self.s.iter().zip(self.dom).zip(st.uv)).any(|((s, d), uv)| {
            let (Surface::Nurbs(n), Some(d)) = (s, d) else {
                return false;
            };
            let out = |axis, x: f64, lo: f64, hi: f64| {
                let slack = 1e-6 * (hi - lo);
                n.period(axis).is_none() && (x < lo - slack || x > hi + slack)
            };
            out(ParamAxis::U, uv.x, d.x_min(), d.x_max())
                || out(ParamAxis::V, uv.y, d.y_min(), d.y_max())
        })
    }

    /// Whether `p`, at `uv` on surface `k` outside its bounded domain, lies within the
    /// tolerance of the surface at `uv` held to the domain: just past its side.
    fn by_side(&self, k: usize, uv: Point2, p: Point3) -> bool {
        let Some(Some(d)) = self.dom.get(k) else {
            return true;
        };
        let held = |axis, x: f64, lo: f64, hi: f64| {
            if self.ends_along(k, axis) {
                x.clamp(lo, hi)
            } else {
                x
            }
        };
        let held = Point2::new(
            held(ParamAxis::U, uv.x, d.x_min(), d.x_max()),
            held(ParamAxis::V, uv.y, d.y_min(), d.y_max()),
        );
        self.eval(k, held)
            .is_some_and(|e| (e.p - p).length() <= self.tol)
    }

    /// The pair with each bounded domain widened to hold the parameters of `ends`, the rib's
    /// corrected ends: the pin's `surface_plane_curve` keeps its trace to the domain widened
    /// to the accepted end parameters (#23575), which a projection onto the end face may
    /// place within the tolerance past an open side.
    fn widened(&self, ends: [&State; 2]) -> Self {
        let mut dom = self.dom;
        for (k, d) in dom.iter_mut().enumerate() {
            if let Some(e) = d {
                let at = ends.iter().filter_map(|st| st.uv.get(k).copied());
                if let Some(w) = Extent2d::hull([e.min(), e.max()].into_iter().chain(at)) {
                    *e = w;
                }
            }
        }
        Self {
            s: self.s,
            dom,
            tol: self.tol,
            fin: self.fin,
            touch: self.touch,
        }
    }

    fn state(&self, uv: [Point2; 2]) -> Option<State> {
        let [a, b] = [self.eval(0, uv[0])?, self.eval(1, uv[1])?];
        Some(State {
            uv,
            p: a.p.midpoint(b.p),
            at: [a, b],
        })
    }

    /// The point of both surfaces nearest `guess` in the plane through `q` across `t`, by
    /// Newton's method on `A(uv_a) = B(uv_b)`, `(A - q) . t = 0`. `t` is a unit vector: the
    /// plane's row is weighed against the partials' in [`solve4`]'s singular test.
    fn correct(&self, guess: [Point2; 2], q: Point3, t: Vec3) -> Option<State> {
        self.correct_within(guess, q, t, true)
    }

    /// The surfaces beside a place near `q`, and where that place is: the frame
    /// [`Pair::correct`] works in far from the origin. Where the two normals close up the Newton
    /// step magnifies the rounding of the two points it subtracts, and past the length it stops
    /// at the steps never settle. `None` where that rounding is below it, so nothing changes near
    /// the origin, and where an analytic surface has no exact move: a frame's origin whose
    /// difference from the place is not a float.
    ///
    /// Exact for an analytic surface, moved, and for `q` itself; any other point less the place can
    /// round. A net has no move (`None` in its place): its points are read less the place
    /// ([`NurbsSurface::point_less`]), of the control points about each alone, so a large net costs no
    /// more. Those are rounded by the place's size, but the same each time: the steps settle on a net
    /// that far off. (Two chamfers of a block on nets 5e6 mm out: whether their mitre's end settled was
    /// up to its last bits, row `PF9581`.)
    fn beside(&self, q: Point3) -> Option<([Option<Surface>; 2], Point3)> {
        let rounded = rounding_of_copies(q.max_dimension()).mm();
        if rounded < STILL * self.tol {
            return None;
        }
        let place = place_by(q);
        let near = |s: &Surface| match s {
            Surface::Nurbs(_) => Some(None),
            _ => moved_to(s, place).map(Some),
        };
        Some(([near(self.s[0])?, near(self.s[1])?], place))
    }

    /// Both surfaces moved to the place by `q` ([`Pair::beside`]), however little the rounding is
    /// there; `None` where one is a net.
    fn moved_beside(&self, q: Point3) -> Option<([Surface; 2], Point3)> {
        let place = place_by(q);
        Some((
            [moved_to(self.s[0], place)?, moved_to(self.s[1], place)?],
            place,
        ))
    }

    /// Surface `k` at `uv`, its point less the place where `near` has one ([`Pair::beside`]).
    fn read_beside(
        &self,
        k: usize,
        uv: Point2,
        near: Option<&([Option<Surface>; 2], Point3)>,
    ) -> Option<Eval> {
        let Some((moved, place)) = near else {
            return self.eval(k, uv);
        };
        match (moved.get(k)?, self.s.get(k)?) {
            (Some(s), _) => eval(s, uv),
            (None, s @ Surface::Nurbs(n)) => {
                // perf: the net's piece read twice, only this far out
                let at = n.point_less([uv.x, uv.y], [Approach::Above; 2], place.to_array());
                let p = Point3::from_array(at);
                p.is_finite().then_some(Eval { p, ..eval(s, uv)? })
            }
            _ => None,
        }
    }

    /// [`Pair::correct`], held inside the domains where `bounded`; else a point outside one
    /// is taken only within the tolerance of its side ([`Pair::by_side`]): a rib's end just
    /// past an open side (the pin's `surface_plane_curve`, #23575, takes an end within its
    /// tolerance of an open side), not one on the surface's continuation well past it. Far from
    /// the origin the steps are taken beside the place ([`Pair::beside`]); the point they come
    /// to is read, and judged, on the surfaces as they stand.
    fn correct_within(
        &self,
        guess: [Point2; 2],
        q: Point3,
        t: Vec3,
        bounded: bool,
    ) -> Option<State> {
        let near = self.beside(q);
        let q = near
            .as_ref()
            .map_or(q, |(_, place)| Point3::ORIGIN + (q - *place));
        let mut x = [guess[0].x, guess[0].y, guess[1].x, guess[1].y];
        for _ in 0..24 {
            let uv = [Point2::new(x[0], x[1]), Point2::new(x[2], x[3])];
            let (a, b) = (
                self.read_beside(0, uv[0], near.as_ref())?,
                self.read_beside(1, uv[1], near.as_ref())?,
            );
            let d = a.p - b.p;
            let rhs = [-d.x, -d.y, -d.z, -(a.p - q).dot(t)];
            let m = [
                [a.su.x, a.sv.x, -b.su.x, -b.sv.x],
                [a.su.y, a.sv.y, -b.su.y, -b.sv.y],
                [a.su.z, a.sv.z, -b.su.z, -b.sv.z],
                [a.su.dot(t), a.sv.dot(t), 0.0, 0.0],
            ];
            let dx = solve4(m, rhs)?;
            for (xi, di) in x.iter_mut().zip(dx) {
                *xi += di;
            }
            let moved = (a.su * dx[0] + a.sv * dx[1]).length();
            if moved <= STILL * self.tol && d.length() <= 1e-3 * self.tol {
                let uv = [Point2::new(x[0], x[1]), Point2::new(x[2], x[3])];
                let st = self.state(uv)?;
                let [a, b] = st.at;
                let ok = (a.p - b.p).length() <= 1e-2 * self.tol
                    && (0..2).all(|k| {
                        let at = uv.get(k).copied().unwrap_or(uv[0]);
                        self.inside(k, at) || (!bounded && self.by_side(k, at, st.p))
                    });
                return ok.then_some(st);
            }
        }
        None
    }

    /// How sharply the cut bends at `st`, in turns of its tangent per mm: its curvature, from each
    /// surface's own along it (`K . n_a` and `K . n_b`, `K` across the cut). `None` where the
    /// surfaces touch or one has no second derivatives.
    fn bend(&self, st: &State, along: Vec3) -> Option<f64> {
        let t = st.tangent(along)?;
        let own = |k: usize| -> Option<(Vec3, f64)> {
            let (e, uv) = (st.at.get(k)?, *st.uv.get(k)?);
            let (n, d) = (unit(e.su.cross(e.sv))?, e.rates(t)?);
            let j = self.s.get(k)?.jet::<2>(uv, [Approach::Above; 2]);
            let second = j.get(2, 0)? * (d.x * d.x)
                + j.get(1, 1)? * (2.0 * d.x * d.y)
                + j.get(0, 2)? * (d.y * d.y);
            Some((n, second.dot(n)))
        };
        let ((na, ka), (nb, kb)) = (own(0)?, own(1)?);
        let square = ka * ka + kb * kb - 2.0 * ka * kb * na.dot(nb);
        Some(square.max(0.0).sqrt() / na.cross(nb).length())
    }

    /// One step of a march: about `h` on from `cur` along its unit tangent `t` (its rate
    /// `lead`), to the next state, its tangent as `tangent` reads it, its rate and the span's
    /// gap. `None` where it does not hold: no such state, a turn over [`CLOSE_TURN`], a step far
    /// from `h`, or a span off the cut by more than [`FIT`] of the tolerance.
    fn stepped(
        &self,
        cur: &State,
        lead: &Rate,
        t: Vec3,
        h: f64,
        tangent: impl Fn(&State) -> Option<Vec3>,
    ) -> Option<(State, Vec3, Rate, f64)> {
        let ra = cur.at[0].rates(t)?;
        let rb = cur.at[1].rates(t)?;
        let guess = [
            Point2::new(cur.uv[0].x + ra.x * h, cur.uv[0].y + ra.y * h),
            Point2::new(cur.uv[1].x + rb.x * h, cur.uv[1].y + rb.y * h),
        ];
        let st = self.correct(guess, cur.p + t * h, t)?;
        let tn = tangent(&st)?;
        let step = (st.p - cur.p).length();
        if !(t.dot(tn) > fmath::cos(CLOSE_TURN) && step <= 2.0 * h && step > 0.25 * h) {
            return None;
        }
        let to = Rate::along(&st, tn)?;
        let gap = self.span(cur, lead, &st, &to)?;
        (gap <= FIT * self.tol).then_some((st, tn, to, gap))
    }

    /// The parameters on surface `k` of `q`, and the surface there, found by Gauss-Newton from
    /// `guess`; `None` unless the point there is within the tolerance of `q` and inside the
    /// domain.
    fn foot(&self, k: usize, guess: Point2, q: Point3) -> Option<(Point2, Eval)> {
        let (uv, e) = self.nearest(k, guess, q)?;
        ((e.p - q).length() <= self.tol).then_some((uv, e))
    }

    /// The point of surface `k` nearest `q` within its box, by Newton's steps from `guess`,
    /// however far from `q` it is.
    fn nearest(&self, k: usize, guess: Point2, q: Point3) -> Option<(Point2, Eval)> {
        let mut uv = guess;
        for _ in 0..24 {
            let e = self.eval(k, uv)?;
            let r = q - e.p;
            let (g11, g12, g22) = (e.su.dot(e.su), e.su.dot(e.sv), e.sv.dot(e.sv));
            let det = g11 * g22 - g12 * g12;
            if det.is_nan() || det.abs() <= 0.0 {
                return None;
            }
            let (r1, r2) = (e.su.dot(r), e.sv.dot(r));
            let du = (g22 * r1 - g12 * r2) / det;
            let dv = (g11 * r2 - g12 * r1) / det;
            uv = Point2::new(uv.x + du, uv.y + dv);
            if (e.su * du + e.sv * dv).length() <= 1e-4 * self.tol {
                break;
            }
        }
        let e = self.eval(k, uv)?;
        self.inside(k, uv).then_some((uv, e))
    }

    /// How far the cubic span from `s0` to `s1`, with the leads `l0` and `l1` there on its
    /// chord-length parameter, stands from the cut, and each of its pcurves on its surface from
    /// it at the same parameter: the largest of the readings at [`SPAN_READ`]
    /// ([`span_largest`]), the cut's point there corrected in the plane across the span's
    /// tangent. `None` where a reading has no value or its correction does not converge.
    ///
    /// Those three read one smooth piece. Where a pcurve crosses its net's knots, the surface may
    /// bow between two of them and lie still at all three (row `PF8995`), so a span they hold is
    /// read again on each piece between the knots ([`Pair::knots_on`], [`piece_largest`]).
    fn span(&self, s0: &State, l0: &Rate, s1: &State, l1: &Rate) -> Option<f64> {
        let w = (s1.p - s0.p).length();
        if w.is_nan() || w <= 0.0 {
            return None;
        }
        let v3 = |p: Point3| [p.x, p.y, p.z];
        let d3 = |v: Vec3| [v.x, v.y, v.z];
        let v2 = |p: Point2| [p.x, p.y];
        // the cut's and each lift's distance from the span at the share `s` of it
        let read = |s: f64| -> Option<[Vec3; 3]> {
            let (x, dx) = hermite(v3(s0.p), d3(l0.t), v3(s1.p), d3(l1.t), w, s);
            let x = Point3::new(x[0], x[1], x[2]);
            let along = Vec3::new(dx[0], dx[1], dx[2]).normalized()?.as_vec();
            let mut uv = [Point2::new(0.0, 0.0); 2];
            let mut lift = [Vec3::new(0.0, 0.0, 0.0); 2];
            for (k, (slot, off)) in uv.iter_mut().zip(&mut lift).enumerate() {
                let (a, b) = (s0.uv.get(k)?, s1.uv.get(k)?);
                let (ra, rb) = (l0.uv.get(k)?, l1.uv.get(k)?);
                let (q, _) = hermite(v2(*a), v2(*ra), v2(*b), v2(*rb), w, s);
                *slot = Point2::new(q[0], q[1]);
                *off = self.eval(k, *slot)?.p - x;
            }
            Some([self.correct(uv, x, along)?.p - x, lift[0], lift[1]])
        };
        let mut at = [[Vec3::new(0.0, 0.0, 0.0); 3]; 3];
        for (slot, y) in at.iter_mut().zip(SPAN_READ) {
            *slot = read(0.5 * (1.0 + y))?;
        }
        let [[pc, pa, pb], [qc, qa, qb], [rc, ra, rb]] = at;
        let mut most = span_largest([pc, qc, rc])
            .max(span_largest([pa, qa, ra]))
            .max(span_largest([pb, qb, rb]));
        if most > FIT * self.tol {
            return Some(most);
        }
        let Crossed { knots, unread } = self.knots_on([s0, s1], [l0, l1], w)?;
        if knots.is_empty() {
            return Some(most + unread);
        }
        // the span is on its states at both ends
        let still = [Vec3::new(0.0, 0.0, 0.0); 3];
        let (mut from, mut here) = (0.0, still);
        for to in knots.into_iter().chain([1.0]) {
            let there = if to < 1.0 { read(to)? } else { still };
            let [p, q, r] = PIECE_READ.map(|y| from + (to - from) * 0.5 * (1.0 + y));
            let [[sc, sa, sb], [ec, ea, eb]] = [here, there];
            let [[pc, pa, pb], [qc, qa, qb], [rc, ra, rb]] = [read(p)?, read(q)?, read(r)?];
            most = most
                .max(piece_largest([sc, pc, qc, rc, ec]))
                .max(piece_largest([sa, pa, qa, ra, ea]))
                .max(piece_largest([sb, pb, qb, rb, eb]));
            // perf: a span off the cut on one piece is not read on the rest
            if most + unread > FIT * self.tol {
                break;
            }
            (from, here) = (to, there);
        }
        Some(most + unread)
    }

    /// Where along the cubic span from `st[0]` to `st[1]`, `w` long with the leads `l` at its
    /// ends, its pcurves cross a knot of their nets, and what readings between those miss
    /// ([`Crossed`]). `None` where a net's lines cannot be told there or are more than
    /// [`MOST_LINES`], or a piece too narrow to read cannot be bounded.
    fn knots_on(&self, st: [&State; 2], l: [&Rate; 2], w: f64) -> Option<Crossed> {
        let (mut knots, mut unread) = (Vec::new(), 0.0);
        for (k, s) in self.s.iter().enumerate() {
            let Some(net) = s.net() else { continue };
            let (a, b) = (st[0].uv.get(k)?, st[1].uv.get(k)?);
            let (ra, rb) = (l[0].uv.get(k)?, l[1].uv.get(k)?);
            let on = [[a.x, ra.x, b.x, rb.x], [a.y, ra.y, b.y, rb.y]]
                .map(|[a, ra, b, rb]| [a, a + w * ra / 3.0, b - w * rb / 3.0, b]);
            let over = on.map(|poles| {
                let lo = poles.into_iter().fold(f64::INFINITY, f64::min);
                (lo, poles.into_iter().fold(f64::NEG_INFINITY, f64::max))
            });
            for (axis, poles, along, across) in [
                (ParamAxis::U, on[0], over[0], over[1]),
                (ParamAxis::V, on[1], over[1], over[0]),
            ] {
                let lines = lines_within(net, axis, along)?;
                for line in lines.crossed {
                    let off = poles.map(|p| p - line);
                    knots.extend(bernstein_roots(&off, 0.0, 1.0, RootLimits::DEFAULT).places);
                }
                for from in lines.narrow {
                    unread += 2.0 * moved_over(net, axis, from, across)?;
                }
            }
        }
        knots.retain(|x| *x > 0.0 && *x < 1.0);
        knots.sort_by(f64::total_cmp);
        knots.dedup();
        Some(Crossed { knots, unread })
    }

    /// The cut's point in the plane through `q` across the unit `dir`, the second surface moved by
    /// `shift`, by steps to where that plane meets both surfaces' tangent planes, to a hundredth
    /// of the tolerance. [`Pair::correct`] weighs the partials against each other as they come and
    /// settles to a ten thousandth, which a net whose parameters run at unlike speeds, or one far
    /// from the origin, does not reach at a small angle.
    fn crossing(
        &self,
        guess: [Point2; 2],
        q: Point3,
        dir: Vec3,
        shift: Vec3,
    ) -> Option<([Point2; 2], Point3, Vec3)> {
        let mut uv = guess;
        let mut before: Option<Point3> = None;
        for _ in 0..24 {
            let (a, mut b) = (self.eval(0, uv[0])?, self.eval(1, uv[1])?);
            b.p += shift;
            let (na, nb) = (unit(a.su.cross(a.sv))?, unit(b.su.cross(b.sv))?);
            let along = na.cross(nb);
            // from `q`, in its plane
            let x = q
                + (nb.cross(dir) * (a.p - q).dot(na) + dir.cross(na) * (b.p - q).dot(nb))
                    * (1.0 / along.dot(dir));
            if !x.is_finite() {
                return None;
            }
            // the steps settle, not the surfaces' distances: at a small angle these are small far off
            let settled = |p: Point3| (p - x).length() <= 1e-2 * self.tol;
            if before.replace(x).is_some_and(settled) && settled(a.p) && settled(b.p) {
                return (0..2)
                    .all(|k| uv.get(k).is_some_and(|at| self.inside(k, *at)))
                    .then_some((uv, x, along));
            }
            for (at, e) in uv.iter_mut().zip([a, b]) {
                let r = e.rates(x - e.p)?;
                *at = Point2::new(at.x + r.x, at.y + r.y);
            }
        }
        None
    }

    /// Whether the cut the march follows at `cur`, along its unit tangent `t`, is the one that
    /// ends at the tangent end `end` (row `PF9032`): where the surfaces cross at a small angle a
    /// chord to an end on another branch can lie within the tolerance of both all along.
    ///
    /// It is asked by places of the cut and an estimate past the last of them
    /// ([`Pair::runs_into`]), not proved.
    ///
    /// The surfaces may stand apart at the end by up to the tolerance (a hair's standoff,
    /// [`Land::Close`]), and at a small angle that moves the cut far off it. So the cut followed is
    /// the one with the second surface moved by what they stand apart there, by the same vector
    /// from the first place on: it has the end on it, and every point of it is within that
    /// distance of both surfaces. It is not the march's own cut, which it leaves by about
    /// `gap / angle` at `cur`, so by that much, beside the tolerance, it may pass the end. That is
    /// the size of the move there and an estimate of it farther on, no bound: the angle changes
    /// along the cut. Where the surfaces do meet at the end it is nothing.
    ///
    /// So too for what two surfaces that touch at the end by their construction stand off touching
    /// there, an angle no more than [`EFF_ZERO_SQRT`] (row PF12455: two nets fitted to rounds that
    /// part by 6e-3 rad a mm stand 3e-8 rad off, and their cut passes the end by 8e-6 mm): over the
    /// way left it lifts one off the other by the angle times the way. That is for the place the
    /// caller names alone ([`between_rounds_touching`]). An end read off the surfaces may be a crossing of
    /// its own at as small an angle, on a branch beside the cut's (review 1408U: two straight cuts
    /// three resolutions apart), and the angle there says nothing of where this cut goes.
    ///
    /// Over a fin ([`Pair::fin`]) the cut does not go to the end at all: it comes back to the
    /// rail line past it, and the fin between the two goes with the run-on. So the cut may come to
    /// any place of that line along the fin. A net's round stands off its exact rail by its fit,
    /// as the gap at the end says, which moves where it comes back by about that over the slope
    /// there (3e-10 at a kink of `1e-5` is 3e-5): by so much past the fin too. That is an estimate
    /// as well, at the slope the fin starts with ([`Fin::slope`]).
    ///
    /// # Errors
    ///
    /// [`Miss::Exhausted`] and [`Miss::Stopped`] as `budget` and `stop` say.
    fn leads_to(
        &self,
        cur: &State,
        end: &State,
        t: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Miss> {
        let [a, b] = end.at;
        let Some(angle) = cur.turn().map(Vec3::length) else {
            return Ok(false);
        };
        // The whole walk is taken beside the end ([`Pair::moved_beside`]) where the coordinates'
        // rounding there can move the cut by more than a tenth of the tolerance. The gap at the
        // end is read to that rounding, and the angle falls from `angle` to none over the way left,
        // so the cut goes off by the root of it: that is so from much nearer the origin than where
        // a step of the march no longer settles ([`Pair::beside`], row PF9821). From there it can move
        // again, where another coordinate of the end is still large (one under a 1024th of the
        // largest is left). Each move takes the largest to at most a 1024th of what it was, so they
        // end. `cur`'s place less the end's can round; its feet are read afresh on the moved surfaces.
        let rounded = rounding_of_copies(end.p.max_dimension()).mm();
        let way = (end.p - cur.p).length();
        let strays = 2.0 * rounded * way > 1e-2 * self.tol * self.tol * angle;
        let near = strays.then(|| self.moved_beside(end.p)).flatten();
        if let Some(([a, b], place)) = near {
            let work = Pair {
                s: [&a, &b],
                touch: self.touch.map(|c| Point3::ORIGIN + (c - place)),
                ..*self
            };
            let here = |st: &State| {
                let p = Point3::ORIGIN + (st.p - place);
                work.state(st.uv).map(|at| State { p, ..at })
            };
            let (Some(cur), Some(end)) = (here(cur), here(end)) else {
                return Ok(false);
            };
            return work.leads_to(&cur, &end, t, budget, stop);
        }
        let (shift, still) = (a.p - b.p, Vec3::new(0.0, 0.0, 0.0));
        let off = end.turn().map_or(0.0, Vec3::length);
        let meant = (self.touch).is_some_and(|c| (end.p - c).length() <= self.tol);
        let tilt = if meant && off <= EFF_ZERO_SQRT {
            off * way
        } else {
            0.0
        };
        let by = self.tol + (shift.length() + tilt) / angle;
        if self.runs_into((cur, end), t, still, by, shift, budget, stop)? {
            return Ok(true);
        }
        let Some(fin) = self.fin else {
            return Ok(false);
        };
        let past = 1.0 + shift.length() / (fin.slope * fin.across.length());
        let run = fin.across * past;
        self.runs_into((cur, end), t, run, self.tol, still, budget, stop)
    }

    /// The most surface `k` moves at along each parameter over the box `over`, enclosed on every
    /// piece the box meets ([`Patch::jet1_over_pieces`]), its pieces past the first charged to
    /// `budget`. `None` where that is not enclosed, or the box meets more than [`MOST_LINES`]
    /// pieces past the first: then none is read.
    fn speeds(
        &self,
        k: usize,
        [u, v]: [Ivl; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[f64; 2]>, Miss> {
        stop.check()?;
        let Some(s) = self.s.get(k) else {
            return Ok(None);
        };
        let most = MOST_LINES as u64;
        // no more than the caller has left: what it has not is refused before a piece is read
        let mut own = Budget::new(most.min(budget.remaining()));
        let jet = Patch::jet1_over_pieces(s, u, v, &mut own);
        if own.used() > most {
            return Ok(None);
        }
        budget.charge(own.used())?;
        let size = |d: Vec3<Ivl>| norm3_upper([d.x, d.y, d.z].map(Ivl::mag));
        Ok(jet.ok().flatten().map(|j| [size(j.su), size(j.sv)]))
    }

    /// Where on the straight run in the parameters from `a` to `b` a net passes from one piece to
    /// the next, in shares of the run, increasing. `None` where a net's lines cannot be told there
    /// or are too many ([`lines_within`]), or the run enters a piece too narrow to read.
    ///
    /// One line alone of an axis may count for nothing, by how far the run moves off it along that
    /// axis: the parameter's way from the line times the most the surface moves at over the box of
    /// the run ([`Pair::speeds`]), and the step the surface itself takes there. It does where both
    /// ends of the run are no farther off it than a place is found to ([`Pair::crossing`]): a cut
    /// that runs along a knot line, as a mitre does along the line two nets share, stands to
    /// either side of it by its rounding. And it does where `b` is within `own` of it: the line is
    /// `b`'s own place. Two lines or more, or a motion not enclosed, always count.
    ///
    /// The step is at the cut of a net that repeats, whose end rows need not be equal
    /// ([`NurbsSurface::cut_gap`]: over the other parameter's domain; past an open end of that,
    /// where the net is its end piece carried on and the rows part further, no bound is known), and
    /// at a knot past full multiplicity, where none is either: no partial has it in it. An end of the run that stands on such a line reads the row
    /// above it, so a run that comes to it from below takes the step though it crosses nothing, and
    /// that line counts too, where the step is more than a place is found to.
    ///
    /// # Errors
    ///
    /// [`Miss::Exhausted`] and [`Miss::Stopped`] as `budget` and `stop` say.
    fn lines_between(
        &self,
        a: [Point2; 2],
        b: [Point2; 2],
        own: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<f64>>, Miss> {
        let found = 1e-2 * self.tol;
        let mut at = Vec::new();
        for (k, ((s, a), b)) in self.s.iter().zip(a).zip(b).enumerate() {
            let Some(net) = s.net() else { continue };
            let over = [(a.x, b.x), (a.y, b.y)].map(|(a, b)| Ivl::new(a.min(b), a.max(b)));
            // one reading for both axes, made where one asks it
            let mut speeds: Option<Option<[f64; 2]>> = None;
            for (axis, across, a, b) in [
                (ParamAxis::U, ParamAxis::V, a.x, b.x),
                (ParamAxis::V, ParamAxis::U, a.y, b.y),
            ] {
                let Some(lines) = lines_within(net, axis, (a.min(b), a.max(b))) else {
                    return Ok(None);
                };
                if !lines.narrow.is_empty() {
                    return Ok(None);
                }
                let (mut met, mut step) = (lines.crossed, 0.0);
                for (line, cut) in lines.stepped {
                    let gap = cut.then(|| net.cut_gap(axis)).flatten();
                    // rows equal to the bit go on alike past an end; others part as they go on
                    let gap = gap.filter(|gap| *gap == 0.0 || !past_end(net, across, over));
                    let gap = gap.unwrap_or(f64::INFINITY);
                    if met.contains(&line) {
                        step = gap;
                    } else if gap > found {
                        met.push(line.clamp(a.min(b), a.max(b)));
                        step = gap;
                    }
                }
                if let [line] = met[..]
                    && step <= found
                {
                    let speeds = match speeds {
                        Some(read) => read,
                        None => *speeds.insert(self.speeds(k, over, budget, stop)?),
                    };
                    let off = |[su, sv]: [f64; 2], x: f64| {
                        let speed = match axis {
                            ParamAxis::U => su,
                            ParamAxis::V => sv,
                        };
                        let way = (Ivl::from(x) - Ivl::from(line)) * Ivl::from(speed);
                        (Ivl::from(way.mag()) + Ivl::from(step)).hi
                    };
                    let own_place = |s| off(s, a).max(off(s, b)) <= found || off(s, b) <= own;
                    if speeds.is_some_and(own_place) {
                        continue;
                    }
                }
                at.extend(met.into_iter().map(|line| (line - a) / (b - a)));
            }
        }
        at.sort_by(f64::total_cmp);
        at.dedup();
        Ok(Some(at))
    }

    /// Whether the cut from `cur` along `t`, the second surface moved by `shift`, passes within
    /// `by` of the tangent end `end`, or of the place nearest to where it has come on the line
    /// from there over `run` (nothing: the end alone). It is followed by steps of half the way
    /// left, until it is there or abreast of it. Each step sets out along the cut's tangent as it
    /// bent over the step before, the first, an eighth, along the tangent alone: where two
    /// branches close in on the end on either side of one line, as `y = x^2` and `y = -x^2`, the
    /// tangent alone comes down midway between them. A step across a net's knots must find the cut
    /// on each piece between them too, at its middle, and at each line: it may end on one side of
    /// a knot line and another start on the other. Those are samples: a cut found on each side of a
    /// line does not show that the two are one, least of all where the net takes a step there
    /// ([`Lines::stepped`]), which the walk does not refuse by its size.
    ///
    /// Where the surfaces no longer resolve a direction before that, its last three places are
    /// asked, by how far their tangents pass the end. A cut that ends there in contact of any order
    /// closes in about as a power of the way left, so over halves of it these distances fall by
    /// one ratio, at most a half, and what they fall to is how far off the cut passes. That is an
    /// estimate: three places do not show such a law, nor what the cut does past the last of them
    /// inside its piece of the nets. It is made only on the piece those places are on: where a
    /// knot lies between the last and the end nothing is known past it, and the answer is no. Where
    /// the distances do not fall one way (a ratio under zero, or none: they swing by rounding, or
    /// stand still) there is no such law to go by and none is used: all three tangents must pass
    /// the end within `by` as they stand. Fewer than three places past the start show nothing. So
    /// where a cut sets out at an angle already near [`EFF_ZERO_SQRT`] its first three are taken past
    /// that, down to the angle at which the coordinates' rounding moves the cut by a tenth of the
    /// tolerance; and so are the rest where a line lies between the last of them and the end (row
    /// PF12455: a mitre along the two rounds' sections, a knot of the one's beside it all the way).
    ///
    /// Each line a step crosses is charged to `budget` as the two places asked for it, and the
    /// pieces [`Pair::speeds`] reads.
    ///
    /// # Errors
    ///
    /// [`Miss::Exhausted`] and [`Miss::Stopped`] as `budget` and `stop` say.
    #[allow(clippy::too_many_arguments)]
    fn runs_into(
        &self,
        (cur, end): (&State, &State),
        t: Vec3,
        run: Vec3,
        by: f64,
        shift: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Miss> {
        let from = end.p;
        let nearest = |p: Point3| {
            let share = (p - from).dot(run) / run.dot(run);
            // no run, no share
            from + run * if share > 0.0 { share.min(1.0) } else { 0.0 }
        };
        let Some((mut uv, mut p, _)) = self.crossing(cur.uv, cur.p, t, shift) else {
            return Ok(false);
        };
        let mut t = t;
        let mut last = [None; 3];
        // the tangent's rate along the cut over the last step, `None` before there is one
        let mut bend = None;
        // the angle at which the coordinates' rounding moves the cut by a tenth of the tolerance
        let rounded = rounding_of_copies(from.max_dimension()).mm();
        let fine = (rounded / (0.1 * self.tol)).min(EFF_ZERO_SQRT);
        // whether it is followed so far past its first three places
        let mut finely = false;
        for _ in 0..FOLLOWED {
            stop.check()?;
            let w = nearest(p) - p;
            let ahead = w.dot(t);
            let past = w - t * ahead;
            if w.length() <= self.tol {
                return Ok(true);
            }
            if ahead <= self.tol {
                // abreast of it, or past it
                return Ok(ahead >= -self.tol && past.length() <= by);
            }
            let (h, curve) = match bend {
                Some(bend) => {
                    last = [last[1], last[2], Some(past)];
                    (0.5 * ahead, bend)
                }
                None => (0.125 * ahead, Vec3::new(0.0, 0.0, 0.0)),
            };
            let on = t * h + curve * (0.5 * h * h);
            let next = (|| {
                let mut guess = uv;
                for ((k, at), from) in guess.iter_mut().enumerate().zip(uv) {
                    let r = self.eval(k, from)?.rates(on)?;
                    *at = Point2::new(from.x + r.x, from.y + r.y);
                }
                let (uv, x, along) = self.crossing(guess, p + t * h, t, shift)?;
                let size = along.length();
                let least = if last[0].is_some() && !finely {
                    EFF_ZERO_SQRT
                } else {
                    fine
                };
                (size > least).then(|| {
                    let on = along * (1.0 / size);
                    (uv, x, if on.dot(t) < 0.0 { on * -1.0 } else { on })
                })
            })();
            let Some(next) = next else {
                if last[0].is_some() && !finely {
                    let rest = self.lines_between(uv, end.uv, 1e-4 * self.tol, budget, stop)?;
                    finely = rest.is_some_and(|lines| !lines.is_empty());
                    if finely {
                        continue;
                    }
                }
                break;
            };
            let Some(lines) = self.lines_between(uv, next.0, 0.0, budget, stop)? else {
                return Ok(false);
            };
            // the middle of each piece between them, the first's and the last's too, and the lines
            let starts = [0.0].into_iter().chain(lines.iter().copied());
            let middles = starts.zip(lines.iter().copied().chain([1.0]));
            let middles: Vec<f64> = middles.map(|(a, b)| 0.5 * (a + b)).collect();
            let guess = |f: f64| [uv[0].lerp(next.0[0], f), uv[1].lerp(next.0[1], f)];
            budget.charge(2 * lines.len() as u64)?;
            // whether the cut is found by the share `f`, on the piece of one of `on`: at a line it
            // may be on either side
            let mut found = |f: f64, on: &[f64]| -> Result<bool, Miss> {
                let at = self.crossing(guess(f), p.lerp(next.1, f), t, shift);
                let Some((feet, ..)) = at else {
                    return Ok(false);
                };
                for m in on {
                    let own = 1e-2 * self.tol;
                    let lines = self.lines_between(guess(*m), feet, own, budget, stop)?;
                    if lines.is_some_and(|l| l.is_empty()) {
                        return Ok(true);
                    }
                }
                Ok(false)
            };
            if !lines.is_empty() {
                for m in &middles {
                    if !found(*m, &[*m])? {
                        return Ok(false);
                    }
                }
                for (line, on) in lines.iter().zip(middles.windows(2)) {
                    if !found(*line, on)? {
                        return Ok(false);
                    }
                }
            }
            bend = Some((next.2 - t) * (1.0 / (next.1 - p).length()));
            (uv, p, t) = next;
        }
        let [Some(first), Some(second), Some(third)] = last else {
            return Ok(false);
        };
        // the end's own feet, or over a fin those of the place on it the cut makes for
        let to = nearest(p);
        let feet = if to == from {
            Some(end.uv)
        } else {
            let foot = |k: usize, at| Some(self.nearest(k, at, to)?.0);
            foot(0, end.uv[0])
                .zip(foot(1, end.uv[1]))
                .map(<[_; 2]>::from)
        };
        // a line no farther from the end than its feet are found to ([`Pair::nearest`]) is its own
        let Some(feet) = feet else {
            return Ok(false);
        };
        let lines = self.lines_between(uv, feet, 1e-4 * self.tol, budget, stop)?;
        if !lines.is_some_and(|lines| lines.is_empty()) {
            return Ok(false);
        }
        let (before, now) = (second - first, third - second);
        let ratio = now.dot(before) / before.dot(before);
        if ratio.is_nan() || ratio <= 0.0 {
            // no fall one way: nothing is foretold, and each must pass it as it stands
            return Ok([first, second, third].iter().all(|d| d.length() <= by));
        }
        let ratio = ratio.min(0.5);
        Ok((third + now * (ratio / (1.0 - ratio))).length() <= by)
    }

    /// How far the pcurves `on`, on their surfaces, are from `curve` over the span `over`, at
    /// the same parameter: the largest of the readings at the ends of its [`PARTS`] parts (its
    /// own ends too: a rib's last point is the one it was given, not the one solved), with
    /// [`ROOM`].
    /// `None` where a curve or a surface has no value there.
    fn apart(
        &self,
        curve: &NurbsCurve<3>,
        on: [&NurbsCurve<2>; 2],
        over: (f64, f64),
        standoff: Option<&Standoff>,
    ) -> Option<f64> {
        let mut gap: f64 = 0.0;
        for i in 0..=PARTS {
            let t = over.0 + (over.1 - over.0) * (f64::from(i) / f64::from(PARTS));
            let [x, y, z] = curve.point(t, Approach::Above).ok()?;
            let x = Point3::new(x, y, z);
            for (k, c) in on.iter().enumerate() {
                let [u, v] = c.point(t, Approach::Above).ok()?;
                // the pcurve on the end surface against the rib's foot there ([`Standoff`])
                let to = match standoff {
                    Some(s) if k == 1 => x + s.shift(t),
                    _ => x,
                };
                let off = self.eval(k, Point2::new(u, v))?.p - to;
                gap = gap.max(off.length());
            }
        }
        Some(gap * ROOM)
    }
}

/// A rib's rate at one of its points along its chord-length parameter: the curve's and each
/// pcurve's. A marched point's is its unit tangent and each surface's parameter rates along it
/// ([`Rate::along`]); a straight piece's ([`Rate::straight`]) its chord's.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Rate {
    t: Vec3,
    uv: [Point2; 2],
}

impl Rate {
    /// The lead of the point `st` along the unit tangent `t`.
    fn along(st: &State, t: Vec3) -> Option<Self> {
        let [a, b] = st.at;
        Some(Self {
            t,
            uv: [a.rates(t)?, b.rates(t)?],
        })
    }

    /// The lead of the straight piece from `a` to `b`, at both its ends: its space chord and
    /// its parameters' straight runs over the chord's length.
    fn straight(a: &State, b: &State) -> Option<Self> {
        let d = (b.p - a.p).length();
        if d.is_nan() || d <= 0.0 {
            return None;
        }
        let w = 1.0 / d;
        let run = |k: usize| {
            let (p, q) = (a.uv.get(k).copied()?, b.uv.get(k).copied()?);
            Some(Point2::new((q.x - p.x) * w, (q.y - p.y) * w))
        };
        Some(Self {
            t: (b.p - a.p) * w,
            uv: [run(0)?, run(1)?],
        })
    }

    /// The same lead on the parameter run the other way.
    fn reversed(self) -> Self {
        let flip = |r: Point2| Point2::new(-r.x, -r.y);
        Self {
            t: self.t * -1.0,
            uv: self.uv.map(flip),
        }
    }
}

/// The cubic Hermite from `a` with rate `da` to `b` with rate `db` over a knot interval `w`, at
/// the share `s` of it: its value and its rate along the parameter.
fn hermite<const N: usize>(
    a: [f64; N],
    da: [f64; N],
    b: [f64; N],
    db: [f64; N],
    w: f64,
    s: f64,
) -> ([f64; N], [f64; N]) {
    let (s2, s3) = (s * s, s * s * s);
    let (h00, h10, h01, h11) = (
        2.0 * s3 - 3.0 * s2 + 1.0,
        s3 - 2.0 * s2 + s,
        3.0 * s2 - 2.0 * s3,
        s3 - s2,
    );
    let (g00, g10, g11) = (6.0 * (s2 - s), 3.0 * s2 - 4.0 * s + 1.0, 3.0 * s2 - 2.0 * s);
    let mut x = [0.0; N];
    let mut dx = [0.0; N];
    for ((((xi, di), ai), bi), (dai, dbi)) in x
        .iter_mut()
        .zip(dx.iter_mut())
        .zip(a)
        .zip(b)
        .zip(da.into_iter().zip(db))
    {
        *xi = h00 * ai + h10 * w * dai + h01 * bi + h11 * w * dbi;
        *di = (g00 * (ai - bi)) / w + g10 * dai + g11 * dbi;
    }
    (x, dx)
}

/// The two parts, cut at `share`, of the cubic from the first of `at` to the last, with the rates
/// `rates` there over `w[2]`, each beside the cubic it replaces, through the middle one over
/// `w[0]` and `w[1]`: their Bezier points.
fn joined_parts<const N: usize>(
    at: [[f64; N]; 3],
    rates: [[f64; N]; 3],
    w: [f64; 3],
    share: f64,
) -> [[[[f64; N]; 4]; 2]; 2] {
    let [a, m, b] = at;
    let [ra, rm, rb] = rates;
    // `p + r d`, coordinate by coordinate
    let along = |mut p: [f64; N], r: [f64; N], d: f64| {
        for (x, y) in p.iter_mut().zip(r) {
            *x += y * d;
        }
        p
    };
    let mix = |p: [f64; N], q: [f64; N]| along(p, along(q, p, -1.0), share);
    let cubic = |p, rp, q, rq, w: f64| [p, along(p, rp, w / 3.0), along(q, rq, -w / 3.0), q];
    let [p0, p1, p2, p3] = cubic(a, ra, b, rb, w[2]);
    let (q0, q1, q2) = (mix(p0, p1), mix(p1, p2), mix(p2, p3));
    let (r0, r1) = (mix(q0, q1), mix(q1, q2));
    let cut = mix(r0, r1);
    [
        [[p0, q0, r0, cut], cubic(a, ra, m, rm, w[0])],
        [[cut, r1, q2, p3], cubic(m, rm, b, rb, w[1])],
    ]
}

/// Where along a cubic span its fit is read, as `y` in `[-1, 1]`: halfway, and at
/// `y^2 = 1/5`, where the odd part of a residual that vanishes with its slope at both ends,
/// `(1 - y^2)^2 y`, is largest (it is nothing halfway: review 1220zzLL).
const SPAN_READ: [f64; 3] = [-0.447_213_595_499_957_9, 0.0, 0.447_213_595_499_957_9];

/// Where along a piece of a span between two knots its fit is read beside its ends, as `y` in
/// `[-1, 1]`: with them the places a quartic through five readings is steadiest from.
const PIECE_READ: [f64; 3] = [
    -std::f64::consts::FRAC_1_SQRT_2,
    0.0,
    std::f64::consts::FRAC_1_SQRT_2,
];

/// The largest length over a piece of a span of the difference that is `d` at its start, at
/// [`PIECE_READ`] and at its end: of the one quartic through those, read at [`PARTS`] parts
/// with [`ROOM`].
fn piece_largest(d: [Vec3; 5]) -> f64 {
    let [start, before, half, after, end] = d;
    let r = PIECE_READ[2];
    let (even, inner) = ((end + start) * 0.5 - half, (after + before) * 0.5 - half);
    let (odd, slope) = ((end - start) * 0.5, (after - before) * (0.5 / r));
    let c4 = even * 2.0 - inner * 4.0;
    let c3 = (odd - slope) * 2.0;
    let (c2, c1) = (even - c4, odd - c3);
    let mut most: f64 = 0.0;
    for i in 0..=PARTS {
        let y = 2.0 * f64::from(i) / f64::from(PARTS) - 1.0;
        let v = half + (c1 + (c2 + (c3 + c4 * y) * y) * y) * y;
        most = most.max(v.dot(v));
    }
    most.sqrt() * ROOM
}

/// The knots a span's pcurves cross ([`Pair::knots_on`]).
struct Crossed {
    /// Where along the span: the shares in `(0, 1)`, increasing.
    knots: Vec<f64>,
    /// The most the surfaces can be off what is read beside the pieces no reading gets inside
    /// ([`NARROW`], [`moved_over`]); nought where every piece is read.
    unread: f64,
}

/// The most knots of a net, along one parameter, a span is read between: past it the span is
/// not taken, and the march steps shorter.
const MOST_LINES: usize = 256;

/// The width of a net's piece, as a share of the largest parameter on the span, below which
/// readings are not trusted to be spread inside it. A parameter on the span is out by a few
/// `f64::EPSILON` of that largest, and a crossing is found to `2^-48` of the span
/// ([`RootLimits::DEFAULT`]), so on a wider piece the places read are where they are meant to
/// within a hundredth of its width.
const NARROW: f64 = 1.0 / (1_u64 << 36) as f64;

/// Whether the range `over`, in both parameters, runs past an open end of `net` along `axis`.
fn past_end(net: &NurbsSurface<3>, axis: ParamAxis, [u, v]: [Ivl; 2]) -> bool {
    let (d0, d1) = net.knot_vector(axis).ends();
    let on = match axis {
        ParamAxis::U => u,
        ParamAxis::V => v,
    };
    net.period(axis).is_none() && !(on.lo >= d0 && on.hi <= d1)
}

/// A net's lines along one parameter over a range of it ([`lines_within`]).
struct Lines {
    /// Where the net passes from one piece to the next, strictly inside the range, increasing.
    crossed: Vec<f64>,
    /// The lines the range's two ends are read on either side of where the net may take a step no
    /// partial has in it, and any such line in `crossed`; whether each is the cut of a net that
    /// repeats, else it is a knot past full multiplicity.
    stepped: Vec<(f64, bool)>,
    /// The lower knot, on the net's own copy, of each piece the range enters that is narrower
    /// than [`NARROW`].
    narrow: Vec<f64>,
}

/// The lines of `net` along `axis` over `(lo, hi)`: its inner knots, and on a net that repeats,
/// those and its seam in every period. Past an open side the end piece goes on, so a domain's
/// end is not crossed. `None` where they cannot be told apart ([`NurbsSurface::copies_met`]) or
/// are more than [`MOST_LINES`].
fn lines_within(net: &NurbsSurface<3>, axis: ParamAxis, (lo, hi): (f64, f64)) -> Option<Lines> {
    let width = NARROW * lo.abs().max(hi.abs());
    let (d0, d1) = net.knot_vector(axis).ends();
    // each line within a narrow piece of the range, with its knot on the net's own copy; one
    // more than are taken, so that no more are walked
    let (from, to) = (lo - width, hi + width);
    let lines: Vec<(f64, f64, usize)> = if net.period(axis).is_some() {
        let lines = net.knot_lines(axis, from, to)?;
        let lines = lines.map(|l| (l.at, l.own, l.times));
        lines.take(MOST_LINES + 1).collect()
    } else if from.is_finite() && to.is_finite() {
        let lines = net.knot_vector(axis).breakpoints_from(from);
        let lines = lines
            .map(|(k, times)| (k, k, times))
            .take_while(|(k, ..)| *k < to);
        lines.take(MOST_LINES + 1).collect()
    } else {
        return None;
    };
    if lines.len() > MOST_LINES {
        return None;
    }
    let open = net.period(axis).is_none();
    let end = |own: f64| own <= d0 || own >= d1;
    let inside = |at: f64| at > lo && at < hi;
    let crossed = lines
        .iter()
        .filter(|(at, own, _)| inside(*at) && !(open && end(*own)));
    // whether `x` is read above the line: beside one on a copy the way home rounds
    let above = |x: f64, at: f64, own: f64| {
        if (x - at).abs() > width {
            return x > at;
        }
        let (read, _) = net.home(axis, x, Approach::Above);
        if end(own) {
            read - d0 < d1 - read
        } else {
            read >= own
        }
    };
    let degree = net.knot_vector(axis).degree();
    let stepped = lines.iter().filter(|(at, own, times)| {
        let may = if end(*own) { !open } else { *times > degree };
        may && (inside(*at) || above(lo, *at, *own) != above(hi, *at, *own))
    });
    let stepped = stepped.map(|(at, own, _)| (*at, end(*own))).collect();
    let beside = lines.iter().zip(lines.iter().skip(1));
    let narrow = beside.filter(|((a, ..), (b, ..))| b - a < width && *b > lo && *a < hi);
    Some(Lines {
        crossed: crossed.map(|(at, ..)| *at).collect(),
        stepped,
        // a copy's start is listed as the end of the one below
        narrow: narrow
            .map(|((_, own, _), _)| if *own >= d1 { d0 } else { *own })
            .collect(),
    })
}

/// How far a point of `net` can move across its piece from the knot `from` of `axis` to the
/// next, the other parameter held anywhere in `(lo, hi)`: from the piece's Bezier points, which
/// hold where no parameter lies between the two knots. `None` where a point may be outside the
/// pieces read, on a net with weights by any amount: past its knots a piece's weights are no
/// mean of its own, and may all but cancel (review 1305G).
fn moved_over(
    net: &NurbsSurface<3>,
    axis: ParamAxis,
    from: f64,
    (lo, hi): (f64, f64),
) -> Option<f64> {
    let across = match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    let on = net.knot_vector(axis).span(from, Approach::Above).ok()?;
    // the pieces met the other way: the one at the range's start and one past each line
    let row = |t: f64, side| net.row_span(across, t, side).map(|s| s.span);
    let mut rows = vec![row(lo, Approach::Below)?, row(hi, Approach::Above)?];
    for line in lines_within(net, across, (lo, hi))?.crossed {
        rows.extend([row(line, Approach::Below)?, row(line, Approach::Above)?]);
    }
    rows.sort_unstable();
    rows.dedup();
    let kv = net.knot_vector(across);
    let (d0, d1) = kv.ends();
    let past = net.period(across).is_none() && (lo < d0 || hi > d1);
    if past {
        // an open net's end piece goes on past its end: no more than rounding may, and there a
        // point is a sum of the piece's own whose shares' sizes add up to `(1 + 2 NARROW)^q`
        if net.weights().is_some() {
            return None;
        }
        let width = |i: usize| Some(kv.knots().get(i + 1)? - kv.knots().get(i)?);
        let spare = |i: Option<&usize>| Some(NARROW * width(*i?)?);
        if lo < d0 - spare(rows.first())? || hi > d1 + spare(rows.last())? {
            return None;
        }
    }
    let mut most = 0.0_f64;
    for row in rows {
        let piece = match axis {
            ParamAxis::U => patch_at(net, on, row)?,
            ParamAxis::V => patch_at(net, row, on)?,
        };
        most = most.max(piece_moves(&piece, axis)?);
    }
    Some(if past { most * ROOM } else { most })
}

/// How far the points of `piece` can be from those at its start along `axis`, the other
/// parameter held. About a fixed point, with the numerator `A` and the weight `w`, a point
/// moves by `(A - S w) / w`, `S` where it starts: a mean over the Bezier points of
/// `A_ij - S w_ij`. At the start the same mean is nought, so any share `c_i` of the start's
/// points may be taken off each row's: with the row's own weight as `c_i`, weights that only
/// scale a row move nothing.
/// All in enclosures from the points' own error bounds: a weighted point far out is rounded by
/// more than the piece may move (review 1305G), and then the answer is as large as that
/// rounding. `None` where a weight may not be positive or the answer is not finite.
fn piece_moves(piece: &Piece, axis: ParamAxis) -> Option<f64> {
    let (p, q) = piece.degrees;
    let (h, _) = piece.net.first()?;
    // any point does; one of the piece's own keeps the products small
    let about = [h[0] / h[3], h[1] / h[3], h[2] / h[3]];
    // the numerator about it, and the weight
    let read = |at: usize| -> Option<([Ivl; 3], Ivl)> {
        let &([x, y, z, w], [ex, ey, ez, ew]) = piece.net.get(at)?;
        let [x, y, z, w] = [(x, ex), (y, ey), (z, ez), (w, ew)]
            .map(|(v, e): (f64, f64)| Ivl::from(v) + Ivl::new(-e, e));
        let [mx, my, mz] = about.map(|m| w.times_point(m));
        Some(([x - mx, y - my, z - mz], w))
    };
    let size = |v: [Ivl; 3]| Ivl::from(norm3_upper(v.map(Ivl::mag)));
    let (mut moved, mut turned, mut wide, mut least) = (0.0_f64, 0.0_f64, 0.0_f64, f64::INFINITY);
    let (_, first) = read(0)?;
    for i in 0..=p {
        for j in 0..=q {
            // the point at the piece's start beside this one, and the first of this one's row
            let (start, row) = match axis {
                ParamAxis::U => (j, i * (q + 1)),
                ParamAxis::V => (i * (q + 1), j),
            };
            let at = i * (q + 1) + j;
            let ((a, w), (a0, w0)) = (read(at)?, read(start)?);
            if !(w.is_positive() && w0.is_positive()) {
                return None;
            }
            // a point at the start is there exactly, whatever its error
            if at != start {
                let share = read(row)?.1.mid() / first.mid();
                let [x, y, z] = a0.map(|v| v.times_point(share));
                moved = moved.max(size([a[0] - x, a[1] - y, a[2] - z]).hi);
                turned = turned.max((w - w0.times_point(share)).mag());
            }
            wide = wide.max((size(a0) / w0).hi);
            least = least.min(w.lo);
        }
    }
    let most = (Ivl::from(moved) + Ivl::from(wide) * Ivl::from(turned)) / Ivl::from(least);
    most.is_finite().then_some(most.hi)
}

/// The largest length over a span of the difference that is nothing with its slope at both
/// ends and `d` at [`SPAN_READ`]: of the one sextic through those, `(1 - y^2)^2 (a + b y +
/// c y^2)`, read at [`PARTS`] parts with [`ROOM`].
fn span_largest(d: [Vec3; 3]) -> f64 {
    let [before, half, after] = d;
    let r = SPAN_READ[2];
    let w = (1.0 - r * r) * (1.0 - r * r);
    let b = (after - before) * (0.5 / (w * r));
    let c = ((after + before) * (0.5 / w) - half) * (1.0 / (r * r));
    let mut most: f64 = 0.0;
    for i in 1..PARTS {
        let y = 2.0 * f64::from(i) / f64::from(PARTS) - 1.0;
        let v = (half + (b + c * y) * y) * ((1.0 - y * y) * (1.0 - y * y));
        most = most.max(v.dot(v));
    }
    most.sqrt() * ROOM
}

/// A march's answer: the states in order, each span's leads at its two ends, and the largest
/// sampled distance between the rib's curves and from the cut.
struct Rib {
    states: Vec<State>,
    leads: Vec<[Rate; 2]>,
    gap: f64,
    /// The march closed after a step failed (RD53).
    retried: bool,
}

impl Rib {
    /// Makes one cubic of the first two spans where the curve check would read the first as an
    /// inner pole: its four poles (the last the second span's, the state's own is not kept,
    /// [`cubic_rib`]) within [`INNER_POLE_ZONE`] of the start (row `PF9100`). A cut 2.0e-5 to
    /// 2.13e-5 long on a net of several spans starts so, its first step a thirty-second of the
    /// length, which the march may not lengthen there: a longer step reads other places and may
    /// pass over a bow. This passes over nothing: the march is done, and the one cubic is taken
    /// only where it stands within [`FIT`] of the tolerance from the two it replaces
    /// ([`Self::start_moved`]) and from the cut ([`Pair::span`]).
    fn join_short_start(&mut self, pair: &Pair<'_>) {
        let (Some(&[a, m, b]), Some(&[[la, lm], [ln, lb]])) = (
            self.states.first_chunk::<3>(),
            self.leads.first_chunk::<2>(),
        ) else {
            return;
        };
        let reaches = (m.p + ln.t * ((b.p - m.p).length() / 3.0) - a.p).length();
        if reaches >= INNER_POLE_ZONE || lm != ln {
            return;
        }
        let fit = FIT * pair.tol;
        let Some(gap) = pair.span(&a, &la, &b, &lb) else {
            return;
        };
        let moved = Self::start_moved(pair, [&a, &m, &b], [&la, &lm, &lb]);
        if gap <= fit && moved.is_some_and(|d| d <= fit) {
            self.states.remove(1);
            self.leads.splice(..2, [[la, lb]]);
            self.gap = self.gap.max(gap);
        }
    }

    /// The most the cubic from the first of `at` to the last stands from the two through the
    /// middle one, at the same share of their lengths, and its pcurves' lifts from theirs, to the
    /// rounding of the points: a piece's difference lies in the hull of its Bezier points'. A
    /// lift moves by the surface's partials along that difference, somewhere between the two
    /// pcurves, so they are enclosed over a box of both: a reading at any one place misses a
    /// surface that runs faster beside it (review 1302B). What the surface steps by at a cut in
    /// the box no partial counts, so it is added (review 1304D). `None` where a surface has no
    /// enclosure there.
    fn start_moved(pair: &Pair<'_>, at: [&State; 3], leads: [&Rate; 3]) -> Option<f64> {
        let [a, m, b] = at;
        let [la, lm, lb] = leads;
        let (w0, w1) = ((m.p - a.p).length(), (b.p - m.p).length());
        let w = [w0, w1, (b.p - a.p).length()];
        let share = w0 / (w0 + w1);
        let d3 = |v: Vec3| [v.x, v.y, v.z];
        let from = |p: Point3| d3(p - a.p);
        let mut most: f64 = 0.0;
        let parts = joined_parts(
            [from(a.p), from(m.p), from(b.p)],
            [la.t, lm.t, lb.t].map(d3),
            w,
            share,
        );
        for (x, y) in parts.iter().flat_map(|[new, old]| new.iter().zip(old)) {
            let d = Vec3::new(x[0] - y[0], x[1] - y[1], x[2] - y[2]).length();
            most = d.is_finite().then(|| most.max(d))?;
        }
        for (k, surface) in pair.s.iter().enumerate() {
            let uv = |st: &State| st.uv.get(k).map(|p| [p.x, p.y]);
            let rate = |l: &Rate| l.uv.get(k).map(|p| [p.x, p.y]);
            let parts = joined_parts(
                [uv(a)?, uv(m)?, uv(b)?],
                [rate(la)?, rate(lm)?, rate(lb)?],
                w,
                share,
            );
            // a blend's face is the net it is: a procedural surface has no enclosure of its own
            let surface = surface.exact();
            for [new, old] in &parts {
                let points = new.iter().chain(old).map(|q| Point2::new(q[0], q[1]));
                let over = Extent2d::hull(points)?;
                let (jet, step) = (surface.jet1_over(over)?, surface.step_over(over)?);
                for (x, y) in new.iter().zip(old) {
                    let (du, dv) = (Ivl::from(x[0] - y[0]), Ivl::from(x[1] - y[1]));
                    let along = |u: Ivl, v: Ivl| u * du + v * dv;
                    let d = Vec3::new(
                        along(jet.su.x, jet.sv.x),
                        along(jet.su.y, jet.sv.y),
                        along(jet.su.z, jet.sv.z),
                    );
                    let d = (d.norm() + Ivl::from(step)).hi;
                    most = d.is_finite().then(|| most.max(d))?;
                }
            }
        }
        Some(most)
    }

    /// [`close`]'s run from `from` pushed, each piece straight; `None` where a piece has no
    /// length.
    fn close_with(&mut self, from: State, run: Vec<(State, f64)>) -> Option<()> {
        let mut prev = from;
        for (st, gap) in run {
            let l = Rate::straight(&prev, &st)?;
            self.push(st, [l, l], gap);
            prev = st;
        }
        Some(())
    }

    fn push(&mut self, to: State, leads: [Rate; 2], gap: f64) {
        self.states.push(to);
        self.leads.push(leads);
        self.gap = self.gap.max(gap);
    }

    /// The same rib from its other end.
    fn reversed(mut self) -> Self {
        self.states.reverse();
        self.leads.reverse();
        for l in &mut self.leads {
            *l = [l[1].reversed(), l[0].reversed()];
        }
        self
    }

    /// Surface `k`'s parameters along the rib: at each state and at the quarters of each span
    /// between, where a pcurve's extremes between states lie (review 1220zzLL: a check of the
    /// states alone misses them).
    fn uv_along(&self, k: usize) -> Option<Vec<Point2>> {
        let mut out = Vec::with_capacity(4 * self.states.len());
        let v2 = |p: Point2| [p.x, p.y];
        for (w, l) in self.states.windows(2).zip(&self.leads) {
            let (a, b) = (w.first()?, w.get(1)?);
            let (ua, ub) = (*a.uv.get(k)?, *b.uv.get(k)?);
            let (ra, rb) = (*l[0].uv.get(k)?, *l[1].uv.get(k)?);
            let len = (b.p - a.p).length();
            out.push(ua);
            for s in [0.25, 0.5, 0.75] {
                let (q, _) = hermite(v2(ua), v2(ra), v2(ub), v2(rb), len, s);
                out.push(Point2::new(q[0], q[1]));
            }
        }
        out.push(*self.states.last()?.uv.get(k)?);
        Some(out)
    }
}

/// The rib of `a` and `b` from `ends[0]` to `ends[1]`, each given with its parameters on
/// `a` then `b`. `dom` bounds the parameters on each surface (`None`: unbounded); `tol` is
/// the most the rib may stand from either surface; `reach` is how far a corrected end
/// may stand from its given point; `round`, where `a` is the round, is its box, whose
/// section parameter names the band between the rails the rib leaves its start into and
/// keeps to ([`heading`], [`Strip`]): a rib that leaves it, or ends on another turn of the
/// far rail, declines.
///
/// # Errors
///
/// [`Miss::Exhausted`] and [`Miss::Stopped`] as the budget and `stop` say; else
/// [`Miss::Declined`] where it finds no rib between the ends (see the module docs).
#[allow(clippy::too_many_arguments)]
pub(crate) fn between(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
    reach: f64,
    round: Option<&Extent2d>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marched, Miss> {
    let landing = (None, None);
    marched(a, b, dom, ends, tol, reach, round, landing, budget, stop)
}

/// [`between`] for two rounds that both touch one face along their rails on it, `ends[1]` where
/// those rails cross (row PF12455). There both have the face's normal, so an angle between the two
/// is their nets' fit, and [`Pair::leads_to`] allows for it. No second cut runs past beside
/// the crossing for that allowance to join: near it each round stands off the face by the square of the
/// way to its own rail over twice its radius, the two are level where those are equal, and that is two
/// lines through the crossing itself.
///
/// # Errors
///
/// As [`between`]'s.
#[allow(clippy::too_many_arguments)]
pub(crate) fn between_rounds_touching(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
    reach: f64,
    round: Option<&Extent2d>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marched, Miss> {
    let landing = (None, Some(ends[1].0));
    marched(a, b, dom, ends, tol, reach, round, landing, budget, stop)
}

/// [`between`], its tangent end an end the round runs on past over material it takes off, no
/// deeper than half the accuracy: `fin` (row `PF4046`, [`crate::plan::run_on_fin`]), one place
/// with the round's support. The cut runs to where the end surface comes back to the rail line
/// at the fin's far end, not to the end, and the rib closes across the material. It is the
/// caller's reason to take a close the cut itself does not lead to ([`Pair::leads_to`]). `None`:
/// no such material.
///
/// # Errors
///
/// As [`between`]'s.
#[allow(clippy::too_many_arguments)]
pub(crate) fn between_past_fin(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
    reach: f64,
    round: Option<&Extent2d>,
    fin: Option<Fin>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marched, Miss> {
    let landing = (fin, None);
    marched(a, b, dom, ends, tol, reach, round, landing, budget, stop)
}

/// The march of [`between`], [`between_past_fin`] and [`between_rounds_touching`]: `fin` and `touch` are
/// [`Pair`]'s.
///
/// # Errors
///
/// As [`between`]'s.
#[allow(clippy::too_many_arguments)]
fn marched(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
    reach: f64,
    round: Option<&Extent2d>,
    (fin, touch): (Option<Fin>, Option<Point3>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marched, Miss> {
    let pair = Pair {
        s: [a, b],
        dom,
        tol,
        fin,
        touch,
    };
    let [(p0, uv0), (p1, uv1)] = ends;
    let chord = p1 - p0;
    let len = chord.length();
    if len.is_nan() || len <= 4.0 * tol {
        return Err(Miss::Declined);
    }
    let start = pair.state(uv0).ok_or(Miss::Declined)?;
    let fin = pair.state(uv1).ok_or(Miss::Declined)?;
    // A tangent end (row `BL7s`) has no direction: the march runs from the other end
    // toward it and closes on it (see [`march`]); two tangent ends decline (an end face's
    // caller asks [`chord_between`] for those the cut is proved to join).
    match (start.tangent(chord), fin.tangent(chord)) {
        (Some(t0), Some(t1)) => {
            // the ends corrected, each inside the domains or just past a side of one, within
            // `reach` of the given points, and the domains widened to hold them (#23575)
            let first = pair
                .correct_within(uv0, p0, t0, false)
                .ok_or(Miss::Declined)?;
            let last = pair
                .correct_within(uv1, p1, t1, false)
                .ok_or(Miss::Declined)?;
            if !((first.p - p0).length() <= reach && (last.p - p1).length() <= reach) {
                return Err(Miss::Declined);
            }
            let pair = pair.widened([&first, &last]);
            // where the cut comes round an end in a bend tighter than a step no shorter than the
            // tolerance can take, the steps go down to what the bend asks (row PF12455: the large
            // round of a slight turn dips under the small one's side face by less than the
            // tolerance, and their cut turns there on a radius of 6e-5 mm), no shorter than a span
            // the curve check reads
            let bends = [&first, &last].map(|st| pair.bend(st, chord).unwrap_or(0.0));
            let sharp = bends.into_iter().fold(0.0, f64::max);
            let least = (CLOSE_TURN / (4.0 * sharp)).max(INNER_POLE_ZONE).min(tol);
            let (along, strip) =
                heading(&pair, round, &first, &last, reach, TOUCH).ok_or(Miss::Declined)?;
            let mut rib = march(
                &pair,
                first,
                last,
                along,
                (Land::Regular, least),
                len,
                budget,
                stop,
            )?;
            rib.join_short_start(&pair);
            if strip.is_some_and(|s| !s.holds(a, &rib)) {
                return Err(Miss::Declined);
            }
            cubic_rib(&rib, false).ok_or(Miss::Declined)
        }
        (Some(t0), None) => {
            let first = pair.correct(uv0, p0, t0).ok_or(Miss::Declined)?;
            let last = touching(&pair, fin, p1, reach)?;
            if (first.p - p0).length() > reach {
                return Err(Miss::Declined);
            }
            let (along, strip) =
                heading(&pair, round, &first, &last, reach, TOUCH).ok_or(Miss::Declined)?;
            let rib = march(
                &pair,
                first,
                last,
                along,
                (Land::Close, tol),
                len,
                budget,
                stop,
            )?;
            if strip.is_some_and(|s| !s.holds(a, &rib)) {
                return Err(Miss::Declined);
            }
            cubic_rib(&rib, true).ok_or(Miss::Declined)
        }
        (None, Some(t1)) => {
            let last = pair.correct(uv1, p1, t1).ok_or(Miss::Declined)?;
            let first = touching(&pair, start, p0, reach)?;
            if (last.p - p1).length() > reach {
                return Err(Miss::Declined);
            }
            let (along, strip) =
                heading(&pair, round, &last, &first, reach, TOUCH).ok_or(Miss::Declined)?;
            let rib = march(
                &pair,
                last,
                first,
                along,
                (Land::Close, tol),
                len,
                budget,
                stop,
            )?;
            if strip.is_some_and(|s| !s.holds(a, &rib)) {
                return Err(Miss::Declined);
            }
            cubic_rib(&rib.reversed(), true).ok_or(Miss::Declined)
        }
        // two surfaces that part so slowly that they are not a thousandth of a radian apart at the
        // far end of the cut either (row PF12455: two rounds of edges that run on into each other,
        // near the size that takes the first one's strip): that end still has a direction, and the
        // march runs from it to the tangent one, each step reading the direction as finely
        (None, None) => {
            let slow = |st: &State| st.direction(chord, EFF_ZERO_SQRT);
            let (from, to, turned) = match (slow(&start), slow(&fin)) {
                (Some(t0), None) => ((uv0, p0, t0), (fin, p1), false),
                (None, Some(t1)) => ((uv1, p1, t1), (start, p0), true),
                _ => return Err(Miss::Declined),
            };
            let first = pair.correct(from.0, from.1, from.2).ok_or(Miss::Declined)?;
            let last = touching(&pair, to.0, to.1, reach)?;
            if (first.p - from.1).length() > reach {
                return Err(Miss::Declined);
            }
            let (along, strip) =
                heading(&pair, round, &first, &last, reach, EFF_ZERO_SQRT).ok_or(Miss::Declined)?;
            let rib = march(
                &pair,
                first,
                last,
                along,
                (Land::CloseSlowly, tol),
                len,
                budget,
                stop,
            )?;
            if strip.is_some_and(|s| !s.holds(a, &rib)) {
                return Err(Miss::Declined);
            }
            let rib = if turned { rib.reversed() } else { rib };
            cubic_rib(&rib, true).ok_or(Miss::Declined)
        }
    }
}

/// The rib of an end face between two ends that are both tangent ends to the march, where the
/// surfaces do cross at each, at an angle under the march's thousandth of a radian (row
/// `PF6164`: a wall round's end beside the wall's seam with a cone `1e-4` rad off it, and the
/// cone's generator crossing the round `9e-5` mm on), and where the cut is proved one branch
/// from the one end to the other ([`Branch::of`]).
///
/// It is their chord where the whole of it is proved within the tolerance of that branch
/// ([`Branch::off`]). A branch that bows farther (a parabola, its bow a quarter of its run along
/// the lean) is taken in cubic spans through places on it, along its own tangents, each proved
/// so too: as few of 1, 2, 4 .. [`MOST_SPANS`] as hold. That the rib is the one crossing, within
/// the tolerance, is proved in every mode; how far it stands off each surface is read at
/// stations, the caller's record.
///
/// # Errors
///
/// [`Miss::Exhausted`]; [`Miss::Declined`] where the ends are not such a pair or no such rib is
/// proved.
pub(crate) fn chord_between(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
    reach: f64,
    budget: &mut Budget,
) -> Result<Marched, Miss> {
    let pair = Pair {
        s: [a, b],
        dom,
        tol,
        fin: None,
        touch: None,
    };
    let [first, last] = near_tangent_ends(&pair, ends, reach).ok_or(Miss::Declined)?;
    budget.charge(1)?;
    let branch = Branch::of(&pair, &first, &last).ok_or(Miss::Declined)?;
    if let Some(m) = branch.chord(&pair, &first, &last) {
        return Ok(m);
    }
    let mut n = 1;
    while n <= MOST_SPANS {
        budget.charge(u64::from(n))?;
        if let Some(m) = branch.spans(&pair, &first, &last, n) {
            return Ok(m);
        }
        n *= 2;
    }
    Err(Miss::Declined)
}

/// The most spans [`chord_between`] takes a bowed branch in: a cubic through a parabola's ends
/// along its tangents is off it by the fourth power of its length, so 16 cut the first's
/// distance by 65536; a cut not held then is not this short crossing.
const MOST_SPANS: u32 = 16;

/// `ends` where both are tangent ends to the march and the surfaces cross at each.
fn near_tangent_ends(
    pair: &Pair<'_>,
    ends: [(Point3, [Point2; 2]); 2],
    reach: f64,
) -> Option<[State; 2]> {
    let [(p0, uv0), (p1, uv1)] = ends;
    let len = (p1 - p0).length();
    if len.is_nan() || len <= pair.tol {
        return None;
    }
    let (start, fin) = (pair.state(uv0)?, pair.state(uv1)?);
    if start.tangent(p1 - p0).is_some() || fin.tangent(p1 - p0).is_some() {
        return None;
    }
    let first = touching(pair, start, p0, reach).ok()?;
    let last = touching(pair, fin, p1, reach).ok()?;
    let along = last.p - first.p;
    first.direction(along, EFF_ZERO_SQRT)?;
    last.direction(along, EFF_ZERO_SQRT)?;
    // the far end's parameters on the start's turn of a periodic surface, as [`close`]'s
    let (ua, a) = pair.foot(0, first.uv[0], last.p)?;
    let (ub, b) = pair.foot(1, first.uv[1], last.p)?;
    let last = State {
        uv: [ua, ub],
        p: last.p,
        at: [a, b],
    };
    Some([first, last])
}

/// Where a state lies in a [`Branch`]'s axes, enclosed.
struct Place {
    c: Ivl,
    v: Ivl,
    /// Its two feet along `c` and `v`.
    feet: [[Ivl; 2]; 2],
    /// The most a foot of it stands off it along the rectangle.
    beside: f64,
    /// The most a foot stands off it along the heights.
    high: f64,
    /// The most its two feet stand off each other along the heights.
    apart: f64,
}

impl Place {
    fn of(pair: &Pair<'_>, st: &State, from: Point3, [c, v, n]: [Vec3; 3]) -> Option<Self> {
        let less = |[lo, hi]: [Point3; 2], p: Point3| {
            Vec3::new(
                Ivl::new(lo.x, hi.x).sub_ulp(Ivl::from(p.x)),
                Ivl::new(lo.y, hi.y).sub_ulp(Ivl::from(p.y)),
                Ivl::new(lo.z, hi.z).sub_ulp(Ivl::from(p.z)),
            )
        };
        // the feet's places enclosed: a zone for rounding would swamp a cut this flat
        let foot = |k: usize| {
            let uv = *st.uv.get(k)?;
            let at = pair.s.get(k)?.box_over(Extent2d::from_corners(uv, uv)?)?;
            Some(less([at.min(), at.max()], st.p))
        };
        let (a, b) = (foot(0)?, foot(1)?);
        let beside = |x| {
            Ivl::from(dot(x, c).mag())
                .add_ulp(Ivl::from(dot(x, v).mag()))
                .hi
        };
        let (ha, hb) = (dot(a, n), dot(b, n));
        let to = less([st.p; 2], from);
        let (to_c, to_v) = (dot(to, c), dot(to, v));
        let along = |x| [to_c.add_ulp(dot(x, c)), to_v.add_ulp(dot(x, v))];
        let out = Self {
            c: to_c,
            v: to_v,
            feet: [along(a), along(b)],
            beside: beside(a).max(beside(b)),
            high: ha.mag().max(hb.mag()),
            apart: ha.sub_ulp(hb).mag(),
        };
        (out.c.is_finite() && out.v.is_finite()).then_some(out)
    }
}

/// One branch of the two surfaces' cut, proved to run from one end to the other over the whole
/// span, by enclosures, no stations.
///
/// Each surface is shown to be a graph of heights along the first's normal `n` over a rectangle
/// `R` across it ([`Graph::over`]), and `g` is the one's height less the other's: the cut over
/// `R` is where `g = 0`. `R`'s side `v` runs along `g`'s gradient at the end where that is the
/// smaller, its side `c` across: a near-tangent cut may leave that end straight across the
/// chord (a parabola's vertex, where the other surface leans along a round's ruling), and over
/// `c` it still runs one way. `R` spans the ends' places along `c`, a length `L`, and along `v`,
/// `m` past each.
///
/// Let `g_v >= k > 0` over `R` (or the same negated), `-a <= g_c <= b`, and `|g| <= e` at the ends.
/// From an end, up to `R`'s far side at the end's own place and along that side by `x`, `g` is at
/// least `k m - e` less `a x` from the one end or `b (L - x)` from the other, whichever way the
/// ends stand along `v`; so nowhere on that side under `k m - e - L a b / (a + b)`, and the near side
/// has the same negated. Where that is above zero, `g` has opposite signs on the two sides and
/// one zero between them at every place along `c`: the cut over `R` is one curve from end to
/// end. Two separate cuts side by side (a plane through two generators of a cylinder, a hair
/// under its crest) have opposite gradients, and are never joined.
struct Branch {
    axes: [Vec3; 3],
    /// The first end, the axes' origin.
    from: Point3,
    graphs: [Graph; 2],
    /// `k`.
    clear: Ivl,
    /// `R` between the ends, along `c` and along `v`.
    inner: [Ivl; 2],
    /// `R` with a margin past `inner`, from a surface's first foot: where its graph is proved.
    sides: [Ivl; 2],
    /// The first end's feet, along `c` and `v`.
    start: [[Ivl; 2]; 2],
    /// The most a length in space is over its root sum of squares along the axes.
    skew: Ivl,
}

impl Branch {
    fn of(pair: &Pair<'_>, first: &State, last: &State) -> Option<Self> {
        let axes = first.cut_axes(last)?;
        let skew = skew(axes)?;
        let place = |st| Place::of(pair, st, first.p, axes);
        let (start, end) = (place(first)?, place(last)?);
        let beside = start.beside.max(end.beside);
        let apart = start.apart.max(end.apart);
        let (len, up) = (end.c, end.v);
        if beside.is_nan() || len.lo.is_nan() || len.lo <= 4.0 * beside {
            return None;
        }
        // the reach past the ends that the gradients at the ends ask for, four times over; what
        // it proves is read after
        let ([p, q], [r, s]) = (first.rise(axes)?, last.rise(axes)?);
        let least = q.abs().min(s.abs());
        // the gradient along `c` changes by `r - p` from end to end, and the box is grown past
        // them
        let past = 0.5 * (r - p).abs();
        let back = lost(past + 0.0_f64.max(-p).max(-r), past + 0.0_f64.max(p).max(r));
        let m = 4.0 * (apart + back * len.hi + 4.0 * beside * (q.abs().max(s.abs()) + 1.0)) / least;
        if !(m.is_finite() && m > 0.0) {
            return None;
        }
        // rounded out, so no less than `m` past either end
        let inner = [
            Ivl::new(0.0, len.hi),
            Ivl::new(0.0_f64.min(up.lo), 0.0_f64.max(up.hi)).add_ulp(Ivl::new(-m, m)),
        ];
        // a place and its foot each stand off the first foot's by up to `2 beside` more, and as
        // much again for a foot between the ends that stands farther off its place
        let margin = Ivl::new(-4.0 * beside, 4.0 * beside);
        let sides = inner.map(|x| x.add_ulp(margin));
        let graph = |k| Graph::over(pair, k, [first, last], axes, sides);
        let graphs = [graph(0)?, graph(1)?];
        let [a, b] = &graphs;
        let along = a.slope[0].sub_ulp(b.slope[0]);
        let clear = Ivl::from(a.slope[1].sub_ulp(b.slope[1]).mig());
        let (down, on) = (0.0_f64.max(-along.lo), 0.0_f64.max(along.hi));
        let most = off(&graphs, beside, apart)
            .add_ulp(Ivl::from(lost(down, on)).mul_ulp(Ivl::from(len.hi)));
        (clear.mul_ulp(Ivl::from(m)).lo > most.hi).then_some(Self {
            axes,
            from: first.p,
            graphs,
            clear,
            inner,
            sides,
            start: start.feet,
            skew,
        })
    }

    /// Whether both feet of `st`, at `at`, are proved on the two graphs, and the graphs' rates
    /// cover the way from each foot to `at`: the foot's parameters lie in the box the graph was
    /// proved over, on that lift, and it and `at` project into the rectangle it covers. The box
    /// maps one to one onto the plane and meets every place of the rectangle, so the foot is
    /// that place's one point of the graph. A second sheet's foot with the same projection (a
    /// cylinder's far side) is outside the box.
    fn on_graphs(&self, st: &State, at: &Place) -> bool {
        let inside = |x: [Ivl; 2], from: [Ivl; 2]| {
            x.into_iter()
                .zip(from)
                .zip(self.sides)
                .all(|((x, from), side)| {
                    let d = x.sub_ulp(from);
                    d.lo >= side.lo && d.hi <= side.hi
                })
        };
        self.graphs
            .iter()
            .zip(st.uv)
            .zip(at.feet)
            .zip(self.start)
            .all(|(((g, uv), foot), from)| {
                g.uv.contains_point(uv, 0.0) && inside(foot, from) && inside([at.c, at.v], from)
            })
    }

    /// The most the straight piece from `a` to `b`, places on `R`, stands off the branch, in
    /// space.
    ///
    /// Over the piece's run in `R`, `g` is no more than its ends' plus an eighth of its second
    /// derivative along the whole run ([`Graph::bend`]). By `g_v >= k` the branch is within
    /// that over `k` along `v`, at the same place along `c`. The height there is the piece's but
    /// for the first surface's own sag over the run, its foot's height off the piece's ends,
    /// and its slope over the step along `v`. Both places are [`Self::on_graphs`].
    fn off(&self, a: &Place, b: &Place) -> Option<Ivl> {
        let within = |p: &Place| {
            let [c, v] = self.inner;
            p.c.lo >= c.lo && p.c.hi <= c.hi && p.v.lo >= v.lo && p.v.hi <= v.hi
        };
        if !(within(a) && within(b)) {
            return None;
        }
        let run = [b.c.sub_ulp(a.c), b.v.sub_ulp(a.v)];
        let [s, t] = &self.graphs;
        let (bs, bt) = (s.bend(self.axes, run)?, t.bend(self.axes, run)?);
        let sag = |x: Ivl| Ivl::from(x.mag()).mul_ulp(Ivl::from(0.125));
        let beside = a.beside.max(b.beside);
        let g = off(&self.graphs, beside, a.apart.max(b.apart)).add_ulp(sag(bs.sub_ulp(bt)));
        let step = g.div_ulp(self.clear);
        let height = Ivl::from(a.high.max(b.high))
            .add_ulp(Ivl::from(beside).mul_ulp(s.steep()))
            .add_ulp(sag(bs))
            .add_ulp(Ivl::from(s.slope[1].mag()).mul_ulp(step));
        let most = step.add_ulp(height).mul_ulp(self.skew);
        most.is_finite().then_some(most)
    }

    /// Whether the whole of `m`, the rib through `states`, is proved within the tolerance of the
    /// branch: each span's Bezier points stand off its chord's by no less than the span does,
    /// and the chord off the branch by [`Self::off`].
    fn holds(&self, pair: &Pair<'_>, states: &[State], m: &Marched) -> Option<bool> {
        let Curve::Nurbs(curve) = &m.curve else {
            return None;
        };
        let places = states
            .iter()
            .map(|st| Place::of(pair, st, self.from, self.axes))
            .collect::<Option<Vec<_>>>()?;
        if !states
            .iter()
            .zip(&places)
            .all(|(st, at)| self.on_graphs(st, at))
        {
            return Some(false);
        }
        let mut knots: Vec<f64> = curve.knots().to_vec();
        knots.dedup();
        if knots.len() != states.len() {
            return Some(false);
        }
        for ((ps, sts), over) in places
            .windows(2)
            .zip(states.windows(2))
            .zip(knots.windows(2))
        {
            let ([a, b], [sa, sb], [lo, hi]) = (ps, sts, over) else {
                return None;
            };
            // the branch runs one way along `c`, and so must its rib
            if b.c.lo <= a.c.hi {
                return Some(false);
            }
            let points = curve.bezier_points(*lo, *hi)?;
            let last = points.len().checked_sub(1)?;
            let mut stray: f64 = 0.0;
            for (i, x) in points.iter().enumerate() {
                let f = Ivl::from(i as f64).div_ulp(Ivl::from(last as f64));
                let mut sum = Ivl::from(0.0);
                for ((x, p), q) in x
                    .iter()
                    .zip([sa.p.x, sa.p.y, sa.p.z])
                    .zip([sb.p.x, sb.p.y, sb.p.z])
                {
                    let run = Ivl::from(q).sub_ulp(Ivl::from(p));
                    let d = x.sub_ulp(Ivl::from(p)).sub_ulp(run.mul_ulp(f));
                    sum = sum.add_ulp(d.mul_ulp(d));
                }
                stray = stray.max(Ivl::new(0.0, sum.hi).sqrt_ulp().hi);
            }
            let most = self.off(a, b)?.add_ulp(Ivl::from(stray));
            if most.hi.is_nan() || most.hi > pair.tol {
                return Some(false);
            }
        }
        Some(true)
    }

    /// The straight rib from `first` to `last`, where it holds.
    fn chord(&self, pair: &Pair<'_>, first: &State, last: &State) -> Option<Marched> {
        let run = close_in(pair, first, last, 1, None)?;
        let mut rib = Rib {
            states: vec![*first],
            leads: Vec::new(),
            gap: 0.0,
            retried: false,
        };
        rib.close_with(*first, run)?;
        let m = cubic_rib(&rib, true)?;
        self.holds(pair, &rib.states, &m)?.then_some(m)
    }

    /// The rib of `n` cubic spans through places on the branch equal runs apart along `c`, along
    /// its tangents there, where it holds.
    fn spans(&self, pair: &Pair<'_>, first: &State, last: &State, n: u32) -> Option<Marched> {
        let [c, ..] = self.axes;
        let lead = |st: &State| Rate::along(st, st.direction(c, EFF_ZERO_SQRT)?);
        let mut rib = Rib {
            states: vec![*first],
            leads: Vec::new(),
            gap: 0.0,
            retried: false,
        };
        let mut from = lead(first)?;
        for i in 1..=n {
            let st = if i == n {
                *last
            } else {
                let f = f64::from(i) / f64::from(n);
                let guess = [0, 1].map(|k: usize| {
                    let (a, b) = (first.uv.get(k), last.uv.get(k));
                    a.zip(b).map(|(a, b)| a.lerp(*b, f))
                });
                let [Some(ua), Some(ub)] = guess else {
                    return None;
                };
                pair.correct([ua, ub], first.p.lerp(last.p, f), c)?
            };
            let to = lead(&st)?;
            rib.push(st, [from, to], 0.0);
            from = to;
        }
        let mut m = cubic_rib(&rib, true)?;
        let (Curve::Nurbs(curve), [Curve2::Nurbs(on_a), Curve2::Nurbs(on_b)]) = (&m.curve, &m.on)
        else {
            return None;
        };
        m.gap = pair.apart(curve, [on_a, on_b], (m.over.min(), m.over.max()), None)?;
        if m.gap.is_nan() || m.gap > pair.tol {
            return None;
        }
        self.holds(pair, &rib.states, &m)?.then_some(m)
    }
}

/// The most a vector's length is over the root sum of squares of its products with `axes`. Where
/// the axes' products with each other are off the unit matrix's by rows of at most `d` in sum,
/// the squares sum to no less than `1 - d` of the length's square, and `1 / sqrt(1 - d)` is no
/// more than `1 + d` for `d` up to a half. `None` past it.
fn skew(axes: [Vec3; 3]) -> Option<Ivl> {
    let mut most = 0.0_f64;
    for (i, a) in axes.iter().enumerate() {
        let a = Vec3::new(Ivl::from(a.x), Ivl::from(a.y), Ivl::from(a.z));
        let mut row = Ivl::from(0.0);
        for (j, b) in axes.iter().enumerate() {
            let unit = Ivl::from(if i == j { 1.0 } else { 0.0 });
            row = row.add_ulp(Ivl::from(dot(a, *b).sub_ulp(unit).mag()));
        }
        if row.hi.is_nan() || row.hi > 0.5 {
            return None;
        }
        most = most.max(row.hi);
    }
    Some(Ivl::from(1.0).add_ulp(Ivl::from(most)))
}

/// `a b / (a + b)` for `a` and `b` not negative, rounded up.
fn lost(a: f64, b: f64) -> f64 {
    if a > 0.0 && b > 0.0 {
        let (x, y) = (Ivl::from(a), Ivl::from(b));
        x.mul_ulp(y).div_ulp(x.add_ulp(y)).hi.min(a).min(b)
    } else {
        0.0
    }
}

/// The most the two heights differ at a place whose feet stand `beside` off it along the
/// rectangle and `apart` from each other along the heights.
fn off([a, b]: &[Graph; 2], beside: f64, apart: f64) -> Ivl {
    Ivl::from(apart).add_ulp(Ivl::from(beside).mul_ulp(a.steep().add_ulp(b.steep())))
}

/// A surface proved a graph of heights over a rectangle, and its rates there.
struct Graph {
    /// The parameter box it is proved over, holding the rectangle's every place once.
    uv: Extent2d,
    /// The height's rates along the rectangle's two sides, over all of it.
    slope: [Ivl; 2],
    /// The rates of the places along the rectangle's two sides, by the parameters.
    map: [[Ivl; 2]; 2],
    /// The second partials (`uu`, `uv`, `vv`), where they are enclosed.
    second: Option<[Vec3<Ivl>; 3]>,
}

impl Graph {
    /// Surface `k` as heights along `n` over the rectangle `sides`, along `c` and `v` from
    /// `ends[0]`, its reach past the ends more than their feet stand off them: `None` where not
    /// proved.
    ///
    /// Over a parameter box holding both feet the map `P` onto the rectangle's plane has its
    /// rates enclosed, their determinant clear of zero: `P` is then one to one on the box
    /// (the mean-value form of `P(x) - P(y)`). Following a straight path in the rectangle from
    /// the first foot, the parameters move by the inverse rates times the path, enclosed; that
    /// stays inside the box, so the path is followed to its end, and every place of the
    /// rectangle is met once in the box.
    fn over(
        pair: &Pair<'_>,
        k: usize,
        ends: [&State; 2],
        [c, v, n]: [Vec3; 3],
        sides: [Ivl; 2],
    ) -> Option<Self> {
        let s = pair.s.get(k)?;
        let (from, to) = (*ends[0].uv.get(k)?, *ends[1].uv.get(k)?);
        let at = ends[0].at.get(k)?;
        let point = |d: Vec3| [Ivl::from(at.su.dot(d)), Ivl::from(at.sv.dot(d))];
        // the box the rates at the first foot ask for, half as wide again and holding the
        // other foot
        let grown = |x: f64, d: Ivl, y: f64| {
            let h = 0.25 * (d.hi - d.lo);
            ((x + d.lo - h).min(y - h), (x + d.hi + h).max(y + h))
        };
        let [du, dv] = moved([point(c), point(v)], sides)?;
        let (u0, u1) = grown(from.x, du, to.x);
        let (v0, v1) = grown(from.y, dv, to.y);
        let uv = Extent2d::from_corners(Point2::new(u0, v0), Point2::new(u1, v1))?;
        let partials = Partials::over(s, uv)?;
        let rates = |d: Vec3| partials.along(d);
        let map = [rates(c)?, rates(v)?];
        let [du, dv] = moved(map, sides)?;
        let holds = |x: f64, d: Ivl, lo: f64, hi: f64| {
            let to = Ivl::from(x).add_ulp(d);
            to.lo > lo && to.hi < hi
        };
        if !(holds(from.x, du, u0, u1) && holds(from.y, dv, v0, v1)) {
            return None;
        }
        // the rectangle's places are in the box the moves reach, no wider than the one they were
        // proved in: the rates are read again there
        let reached = |x: f64, d: Ivl, y: f64| {
            let to = Ivl::from(x).add_ulp(d);
            (to.lo.min(y), to.hi.max(y))
        };
        let ((u0, u1), (v0, v1)) = (reached(from.x, du, to.x), reached(from.y, dv, to.y));
        let uv = Extent2d::from_corners(Point2::new(u0, v0), Point2::new(u1, v1))?;
        let partials = Partials::over(s, uv)?;
        let rates = |d: Vec3| partials.along(d);
        let map = [rates(c)?, rates(v)?];
        // the height's rates along the parameters, by the inverse rates of the map
        let [[cu, cv], [vu, vv]] = map;
        let det = cu.mul_ulp(vv).sub_ulp(cv.mul_ulp(vu));
        let [nu, nv] = rates(n)?;
        let slope = [
            nu.mul_ulp(vv).sub_ulp(nv.mul_ulp(vu)).div_ulp(det),
            nv.mul_ulp(cu).sub_ulp(nu.mul_ulp(cv)).div_ulp(det),
        ];
        slope.iter().all(|x| x.is_finite()).then_some(Self {
            uv,
            slope,
            map,
            second: partials.second(),
        })
    }

    /// The height's second derivative along a straight run of the rectangle, by the share of the
    /// whole `run`, over the rectangle: `None` where the second partials are not enclosed.
    ///
    /// The parameters `w` over the run move at the inverse rates times it, and the place at a
    /// constant rate. `n - h_c c - h_v v` is across both partials, so along it `S(w)''` has
    /// nothing of `w''`: it is `S_ww [w', w']` there, and with no second derivative along `c` or
    /// `v`, it is the height's.
    fn bend(&self, [c, v, n]: [Vec3; 3], run: [Ivl; 2]) -> Option<Ivl> {
        let [uu, uv, vv] = self.second?;
        let [du, dv] = moved(self.map, run)?;
        let [hc, hv] = self.slope;
        let on = |x: Vec3<Ivl>| {
            dot(x, n)
                .sub_ulp(dot(x, c).mul_ulp(hc))
                .sub_ulp(dot(x, v).mul_ulp(hv))
        };
        let cross = du.mul_ulp(dv).mul_ulp(Ivl::from(2.0));
        Some(
            on(uu)
                .mul_ulp(du.mul_ulp(du))
                .add_ulp(on(uv).mul_ulp(cross))
                .add_ulp(on(vv).mul_ulp(dv.mul_ulp(dv))),
        )
    }

    /// The most the height changes for a unit moved in the rectangle's plane, over the two
    /// sides' sum.
    fn steep(&self) -> Ivl {
        Ivl::from(self.slope[0].mag()).add_ulp(Ivl::from(self.slope[1].mag()))
    }
}

/// A surface's two partials over a parameter box, enclosed.
// one at a time, on the stack: a box for the larger would only add an allocation
#[allow(clippy::large_enum_variant)]
enum Partials<'s> {
    /// About the box's middle: the partials there, the second partials over the box, and the
    /// half sides. Its width is first order in the box, with no more than the turn itself.
    Middle {
        at: [Vec3<Ivl>; 2],
        second: [Vec3<Ivl>; 3],
        half: [Ivl; 2],
    },
    /// Over the box as the surface's form gives them: a net with a knot inside (its partials
    /// may jump there) and a surface with no second partials enclosed.
    Whole(scx_surface::AlongForm<'s>),
}

impl<'s> Partials<'s> {
    /// Over `uv`. A net is read past its domain as its end piece continued
    /// ([`Patch`], as [`scx_surface::extend`] continues it): a face cut along a generator has
    /// its net end on it, and the cut's other end lies there. `None` for a box past the
    /// domain that also holds a knot line inside it.
    fn over(s: &'s Surface, uv: Extent2d) -> Option<Self> {
        let (mut one, mut inside) = (true, true);
        if let Surface::Nurbs(n) = s {
            for (axis, x) in [
                (ParamAxis::U, uv.x_interval()),
                (ParamAxis::V, uv.y_interval()),
            ] {
                let k = n.knot_vector(axis);
                let d = k.domain();
                inside = inside && d.min() <= x.min() && x.max() <= d.max();
                let knot = |k: &f64| *k > x.min().max(d.min()) && *k < x.max().min(d.max());
                one = one && !k.knots().iter().any(knot);
            }
        }
        // no knot is inside the box, so its middle is in its one piece, but where the middle rounds
        // to the box's high side that side may be a knot: the piece is the one below it
        let mid = uv.mid();
        let side = |m: f64, lo: f64, hi: f64| {
            if lo < hi && m >= hi {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        let sides = [
            side(mid.x, uv.x_min(), uv.x_max()),
            side(mid.y, uv.y_min(), uv.y_max()),
        ];
        let jet = |u: Ivl, v: Ivl| match s {
            Surface::Nurbs(_) => Patch::at_from(s, mid, sides)?.jet_tight(u, v),
            _ => s.jet_over(Extent2d::from_corners(
                Point2::new(u.lo, v.lo),
                Point2::new(u.hi, v.hi),
            )?),
        };
        if one
            && let Some(over) = jet(
                Ivl::new(uv.x_min(), uv.x_max()),
                Ivl::new(uv.y_min(), uv.y_max()),
            )
            && let Some(at) = jet(Ivl::from(mid.x), Ivl::from(mid.y))
        {
            let half = |m: f64, lo: f64, hi: f64| {
                let h = Ivl::from(hi)
                    .sub_ulp(Ivl::from(m))
                    .hull(Ivl::from(m).sub_ulp(Ivl::from(lo)))
                    .mag();
                Ivl::new(-h, h)
            };
            return Some(Self::Middle {
                at: [at.su, at.sv],
                second: [over.suu, over.suv, over.svv],
                half: [
                    half(mid.x, uv.x_min(), uv.x_max()),
                    half(mid.y, uv.y_min(), uv.y_max()),
                ],
            });
        }
        inside.then(|| s.along_form(uv).map(Self::Whole)).flatten()
    }

    fn second(&self) -> Option<[Vec3<Ivl>; 3]> {
        match self {
            Self::Middle { second, .. } => Some(*second),
            Self::Whole(_) => None,
        }
    }

    /// The rates of `dir . S` along the two parameters over the box.
    fn along(&self, dir: Vec3) -> Option<[Ivl; 2]> {
        let dot = |x| dot(x, dir);
        match self {
            Self::Whole(f) => f.along(dir).map(|a| [a.du, a.dv]),
            Self::Middle {
                at: [su, sv],
                second: [suu, suv, svv],
                half: [hu, hv],
            } => {
                let (uu, ub, bb) = (dot(*suu), dot(*suv), dot(*svv));
                let rate =
                    |m, a: Ivl, b: Ivl| dot(m).add_ulp(a.mul_ulp(*hu)).add_ulp(b.mul_ulp(*hv));
                Some([rate(*su, uu, ub), rate(*sv, ub, bb)])
            }
        }
    }
}

/// The parameters' moves for a move of `sides` in a plane the map with rates `[[cu, cv],
/// [vu, vv]]` goes onto: `None` where the rates' determinant is not clear of zero.
fn moved([[cu, cv], [vu, vv]]: [[Ivl; 2]; 2], [c, v]: [Ivl; 2]) -> Option<[Ivl; 2]> {
    let det = cu.mul_ulp(vv).sub_ulp(cv.mul_ulp(vu));
    if !(det.is_finite() && det.mig() > 0.0) {
        return None;
    }
    let out = [
        vv.mul_ulp(c).sub_ulp(cv.mul_ulp(v)).div_ulp(det),
        cu.mul_ulp(v).sub_ulp(vu.mul_ulp(c)).div_ulp(det),
    ];
    out.iter().all(|x| x.is_finite()).then_some(out)
}

fn dot(x: Vec3<Ivl>, d: Vec3) -> Ivl {
    x.x.mul_ulp(Ivl::from(d.x))
        .add_ulp(x.y.mul_ulp(Ivl::from(d.y)))
        .add_ulp(x.z.mul_ulp(Ivl::from(d.z)))
}

fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v * (1.0 / l))
}

/// An end of a rib the caller has ruled one place with the end surface though the two
/// surfaces part there (row `PF4137`): a round run on past a vertex whose next edge bends
/// under the round's edge continued by no more than the zone ([`crate::plan::run_on_fin`]).
/// The material between them, `depth` deep and `length` long, is one place with the round's
/// support continued (12-10 (a)) and goes with the run-on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Touch {
    /// How deep the material the rib runs across is, in mm.
    pub(crate) depth: f64,
    /// How far past the vertex it runs along the round's edge continued, in mm.
    pub(crate) length: f64,
}

/// The rib of the round `a` (over `round`, its section's contact order `order`) and end
/// surface `b` between its rails' ends `ends`, where one end is a [`Touch`]: the end at which
/// the surfaces lie flatter (the smaller angle between their normals; the other end leaves
/// along a direction). Row `PF4137`.
///
/// The end surface leaves the round's support at the touch and comes back to it past the
/// material it takes off: the two surfaces' cut meets the round's rail line at the touch (the
/// section parameter at the touch's, the iso line the rail runs on) a second time, at `M`,
/// the fin's length past it, and there the cut leaves the rail line square to it, as a
/// tangent end's rib does (the section's circle lies in the end surface's tangent plane at
/// `M` to the first order). So the rib is two pieces with a corner at `M`:
/// - the foot, from the touch to `M` along the rail line, on the round exactly and off the
///   end surface by at most the material's depth (the rib's curve halfway, each surface half
///   that from it, recorded in [`Marched::gap`]);
/// - the cut, from `M` to the other end, solved section by section from `M` as a tangent
///   end's rib ([`from_tangent_end`]), on both surfaces.
///
/// The rib's curve and pcurves are one cubic each with a knot of full multiplicity at `M`,
/// [`Marched::corner`]; the caller makes the two pieces two edges at it. The rib is held
/// between its rails on the round (the section parameter between the ends' own): past the
/// rail the cut goes on off the round.
///
/// # Errors
///
/// As [`from_tangent_end`]'s, and [`Miss::Declined`] where `a` has no section parameter, the
/// touch is not the flatter end, the rail line does not come back to the end surface between
/// the ends, or the foot's fit is not within the tolerance of its points.
#[allow(clippy::too_many_arguments)]
pub(crate) fn between_touching(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    round: &Extent2d,
    order: u32,
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
    reach: f64,
    touch: Touch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marched, Miss> {
    if !(touch.depth >= 0.0 && touch.length > 0.0) {
        return Err(Miss::Declined);
    }
    let mut ends = ends;
    ends[1].1[0] = turned_to(a, ends[0].1[0], ends[1].1[0]);
    let section = section_of(a, round, ends[0].1[0], ends[1].1[0]).ok_or(Miss::Declined)?;
    let split = move |uv: Point2| {
        if section == 0 {
            (uv.x, uv.y)
        } else {
            (uv.y, uv.x)
        }
    };
    let join = move |sigma: f64, alpha: f64| {
        if section == 0 {
            Point2::new(sigma, alpha)
        } else {
            Point2::new(alpha, sigma)
        }
    };
    let mut dom = dom;
    if dom[0].is_none() {
        let d = a.domain();
        let (s0, a0) = split(ends[0].1[0]);
        let (s1, a1) = split(ends[1].1[0]);
        // along the rib, the along parameter's run is free: a period, or the whole line
        let period = if section == 0 {
            d.v.period()
        } else {
            d.u.period()
        };
        let along = match period {
            Some(p) => (a0.min(a1) - p, a0.max(a1) + p),
            None => (f64::MIN, f64::MAX),
        };
        let lo = join(s0.min(s1), along.0);
        let hi = join(s0.max(s1), along.1);
        dom[0] = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y);
        if dom[0].is_none() {
            return Err(Miss::Declined);
        }
    }
    let pair = Pair {
        s: [a, b],
        dom,
        tol,
        fin: None,
        touch: None,
    };
    let start = pair.state(ends[0].1).ok_or(Miss::Declined)?;
    let fin = pair.state(ends[1].1).ok_or(Miss::Declined)?;
    let flat = |s: &State| s.turn().map(Vec3::length);
    let k = match (flat(&start), flat(&fin)) {
        (Some(x), Some(y)) if x <= y => 0,
        (Some(_), Some(_)) => 1,
        _ => return Err(Miss::Declined),
    };
    let [(p_t, at_t), (p_o, at_o)] = if k == 0 { ends } else { [ends[1], ends[0]] };
    touching(&pair, if k == 0 { start } else { fin }, p_t, reach)?;
    let (sigma, alpha_t) = split(at_t[0]);
    let (_, alpha_o) = split(at_o[0]);
    budget.charge(1)?;
    stop.check()?;
    let m = rail_meets(&pair, sigma, alpha_t, alpha_o, at_t[1], touch, &join)?;
    let (_, alpha_m) = split(m.uv[0]);
    // the cut, from `M` (its tangent end) to the other end
    let cut = from_tangent_end_at(
        a,
        b,
        dom,
        round,
        order,
        [(m.p, m.uv), (p_o, at_o)],
        tol,
        reach,
        0.0,
        Some(0),
        budget,
        stop,
    )?;
    let foot = foot_run(
        &pair, sigma, alpha_t, alpha_m, at_t[1], p_t, &m, &join, budget, stop,
    )?;
    let (Curve::Nurbs(c3), [Curve2::Nurbs(cf), Curve2::Nurbs(ce)]) = (&cut.curve, &cut.on) else {
        return Err(Miss::Declined);
    };
    // each piece on its own length (its control polygon's), so that the rib's parameter
    // runs at about its speed in space on both sides of the corner
    let (lf, lc) = (polygon(&foot.0), polygon(c3));
    let (Some(j3), Some(jf), Some(je)) = (
        joined(&foot.0, c3, lf, lc),
        joined(&foot.1, cf, lf, lc),
        joined(&foot.2, ce, lf, lc),
    ) else {
        return Err(Miss::Declined);
    };
    let corner = lf;
    let (j3, jf, je, corner) = if k == 0 {
        (j3, jf, je, corner)
    } else {
        let d = j3.domain();
        let back = d.min() + d.max() - corner;
        (j3.reversed(), jf.reversed(), je.reversed(), back)
    };
    Ok(Marched {
        over: j3.domain(),
        curve: Curve::Nurbs(Arc::new(j3)),
        on: [Curve2::Nurbs(Arc::new(jf)), Curve2::Nurbs(Arc::new(je))],
        gap: cut.gap.max(foot.3),
        tangent_end: true,
        owed: None,
        standoff: None,
        corner: Some(corner),
    })
}

/// The side of its tangent the rib leaves `from` on toward `to`, the other end, both
/// corrected onto the two surfaces, and the strip of the round it must keep to (row PF5466,
/// review CAA1). Decided once, at the start, from the geometry:
///
/// - without a round box, or where its section parameter is not read ([`section_of`]), the
///   side of the displacement `to.p - from.p` (the pin's two-point trace,
///   `two_pnts_intersection`, heads along the chord too), and no strip;
/// - else the strip is the band of the round's section parameter between the ends, `from`'s
///   rail and `to`'s ([`Strip`]), and the side is the one whose first step, the march's own
///   (a 32nd of the chord's length), corrected onto both surfaces in the plane across it,
///   lands inside its bounded domains and in the strip within the positional allowance
///   `allow`. Where exactly one side does, that side: a rib leaves a rail into the band
///   between the rails, never out of it (row PF5466: a bore's rim round ended by a screw
///   blade's helicoid flank, whose cut leaves the rail nearly square to the chord, its
///   chord side the tube's long way round). Where both sides do (the cut runs along the
///   rail there and leaves it later) or neither does, the chord's side, as before.
///
/// The step decides by where the cut is a step on, not by its rate at the start, so a cut
/// that follows a rail and turns into the band later keeps its side however small its first
/// rate is. `None` where the surfaces touch at `from`: the sine of the angle they cross at there is
/// no more than `least`.
fn heading(
    pair: &Pair<'_>,
    round: Option<&Extent2d>,
    from: &State,
    to: &State,
    allow: f64,
    least: f64,
) -> Option<(Vec3, Option<Strip>)> {
    let chord = to.p - from.p;
    let t = from.direction(chord, least)?;
    let (Some(round), Some(a)) = (round, pair.s.first().copied()) else {
        return Some((t, None));
    };
    let Some(strip) = Strip::of(a, round, from, to, allow) else {
        return Some((t, None));
    };
    let h = chord.length() / 32.0;
    let lands = |d: Vec3| {
        pair.correct(from.uv, from.p + d * h, d)
            .is_some_and(|st| strip.within(a, &st))
    };
    let back = t * -1.0;
    Some(if !lands(t) && lands(back) {
        (back, Some(strip))
    } else {
        (t, Some(strip))
    })
}

/// The way the curve of `a` and `b` leaves `ends[0]` into the band of the round `a` between its
/// rails, `round`, on its way to `ends[1]` ([`heading`], for a trace of another kind): `None` where
/// no band is read, or an end has no state, and the chord is all there is to go by.
pub(crate) fn way_into(
    [a, b]: [&Surface; 2],
    dom: [Option<Extent2d>; 2],
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
    reach: f64,
    round: &Extent2d,
) -> Option<Vec3> {
    let pair = Pair {
        s: [a, b],
        dom,
        tol,
        fin: None,
        touch: None,
    };
    let [(_, from), (_, to)] = ends;
    let (from, to) = (pair.state(from)?, pair.state(to)?);
    let (way, strip) = heading(&pair, Some(round), &from, &to, reach, TOUCH)?;
    strip.map(|_| way)
}

/// The band a rib of a round keeps to (review CAA1): the round's section parameter `k`
/// between the rails its two ends stand on, `lo` at the start's and `hi` at the far end's,
/// unwrapped there, and the allowance across it, in parameter.
///
/// On a periodic section parameter the far end is read on the start's turn, the short way:
/// that holds only for a section known to span less than half a turn, a cylinder's or a
/// torus's circular round, whose section is the minor arc between its rails
/// (`scx_surface::blend::section`'s `circle`). Any other periodic section parameter, or ends
/// half a turn apart within the allowance (either way round is as short), reads no strip.
#[derive(Debug, Clone, Copy)]
struct Strip {
    k: usize,
    lo: f64,
    hi: f64,
    /// The allowance in parameter: the positional allowance over the section's speed at
    /// the start.
    slack: f64,
}

impl Strip {
    fn of(a: &Surface, round: &Extent2d, from: &State, to: &State, allow: f64) -> Option<Self> {
        let f0 = *from.uv.first()?;
        let f1 = turned_to(a, f0, *to.uv.first()?);
        let k = section_of(a, round, f0, f1)?;
        let e = from.at.first()?;
        let (lo, hi, speed) = if k == 0 {
            (f0.x, f1.x, e.su.length())
        } else {
            (f0.y, f1.y, e.sv.length())
        };
        if speed.is_nan() || speed <= 0.0 {
            return None;
        }
        let slack = allow / speed;
        // both ends on one rail: no band between rails to keep to
        if (hi - lo).abs() <= slack {
            return None;
        }
        if let Some(p) = Self::period(a, k) {
            let circular = matches!(a, Surface::Cylinder(_) | Surface::Torus(_));
            if !circular || ((hi - lo).abs() - 0.5 * p).abs() <= slack {
                return None;
            }
        }
        Some(Self { k, lo, hi, slack })
    }

    fn period(a: &Surface, k: usize) -> Option<f64> {
        let d = a.domain();
        if k == 0 { d.u.period() } else { d.v.period() }
    }

    /// `x`, the section parameter of a point, on the turn nearest `near`.
    fn unwrapped(&self, a: &Surface, x: f64, near: f64) -> f64 {
        Self::period(a, self.k).map_or(x, |p| x + p * ((near - x) / p).round())
    }

    fn section(&self, st: &State) -> Option<f64> {
        st.uv
            .first()
            .map(|uv| if self.k == 0 { uv.x } else { uv.y })
    }

    /// Whether `x` (unwrapped) lies in the band within the slack.
    fn holds_at(&self, x: f64) -> bool {
        let (lo, hi) = if self.lo <= self.hi {
            (self.lo, self.hi)
        } else {
            (self.hi, self.lo)
        };
        x >= lo - self.slack && x <= hi + self.slack
    }

    /// Whether the point `st`, a step from the start, lies in the band.
    fn within(&self, a: &Surface, st: &State) -> bool {
        self.section(st)
            .is_some_and(|x| self.holds_at(self.unwrapped(a, x, self.lo)))
    }

    /// Whether the rib's pcurve on the round ([`Rib::uv_along`]), its section parameter
    /// unwrapped reading by reading from the start, stays in the band and ends on the far
    /// rail's own copy, not on another turn.
    fn holds(&self, a: &Surface, rib: &Rib) -> bool {
        let Some(along) = rib.uv_along(0) else {
            return false;
        };
        let mut at = self.lo;
        for uv in along {
            let x = if self.k == 0 { uv.x } else { uv.y };
            at = self.unwrapped(a, x, at);
            if !self.holds_at(at) {
                return false;
            }
        }
        (at - self.hi).abs() <= self.slack
    }
}

/// The section parameter of the round `a` over `round` (0 or 1), from the ends' parameters
/// on it `f0` and `f1` (the second on the first's turn): a cylinder's first, a torus's
/// second, and of any other the one across which the ends lie on the two sides of `round`.
/// An end is on a side within a millionth, and never farther off it than a quarter of the way to
/// the other: in a direction shorter than that an end in the middle is on neither.
pub(crate) fn section_of(a: &Surface, round: &Extent2d, f0: Point2, f1: Point2) -> Option<usize> {
    let across = |x: f64, y: f64, lo: f64, hi: f64| {
        let width = (hi - lo).abs();
        let slack = (1e-6 * width.max(1.0)).min(0.25 * width);
        ((x - lo).abs() <= slack && (y - hi).abs() <= slack)
            || ((x - hi).abs() <= slack && (y - lo).abs() <= slack)
    };
    if matches!(a, Surface::Cylinder(_)) {
        Some(0)
    } else if matches!(a, Surface::Torus(_)) {
        Some(1)
    } else if across(f0.x, f1.x, round.x_min(), round.x_max()) {
        Some(0)
    } else if across(f0.y, f1.y, round.y_min(), round.y_max()) {
        Some(1)
    } else {
        None
    }
}

/// `M` of [`between_touching`]: where the round's rail line through the touch (section
/// parameter `sigma`, from `alpha_t` toward the other end's `alpha_o`) comes back to the end
/// surface past the material the touch runs across. The line's signed distance from the end
/// surface has one sign over that material (read `touch.length` past the touch, halved
/// toward it until it has) and the other at `alpha_o`; `M` is the zero between, by
/// bisection. `guess` is the touch's parameters on the end surface.
fn rail_meets(
    pair: &Pair<'_>,
    sigma: f64,
    alpha_t: f64,
    alpha_o: f64,
    guess: Point2,
    touch: Touch,
    join: &dyn Fn(f64, f64) -> Point2,
) -> Result<State, Miss> {
    // the signed distance of the line at `alpha` from the end surface, with its feet
    let off = |alpha: f64, guess: Point2| -> Option<(f64, State)> {
        let on = join(sigma, alpha);
        let ea = pair.eval(0, on)?;
        let (uv, eb) = pair.nearest(1, guess, ea.p)?;
        let n = eb.su.cross(eb.sv);
        let len = n.length();
        if len.is_nan() || len <= 0.0 {
            return None;
        }
        let st = State {
            uv: [on, uv],
            p: ea.p.midpoint(eb.p),
            at: [ea, eb],
        };
        Some(((ea.p - eb.p).dot(n) / len, st))
    };
    let (beyond, _) = off(alpha_o, guess).ok_or(Miss::Declined)?;
    if beyond.is_nan() || beyond == 0.0 {
        return Err(Miss::Declined);
    }
    // the touch's length in the along parameter, from the line's speed at the touch
    let speed = {
        let e = pair.eval(0, join(sigma, alpha_t)).ok_or(Miss::Declined)?;
        let (s0, s1) = (e.su.length(), e.sv.length());
        if join(0.0, 1.0).x == 0.0 { s1 } else { s0 }
    };
    if speed.is_nan() || speed <= 0.0 {
        return Err(Miss::Declined);
    }
    let way = (alpha_o - alpha_t).signum();
    let mut step = way * touch.length / speed;
    let mut inside = None;
    for _ in 0..16 {
        let alpha = alpha_t + 0.5 * step;
        if (alpha - alpha_t) * (alpha_o - alpha) > 0.0
            && let Some((d, _)) = off(alpha, guess)
            && d * beyond < 0.0
        {
            inside = Some(alpha);
            break;
        }
        step *= 0.5;
    }
    let mut lo = inside.ok_or(Miss::Declined)?;
    let mut hi = alpha_o;
    let mut at = guess;
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if !(mid != lo && mid != hi) {
            break;
        }
        let (d, st) = off(mid, at).ok_or(Miss::Declined)?;
        at = st.uv[1];
        if d * beyond < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let (_, st) = off(hi, at).ok_or(Miss::Declined)?;
    let [ea, eb] = st.at;
    if (ea.p - eb.p).length() > 1e-2 * pair.tol {
        return Err(Miss::Declined);
    }
    Ok(st)
}

/// The foot of [`between_touching`]: from the touch (`alpha_t`) to `m` along the rail line
/// (section parameter `sigma`), as cubics on `t` in `[0, 1]` in space, on the round and on
/// the end surface, and the largest distance of the curve from either surface. Each station
/// is the line's point and its foot on the end surface, the curve halfway between; the
/// spans are doubled from 8 to [`MAX_SPANS`] until each span's middle is within `tol` of the
/// exact one. The curve starts at the touch as given, `p_t`, and ends at `m`.
#[allow(clippy::too_many_arguments)]
fn foot_run(
    pair: &Pair<'_>,
    sigma: f64,
    alpha_t: f64,
    alpha_m: f64,
    guess: Point2,
    p_t: Point3,
    m: &State,
    join: &dyn Fn(f64, f64) -> Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(NurbsCurve<3>, NurbsCurve<2>, NurbsCurve<2>, f64), Miss> {
    let station = |alpha: f64, guess: Point2| -> Option<State> {
        let on = join(sigma, alpha);
        let ea = pair.eval(0, on)?;
        let (uv, eb) = pair.nearest(1, guess, ea.p)?;
        Some(State {
            uv: [on, uv],
            p: ea.p.midpoint(eb.p),
            at: [ea, eb],
        })
    };
    let tol = pair.tol;
    let mut spans = 8_u32;
    while spans as usize <= MAX_SPANS {
        budget.charge(u64::from(spans))?;
        stop.check()?;
        let mut at: Vec<State> = Vec::with_capacity(spans as usize + 1);
        let mut g = guess;
        for j in 0..=spans {
            let f = f64::from(j) / f64::from(spans);
            let st = if j == spans {
                *m
            } else {
                let mut st = station(alpha_t + (alpha_m - alpha_t) * f, g).ok_or(Miss::Declined)?;
                // the touch is the rail's end as given
                if j == 0 {
                    st.p = p_t;
                }
                st
            };
            g = st.uv[1];
            at.push(st);
        }
        let ts: Vec<f64> = (0..=spans)
            .map(|j| f64::from(j) / f64::from(spans))
            .collect();
        let xyz: Vec<[f64; 3]> = at.iter().map(|s| [s.p.x, s.p.y, s.p.z]).collect();
        let fil: Vec<[f64; 2]> = at.iter().map(|s| [s.uv[0].x, s.uv[0].y]).collect();
        let end: Vec<[f64; 2]> = at.iter().map(|s| [s.uv[1].x, s.uv[1].y]).collect();
        let (Some(c3), Some(cf), Some(ce)) = (cubic(&xyz, &ts), cubic(&fil, &ts), cubic(&end, &ts))
        else {
            return Err(Miss::Declined);
        };
        // each span's middle against the exact station there, and the pcurves against the
        // curve in space all along
        let mut gap: f64 = 0.0;
        let mut fits = true;
        for (w, s0) in ts.windows(2).zip(&at) {
            let [t0, t1] = w else {
                return Err(Miss::Declined);
            };
            let t = 0.5 * (t0 + t1);
            let exact =
                station(alpha_t + (alpha_m - alpha_t) * t, s0.uv[1]).ok_or(Miss::Declined)?;
            let (Ok(q3), Ok(qf), Ok(qe)) = (
                c3.point(t, Approach::Above),
                cf.point(t, Approach::Above),
                ce.point(t, Approach::Above),
            ) else {
                return Err(Miss::Declined);
            };
            let (Some(on_a), Some(on_b)) = (
                pair.eval(0, Point2::new(qf[0], qf[1])),
                pair.eval(1, Point2::new(qe[0], qe[1])),
            ) else {
                return Err(Miss::Declined);
            };
            let [xa, xb] = exact.at;
            let d = (Point3::new(q3[0], q3[1], q3[2]) - exact.p)
                .length()
                .max((on_a.p - xa.p).length())
                .max((on_b.p - xb.p).length());
            if d.is_nan() || d > tol {
                fits = false;
                break;
            }
            let apart = pair
                .apart(&c3, [&cf, &ce], (*t0, *t1), None)
                .ok_or(Miss::Declined)?;
            gap = gap.max(apart);
        }
        if fits {
            return Ok((c3, cf, ce, gap));
        }
        spans *= 2;
    }
    Err(Miss::Declined)
}
/// `uv` on the turn of `to` of each periodic parameter of `s`.
pub(crate) fn turned_to(s: &Surface, to: Point2, uv: Point2) -> Point2 {
    let d = s.domain();
    let turn = |p: Option<f64>, to: f64, x: f64| p.map_or(x, |p| x + p * ((to - x) / p).round());
    Point2::new(
        turn(d.u.period(), to.x, uv.x),
        turn(d.v.period(), to.y, uv.y),
    )
}

/// The cubic `a` on `[0, la]` then `b` on `[la, la + lb]` (each taken there from its own
/// domain, affinely), `b` from `a`'s last point: one curve with a knot of full multiplicity
/// (a corner) where they meet. `None` unless both are non-rational clamped cubics on domains
/// of some length and `la`, `lb` are lengths.
fn joined<const N: usize>(
    a: &NurbsCurve<N>,
    b: &NurbsCurve<N>,
    la: f64,
    lb: f64,
) -> Option<NurbsCurve<N>> {
    if a.degree() != 3 || b.degree() != 3 || a.is_rational() || b.is_rational() {
        return None;
    }
    let (da, db) = (a.domain(), b.domain());
    if !(la > 0.0 && lb > 0.0 && da.length() > 0.0 && db.length() > 0.0) {
        return None;
    }
    let on_a = |x: f64| (x - da.min()) / da.length() * la;
    let on_b = |x: f64| la + (x - db.min()) / db.length() * lb;
    let (ka, kb) = (a.knots(), b.knots());
    let mut knots: Vec<f64> = ka
        .get(..ka.len().checked_sub(1)?)?
        .iter()
        .map(|&x| on_a(x))
        .collect();
    knots.extend(kb.get(4..)?.iter().map(|&x| on_b(x)));
    let mut points = a.points().to_vec();
    points.extend_from_slice(b.points().get(1..)?);
    NurbsCurve::new(KnotVector::new(3, knots).ok()?, points, None).ok()
}

/// The length of `c`'s control polygon: at least its own.
fn polygon(c: &NurbsCurve<3>) -> f64 {
    c.points()
        .windows(2)
        .map(|w| match w {
            [p, q] => Vec3::new(q[0] - p[0], q[1] - p[1], q[2] - p[2]).length(),
            _ => 0.0,
        })
        .sum()
}

/// The most spans [`from_tangent_end`] solves its rib at: from 8, halved (the pin's).
const MAX_SPANS: usize = 1024;

/// The most Newton steps one section's point takes (the pin's).
const SECTION_STEPS: usize = 40;

/// Which of `ends` (each a point and its feet on `a` and `b`) is the tangent end of the round
/// `a` and end surface `b`, where the other is not, and the sine of the angle between the
/// surfaces' unit normals there: within [`State::tangent`]'s thousandth of a radian, as
/// [`from_tangent_end`] reads its ends.
/// `None` where neither or both are, the ends coincide within `4 tol`, or a surface has no
/// normal at a foot. Read before any cut, so a tangent end's rib is solved from it and never
/// intersected into it (the pin's `calc_fillet_int_side_face` at a tangent end, WR-600).
pub(crate) fn tangent_end(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
) -> Option<(usize, f64)> {
    let pair = Pair {
        s: [a, b],
        dom,
        tol,
        fin: None,
        touch: None,
    };
    let [(p0, uv0), (p1, uv1)] = ends;
    let chord = p1 - p0;
    let len = chord.length();
    if len.is_nan() || len <= 4.0 * tol {
        return None;
    }
    let (start, fin) = (pair.state(uv0)?, pair.state(uv1)?);
    start.turn()?;
    fin.turn()?;
    let sine = |s: &State| s.turn().map_or(f64::NAN, Vec3::length);
    match (start.tangent(chord), fin.tangent(chord)) {
        (None, Some(_)) => Some((0, sine(&start))),
        (Some(_), None) => Some((1, sine(&fin))),
        _ => None,
    }
}

/// The rib of the round `a` and end surface `b` from `ends[0]` to `ends[1]` where one end
/// is a tangent end (the two surfaces touch there; the flatter one, where both normals' angles
/// are under the limit), solved section by section from that
/// end outward and never marched into it: the pin's `tangent_end_rib` (WR-600, row
/// `PT11d`). The section parameter `sigma` of `a` is the one its circles run by: a
/// cylinder's first, a torus's second, and of any other the one across which the ends lie on
/// the two sides of `round`, its domain. Each other end is read on the tangent end's turn of
/// a periodic surface. With `k` = `order`, the section's order of contact with its faces
/// ([`contact_order`]), the rib leaves the tangent end as `alpha ~ s^(k/2)` (`s` the share of
/// the section from the tangent end), so it is taken at `s = t` for an even `k` and `s = t^2`
/// for an odd one, in which `alpha` is analytic in the rib's parameter `t` (the pin's
/// `tangent_end_rib_with`), each station's point
/// exact (`section_point`, Newton on the along parameter and `b`'s uv). The three curves
/// (on `t` in `[0, 1]`: in space, on `a`, on `b`) interpolate the stations' points by
/// cubics, with the exact derivative at the end away from the tangent one
/// ([`other_end_rate`]), the spans doubled from 8 to [`MAX_SPANS`] until each span's middle on each
/// curve is within `tol` of the exact point there, and either pcurve at [`PARTS`] parts of the
/// span of the one in space. For an odd `k` past 1 the curves have zero speed at the tangent
/// end (the fork's tangency-labs/smlib@cd47efd): their first derivative there is zero and their
/// second the exact `2 (s1 - s0) dX/ds` ([`zero_speed_ends`]), and only the spans off the rib
/// are halved, as at a knee. The rib is sampled: those readings are its gap, not a proof.
///
/// # Errors
///
/// [`Miss::Exhausted`] and [`Miss::Stopped`] as the budget and `stop` say; else
/// [`Miss::Declined`] where neither end is a tangent end, an end is off either
/// surface by more than `reach`, no parameter of `a` is the section's or the ends lie on one
/// section,
/// the rib does not reach its other end, or no station count gives it within `tol`; for a
/// zero-speed rib also where the end surface is singular at the tangent end (the pin's
/// `TangentEndSingular`) or the round's section leaves its tangent plane there.
#[allow(clippy::too_many_arguments)]
pub(crate) fn from_tangent_end(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    round: &Extent2d,
    order: u32,
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
    reach: f64,
    allow: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marched, Miss> {
    from_tangent_end_at(
        a, b, dom, round, order, ends, tol, reach, allow, None, budget, stop,
    )
}

/// [`from_tangent_end`], the tangent end `ends[k]` where `tangent` is `Some(k)` (a
/// [`Touch`]'s `M`, [`between_touching`]), however far its normals stand apart.
#[allow(clippy::too_many_arguments)]
fn from_tangent_end_at(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    round: &Extent2d,
    order: u32,
    ends: [(Point3, [Point2; 2]); 2],
    tol: f64,
    reach: f64,
    allow: f64,
    tangent: Option<usize>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marched, Miss> {
    let pair = Pair {
        s: [a, b],
        dom,
        tol,
        fin: None,
        touch: None,
    };
    let [(p0, uv0), (p1, uv1)] = ends;
    let chord = p1 - p0;
    let len = chord.length();
    if len.is_nan() || len <= 4.0 * tol {
        return Err(Miss::Declined);
    }
    let start = pair.state(uv0).ok_or(Miss::Declined)?;
    let fin = pair.state(uv1).ok_or(Miss::Declined)?;
    let reverse = match (tangent, start.tangent(chord), fin.tangent(chord)) {
        (Some(k), _, _) => k == 1,
        (None, None, Some(_)) => false,
        (None, Some(_), None) => true,
        // a rib so short that the surfaces have hardly turned apart at its other end (row
        // `PF947`): the flatter end is the tangent one, and the stations and the gap say
        // whether the rib is one
        (None, None, None) => {
            let (Some(a), Some(b)) = (start.turn(), fin.turn()) else {
                return Err(Miss::Declined);
            };
            b.length() < a.length()
        }
        (None, Some(_), Some(_)) => return Err(Miss::Declined),
    };
    let (tan, other, p_tan, p_other) = if reverse {
        (fin, start, p1, p0)
    } else {
        (start, fin, p0, p1)
    };
    touching(&pair, other, p_other, reach)?;
    // the tangent end on both surfaces, or on the round with the end surface standing off it
    // by a standoff the model allows ([`Standoff`]): which rib is decided here, from the
    // tangent end's feet, before any is solved. (The pin solves the rib of the surfaces as
    // they are first and takes the standoff's where that is not certified; its end check
    // refuses that rib wherever the end surface stands off past the tolerance, where scx
    // takes the standoff's at once, and scx keeps the plain rib within it.)
    let standoff = match touching(&pair, tan, p_tan, reach) {
        Ok(_) => None,
        Err(miss) => {
            let [on_a, _] = tan.at;
            let on_round = (on_a.p - p_tan).length() <= tol
                && pair.inside(0, tan.uv[0])
                && pair.inside(1, tan.uv[1]);
            if !on_round {
                return Err(miss);
            }
            Some(Standoff::at(&pair, order, p_tan, tan.uv[1], allow).ok_or(miss)?)
        }
    };
    // the other end on the tangent end's turn of a periodic surface (a round's section and the
    // piece of its end are each less than half a turn)
    let turned = |k: usize, to: Point2, uv: Point2| -> Point2 {
        let Some(d) = pair.s.get(k).map(|s| s.domain()) else {
            return uv;
        };
        let near =
            |p: Option<f64>, to: f64, x: f64| p.map_or(x, |p| x + p * ((to - x) / p).round());
        Point2::new(
            near(d.u.period(), to.x, uv.x),
            near(d.v.period(), to.y, uv.y),
        )
    };
    let f0 = tan.uv[0];
    let f1 = turned(0, f0, other.uv[0]);
    // an analytic round's box is wider than its rails: its section is the circle it turns by
    let section = section_of(a, round, f0, f1).ok_or(Miss::Declined)?;
    let split = |uv: Point2| {
        if section == 0 {
            (uv.x, uv.y)
        } else {
            (uv.y, uv.x)
        }
    };
    let ((sigma0, alpha0), (sigma1, alpha1)) = (split(f0), split(f1));
    if (alpha1 - alpha0).abs() <= 1e-6 * alpha0.abs().max(1.0) {
        return Err(Miss::Declined);
    }
    let on_round = |sigma: f64, alpha: f64| {
        if section == 0 {
            Point2::new(sigma, alpha)
        } else {
            Point2::new(alpha, sigma)
        }
    };
    let odd = order % 2 == 1;
    let zero_speed = odd && order > 1;
    // perf: the pin's settling of every rib's points on faces it encloses, a few Newton
    // steps per station past the residual stop ([`settled`], [`encloses`])
    let enclosed = pair.s.iter().all(|s| encloses(s));
    let end0 = tan.uv[1];
    let end1 = turned(1, end0, other.uv[1]);
    // a section that leaves its end across the end surface at a small angle: a chamfer's
    // section map without a knee, a round's knee halved where it is off (the pin's
    // `transverse_start`, #24070; for contact order 1 or 2, and not for a zero-speed rib)
    let slant = if zero_speed || standoff.is_some() {
        None
    } else {
        transverse_start(
            &pair,
            section,
            order,
            f0,
            end0,
            sigma1 - sigma0,
            alpha1 - alpha0,
        )
    };
    let lin = slant.map_or(0.0, |s| s.sigma_lin);
    // an odd order leaves the tangent end as `alpha ~ s^(k/2)`: `s = t^2` makes it analytic
    // in `t` (the pin's), and for a chamfer crossing at a slant `s = t (lin + (1 - lin) t)`
    let share = |t: f64| {
        if !odd {
            t
        } else if lin > 0.0 {
            t * (lin + (1.0 - lin) * t)
        } else {
            t * t
        }
    };
    let sigma_at = |t: f64| sigma0 + (sigma1 - sigma0) * share(t);
    // the exact point at `t` from a guess, on the other end's side of the tangent end
    // a zero-speed rib's points, and every rib's on enclosed faces, settled ([`settled`])
    let solve = |t: f64, alpha: f64, uv: Point2| {
        let sigma = sigma_at(t);
        let shift = standoff.map(|s| s.shift(t));
        section_point(&pair, section, sigma, alpha, uv, shift)
            .map(|p| {
                if zero_speed || enclosed {
                    settled(&pair, section, sigma, p, shift)
                } else {
                    p
                }
            })
            .filter(|&(x, _, _)| (x - alpha0) * (alpha1 - alpha0) > 0.0)
    };
    // only the spans off the rib are halved, not every span, at a knee
    let knee = slant.is_some_and(|s| s.adaptive);
    // a zero-speed rib's end conditions at the tangent end, and its spans halved where off
    let start = if zero_speed {
        let (d3, df, de) =
            zero_speed_ends(&pair, section, sigma1 - sigma0, f0, end0).ok_or(Miss::Declined)?;
        Some((Lead::Zero(d3), Lead::Zero(df), Lead::Zero(de)))
    } else if tangent.is_some() {
        // a touch's M, where the surfaces cross at the fin's slant: the rib leaves it along
        // their tangent planes' crossing (the section moving at its rate, the along parameter
        // not at all: the cut leaves the rail line square) and turns there as the crossing
        // does, the fit's first and second derivatives, so that its corner at M is the
        // crossing's, not the fit's (the plan's step reads that corner's radius,
        // [`crate::plan::Reach`])
        let ((a3, b3), (af, bf), (ae, be)) =
            crossing_jet(&pair, section, sigma1 - sigma0, f0, end0).ok_or(Miss::Declined)?;
        Some((
            Lead::Turning(a3, b3),
            Lead::Turning(af, bf),
            Lead::Turning(ae, be),
        ))
    } else {
        None
    };
    let adaptive = knee || zero_speed;
    // the stations' t, from the tangent end outward: from 8 even spans, halved
    let mut ts: Vec<f64> = (0..=8u32).map(|j| f64::from(j) / 8.0).collect();
    // a zero-speed rib's stations, kept from one count to the next with the exact midpoints
    // of the spans off the rib put between them (the pin's: the stations follow the rib's own
    // smoothness in `t`, and none is solved again from a guess carried past its neighbours)
    let mut kept: Option<Vec<(f64, f64, Point2, Point3)>> = None;
    while ts.len() - 1 <= MAX_SPANS {
        let spans = ts.len() - 1;
        budget.charge(spans as u64)?;
        stop.check()?;
        // the stations: (t, alpha, b's uv, point)
        let mut at: Vec<(f64, f64, Point2, Point3)> = kept
            .take()
            .unwrap_or_else(|| vec![(0.0, alpha0, end0, p_tan)]);
        let mut unsolved = None;
        for (j, &t) in ts.iter().enumerate().skip(at.len()) {
            // guess: the chord to the other end first, then the last two carried on
            let (alpha, uv) = if j == spans {
                (alpha1, end1)
            } else if let [.., (t2, a2, e2, _), (t1, a1, e1, _)] = at.as_slice() {
                // (`r` is 1 on even spans)
                let r = (t - t1) / (t1 - t2);
                let on = |x1: f64, x2: f64| (1.0 + r) * x1 - r * x2;
                (on(*a1, *a2), Point2::new(on(e1.x, e2.x), on(e1.y, e2.y)))
            } else {
                (
                    alpha0 + (alpha1 - alpha0) * t,
                    Point2::new(
                        end0.x + (end1.x - end0.x) * t,
                        end0.y + (end1.y - end0.y) * t,
                    ),
                )
            };
            let Some((x, e, q)) = solve(t, alpha, uv) else {
                unsolved = Some(j - 1);
                break;
            };
            at.push((t, x, e, q));
        }
        if let Some(j) = unsolved {
            if !halve(&mut ts, knee.then_some(&[j][..])) {
                break;
            }
            continue;
        }
        let last = at.last_mut().ok_or(Miss::Declined)?;
        if (last.3 - p_other).length() > reach {
            return Err(Miss::Declined);
        }
        last.3 = p_other;
        let xyz: Vec<[f64; 3]> = at.iter().map(|s| [s.3.x, s.3.y, s.3.z]).collect();
        let fil: Vec<[f64; 2]> = at
            .iter()
            .map(|s| {
                let q = on_round(sigma_at(s.0), s.1);
                [q.x, q.y]
            })
            .collect();
        let end: Vec<[f64; 2]> = at.iter().map(|s| [s.2.x, s.2.y]).collect();
        let Some((d3, df, de)) = at.last().and_then(|&(t, x, e, _)| {
            let on = on_round(sigma_at(t), x);
            // (ds/dt at t = 1: 2 where s = t^2, 2 - lin where s = t (lin + (1 - lin) t))
            let rate = (sigma1 - sigma0) * if odd { 2.0 - lin } else { 1.0 };
            other_end_rate(&pair, section, rate, on, e)
        }) else {
            return Err(Miss::Declined);
        };
        let (Some(c3), Some(cf), Some(ce)) = (
            cubic_to(&xyz, &ts, start.map(|z| z.0), d3),
            cubic_to(&fil, &ts, start.map(|z| z.1), df),
            cubic_to(&end, &ts, start.map(|z| z.2), de),
        ) else {
            return Err(Miss::Declined);
        };
        // each span's middle on each curve against the exact point there: the spans off the
        // rib (all of them at a knee, else the first)
        let mut gap: f64 = 0.0;
        let mut off: Vec<usize> = Vec::new();
        // the exact midpoints of the spans off the rib (a zero-speed rib's, kept)
        let mut mids: Vec<(usize, (f64, f64, Point2, Point3))> = Vec::new();
        let midpoint = |i: usize| {
            let [(t0, a0, e0, _), (t1, a1, e1, _)] = at.get(i..i + 2)? else {
                return None;
            };
            let t = 0.5 * (t0 + t1);
            solve(t, 0.5 * (a0 + a1), e0.midpoint(*e1)).map(|(x, e, q)| (t, x, e, q))
        };
        for (i, w) in at.windows(2).enumerate() {
            if !(adaptive || off.is_empty()) {
                break;
            }
            let [(t0, _, _, _), (t1, _, _, _)] = w else {
                return Err(Miss::Declined);
            };
            let t = 0.5 * (t0 + t1);
            let Some(mid) = midpoint(i) else {
                off.push(i);
                continue;
            };
            let exact = mid.3;
            let (Ok(q3), Ok(qf), Ok(qe)) = (
                c3.point(t, Approach::Above),
                cf.point(t, Approach::Above),
                ce.point(t, Approach::Above),
            ) else {
                return Err(Miss::Declined);
            };
            let (Some(on_a), Some(on_b)) = (
                pair.eval(0, Point2::new(qf[0], qf[1])),
                pair.eval(1, Point2::new(qe[0], qe[1])),
            ) else {
                return Err(Miss::Declined);
            };
            let q3 = Point3::new(q3[0], q3[1], q3[2]);
            // the rib's foot on the end surface: its point, or that point moved by the standoff
            let foot = standoff.map_or(exact, |s| exact + s.shift(t));
            let d = (q3 - exact)
                .length()
                .max((on_a.p - exact).length())
                .max((on_b.p - foot).length());
            if d.is_nan() || d > tol {
                off.push(i);
                if zero_speed {
                    mids.push((i, mid));
                }
                continue;
            }
            gap = gap.max(d);
        }
        // and the pcurves against the curve in space all along
        for (i, w) in ts.windows(2).enumerate() {
            if !(adaptive || off.is_empty()) {
                break;
            }
            if off.contains(&i) {
                continue;
            }
            let [t0, t1] = w else {
                return Err(Miss::Declined);
            };
            let d = pair
                .apart(&c3, [&cf, &ce], (*t0, *t1), standoff.as_ref())
                .ok_or(Miss::Declined)?;
            if d.is_nan() || d > tol {
                off.push(i);
                continue;
            }
            gap = gap.max(d);
        }
        if !off.is_empty() && zero_speed {
            off.sort_unstable();
            // each span off the rib halved at its exact midpoint; one with none ends the rib
            // (the pin's `RibStationNotSolved`)
            if ts.len() - 1 + off.len() > MAX_SPANS {
                break;
            }
            let mut put = Vec::with_capacity(off.len());
            for &i in &off {
                put.push(match mids.iter().find(|m| m.0 == i) {
                    Some(&(_, m)) => m,
                    None => midpoint(i).ok_or(Miss::Declined)?,
                });
            }
            for (&i, &mid) in off.iter().zip(&put).rev() {
                let (Some(&(t0, ..)), Some(&(t1, ..))) = (at.get(i), at.get(i + 1)) else {
                    return Err(Miss::Declined);
                };
                if !(t0 < mid.0 && mid.0 < t1) {
                    return Err(Miss::Declined);
                }
                at.insert(i + 1, mid);
                ts.insert(i + 1, mid.0);
            }
            kept = Some(at);
            continue;
        }
        if !off.is_empty() {
            off.sort_unstable();
            if !halve(&mut ts, adaptive.then_some(&off[..])) {
                break;
            }
            continue;
        }
        let (c3, cf, ce) = if reverse {
            (c3.reversed(), cf.reversed(), ce.reversed())
        } else {
            (c3, cf, ce)
        };
        // with a standoff the pcurve on the end surface stands up to `|lambda0|` off the
        // curve, beyond its fit to the moved rib's foot
        let lambda0 = standoff.map(|s| s.lambda0);
        return Ok(Marched {
            over: c3.domain(),
            curve: Curve::Nurbs(Arc::new(c3)),
            on: [Curve2::Nurbs(Arc::new(cf)), Curve2::Nurbs(Arc::new(ce))],
            gap: gap + lambda0.map_or(0.0, f64::abs),
            tangent_end: true,
            owed: None,
            standoff: lambda0,
            corner: None,
        });
    }
    Err(Miss::Declined)
}

/// Halves the spans between the stations `ts`: those `only` names (in order), else every
/// one. `false` where a span is too short to halve or the count would pass [`MAX_SPANS`].
fn halve(ts: &mut Vec<f64>, only: Option<&[usize]>) -> bool {
    let all: Vec<usize> = (0..ts.len().saturating_sub(1)).collect();
    let spans = only.unwrap_or(&all);
    if ts.len() - 1 + spans.len() > MAX_SPANS {
        return false;
    }
    let mut mid = Vec::with_capacity(spans.len());
    for &i in spans {
        let (Some(&t0), Some(&t1)) = (ts.get(i), ts.get(i + 1)) else {
            return false;
        };
        let t = 0.5 * (t0 + t1);
        if !(t0 < t && t < t1) {
            return false;
        }
        mid.push((i + 1, t));
    }
    for &(at, t) in mid.iter().rev() {
        ts.insert(at, t);
    }
    true
}

/// How a section leaves its tangent end across the end surface at a small angle
/// ([`transverse_start`]).
#[derive(Debug, Clone, Copy)]
struct Slant {
    /// The linear term of a chamfer's section map `s = t (lin + (1 - lin) t)` (`0` for a
    /// round, whose section is taken at `s = t`).
    sigma_lin: f64,
    /// Whether the rib bends near the end: only the spans off it are halved.
    adaptive: bool,
}

/// Whether the section of contact order `order` (1 or 2) of the blend `pair.s[0]` leaves its
/// tangent end (`f`, `e` on the two surfaces) across the end surface at a small angle instead
/// of touching it, and how its rib is taken there (the pin's `transverse_start`, #24070).
///
/// With the blend's section parameter `sigma` (its `section`-th) and the other `alpha`, the
/// blend's height over the end surface's tangent plane near the end is
/// `h ≈ c * s^k + h_a * da + h_aa * da^2 / 2` (`s` the section's share `[0, 1]` of
/// `d_sigma`, `da` the share of `d_alpha`), where `h_a` (the blend's `alpha` rate across the
/// end surface) is not zero:
/// - a chamfer (`k = 1`), where `h_a` and `h_aa` do not bend with `c`: the section taken at
///   `s = t (lin + (1 - lin) t)` with `lin = 2 |h_a| / (sqrt(h_a^2 - 2 h_aa c) + |h_a|)` turns
///   the discriminant of `da(s)` into the square `(1 + q t)^2`, so the rib has no knee in `t`
///   (`lin` is `1` for a flat end surface, and goes to `0`, `s = t^2`, as `h_a` does); the
///   spans off the rib are halved where `h_aa` bends it;
/// - a round (`k = 2`), where `h_a` and `h_aa` both bend against `c`: `da(s)` turns at
///   `s0 = |h_a| / sqrt(-2 h_aa c)`, close to the end for a shallow crossing, a knee whose
///   spans off the rib are halved.
///
/// `None` for any other order, where the blend touches the end surface (`h_a` within
/// `EFF_ZERO_SQRT` of its rate), either surface is singular there, or the signs do not
/// hold: the pin's tests and constants.
#[allow(clippy::too_many_arguments)]
fn transverse_start(
    pair: &Pair<'_>,
    section: usize,
    order: u32,
    f: Point2,
    e: Point2,
    d_sigma: f64,
    d_alpha: f64,
) -> Option<Slant> {
    if order != 1 && order != 2 {
        return None;
    }
    let [a, b] = pair.s;
    let ja = a.jet::<2>(f, [Approach::Above; 2]);
    let jb = b.jet::<2>(e, [Approach::Above; 2]);
    let (fu, fv, fuu, fvv) = (ja.get(1, 0)?, ja.get(0, 1)?, ja.get(2, 0)?, ja.get(0, 2)?);
    let (eu, ev, euu, euv, evv) = (
        jb.get(1, 0)?,
        jb.get(0, 1)?,
        jb.get(2, 0)?,
        jb.get(1, 1)?,
        jb.get(0, 2)?,
    );
    let (f_sigma, f_alpha, f_ss, f_aa) = if section == 0 {
        (fu, fv, fuu, fvv)
    } else {
        (fv, fu, fvv, fuu)
    };
    let normal = eu.cross(ev);
    let n_len = normal.length();
    if !(n_len.is_finite() && n_len > EFF_ZERO * eu.length() * ev.length()) {
        return None;
    }
    let n = normal * (1.0 / n_len);
    let f_a_len = f_alpha.length();
    if !(f_a_len.is_finite() && f_a_len > EFF_ZERO) {
        return None;
    }
    let h_a = f_alpha.dot(n);
    if !(h_a.is_finite() && h_a.abs() > EFF_ZERO_SQRT * f_a_len) {
        return None;
    }
    // the second rate along the rail against the end surface's: the end surface taken along
    // the tangential part of the blend's alpha rate
    let (g00, g01, g11) = (eu.dot(eu), eu.dot(ev), ev.dot(ev));
    let det = g00 * g11 - g01 * g01;
    if !(det.is_finite() && det > EFF_ZERO * g00 * g11) {
        return None;
    }
    let tan = f_alpha - n * h_a;
    let (ru, rv) = (eu.dot(tan), ev.dot(tan));
    let (ua, va) = ((g11 * ru - g01 * rv) / det, (g00 * rv - g01 * ru) / det);
    let e_aa = euu * (ua * ua) + euv * (2.0 * ua * va) + evv * (va * va);
    let h_aa = (f_aa - e_aa).dot(n);
    if !h_aa.is_finite() {
        return None;
    }
    let linear = h_a * d_alpha;
    let curved = (0.5 * h_aa * d_alpha * d_alpha).abs() > EFF_ZERO_SQRT * f_a_len * d_alpha.abs();
    if order == 1 {
        let c1 = f_sigma.dot(n) * d_sigma;
        if !(c1.is_finite() && linear * c1 < 0.0 && h_aa * c1 <= 0.0) {
            return None;
        }
        let a = h_a.abs();
        let prod = -2.0 * h_aa * c1;
        let b = if prod > 0.0 { prod.sqrt() } else { 0.0 };
        let denom = (a * a + b * b).sqrt() + a;
        let sigma_lin = if denom.is_finite() && denom > 0.0 {
            (2.0 * a / denom).clamp(0.0, 1.0)
        } else {
            0.0
        };
        Some(Slant {
            sigma_lin,
            adaptive: curved,
        })
    } else {
        let c2 = 0.5 * f_ss.dot(n) * d_sigma * d_sigma;
        (c2.is_finite() && curved && linear * c2 < 0.0 && h_aa * c2 < 0.0).then_some(Slant {
            sigma_lin: 0.0,
            adaptive: true,
        })
    }
}

/// The round's point at section parameter `sigma` on the end surface (the pair's second),
/// by Newton on (`alpha`, the round's other parameter; the end surface's uv) from the
/// guesses, at most [`SECTION_STEPS`] steps (the pin's `tangent_end_rib_point`). Returns
/// `(alpha, end uv, point)`, or `None` where it does not converge or the system is
/// singular. With `shift` (a standoff's `lambda(t) n` at this section, [`Standoff`]) the point
/// is the round's point `X` with `X + shift` on the end surface.
fn section_point(
    pair: &Pair<'_>,
    section: usize,
    sigma: f64,
    alpha: f64,
    uv: Point2,
    shift: Option<Vec3>,
) -> Option<(f64, Point2, Point3)> {
    let (mut alpha, mut uv) = (alpha, uv);
    for step in 0..SECTION_STEPS {
        let on = if section == 0 {
            Point2::new(sigma, alpha)
        } else {
            Point2::new(alpha, sigma)
        };
        let f = pair.eval(0, on)?;
        let e = pair.eval(1, uv)?;
        let r = shift.map_or(f.p, |m| f.p + m) - e.p;
        let d_alpha = if section == 0 { f.sv } else { f.su };
        let scale = f.p.x.abs().max(f.p.y.abs()).max(f.p.z.abs()).max(1.0);
        if r.length() <= 4e-12 * scale && step > 0 {
            // the rib's point: on both surfaces, or with a standoff the round's
            return Some((alpha, uv, if shift.is_some() { f.p } else { e.p }));
        }
        let (eu, ev) = (e.su * -1.0, e.sv * -1.0);
        let n = eu.cross(ev);
        let det = d_alpha.dot(n);
        if det.is_nan() || det.abs() <= 1e-12 * d_alpha.length() * eu.length() * ev.length() {
            return None;
        }
        let m = r * -1.0;
        alpha += m.dot(n) / det;
        uv = Point2::new(
            uv.x + d_alpha.dot(m.cross(ev)) / det,
            uv.y + d_alpha.dot(eu.cross(m)) / det,
        );
    }
    None
}

/// Whether the pin settles a rib's points on `s` ([`settled`]): the faces its certificate
/// encloses (`tangent_end_rib::certificate::Face::of`, #17744): not a cone, a cylinder (no
/// net it evaluates past its knots as the kernel does) or a blend evaluated by its
/// definition (here a procedural face).
fn encloses(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_) | Surface::Sphere(_) | Surface::Torus(_) | Surface::Nurbs(_)
    )
}

/// A rib point of [`section_point`] with its Newton steps continued until they settle
/// ([`scx_algo::krawczyk::newton`]: the step no longer shrinks), or the point as it is where
/// they fail or do not move it (the pin's `settled_point`, #17744, row `PF1567`). The residual
/// stop leaves `alpha` off by the residual over the system's least singular value, which
/// vanishes toward a tangent end: on the peg's G3 front round a station at `t = 1/16` stood
/// 3e-5 off along the rail (its standoff from the front face 5e-11 for the `s^5` law's 3e-12),
/// and no station count fitted the rib past it. Settled, as the pin's, where both faces are
/// ones it encloses ([`encloses`]), and on a zero-speed rib ([`from_tangent_end`]), whose
/// system vanishes at its end, on any faces: on a cylinder's net too, where the pin does not
/// settle (settling every rib, a cusp's roll-over on a cylinder's net (`rails_cross`) moved a
/// point onto a rail's knot line).
fn settled(
    pair: &Pair<'_>,
    section: usize,
    sigma: f64,
    (alpha, uv, x): (f64, Point2, Point3),
    shift: Option<Vec3>,
) -> (f64, Point2, Point3) {
    let at = |y: [f64; 3]| -> Result<scx_algo::krawczyk::Linearised<3>, core::convert::Infallible> {
        let [a, u, v] = y;
        let on = if section == 0 {
            Point2::new(sigma, a)
        } else {
            Point2::new(a, sigma)
        };
        let (Some(f), Some(e)) = (pair.eval(0, on), pair.eval(1, Point2::new(u, v))) else {
            return Ok(None);
        };
        let f_a = if section == 0 { f.sv } else { f.su };
        let r = shift.map_or(f.p, |m| f.p + m) - e.p;
        let col = |c: Vec3| [c.x, c.y, c.z];
        Ok(Some((
            [r.x, r.y, r.z],
            [col(f_a), col(e.su * -1.0), col(e.sv * -1.0)],
        )))
    };
    let start = [alpha, uv.x, uv.y];
    match scx_algo::krawczyk::newton(start, at) {
        Ok(Some([a, u, v])) if [a, u, v] != start => {
            let e = Point2::new(u, v);
            // (with a standoff the rib's point is the round's, `shift` back)
            pair.eval(1, e)
                .map_or((alpha, uv, x), |q| (a, e, shift.map_or(q.p, |m| q.p - m)))
        }
        _ => (alpha, uv, x),
    }
}

/// A zero-speed rib's second derivatives in `t` at the tangent end ([`from_tangent_end`], an
/// odd contact order past 1), at `on` of the round and `uv` of the end surface: in space,
/// `X'' = 2 d_sigma dX/dsigma` along the round's section (`s = t^2`, and `alpha` moves only at
/// `t^k`); on the round, `2 d_sigma` along its section parameter; on the end surface, the uv
/// rates `E_u u'' + E_v v'' = X''` by the normal equations of its tangent plane (the pin's
/// `tangent_end_rib_with`, the fork's tangency-labs/smlib@cd47efd). `None` where the end
/// surface is singular there (the pin's `TangentEndSingular`: its `det <= EFF_ZERO a c`) or
/// `X''` leaves its tangent plane by more than `EFF_ZERO_SQRT` of its length (the round does
/// not touch it there): the pin's tests, its constants.
fn zero_speed_ends(
    pair: &Pair<'_>,
    section: usize,
    d_sigma: f64,
    on: Point2,
    uv: Point2,
) -> Option<([f64; 3], [f64; 2], [f64; 2])> {
    let f = pair.eval(0, on)?;
    let e = pair.eval(1, uv)?;
    let two = 2.0 * d_sigma;
    let x2 = if section == 0 { f.su } else { f.sv } * two;
    let on_round = if section == 0 { [two, 0.0] } else { [0.0, two] };
    let (a, b, c) = (e.su.dot(e.su), e.su.dot(e.sv), e.sv.dot(e.sv));
    let det = a * c - b * b;
    if det.is_nan() || det <= EFF_ZERO * a * c {
        return None;
    }
    let (ru, rv) = (e.su.dot(x2), e.sv.dot(x2));
    let (du, dv) = ((c * ru - b * rv) / det, (a * rv - b * ru) / det);
    let off = x2 - e.su * du - e.sv * dv;
    if off.length().is_nan() || off.length() > EFF_ZERO_SQRT * x2.length().max(1.0) {
        return None;
    }
    Some(([x2.x, x2.y, x2.z], on_round, [du, dv]))
}

/// The order of contact `k` of a round's section with its faces, which sets how its rib
/// leaves a tangent end ([`from_tangent_end`]): 1 for a chamfer's straight section, 2 for a
/// circle or a conic (the pin's `section_contact_order`), and for a Gⁿ section `n + 1`, or
/// `n + 2` between two planes, where the section's `t^(n+1)` term along each face's normal
/// vanishes (the pin's `gn_section_contact_order`, decided there from the station's jets; its
/// coefficient is zero exactly when both faces are planes). scx's own Gⁿ section may meet a
/// curved face at a higher order than `n + 1` (row `BL56`, its top jet along the normal); an
/// even order read as the odd one below it still gives a rib analytic in `t` (`s = t^2`), only
/// with more stations. `None` for a section of no known order.
pub(crate) fn contact_order(blend: &scx_surface::blend::Blend) -> Option<u32> {
    use scx_surface::blend::{Section, SmoothOrder};
    Some(match blend.section() {
        Section::Chord => 1,
        Section::Circle | Section::Conic(_) => 2,
        Section::Smooth { order, .. } => {
            let n = match order {
                SmoothOrder::G2 => 2,
                SmoothOrder::G3 => 3,
                SmoothOrder::G4 => 4,
            };
            let planes = blend
                .supports()
                .iter()
                .all(|s| matches!(s.surface(), Surface::Plane(_)));
            if planes { n + 2 } else { n + 1 }
        }
        _ => return None,
    })
}

/// The derivatives in the rib's parameter at the end away from its tangent end
/// ([`from_tangent_end`]), at `on` of the round and `uv` of the end surface: in space, on the
/// round and on the end surface. The surfaces cross there, so their tangent planes give the
/// exact direction: the section parameter moves at `rate`, and the along parameter and the end
/// surface's follow by [`section_point`]'s system. A rib fitted through its points alone leaves
/// that end off by the fit's error over a span, and a chain that runs on along the rib from
/// another edge (the cusp Roll-over's) turns there. `None` where the system is singular.
fn other_end_rate(
    pair: &Pair<'_>,
    section: usize,
    rate: f64,
    on: Point2,
    uv: Point2,
) -> Option<([f64; 3], [f64; 2], [f64; 2])> {
    let f = pair.eval(0, on)?;
    let e = pair.eval(1, uv)?;
    let (across, along) = if section == 0 {
        (f.su, f.sv)
    } else {
        (f.sv, f.su)
    };
    let moved = across * rate;
    // moved + along da = su du + sv dv
    let n = e.su.cross(e.sv);
    let det = along.dot(n);
    if det.is_nan() || det.abs() <= 1e-12 * along.length() * e.su.length() * e.sv.length() {
        return None;
    }
    let da = -moved.dot(n) / det;
    let d = moved + along * da;
    let nn = n.dot(n);
    let (du, dv) = (d.cross(e.sv).dot(n) / nn, e.su.cross(d).dot(n) / nn);
    let on_round = if section == 0 { [rate, da] } else { [da, rate] };
    Some(([d.x, d.y, d.z], on_round, [du, dv]))
}

/// The first and second derivatives, in `t`, of the two surfaces' crossing through the round's
/// `on` and the end surface's `uv` (one point), the round's section parameter moving at `rate`
/// and its along parameter as the crossing makes it: of the point, on the round and on the
/// end surface. From `f(s, a) = e(u, v)` differentiated twice, `s'' = 0`: the along
/// parameter's `a''` from the part along the end surface's normal, then the end surface's
/// `(u'', v'')` from the rest. `None` where the round's along direction lies in the end
/// surface's tangent plane (the crossing is not a curve there) or a jet does not evaluate.
fn crossing_jet(
    pair: &Pair<'_>,
    section: usize,
    rate: f64,
    on: Point2,
    uv: Point2,
) -> Option<Jets> {
    let (d3, df, de) = other_end_rate(pair, section, rate, on, uv)?;
    let jet = |k: usize, at: Point2| pair.s.get(k).map(|s| s.jet::<2>(at, [Approach::Above; 2]));
    let (f, e) = (jet(0, on)?, jet(1, uv)?);
    // the round's partials along and twice across (the section), across and along, twice along
    let (fa, fss, fsa, faa) = if section == 0 {
        (f.get(0, 1)?, f.get(2, 0)?, f.get(1, 1)?, f.get(0, 2)?)
    } else {
        (f.get(1, 0)?, f.get(0, 2)?, f.get(1, 1)?, f.get(2, 0)?)
    };
    let (eu, ev) = (e.get(1, 0)?, e.get(0, 1)?);
    let (euu, euv, evv) = (e.get(2, 0)?, e.get(1, 1)?, e.get(0, 2)?);
    let a1 = if section == 0 { df[1] } else { df[0] };
    let (u1, v1) = (de[0], de[1]);
    let k = fss * (rate * rate) + fsa * (2.0 * rate * a1) + faa * (a1 * a1)
        - (euu * (u1 * u1) + euv * (2.0 * u1 * v1) + evv * (v1 * v1));
    let n = eu.cross(ev);
    let det = fa.dot(n);
    if det.is_nan() || det.abs() <= 1e-12 * fa.length() * eu.length() * ev.length() {
        return None;
    }
    let a2 = -k.dot(n) / det;
    let rest = k + fa * a2;
    let nn = n.dot(n);
    let (u2, v2) = (rest.cross(ev).dot(n) / nn, eu.cross(rest).dot(n) / nn);
    let p2 = fss * (rate * rate) + fsa * (2.0 * rate * a1) + faa * (a1 * a1) + fa * a2;
    let on2 = if section == 0 { [0.0, a2] } else { [a2, 0.0] };
    let all = [p2.x, p2.y, p2.z];
    all.iter()
        .chain(&on2)
        .chain(&[u2, v2])
        .all(|x| x.is_finite())
        .then_some(((d3, all), (df, on2), (de, [u2, v2])))
}

/// A crossing's first and second derivatives: of the point, on the round, on the end surface
/// ([`crossing_jet`]).
type Jets = (
    ([f64; 3], [f64; 3]),
    ([f64; 2], [f64; 2]),
    ([f64; 2], [f64; 2]),
);

/// How a rib leaves its tangent end ([`cubic_to`]).
#[derive(Debug, Clone, Copy)]
enum Lead<const N: usize> {
    /// At zero speed, with this second derivative (the first two control points are then
    /// one: [`zero_speed_ends`]).
    Zero([f64; N]),
    /// With these first and second derivatives.
    Turning([f64; N], [f64; N]),
}

/// The cubic through `data` at the parameters `t` with the derivative `d` at the last, and
/// leaving the first as `lead` says where it says.
fn cubic_to<const N: usize>(
    data: &[[f64; N]],
    t: &[f64],
    lead: Option<Lead<N>>,
    d: [f64; N],
) -> Option<NurbsCurve<N>> {
    use scx_nurbs::fit::{End, interpolate};
    let first = match lead {
        None => End::Point,
        Some(Lead::Zero(d2)) => End::Curvature { d1: [0.0; N], d2 },
        Some(Lead::Turning(d1, d2)) => End::Curvature { d1, d2 },
    };
    interpolate(data, t, 3, &first, &End::Tangent { d1: d })
        .ok()?
        .into_curve()
        .ok()
}

/// The cubic through `data` at the parameters `t`.
pub(crate) fn cubic<const N: usize>(data: &[[f64; N]], t: &[f64]) -> Option<NurbsCurve<N>> {
    let end = scx_nurbs::fit::End::Point;
    scx_nurbs::fit::interpolate(data, t, 3, &end, &end)
        .ok()?
        .into_curve()
        .ok()
}

/// The tangent end `st`, given as `p`: its feet on the two surfaces must be within the
/// tolerance of each other and its place within `reach` of `p`, else declined.
fn touching(pair: &Pair<'_>, st: State, p: Point3, reach: f64) -> Result<State, Miss> {
    let [a, b] = st.at;
    let ok = (a.p - b.p).length() <= pair.tol
        && (st.p - p).length() <= reach
        && pair.inside(0, st.uv[0])
        && pair.inside(1, st.uv[1]);
    if ok { Ok(st) } else { Err(Miss::Declined) }
}

/// The closing chord from `cur` to the tangent end `last`: the end's feet are taken again
/// from `cur`'s parameters (so a periodic parameter does not wrap between them), and the
/// chord must leave `cur` within [`CLOSE_TURN`] of the march's tangent `t`. It is cut into
/// `pieces` equal pieces, checked once ([`close_in`]). A piece is a step of the march (each
/// adds one state to the rib), so the pieces are bounded by the march's steps left, not by a
/// count of their own. A chord that holds is taken only where the cut leads to the end
/// ([`Pair::leads_to`]).
/// Returns the states after `cur` to the end, each with its largest distance.
///
/// # Errors
///
/// [`Miss::Exhausted`] and [`Miss::Stopped`] as `budget` and `stop` say.
fn close(
    pair: &Pair<'_>,
    cur: &State,
    last: &State,
    t: Vec3,
    pieces: Pieces,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(State, f64)>>, Miss> {
    let Some((end, run)) = closing(pair, cur, last, t, pieces) else {
        return Ok(None);
    };
    Ok(pair.leads_to(cur, &end, t, budget, stop)?.then_some(run))
}

/// The chord or arc of [`close`] that holds, with the end on `cur`'s parameters: whether the cut
/// leads there is not asked yet.
fn closing(
    pair: &Pair<'_>,
    cur: &State,
    last: &State,
    t: Vec3,
    pieces: Pieces,
) -> Option<(State, Vec<(State, f64)>)> {
    let c = last.p - cur.p;
    let d = c.length();
    if d.is_nan() || d <= 0.0 || c.dot(t) <= d * fmath::cos(CLOSE_TURN) {
        return None;
    }
    let (ua, a) = pair.foot(0, cur.uv[0], last.p)?;
    let (ub, b) = pair.foot(1, cur.uv[1], last.p)?;
    let end = State {
        uv: [ua, ub],
        p: last.p,
        at: [a, b],
    };
    let n = match pieces {
        Pieces::One | Pieces::Arc => 1,
        Pieces::Bound { left } => close_pieces(pair, cur, &end, left)?,
    };
    // The close leaves `cur` along the march's tangent (row PF4046): a straight chord turns
    // from the last step by as much as it stands off `t`, up to [`CLOSE_TURN`], a corner of
    // the polyline past Full's one degree (a kinked wall's run-on cut, 2.1 degrees at eps
    // 4e-4). Where that corner is past a step's [`TURN`], the arc that leaves along `t` is
    // taken instead: it turns by twice the corner over its length, cut into pieces each
    // turning less than [`TURN`]. A smaller corner, or an arc that strays off a surface,
    // keeps the chord. A one-piece close the chord does not hold is declined as before, so
    // the march steps on and closes from nearer; the arc stands in for a failed chord in the
    // march's last close ([`Pieces::Bound`]) and where the march would otherwise refuse
    // ([`Pieces::Arc`]).
    let straight = match pieces {
        Pieces::Arc => None,
        _ => close_in(pair, cur, &end, n, None),
    };
    let corner = turn_of(cur, last, t);
    if corner > TURN && (straight.is_some() || !matches!(pieces, Pieces::One)) {
        // `2 corner / TURN` is finite and above one here; the cast saturates
        let bent = (2.0 * corner / TURN).ceil() as usize;
        let room = match pieces {
            Pieces::One | Pieces::Arc => true,
            Pieces::Bound { left } => u64::try_from(bent.max(n)).is_ok_and(|k| k <= left),
        };
        if room && let Some(run) = close_in(pair, cur, &end, bent.max(n), Some(t)) {
            return Some((end, run));
        }
    }
    straight.map(|run| (end, run))
}

/// The angle between the march's tangent `t` at `cur` and the chord from `cur` to `last`.
fn turn_of(cur: &State, last: &State, t: Vec3) -> f64 {
    let c = last.p - cur.p;
    fmath::acos((c.dot(t) / c.length()).clamp(-1.0, 1.0))
}

/// How many pieces [`close`] cuts its chord into.
#[derive(Debug, Clone, Copy)]
enum Pieces {
    /// One: the march closes while it still steps.
    One,
    /// As many as [`close_pieces`]'s sag bound asks, at most `left`: the march's steps left
    /// ([`STEPS`] less the rib's states).
    Bound { left: u64 },
    /// The arc alone, never the chord: a close the march passed over, taken where it would
    /// otherwise refuse ([`march`]).
    Arc,
}

/// The pieces a closing chord from `cur` to `end` needs, from its sag bound: a pcurve's
/// straight run over `d = end - cur` in parameters maps off its chord by the surface's
/// second derivative along it, `|S''[d, d]| / 8` (Taylor's), at `cur`; doubled for what
/// changes over the run, times [`ROOM`], and a piece's sag is the run's over the square of
/// the pieces. `None` where the bound asks more than the march's `left` steps (row `PF3781`:
/// each piece is a state of the rib, as a step is, so [`STEPS`] bounds them; there was a cap
/// of 16 of their own, which refused F21's close of 58) or a surface has no second
/// derivatives there.
fn close_pieces(pair: &Pair<'_>, cur: &State, end: &State, left: u64) -> Option<usize> {
    let mut sag: f64 = 0.0;
    for ((s, a), b) in pair.s.iter().zip(cur.uv).zip(end.uv) {
        let j = s.jet::<2>(a, [Approach::Above; 2]);
        let (du, dv) = (b.x - a.x, b.y - a.y);
        let second =
            j.get(2, 0)? * (du * du) + j.get(1, 1)? * (2.0 * du * dv) + j.get(0, 2)? * (dv * dv);
        sag = sag.max(2.0 * ROOM * second.length() / 8.0);
    }
    let n = (sag / pair.tol).sqrt().ceil().max(1.0);
    // `n` is at least one and finite here; the cast saturates past `u64::MAX`
    let n = n as u64;
    (n <= left).then(|| usize::try_from(n).ok()).flatten()
}

/// [`close`]'s chord from `cur` to `end` in `n` equal pieces: the states between are the
/// chord's points' nearest points on both surfaces, put between them (the two within the
/// tolerance of each other: near a tangent end the surfaces lie together, and the chord's
/// sag off them is what the pieces cut down), and each
/// piece's pcurves' straight runs map within the tolerance of its own chord at [`PARTS`]
/// parts, with [`ROOM`].
///
/// With `along`, the pieces run on the quadratic arc from `cur` along that unit tangent to
/// `end` (its middle pole half the chord's length out along it) rather than on the chord.
fn close_in(
    pair: &Pair<'_>,
    cur: &State,
    end: &State,
    n: usize,
    along: Option<Vec3>,
) -> Option<Vec<(State, f64)>> {
    let c = end.p - cur.p;
    let pole = along.map(|t| cur.p + t * (0.5 * c.length()));
    let at = |f: f64| match pole {
        Some(m) => cur.p.lerp(m, f).lerp(m.lerp(end.p, f), f),
        None => cur.p + c * f,
    };
    let mut out: Vec<(State, f64)> = Vec::with_capacity(n);
    let mut prev = *cur;
    for i in 1..=n {
        let (next, mut gap) = if i == n {
            (*end, 0.0)
        } else {
            let x = at(i as f64 / n as f64);
            let (ua, a) = pair.nearest(0, prev.uv[0], x)?;
            let (ub, b) = pair.nearest(1, prev.uv[1], x)?;
            let apart = (a.p - b.p).length();
            if apart.is_nan() || apart > pair.tol {
                return None;
            }
            let st = State {
                uv: [ua, ub],
                p: a.p + (b.p - a.p) * 0.5,
                at: [a, b],
            };
            (st, 0.5 * apart)
        };
        let piece = next.p - prev.p;
        let lead = Rate::straight(&prev, &next)?;
        let over = pair.knots_on([&prev, &next], [&lead; 2], piece.length())?;
        let Crossed { knots, unread } = over;
        // and on each piece between the nets' knots, which may be shorter than a part (`PF8995`)
        let ends = || [0.0].into_iter().chain(knots.iter().copied());
        let between = ends().zip(ends().skip(1).chain([1.0]));
        let beside = between
            .filter(|_| !knots.is_empty())
            .flat_map(|(a, b)| [0.25, 0.5, 0.75, 1.0].map(|y| a + (b - a) * y));
        let parts = (0..=PARTS).map(|j| f64::from(j) / f64::from(PARTS));
        let mut most = 0.0_f64;
        for f in parts.chain(beside) {
            let q = prev.p + piece * f;
            for k in 0..2 {
                let (u0, u1) = (prev.uv.get(k)?, next.uv.get(k)?);
                let uv = Point2::new(u0.x + (u1.x - u0.x) * f, u0.y + (u1.y - u0.y) * f);
                let off = (pair.eval(k, uv)?.p - q).length() * ROOM;
                if off.is_nan() || off > pair.tol {
                    return None;
                }
                most = most.max(off);
            }
        }
        // a piece too narrow to read counts by the most it can move
        if most + unread > pair.tol {
            return None;
        }
        gap = gap.max(most + unread);
        out.push((next, gap));
        prev = next;
    }
    Some(out)
}

/// How the curve two surfaces meet in goes on from a point of it ([`onward`]).
pub(crate) enum Onward {
    /// The surfaces touch at the point: no one curve leaves it.
    Touch,
    /// The point is on a side of a bounded surface's domain and the curve leaves through it.
    Side,
    /// It goes on along this curve, whose parameter is its chords' length: for the length asked,
    /// or to where the surfaces stop crossing or a domain ends.
    Runs {
        /// The curve.
        on: Box<Marched>,
        /// Whether it ends at a side of a bounded domain, past which its next step comes out
        /// ([`Pair::steps_out`]): an exit of this march. Not where the steps ran down for another
        /// reason, a turn too tight for the step say: another length takes other steps and may
        /// get past there.
        ended: bool,
    },
    /// The surfaces cross at the point and the march takes no step from it.
    Stalled,
}

/// The curve `a` and `b` meet in, run on from `from` (its point and its parameters on each) on the
/// side of `along`, for `len`: cubic spans, each kept as [`march`]'s are, so sampled and with no
/// bound (the caller's run owes one). [`Onward::Touch`] and [`Onward::Side`] are read from the
/// surfaces at `from`, before any step.
///
/// # Errors
///
/// [`Miss::Exhausted`] and [`Miss::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn onward(
    a: &Surface,
    b: &Surface,
    dom: [Option<Extent2d>; 2],
    from: (Point3, [Point2; 2]),
    along: Vec3,
    len: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Onward, Miss> {
    let pair = Pair {
        s: [a, b],
        dom,
        tol,
        fin: None,
        touch: None,
    };
    let mut h = len / 32.0;
    let Some(at) = pair.state(from.1) else {
        return Ok(Onward::Stalled);
    };
    let Some(t) = at.tangent(along) else {
        return Ok(Onward::Touch);
    };
    if (0..2).any(|k| pair.leaves_by_side(k, &at, t * h)) {
        return Ok(Onward::Side);
    }
    let Some((first, mut t)) = pair
        .correct(from.1, from.0, t)
        .filter(|st| (st.p - from.0).length() <= tol)
        .and_then(|st| Some((st, st.tangent(along)?)))
    else {
        return Ok(Onward::Stalled);
    };
    let mut cur = first;
    let mut run = 0.0;
    // the last step tried, where it was refused
    let mut refused = None;
    let mut rib = Rib {
        states: vec![cur],
        leads: Vec::new(),
        gap: 0.0,
        retried: false,
    };
    while run < len && h > tol && (rib.states.len() as u64) < STEPS {
        budget.charge(1)?;
        stop.check()?;
        let next = Rate::along(&cur, t).and_then(|lead| {
            let (st, tn, to, gap) = pair.stepped(&cur, &lead, t, h, |st| st.tangent(t))?;
            Some((st, tn, [lead, to], gap))
        });
        if let Some((st, tn, leads, gap)) = next {
            run += (st.p - cur.p).length();
            rib.push(st, leads, gap);
            cur = st;
            t = tn;
            h = (h * 1.5).min(len / 8.0);
            refused = None;
        } else {
            refused = Some(h);
            h *= 0.5;
        }
    }
    let ended = h <= tol && refused.is_some_and(|h| pair.steps_out(&cur, t, h));
    Ok((rib.states.len() > 1)
        .then(|| cubic_rib(&rib, false))
        .flatten()
        .map_or(Onward::Stalled, |m| Onward::Runs {
            on: Box::new(m),
            ended,
        }))
}

/// How a march ends on its far point, chosen up front from the geometry there ([`between`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Land {
    /// A regular end: the last span lands on it along its tangent.
    Regular,
    /// A tangent end: the march closes on it by a chord ([`close`]). Within the tolerance of
    /// the end the surfaces stand within the tolerance of each other (they part as the square
    /// of the distance), so the cut there is not resolved: a standoff below the tolerance
    /// (`hair_off_end`) moves the exact cut off the end by up to that distance, and no branch
    /// of it need reach the end. So the close is a chord within the tolerance of both surfaces,
    /// taken where the cut is shown to lead to the end ([`Pair::leads_to`]).
    Close,
    /// [`Land::Close`] on a cut whose first end is under [`TOUCH`] too: every direction along it is
    /// read down to [`EFF_ZERO_SQRT`].
    CloseSlowly,
}

/// The march from `first` to `last`, leaving `first` on the side of `along` ([`heading`]),
/// landing on `last` as `land` says. Each step is a cubic span, kept where its fit to the cut
/// and of its pcurves to it ([`Pair::span`]) is within [`FIT`] of the tolerance. A step is
/// halved to no less than `floor`.
#[allow(clippy::too_many_arguments)]
fn march(
    pair: &Pair<'_>,
    first: State,
    last: State,
    along: Vec3,
    (land, floor): (Land, f64),
    len: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rib, Miss> {
    let tol = pair.tol;
    let fit = FIT * tol;
    let hmax = len / 8.0;
    // the first trial is no shorter than the zone the curve check reads a span as an inner pole
    // by: a cut just past twice the zone long took a step of 6.4e-7 (row `PF8620`). Only where the
    // zone is within the tolerance and a step may be that long, and each surface is one piece
    // ([`one_piece`]): on a net of more spans every later station moves with the first, and the
    // readings can pass over a bow that those of a thirty-second meet
    let mut h = len / 32.0;
    if INNER_POLE_ZONE <= tol.min(hmax) && pair.s.into_iter().all(one_piece) {
        h = h.max(INNER_POLE_ZONE);
    }
    let mut cur = first;
    let least = if land == Land::CloseSlowly {
        EFF_ZERO_SQRT
    } else {
        TOUCH
    };
    let mut t = cur.direction(along, least).ok_or(Miss::Declined)?;
    let mut rib = Rib {
        states: vec![cur],
        leads: Vec::new(),
        gap: 0.0,
        retried: false,
    };
    let mut run = 0.0;
    // the closes the march passed over, newest last: where it would refuse, it closes by the
    // arc from the nearest of them that holds ([`Pieces::Arc`], row PF4046)
    let mut passed: Vec<Passed> = Vec::new();
    loop {
        budget.charge(1)?;
        stop.check()?;
        if rib.states.len() as u64 > STEPS || run > LONG * len {
            return arc_rescue(pair, rib, &passed, &last, budget, stop);
        }
        let to_end = last.p - cur.p;
        let lead = Rate::along(&cur, t).ok_or(Miss::Declined)?;
        match land {
            Land::Close | Land::CloseSlowly if to_end.length() <= 1.5 * h => {
                if let Some(run) = close(pair, &cur, &last, t, Pieces::One, budget, stop)? {
                    rib.close_with(cur, run).ok_or(Miss::Declined)?;
                    break;
                }
                pass_over(&mut passed, &rib, cur, &last, t);
                // a tangent end is often where two branches of the cut cross: step short of
                // it so the march does not jump the crossing, and close from nearer
                if to_end.dot(t) > 0.0 {
                    h = h.min(0.5 * to_end.length());
                }
            }
            Land::Regular if to_end.length() <= 1.5 * h && to_end.dot(t) > 0.0 => {
                let tl = last.tangent(t).ok_or(Miss::Declined)?;
                let d = to_end.length();
                let landed = (|| {
                    let ra = cur.at[0].rates(t)?;
                    let rb = cur.at[1].rates(t)?;
                    let guess = [
                        Point2::new(cur.uv[0].x + ra.x * d, cur.uv[0].y + ra.y * d),
                        Point2::new(cur.uv[1].x + rb.x * d, cur.uv[1].y + rb.y * d),
                    ];
                    let end = pair.correct(guess, last.p, tl)?;
                    if !((end.p - last.p).length() <= tol && t.dot(tl) > fmath::cos(CLOSE_TURN)) {
                        return None;
                    }
                    let to = Rate::along(&end, tl)?;
                    let gap = pair.span(&cur, &lead, &end, &to)?;
                    (gap <= fit).then_some((end, to, gap))
                })();
                if let Some((end, to, gap)) = landed {
                    rib.push(end, [lead, to], gap);
                    break;
                }
            }
            _ => {}
        }
        // The normals may come within the tangent angle before the
        // closing chord has turned toward the cut. Where that chord
        // still turns too far, keep stepping along the corrected cut.
        let turned_off = land != Land::Regular
            && to_end.dot(t) > 0.0
            && to_end.dot(t) <= to_end.length() * fmath::cos(CLOSE_TURN);
        let next = pair.stepped(&cur, &lead, t, h, |st| {
            if turned_off {
                st.direction(t, EFF_ZERO_SQRT)
            } else {
                st.direction(t, least)
            }
        });
        if let Some((st, tn, to, gap)) = next {
            run += (st.p - cur.p).length();
            rib.push(st, [lead, to], gap);
            cur = st;
            t = tn;
            h = (h * 1.5).min(hmax);
        } else {
            if land != Land::Regular {
                // Retry, declared (RD53, PF1493; scx's own, [`Owed::ScxRetry`] on the rib):
                // toward a tangent end the surfaces' normals close up and the step fails short
                // of it, so the march closes from here where one straight chord holds, else
                // steps shorter. Where it can step no shorter (Newton's correction has lost its
                // footing) it closes once more, the chord cut into the pieces its sag bound
                // asks ([`close_pieces`]), and refuses if that does not hold. That last close is
                // taken however far the tangent end is (row PF3781): the chord is proved piece
                // by piece on both surfaces ([`close_in`]), where surfaces that part slowly
                // leave the march short of it by more than its longest step (F21: 0.63 mm of a
                // 4.4 mm seam). Only an end chosen to close ([`Land::Close`]) closes.
                let near = to_end.length() <= hmax;
                if near && let Some(run) = close(pair, &cur, &last, t, Pieces::One, budget, stop)? {
                    rib.close_with(cur, run).ok_or(Miss::Declined)?;
                    rib.retried = true;
                    break;
                }
                if near {
                    pass_over(&mut passed, &rib, cur, &last, t);
                }
            }
            h *= 0.5;
            if h.is_nan() || h <= floor {
                let left = STEPS.saturating_sub(rib.states.len() as u64);
                if land != Land::Regular
                    && let Some(run) =
                        close(pair, &cur, &last, t, Pieces::Bound { left }, budget, stop)?
                {
                    // each piece is charged as the step it stands for
                    budget.charge(run.len() as u64)?;
                    rib.close_with(cur, run).ok_or(Miss::Declined)?;
                    rib.retried = true;
                    break;
                }
                return arc_rescue(pair, rib, &passed, &last, budget, stop);
            }
        }
    }
    Ok(rib)
}

/// A one-piece close toward a tangent end the march passed over where its chord did not
/// hold: the rib's states and largest distance there, and the march's place and tangent.
#[derive(Debug, Clone, Copy)]
struct Passed {
    states: usize,
    gap: f64,
    cur: State,
    t: Vec3,
}

/// The most closes [`march`] keeps passed over: the newest, nearest the end.
const PASSED: usize = 4;

/// Keeps the close from `cur` the march passes over, if its chord turns off `t` past
/// [`TURN`] and within [`CLOSE_TURN`] (only such a close can be taken as an arc, [`close`]).
fn pass_over(passed: &mut Vec<Passed>, rib: &Rib, cur: State, last: &State, t: Vec3) {
    let turn = turn_of(&cur, last, t);
    if !(turn > TURN && turn < CLOSE_TURN) {
        return;
    }
    if passed.len() == PASSED {
        passed.remove(0);
    }
    passed.push(Passed {
        states: rib.states.len(),
        gap: rib.gap,
        cur,
        t,
    });
}

/// Where the march toward a tangent end would refuse, the rib cut back to the nearest close
/// it passed over whose arc holds ([`Pieces::Arc`]), closed by that arc, else refused.
/// Retry, declared (RD53's last close, [`Owed::ScxRetry`] on the rib, row PF4046): the arc
/// is the close the march declined while its chord did not hold, taken only where the march
/// finds no other; a march that closes is unchanged.
fn arc_rescue(
    pair: &Pair<'_>,
    mut rib: Rib,
    passed: &[Passed],
    last: &State,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rib, Miss> {
    for p in passed.iter().rev() {
        if let Some(run) = close(pair, &p.cur, last, p.t, Pieces::Arc, budget, stop)? {
            // each piece is charged as the step it stands for
            budget.charge(run.len() as u64)?;
            rib.states.truncate(p.states);
            rib.leads.truncate(p.states.saturating_sub(1));
            rib.gap = p.gap;
            rib.close_with(p.cur, run);
            rib.retried = true;
            return Ok(rib);
        }
    }
    Err(Miss::Declined)
}

/// The cubic through the rib's states on chord length, each span the Hermite of its leads,
/// and its pcurves the same on each surface: continuous in its rate along the parameter,
/// a double knot, where the leads on a state's two sides are one (a marched state's), a
/// triple knot where they differ (a close's straight piece after a marched span).
fn cubic_rib(rib: &Rib, tangent_end: bool) -> Option<Marched> {
    let states = &rib.states;
    let n = rib.leads.len();
    if n == 0 || states.len() != n + 1 {
        return None;
    }
    let mut s = Vec::with_capacity(n + 1);
    let mut acc = 0.0;
    let mut prev: Option<Point3> = None;
    for st in states {
        if let Some(q) = prev {
            acc += (st.p - q).length();
        }
        s.push(acc);
        prev = Some(st.p);
    }
    let (first, last) = (*s.first()?, *s.last()?);
    let start = states.first()?;
    let mut knots = vec![first; 4];
    let mut p3: Vec<[f64; 3]> = vec![[start.p.x, start.p.y, start.p.z]];
    let mut p2: [Vec<[f64; 2]>; 2] = [0, 1].map(|k| {
        let uv = start.uv.get(k).copied().unwrap_or(start.uv[0]);
        vec![[uv.x, uv.y]]
    });
    for (i, l) in rib.leads.iter().enumerate() {
        let [l0, l1] = *l;
        let (a, b) = (states.get(i)?, states.get(i + 1)?);
        let w = s.get(i + 1)? - s.get(i)?;
        if i > 0 {
            let at = *s.get(i)?;
            if rib.leads.get(i - 1).is_some_and(|before| before[1] == l0) {
                // the state's own pole goes: it lies on the chord of its neighbours
                p3.pop();
                for p in &mut p2 {
                    p.pop();
                }
                knots.extend([at; 2]);
            } else {
                knots.extend([at; 3]);
            }
        }
        let (ta, tb) = (l0.t * (w / 3.0), l1.t * (w / 3.0));
        let (qa, qb) = (a.p + ta, b.p - tb);
        p3.extend([
            [qa.x, qa.y, qa.z],
            [qb.x, qb.y, qb.z],
            [b.p.x, b.p.y, b.p.z],
        ]);
        for (k, p) in p2.iter_mut().enumerate() {
            let (ua, ub) = (a.uv.get(k)?, b.uv.get(k)?);
            let (ra, rb) = (l0.uv.get(k)?, l1.uv.get(k)?);
            let c = w / 3.0;
            p.extend([
                [ua.x + ra.x * c, ua.y + ra.y * c],
                [ub.x - rb.x * c, ub.y - rb.y * c],
                [ub.x, ub.y],
            ]);
        }
    }
    knots.extend([last; 4]);
    let k = KnotVector::new(3, knots).ok()?;
    let [pa, pb] = p2;
    let on = |pts: Vec<[f64; 2]>| -> Option<Curve2> {
        Some(Curve2::Nurbs(Arc::new(
            NurbsCurve::new(k.clone(), pts, None).ok()?,
        )))
    };
    let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(k.clone(), p3, None).ok()?));
    Some(Marched {
        curve,
        over: Extent1d::new(first, last)?,
        on: [on(pa)?, on(pb)?],
        gap: rib.gap,
        tangent_end,
        owed: rib.retried.then_some(scx_num::cert::Owed::ScxRetry),
        standoff: None,
        corner: None,
    })
}

/// `m x = r` by Cramer's rule; `None` when `m` is singular to its rounding.
fn solve4(m: [[f64; 4]; 4], r: [f64; 4]) -> Option<[f64; 4]> {
    let d = det4(m);
    let scale = m.iter().flatten().fold(0.0_f64, |acc, x| acc.max(x.abs()));
    if d.is_nan() || d.abs() <= 1e-12 * fmath::powi(scale, 4) {
        return None;
    }
    let mut x = [0.0; 4];
    for (c, xc) in x.iter_mut().enumerate() {
        let mut mc = m;
        for (row, ri) in mc.iter_mut().zip(r) {
            if let Some(v) = row.get_mut(c) {
                *v = ri;
            }
        }
        *xc = det4(mc) / d;
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// The determinant of `m`, by its 2 x 2 minors.
fn det4(m: [[f64; 4]; 4]) -> f64 {
    let [
        [a0, a1, a2, a3],
        [b0, b1, b2, b3],
        [c0, c1, c2, c3],
        [d0, d1, d2, d3],
    ] = m;
    let s = [
        a0 * b1 - a1 * b0,
        a0 * b2 - a2 * b0,
        a0 * b3 - a3 * b0,
        a1 * b2 - a2 * b1,
        a1 * b3 - a3 * b1,
        a2 * b3 - a3 * b2,
    ];
    let c = [
        c0 * d1 - c1 * d0,
        c0 * d2 - c2 * d0,
        c0 * d3 - c3 * d0,
        c1 * d2 - c2 * d1,
        c1 * d3 - c3 * d1,
        c2 * d3 - c3 * d2,
    ];
    let [s0, s1, s2, s3, s4, s5] = s;
    let [k0, k1, k2, k3, k4, k5] = c;
    s0 * k5 - s1 * k4 + s2 * k3 + s3 * k2 - s4 * k1 + s5 * k0
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs_surface::Net;
    use scx_surface::{Cone, Cylinder, Plane, Sphere, Torus};

    const TOL: f64 = 5e-7;

    fn cylinder(r: f64) -> Surface {
        Surface::Cylinder(Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap())
    }

    fn plane(origin: Point3, z: Vec3) -> Surface {
        let x = if z.x.abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        Surface::Plane(Plane::new(Frame::new(origin, z, x).unwrap()))
    }

    /// The section runs between the rails, and in a direction shorter than the allowance of an end
    /// on a side, an end in the middle is on neither side (review 1381T): the other direction's
    /// band is read.
    #[test]
    fn a_section_is_not_read_across_a_direction_too_short_to_tell_its_sides() {
        let flat = plane(Point3::ORIGIN, Vec3::Z);
        let at = |u: f64, v: f64| Point2::new(u, v);
        for width in [5e-7, 1.0] {
            let round = Extent2d::from_bounds(0.0, 0.0, width, 1.0).unwrap();
            let mid = 0.5 * width;
            let along = |a, b| section_of(&flat, &round, a, b);
            assert_eq!(along(at(mid, 0.0), at(mid, 1.0)), Some(1), "{width:e}");
            assert_eq!(along(at(0.0, 0.5), at(width, 0.5)), Some(0), "{width:e}");
            assert_eq!(along(at(mid, 0.5), at(mid, 0.5)), None, "{width:e}");
        }
    }

    /// The pin's `certificate::Face::of`: a plane, sphere, torus or spline is enclosed, a
    /// cylinder or cone is not; a rib is settled only where both its faces are.
    #[test]
    fn ribs_are_settled_on_the_faces_the_pin_encloses() {
        let ball = Surface::Sphere(
            Sphere::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap(),
        );
        let flat = plane(Point3::new(0.0, 0.0, 5.0), Vec3::new(0.0, 0.0, 1.0));
        assert!(encloses(&ball) && encloses(&flat));
        assert!(!encloses(&cylinder(10.0)));
        let cone = Surface::Cone(
            Cone::new(Frame::WORLD, Length::from_mm(10.0), 0.3, Sense::Forward).unwrap(),
        );
        assert!(!encloses(&cone));
        // a settled point on the ball's section `u = 0.3` where it meets z = 5: on both, no
        // farther off them than the section's own point
        let pair = Pair {
            s: [&ball, &flat],
            dom: [None, None],
            tol: TOL,
            fin: None,
            touch: None,
        };
        let guess = feet(&flat, &flat, Point3::new(8.0, 2.5, 5.0)).1[0];
        let at = section_point(&pair, 0, 0.3, 0.6, guess, None).unwrap();
        let off = |x: Point3| (x.z - 5.0).abs().max((x.to_vec().length() - 10.0).abs());
        let (_, _, x) = settled(&pair, 0, 0.3, at, None);
        assert!(
            off(x) <= off(at.2).max(1e-14),
            "{:e} {:e}",
            off(x),
            off(at.2)
        );
    }

    fn feet(a: &Surface, b: &Surface, p: Point3) -> (Point3, [Point2; 2]) {
        let mut budget = Budget::new(1_000_000);
        let stop = Stop::new();
        let on = |s: &Surface, budget: &mut Budget| {
            s.invert(p, None, None, budget, &stop)
                .unwrap()
                .into_foot()
                .at
        };
        let ua = on(a, &mut budget);
        let ub = on(b, &mut budget);
        (p, [ua, ub])
    }

    /// Two round walls under a tilted lid. The side point is transverse,
    /// the ends on the lid are tangent. The cut must not stall just short
    /// of the lid because adding the placement rounds the Newton residual.
    #[test]
    fn a_distant_cylinder_mitre_reaches_the_tangent_rail() {
        let cylinder = |o, x, z, r| {
            let f = Frame::from_axes(o, x, z).unwrap();
            Surface::Cylinder(Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let a = cylinder(
            Point3::new(630007.75, -220499.60790024215, 693008.1033949959),
            Vec3::X,
            Vec3::new(0., -0.9988313960820002, 0.04833055142332259),
            2.25,
        );
        let b = cylinder(
            Point3::new(630000., -220507.85373039357, 693008.6062385327),
            Vec3::Y,
            -Vec3::X,
            2.1462696064186684,
        );
        let side = Point3::new(630010., -220510., 693008.6062385327);
        let touch = Point3::new(630007.75, -220507.75, 693010.75);
        let tol = 5e-6;
        for ends in [[side, touch], [touch, side]] {
            let m = between(
                &a,
                &b,
                [None, None],
                ends.map(|p| feet(&a, &b, p)),
                tol,
                2e-5,
                None,
                &mut Budget::new(1_000_000),
                &Stop::new(),
            )
            .unwrap();
            assert!(m.tangent_end);
            let knots = rib_knots(&m);
            assert!((m.curve.point(knots[0]) - ends[0]).length() <= tol);
            assert!((m.curve.point(*knots.last().unwrap()) - ends[1]).length() <= tol);
            for span in knots.windows(2) {
                for j in 0..=8 {
                    let t = span[0] + (span[1] - span[0]) * f64::from(j) / 8.;
                    let p = m.curve.point(t);
                    for (s, on) in [&a, &b].into_iter().zip(&m.on) {
                        assert!((s.point(on.point(t)) - p).length() <= tol);
                    }
                }
            }
        }
    }

    /// The tilted plane `z = y / 2` cuts the cylinder `x^2 + y^2 = 4` in an ellipse: the
    /// march from the point at -60 degrees to the one at 60 runs through `x > 0`, every
    /// vertex and every chord's middle on both surfaces within the tolerance, its pcurves
    /// on the vertices' parameters, its ends the given points.
    #[test]
    fn tilted_plane_across_a_cylinder_marches_the_ellipse_arc() {
        let a = cylinder(2.0);
        let b = plane(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, -0.5, 1.0));
        let at = |deg: f64| {
            let (s, c) = fmath::sin_cos(deg.to_radians());
            Point3::new(2.0 * c, 2.0 * s, s)
        };
        let ends = [feet(&a, &b, at(-60.0)), feet(&a, &b, at(60.0))];
        let mut budget = Budget::new(1_000_000);
        let m = between(
            &a,
            &b,
            [None, None],
            ends,
            TOL,
            1e-6,
            None,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        let pts = rib_points(&m);
        assert!(pts.len() > 2);
        let on_both = |q: Point3| {
            let r = (q.x * q.x + q.y * q.y).sqrt();
            ((r - 2.0).abs(), (q.z - 0.5 * q.y).abs() / 1.25_f64.sqrt())
        };
        for p in &pts {
            let (dr, dz) = on_both(*p);
            assert!(dr <= 1e-9 && dz <= 1e-9, "state off: {dr:e} {dz:e}");
        }
        for p in rib_readings(&m) {
            let (dr, dz) = on_both(p);
            assert!(dr <= TOL && dz <= TOL, "span off: {dr:e} {dz:e}");
            assert!(p.x > 0.0, "the arc through x > 0");
        }
        assert!((pts[0] - at(-60.0)).length() <= 1e-9);
        assert!((pts[pts.len() - 1] - at(60.0)).length() <= 1e-9);
        assert!(m.gap <= TOL);
        // The pcurve on the cylinder reads the curve's own states at its knots.
        for (t, p) in rib_knots(&m).into_iter().zip(pts) {
            assert!((a.point(m.on[0].point(t)) - p).length() <= 1e-9);
        }
    }

    /// A short rib round a small radius (PF2117: a half torus's notched rim, its side ribs
    /// 0.014 mm long round 0.084 mm) turns sixteen degrees in about as many chords as its step
    /// cap allows: every corner of the polyline stays within Full's one degree (test 8).
    #[test]
    fn a_short_rib_round_a_small_radius_turns_under_a_degree_at_each_corner() {
        // a tolerance at which the sag lets the steps reach the cap (old: a 1.257 degree corner)
        let (r, tol) = (0.084, 1e-5);
        let a = cylinder(r);
        let b = plane(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, -0.5, 1.0));
        let at = |deg: f64| {
            let (s, c) = fmath::sin_cos(deg.to_radians());
            Point3::new(r * c, r * s, 0.5 * r * s)
        };
        let ends = [feet(&a, &b, at(-8.0)), feet(&a, &b, at(8.0))];
        let mut budget = Budget::new(1_000_000);
        let m = between(
            &a,
            &b,
            [None, None],
            ends,
            tol,
            1e-6,
            None,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        let knots = rib_knots(&m);
        assert!(knots.len() > 2, "{} states", knots.len());
        for &t in &knots[1..knots.len() - 1] {
            let [d0, d1] =
                [Approach::Below, Approach::Above].map(|side| m.curve.jet::<1>(t, side).d[0]);
            let cos = d0.dot(d1) / (d0.length() * d1.length());
            assert!(
                cos > scx_curve::COSINE_TOL,
                "a corner of {:.3} degrees",
                fmath::acos(cos).to_degrees()
            );
        }
        assert!(m.gap <= tol);
    }

    /// Sextics that are nothing with their slope at both ends, `(1 - y^2)^2 (a + b y + c y^2)`,
    /// read at [`SPAN_READ`]: the figure is at least the largest length over the span and at
    /// most [`ROOM`] times it. The odd part, `(1 - y^2)^2 y`, is nothing halfway, where a
    /// reading there alone reads it as none (review 1220zzLL).
    #[test]
    fn a_spans_largest_difference_is_read_between_its_readings() {
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.3, 0.8, -0.5));
        for k in [-2.0, -0.9, -0.35, 0.0, 0.35, 1.0, 4.0] {
            for (a, b, c) in [
                (x, x * k, x * 0.0),
                (x, y * k, x * 0.2),
                (x, x * 0.4, y * k),
                (x * 0.0, y, x * k),
            ] {
                let at = |t: f64| (a + (b + c * t) * t) * ((1.0 - t * t) * (1.0 - t * t));
                let most = (0..=20_000)
                    .map(|i| at(f64::from(i) / 10_000.0 - 1.0).length())
                    .fold(0.0, f64::max);
                let read = span_largest(SPAN_READ.map(at));
                assert!(
                    read >= most * (1.0 - 1e-3) && read <= most * ROOM * (1.0 + 1e-12),
                    "{k}: {read} of {most}"
                );
            }
        }
        let odd = |t: f64| Vec3::new(1.0, 0.0, 0.0) * (t * (1.0 - t * t) * (1.0 - t * t));
        assert!(odd(0.0).length() == 0.0 && span_largest(SPAN_READ.map(odd)) > 0.2);
    }

    /// The plane `y = 2.5` cuts the torus of radii 3 and 1 in a spiric arc along which
    /// neither angle runs evenly: a pcurve straight over a step leaves the space chord by
    /// more than the chord leaves the cut. Read at one parameter, the edge's three curves stay
    /// within the tolerance of each other, and within the recorded gap (row `PF791`).
    #[test]
    fn a_marched_ribs_pcurves_follow_it() {
        let a = Surface::Torus(
            Torus::new(
                Frame::WORLD,
                Length::from_mm(3.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let b = plane(Point3::new(0.0, 2.5, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let at = |v: f64| {
            let rho = 3.0 + fmath::cos(v);
            Point3::new((rho * rho - 6.25).sqrt(), 2.5, fmath::sin(v))
        };
        let ends = [feet(&a, &b, at(0.2)), feet(&a, &b, at(1.5))];
        let m = between(
            &a,
            &b,
            [None, None],
            ends,
            TOL,
            1e-6,
            None,
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
        .unwrap();
        let Curve::Nurbs(c) = &m.curve else {
            panic!("a polyline")
        };
        let knots = c.knots();
        let mut far: f64 = 0.0;
        for w in knots.windows(2) {
            for i in 0..=128 {
                let t = w[0] + f64::from(i) / 128.0 * (w[1] - w[0]);
                let p = m.curve.point(t);
                for (s, on) in [&a, &b].into_iter().zip(&m.on) {
                    far = far.max((s.point(on.point(t)) - p).length());
                }
            }
        }
        assert!(far <= m.gap + 1e-14 && m.gap <= TOL, "{far:e} {:e}", m.gap);
    }

    /// A cylinder of radius 1 across the y axis touching `x^2 + y^2 = 4` at `T = (2, 0, 0)`,
    /// where both normals are `+x`: their cut through `y > 0` is
    /// `(x(z), sqrt(4 - x(z)^2), z)`, `x(z) = 1 + sqrt(1 - z^2)`, and reaches `T` at `z = 0`
    /// as a tangent end. Marched either way between `z = 0.8` and `T`, it ends exactly at
    /// `T`, closed on by a chord, every state is on both cylinders, every span within the
    /// tolerance, and it stays on the `y > 0` branch.
    #[test]
    fn a_tangent_end_is_closed_on_by_a_chord() {
        let a = cylinder(2.0);
        let frame = Frame::new(
            Point3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let b =
            Surface::Cylinder(Cylinder::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap());
        let rib = |z: f64| {
            let x = 1.0 + (1.0 - z * z).sqrt();
            Point3::new(x, (4.0 - x * x).sqrt(), z)
        };
        let t = Point3::new(2.0, 0.0, 0.0);
        let off = |q: Point3| {
            let ra = (q.x * q.x + q.y * q.y).sqrt();
            let rb = ((q.x - 1.0) * (q.x - 1.0) + q.z * q.z).sqrt();
            ((ra - 2.0).abs(), (rb - 1.0).abs())
        };
        for flip in [false, true] {
            let mut ends = [feet(&a, &b, rib(0.8)), feet(&a, &b, t)];
            if flip {
                ends.reverse();
            }
            let mut budget = Budget::new(1_000_000);
            let m = between(
                &a,
                &b,
                [None, None],
                ends,
                TOL,
                1e-6,
                None,
                &mut budget,
                &Stop::new(),
            )
            .unwrap();
            assert!(m.tangent_end);
            assert!(m.gap <= TOL);
            let pts = rib_points(&m);
            assert!(pts.len() > 2);
            let (first, last) = (pts[0], pts[pts.len() - 1]);
            let (from, to) = if flip { (t, rib(0.8)) } else { (rib(0.8), t) };
            assert!((first - from).length() <= 1e-9 && (last - to).length() <= 1e-9);
            for p in &pts {
                let (da, db) = off(*p);
                assert!(da <= 1e-9 && db <= 1e-9, "state off: {da:e} {db:e}");
                assert!(p.y >= 0.0 && p.z >= -1e-12, "on the y > 0 branch");
            }
            for p in rib_readings(&m) {
                let (da, db) = off(p);
                assert!(da <= TOL && db <= TOL, "span off: {da:e} {db:e}");
            }
        }
    }

    /// Two equal tori a little apart. Their outside cut lies in the
    /// midplane. The normals come within the tangent angle while the chord
    /// to the top still turns too far to close.
    #[test]
    fn a_shallow_cut_keeps_turning_towards_its_tangent_end() {
        let tol = 5e-6;
        let half = 0.012;
        let ring = |x| {
            let frame = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            Surface::Torus(
                Torus::new(
                    frame,
                    Length::from_mm(6.0),
                    Length::from_mm(4.0),
                    Sense::Forward,
                )
                .unwrap(),
            )
        };
        let (a, b) = (ring(-half), ring(half));
        let at = |r: f64, z| feet(&a, &b, Point3::new(0.0, (r * r - half * half).sqrt(), z));
        for ends in [[at(10.0, 0.0), at(6.0, 4.0)], [at(6.0, 4.0), at(10.0, 0.0)]] {
            let m = between(
                &a,
                &b,
                [None; 2],
                ends,
                tol,
                2e-5,
                None,
                &mut Budget::new(100_000),
                &Stop::new(),
            )
            .unwrap();
            assert!(m.tangent_end && m.gap <= tol);
            for (t, (p, _)) in [m.over.min(), m.over.max()].into_iter().zip(ends) {
                assert!(m.curve.point(t).distance(p) <= tol);
            }
            for p in rib_points(&m).into_iter().chain(rib_readings(&m)) {
                {
                    assert!(p.x.abs() <= tol && p.y > 0.0 && p.z >= -tol);
                    for x in [-half, half] {
                        let r = ((p.x - x) * (p.x - x) + p.y * p.y).sqrt() - 6.0;
                        assert!(((r * r + p.z * p.z).sqrt() - 4.0).abs() <= tol);
                    }
                }
            }
        }
    }

    /// The close onto a tangent end (RD53, row PF5486, which dropped the close-turn bound of
    /// row PF2367) where its chord turns under a step's [`TURN`]: the straight close, kept
    /// beside the arc that takes a chord turning past it (PF4046; the flat-nut groove's and
    /// 20980's closes in `flat_nut_groove_rounds.rs` and scx-difftest). On
    /// [`a_tangent_end_is_landed_on_along_its_branch`]'s cylinders, whose cut reaches `T`:
    /// - from `z = 0.001` the chord holds as one piece, ending exactly on `T`;
    /// - from `z = 0.005` it sags past the tolerance as one piece, so the last close
    ///   ([`Pieces::Bound`]) cuts it into the pieces its sag bound asks, each within the
    ///   tolerance of both cylinders and turning less than [`TURN`] from the last, ending
    ///   exactly on `T`.
    #[test]
    fn a_close_on_a_tangent_end_under_a_step_s_turn_is_the_straight_chord() {
        let a = cylinder(2.0);
        let frame = Frame::new(
            Point3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let b =
            Surface::Cylinder(Cylinder::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap());
        let pair = Pair {
            s: [&a, &b],
            dom: [None, None],
            tol: TOL,
            fin: None,
            touch: None,
        };
        let rib = |z: f64| {
            let x = 1.0 + (1.0 - z * z).sqrt();
            Point3::new(x, (4.0 - x * x).sqrt(), z)
        };
        // the cut's unit tangent at `rib(z)`, toward `T` (decreasing z)
        let toward = |z: f64| {
            let h = 1e-6;
            let d = rib(z - h) - rib(z + h);
            d * (1.0 / d.length())
        };
        let off = |q: Point3| {
            let ra = (q.x * q.x + q.y * q.y).sqrt();
            let rb = ((q.x - 1.0) * (q.x - 1.0) + q.z * q.z).sqrt();
            (ra - 2.0).abs().max((rb - 1.0).abs())
        };
        let state = |p: Point3| pair.state(feet(&a, &b, p).1).unwrap();
        let t_end = Point3::new(2.0, 0.0, 0.0);
        let last = state(t_end);

        let turns_under = |pts: &[Point3]| {
            pts.windows(3).all(|w| {
                let (u, v) = (w[1] - w[0], w[2] - w[1]);
                u.dot(v) / (u.length() * v.length()) > fmath::cos(TURN)
            })
        };

        let cur = state(rib(0.001));
        let corner = turn_of(&cur, &last, toward(0.001));
        assert!(corner > 0.0 && corner < TURN, "corner {corner}");
        let closed = |cur: &State, t: Vec3, pieces: Pieces| {
            let budget = &mut Budget::new(1_000_000);
            close(&pair, cur, &last, t, pieces, budget, &Stop::new()).unwrap()
        };
        let run = closed(&cur, toward(0.001), Pieces::One).expect("the chord holds");
        assert_eq!(run.len(), 1, "one straight piece");
        let (st, gap) = run[0];
        assert!(
            st.p.distance(t_end) <= 1e-12 && gap <= TOL,
            "{:?} {gap:e}",
            st.p
        );

        let (cur, t) = (state(rib(0.005)), toward(0.005));
        let corner = turn_of(&cur, &last, t);
        assert!(corner > 0.0 && corner < TURN, "corner {corner}");
        assert!(closed(&cur, t, Pieces::One).is_none(), "one piece sags");
        let run = closed(&cur, t, Pieces::Bound { left: 10_000 }).expect("the pieces hold");
        assert!(run.len() > 1, "cut into pieces");
        let pts: Vec<Point3> = core::iter::once(cur.p)
            .chain(run.iter().map(|(s, _)| s.p))
            .collect();
        assert!(pts[pts.len() - 1].distance(t_end) <= 1e-12);
        assert!(turns_under(&pts), "a piece turns past a step");
        for (p, (_, gap)) in pts[1..].iter().zip(&run) {
            assert!(
                off(*p) <= TOL && *gap <= TOL,
                "off {:e} gap {gap:e}",
                off(*p)
            );
        }
    }

    /// A plane tangent to the cylinder along a ruling has no direction to march: declined,
    /// not traced.
    #[test]
    fn a_tangent_plane_is_declined() {
        let a = cylinder(2.0);
        let b = plane(Point3::new(2.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let ends = [
            feet(&a, &b, Point3::new(2.0, 0.0, 0.0)),
            feet(&a, &b, Point3::new(2.0, 0.0, 3.0)),
        ];
        let mut budget = Budget::new(1_000_000);
        let got = between(
            &a,
            &b,
            [None, None],
            ends,
            TOL,
            1e-6,
            None,
            &mut budget,
            &Stop::new(),
        );
        assert_eq!(got.err(), Some(Miss::Declined));
    }

    /// Row PF6164: a plane through a point of a cylinder (radius 3), leaning `1e-4` rad along
    /// its axis from the tangent plane there, crosses it in `z = y^2 / 6e-4`. From that point
    /// to the one at `y = 9e-5` the surfaces cross at `1e-4` rad, under the march's tangent
    /// angle at both ends. The rib is the chord: on both surfaces, and the cut nowhere farther
    /// from it than its `z` run's quarter, `3.4e-6`, within the tolerance.
    #[test]
    fn a_short_rib_between_two_near_tangent_ends_is_its_chord() {
        let a = cylinder(3.0);
        let b = plane(Point3::new(3.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 1e-4));
        let on_cut = |y: f64| {
            let x = (9.0 - y * y).sqrt();
            Point3::new(x, y, y * y / (3.0 + x) / 1e-4)
        };
        let (p, q) = (on_cut(0.0), on_cut(9e-5));
        let tol = 5e-6;
        let ends = [feet(&a, &b, p), feet(&a, &b, q)];
        let (dom, budget) = ([None, None], &mut Budget::new(1_000_000));
        let got = chord_between(&a, &b, dom, ends, tol, 1e-6, budget).unwrap();
        // the march itself still declines two tangent ends
        let march = between(&a, &b, dom, ends, tol, 1e-6, None, budget, &Stop::new());
        assert_eq!(march.err(), Some(Miss::Declined));
        assert!(got.tangent_end && got.gap < 1e-8, "{got:?}");
        let at = |f: f64| {
            got.curve
                .point(got.over.min() + (got.over.max() - got.over.min()) * f)
        };
        assert!((at(0.0) - p).length() < 1e-9 && (at(1.0) - q).length() < 1e-9);
        for f in [0.25, 0.5, 0.75] {
            let x = at(f);
            assert!((x - on_cut(x.y)).length() < 3.5e-6, "{x:?}");
        }
    }

    /// A cut that bows farther than the tolerance from its ends' chord is not that chord: the
    /// test above to `y = 3e-4`, where the cut runs `1.5e-4` up the axis and the chord stands
    /// 3.75e-5 off it halfway, though within 4e-9 of both surfaces. The rib follows the cut, and
    /// so crosses a rail lying between the two where the cut does: the ring `z = 5.625e-5`
    /// round the cylinder at `y = 1.837e-4`, the chord at 1.125e-4. Each way along.
    #[test]
    fn a_short_rib_follows_a_cut_that_bows_off_its_chord() {
        let a = cylinder(3.0);
        let lean = 1e-4;
        let b = plane(Point3::new(3.0, 0.0, 0.0), Vec3::new(1.0, 0.0, lean));
        let on_cut = |y: f64| {
            let x = (9.0 - y * y).sqrt();
            Point3::new(x, y, y * y / (3.0 + x) / lean)
        };
        let (p, q) = (on_cut(0.0), on_cut(3e-4));
        let tol = 5e-6;
        for ends in [[p, q], [q, p]] {
            let feet = ends.map(|p| feet(&a, &b, p));
            let budget = &mut Budget::new(1_000_000);
            let got = chord_between(&a, &b, [None, None], feet, tol, 1e-6, budget).unwrap();
            assert!(got.tangent_end && got.gap < 1e-7, "{got:?}");
            let at = |f: f64| {
                got.curve
                    .point(got.over.min() + (got.over.max() - got.over.min()) * f)
            };
            assert!((at(0.0) - ends[0]).length() < 1e-9 && (at(1.0) - ends[1]).length() < 1e-9);
            let mut across = Vec::new();
            for i in 0..1000 {
                let (x, next) = (at(f64::from(i) / 1000.0), at(f64::from(i + 1) / 1000.0));
                assert!((x - on_cut(x.y)).length() <= tol, "{i}: {x:?}");
                let ring = 5.625e-5;
                if (x.z < ring) != (next.z < ring) {
                    across.push(x.y);
                }
            }
            let [y] = across[..] else {
                panic!("crosses the ring {across:?}")
            };
            assert!((y - (6.0 * lean * 5.625e-5_f64).sqrt()).abs() < tol, "{y}");
        }
    }

    /// A net is read past its side as its end piece runs on (PF7162): `z = u^2` over `u` in
    /// `[0, 1]`, read over `[0.9, 1.2]`, slopes as the parabola does. A sheet folded at `u = 1/2`,
    /// flat below and `z = 2 u - 1` above, is read over a box ending on the fold by the piece
    /// the box is in, and past its side by the last; a box past the side that holds the fold too
    /// has no one piece.
    #[test]
    fn a_net_is_read_past_its_side_by_its_end_piece() {
        let net = |degree: usize, knots: Vec<f64>, xz: &[(f64, f64)]| {
            let row = |&(x, z): &(f64, f64)| [0.0, 1.0].map(|y| [x, y, z]);
            let points: Vec<[f64; 3]> = xz.iter().flat_map(row).collect();
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(
                    KnotVector::new(degree, knots).unwrap(),
                    KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                    Net::new(xz.len(), 2, points).unwrap(),
                    None,
                )
                .unwrap(),
            ))
        };
        // the slope up the sheet at the box's middle, and its change
        let read = |s: &Surface, u0: f64, u1: f64| {
            let uv = Extent2d::from_corners(Point2::new(u0, 0.2), Point2::new(u1, 0.4)).unwrap();
            match Partials::over(s, uv) {
                Some(Partials::Middle { at, second, .. }) => Some((at[0].z, second[0].z)),
                Some(Partials::Whole(_)) | None => None,
            }
        };
        let holds = |x: Ivl, v: f64| x.lo <= v && v <= x.hi && x.hi - x.lo < 1e-9;
        let bowl = net(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            &[(0.0, 0.0), (0.5, 0.0), (1.0, 1.0)],
        );
        let (slope, bend) = read(&bowl, 0.9, 1.2).unwrap();
        assert!(holds(slope, 2.1) && holds(bend, 2.0), "{slope:?} {bend:?}");
        let fold = net(
            1,
            vec![0.0, 0.0, 0.5, 1.0, 1.0],
            &[(0.0, 0.0), (0.5, 0.0), (1.0, 1.0)],
        );
        for (u0, u1, want) in [(0.3, 0.5, 0.0), (0.5, 0.7, 2.0), (0.9, 1.2, 2.0)] {
            let (slope, _) = read(&fold, u0, u1).unwrap();
            assert!(holds(slope, want), "{u0} {u1}: {slope:?}");
        }
        // a box one float wide below the fold: its rounded middle is the fold itself
        let (slope, _) = read(&fold, 0.5_f64.next_down(), 0.5).unwrap();
        assert!(holds(slope, 0.0), "{slope:?}");
        assert!(read(&fold, 0.4, 1.2).is_none());
    }

    /// A rib is held to the sheets its branch was proved on. One net carries two flat walls,
    /// `x = 3 - 1e-4 z` and, folded back, its mirror image `x = 1e-4 z - 3`: each cuts the
    /// radius 3 cylinder in `y^2 = 6e-4 z - 1e-8 z^2`. On the `+x` wall from `y = 0` to `1e-4`
    /// the rib through the cut's point halfway holds. That point's mirror image is on both
    /// surfaces too, its two feet together, and has the same place across the first normal, 6
    /// off in height: a rib through it is not held.
    #[test]
    fn a_rib_through_a_second_sheet_is_not_held() {
        let (a, lean) = (cylinder(3.0), 1e-4_f64);
        let row = |side: f64, y: f64| [-1.0, 1.0].map(|z| [side * (3.0 - lean * z), y, z]);
        let points = [
            row(1.0, -1.0),
            row(1.0, 1.0),
            row(-1.0, 1.0),
            row(-1.0, -1.0),
        ]
        .concat();
        let b = Surface::Nurbs(Arc::new(
            NurbsSurface::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(4, 2, points).unwrap(),
                None,
            )
            .unwrap(),
        ));
        let pair = Pair {
            s: [&a, &b],
            dom: [None, None],
            tol: 5e-6,
            fin: None,
            touch: None,
        };
        let on = |side: f64, y: f64| {
            let x = (9.0 - y * y).sqrt();
            let p = Point3::new(side * x, y, y * y / (3.0 + x) / lean);
            pair.state(feet(&a, &b, p).1).unwrap()
        };
        let (first, last) = (on(1.0, 0.0), on(1.0, 1e-4));
        let branch = Branch::of(&pair, &first, &last).unwrap();
        let held = |mid: State| {
            let mut rib = Rib {
                states: vec![first],
                leads: Vec::new(),
                gap: 0.0,
                retried: false,
            };
            rib.close_with(first, vec![(mid, 0.0), (last, 0.0)])
                .unwrap();
            let m = cubic_rib(&rib, true).unwrap();
            branch.holds(&pair, &rib.states, &m)
        };
        assert_eq!(held(on(1.0, 5e-5)), Some(true));
        let far = on(-1.0, 5e-5);
        assert!((far.at[0].p - far.at[1].p).length() < 1e-12 && far.p.x < -2.9);
        assert_eq!(held(far), Some(false));
    }

    /// The chord's proof reads places, not a zone for them: with the cylinder and the plane of
    /// the test above moved by 2000 and the lean 2e-5 rad, the cut's branch from the foot to
    /// `y = 4e-5` is proved as at the origin.
    #[test]
    fn a_flat_cut_is_proved_one_branch_far_from_the_origin() {
        for far in [0.0, 2000.0] {
            let frame = Frame::new(
                Point3::new(far, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            );
            let a = Surface::Cylinder(
                Cylinder::new(frame.unwrap(), Length::from_mm(3.0), Sense::Forward).unwrap(),
            );
            let lean = 2e-5;
            let b = plane(Point3::new(far + 3.0, 0.0, 0.0), Vec3::new(1.0, 0.0, lean));
            let on_cut = |y: f64| {
                let x = (9.0 - y * y).sqrt();
                Point3::new(far + x, y, y * y / (3.0 + x) / lean)
            };
            let ends = [feet(&a, &b, on_cut(0.0)), feet(&a, &b, on_cut(4e-5))];
            let budget = &mut Budget::new(1_000_000);
            let got = chord_between(&a, &b, [None, None], ends, 5e-6, 1e-6, budget);
            assert!(got.is_ok(), "{far}");
        }
    }

    /// A cut that two near-tangent crossings do not share is never bridged, though the chord
    /// between them lies on both surfaces within the tolerance: the plane `x = sqrt(9 - h^2)`
    /// (`h` = 3e-4) cuts the radius 3 cylinder in two generators, `y = -h` and `y = h`. The
    /// surfaces cross at each at `1e-4` rad, and the chord across (6e-4 long, 1.5e-8 off the
    /// cylinder) stands `h` from either in its middle. So too along a slant between them, from
    /// one generator to a point up the other. Along one generator the cut is the chord.
    #[test]
    fn a_chord_between_two_separate_cuts_is_declined() {
        let h = 3e-4_f64;
        let x = (9.0 - h * h).sqrt();
        let a = cylinder(3.0);
        let b = plane(Point3::new(x, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let budget = &mut Budget::new(1_000_000);
        let mut ask = |p: Point3, q: Point3| {
            let ends = [feet(&a, &b, p), feet(&a, &b, q)];
            let dom = [None, None];
            let march = between(&a, &b, dom, ends, 5e-6, 1e-6, None, budget, &Stop::new());
            assert_eq!(march.err(), Some(Miss::Declined));
            let chord = chord_between(&a, &b, dom, ends, 5e-6, 1e-6, budget);
            chord.map(|m| m.gap)
        };
        for z in [0.0, 1e-4, 6e-4, 6e-3, 1.0] {
            let got = ask(Point3::new(x, -h, 0.0), Point3::new(x, h, z));
            assert_eq!(got.err(), Some(Miss::Declined), "{z}");
        }
        let got = ask(Point3::new(x, h, 0.0), Point3::new(x, h, 6e-4));
        assert!(got.is_ok_and(|gap| gap < 1e-9));
    }

    /// An end off the cut is not joined to it, though its feet are within the tolerance of each
    /// other: the plane leaning `1e-4` rad through the radius 3 cylinder's ruling at its foot cuts
    /// it in `z = y^2 / (6 lean)`. A place on the cylinder `6e-4` up at `y` = 1e-4 stands 5.8e-8
    /// off the plane and 5.8e-4 from the cut (1.7e-5 up there). The place on the cut is joined.
    #[test]
    fn an_end_off_a_flat_cut_is_not_joined_to_it() {
        let lean = 1e-4;
        let a = cylinder(3.0);
        let b = plane(Point3::new(3.0, 0.0, 0.0), Vec3::new(1.0, 0.0, lean));
        let y = 1e-4_f64;
        let x = (9.0 - y * y).sqrt();
        let joined = |z: f64| {
            let foot = feet(&a, &b, Point3::new(3.0, 0.0, 0.0));
            let ends = [foot, feet(&a, &b, Point3::new(x, y, z))];
            let budget = &mut Budget::new(1_000_000);
            chord_between(&a, &b, [None, None], ends, 5e-6, 1e-6, budget).is_ok()
        };
        assert!(joined(y * y / (3.0 + x) / lean));
        assert!(!joined(6e-4));
    }

    /// Both ends tangent and no rib between them: along a ruling where the plane touches the
    /// cylinder, the surfaces do not turn apart anywhere; and where a cylinder across touches
    /// the first twice, the normals are parallel at both ends and the cut between them is a
    /// half turn of an ellipse on either side.
    #[test]
    fn two_tangent_ends_are_declined() {
        let a = cylinder(2.0);
        let touching = plane(Point3::new(2.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let across =
            Surface::Cylinder(Cylinder::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap());
        let p = Point3::new;
        for (b, ends) in [
            (&touching, [p(2.0, 0.0, 0.0), p(2.0, 0.0, 3.0)]),
            (&across, [p(2.0, 0.0, 0.0), p(-2.0, 0.0, 0.0)]),
        ] {
            let round =
                Extent2d::from_corners(Point2::new(-4.0, -4.0), Point2::new(4.0, 4.0)).unwrap();
            let got = from_tangent_end(
                &a,
                b,
                [None, None],
                &round,
                2,
                ends.map(|q| feet(&a, b, q)),
                TOL,
                1e-6,
                0.0,
                &mut Budget::new(1_000_000),
                &Stop::new(),
            );
            assert_eq!(got.err(), Some(Miss::Declined));
        }
    }

    /// A far end a unit off the cut (the plane across the axis meets the cylinder in one
    /// circle; the end is above it): its corrected place is past `reach`, so no rib.
    #[test]
    fn an_end_off_the_cut_is_declined() {
        let a = cylinder(2.0);
        let b = plane(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let ends = [
            feet(&a, &b, Point3::new(2.0, 0.0, 0.0)),
            feet(&a, &b, Point3::new(0.0, 2.0, 1.0)),
        ];
        let mut budget = Budget::new(1_000_000);
        let got = between(
            &a,
            &b,
            [None, None],
            ends,
            TOL,
            1e-6,
            None,
            &mut budget,
            &Stop::new(),
        );
        assert_eq!(got.err(), Some(Miss::Declined));
    }

    /// A round, its cut by section angle and the angle back from a point.
    type Cut<'a> = (
        &'a Surface,
        &'a dyn Fn(f64) -> Point3,
        &'a dyn Fn(Point3) -> f64,
    );

    /// The end cylinder `x^2 + y^2 = 100` touched at `(10, 0, 0)` by a round of radius 1, a
    /// cylinder about `x = 9` and a torus of major radius 20 through it. Each rib is exact at
    /// every section angle: it is a cubic within the tolerance, the curve's end away from the
    /// touching one leaves along the surfaces' own cut, and the other end's parameters may be
    /// given a turn away (row `PF901`).
    #[test]
    fn a_tangent_end_rib_follows_an_analytic_round() {
        let end = cylinder(10.0);
        let mm = Length::from_mm;
        let axis = Frame::new(
            Point3::new(9.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let straight = Surface::Cylinder(Cylinder::new(axis, mm(1.0), Sense::Forward).unwrap());
        let about = Frame::new(
            Point3::new(29.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(-1.0, 0.0, 0.0),
        )
        .unwrap();
        let turned = Surface::Torus(Torus::new(about, mm(20.0), mm(1.0), Sense::Forward).unwrap());
        // the cut at the section angle `s` from the touching point
        let on_straight = |s: f64| {
            let x = 9.0 + fmath::cos(s);
            Point3::new(x, (100.0 - x * x).max(0.0).sqrt(), fmath::sin(s))
        };
        let on_turned = |s: f64| {
            let rho = 20.0 - fmath::cos(s);
            let x = (100.0 + 29.0 * 29.0 - rho * rho) / 58.0;
            Point3::new(x, (100.0 - x * x).max(0.0).sqrt(), fmath::sin(s))
        };
        // the section angle of a point on each
        let of_straight = |q: Point3| fmath::atan2(q.z, q.x - 9.0);
        let of_turned = |q: Point3| fmath::atan2(q.z, 20.0 - fmath::hypot(29.0 - q.x, q.y));
        let cuts: [Cut<'_>; 2] = [
            (&straight, &on_straight, &of_straight),
            (&turned, &on_turned, &of_turned),
        ];
        let top = 1.2;
        let turn = |s: &Surface| s.domain().u.period().unwrap();
        for (round, cut, angle) in cuts {
            let touch = feet(round, &end, cut(0.0));
            let (p, [on, uv]) = feet(round, &end, cut(top));
            for (k, reversed) in [(0.0, false), (1.0, false), (-1.0, true)] {
                let far = (
                    p,
                    [
                        Point2::new(on.x + k * turn(round), on.y),
                        Point2::new(uv.x - k * turn(&end), uv.y),
                    ],
                );
                let ends = if reversed { [far, touch] } else { [touch, far] };
                let all = Extent2d::from_bounds(-1e3, -1e3, 1e3, 1e3).unwrap();
                let mut budget = Budget::new(1_000_000);
                let m = from_tangent_end(
                    round,
                    &end,
                    [None, None],
                    &all,
                    2,
                    ends,
                    TOL,
                    1e-6,
                    0.0,
                    &mut budget,
                    &Stop::new(),
                )
                .unwrap();
                assert!(m.tangent_end && m.gap <= TOL, "{}", m.gap);
                let Curve::Nurbs(c) = &m.curve else {
                    panic!("no spline")
                };
                assert_eq!(c.degree(), 3);
                let from = |t: f64| if reversed { -t } else { t };
                for i in 0..=200 {
                    let t = f64::from(i) / 200.0;
                    let q = m.curve.point(from(t));
                    let off = (q - cut(angle(q))).length();
                    assert!(off <= TOL, "{off:e} at {t}");
                    for (s, pc) in [round, &end].into_iter().zip(&m.on) {
                        let off = (s.point(pc.point(from(t))) - q).length();
                        assert!(off <= 2.0 * TOL, "{off:e} at {t}");
                    }
                }
                let h = 1e-5;
                let d = cut(top + h) - cut(top - h);
                let side = if reversed {
                    Approach::Above
                } else {
                    Approach::Below
                };
                let [_, [x, y, z]] = c.derivs::<2>(from(1.0), side).unwrap();
                let got = Vec3::new(x, y, z);
                let sine = got.cross(d).length() / (got.length() * d.length());
                assert!(sine <= 1e-9, "{sine:e}");
            }
        }
    }

    /// The round of `a_tangent_end_rib_follows_an_analytic_round` (the unit cylinder about
    /// `(9, 0, 0)` along y, inside the end cylinder `x^2 + y^2 = 100`): it touches the end at
    /// section angle 0 and crosses it at 1.2. [`tangent_end`] reads the touch as the tangent
    /// end in either order, before any cut (row PF4272, the pin's `calc_fillet_int_side_face`
    /// at a tangent end); two crossings (1.2 and -1.2) hold none, and neither do two ends
    /// within `4 tol`.
    #[test]
    fn tangent_end_reads_which_rail_end_the_round_touches_its_end_at() {
        let end = cylinder(10.0);
        let axis = Frame::new(
            Point3::new(9.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let round =
            Surface::Cylinder(Cylinder::new(axis, Length::from_mm(1.0), Sense::Forward).unwrap());
        let cut = |s: f64| {
            let x = 9.0 + fmath::cos(s);
            Point3::new(x, (100.0 - x * x).max(0.0).sqrt(), fmath::sin(s))
        };
        let touch = feet(&round, &end, cut(0.0));
        let cross = feet(&round, &end, cut(1.2));
        let below = feet(&round, &end, cut(-1.2));
        let read = |ends| tangent_end(&round, &end, [None, None], ends, TOL);
        let (k, sine) = read([touch, cross]).unwrap();
        assert!(k == 0 && sine <= 1e-12, "{sine:e}");
        assert_eq!(read([cross, touch]).map(|(k, _)| k), Some(1));
        assert_eq!(read([below, cross]), None);
        assert_eq!(read([touch, touch]), None);
    }

    /// The round of `a_tangent_end_rib_follows_an_analytic_round` with its axis turned by
    /// `1e-4` about `(9, 0, 0)`: it crosses the end cylinder at that small angle instead of
    /// touching it, and the rib from the crossing bends at a knee within a few thousandths of
    /// the section's start. Only the spans off the rib are halved there (the pin's
    /// `transverse_start`, #24070): the rib is a cubic within the tolerance at every section
    /// angle, where even spans run out at 1024 before the knee is followed.
    #[test]
    fn a_tangent_end_rib_follows_a_round_that_crosses_its_end_at_a_shallow_angle() {
        let end = cylinder(10.0);
        let (se, ce) = (fmath::sin(1e-4), fmath::cos(1e-4));
        let (d, x) = (Vec3::new(se, ce, 0.0), Vec3::new(ce, -se, 0.0));
        let c = Point3::new(9.0, 0.0, 0.0);
        let axis = Frame::new(c, d, x).unwrap();
        let round =
            Surface::Cylinder(Cylinder::new(axis, Length::from_mm(1.0), Sense::Forward).unwrap());
        // the cut at the section angle `s`: `a^2 + 18 sin(e) a + cos(s)^2 + 18 cos(s) cos(e)
        // - 19 = 0` along the axis, the root that grows with `s`
        let cut = |s: f64| {
            let cs = fmath::cos(s);
            let k = cs * cs + 18.0 * cs * ce - 19.0;
            let a = -9.0 * se + (81.0 * se * se - k).sqrt();
            c + d * a + x * cs + Vec3::new(0.0, 0.0, fmath::sin(s))
        };
        let angle = |q: Point3| fmath::atan2(q.z, (q - c).dot(x));
        let top = 1.2;
        let start = feet(&round, &end, cut(0.0));
        let far = feet(&round, &end, cut(top));
        let pair = Pair {
            s: [&round, &end],
            dom: [None, None],
            tol: TOL,
            fin: None,
            touch: None,
        };
        let (f0, e0) = (start.1[0], start.1[1]);
        let (f1, _) = (far.1[0], far.1[1]);
        assert!(
            transverse_start(&pair, 0, 2, f0, e0, f1.x - f0.x, f1.y - f0.y)
                .is_some_and(|s| s.adaptive)
        );
        let all = Extent2d::from_bounds(-1e3, -1e3, 1e3, 1e3).unwrap();
        let mut budget = Budget::new(1_000_000);
        let m = from_tangent_end(
            &round,
            &end,
            [None, None],
            &all,
            2,
            [start, far],
            TOL,
            1e-6,
            0.0,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(m.tangent_end && m.gap <= TOL, "{}", m.gap);
        let Curve::Nurbs(n) = &m.curve else {
            panic!("no spline")
        };
        assert!(n.points().len() < 1024, "{}", n.points().len());
        for i in 0..=2000 {
            let t = f64::from(i) / 2000.0;
            let q = m.curve.point(t);
            let off = (q - cut(angle(q))).length();
            assert!(off <= TOL, "{off:e} at {t}");
        }
    }

    /// A chamfer's flat section (the plane through `(10, 0, 0)` spanned by its section
    /// `(-sin e, 0, cos e)` and its rail, about `(sin d, cos d, 0)`) leaving the end cylinder
    /// `x^2 + y^2 = 100` at its rail end across it at a slant (`e = 4e-4`, `d = 2e-4`: its
    /// normal within a thousandth of a radian of the cylinder's, so a tangent end). Along the
    /// section the rib runs as `alpha ~ sqrt(s)` past a knee near `s = 2.5e-4`: the pin's
    /// order-1 arm of `transverse_start` (#24070) takes the section at
    /// `s = t (lin + (1 - lin) t)`, in which the rib has no knee, and halves only the spans off
    /// it. The rib is built from its tangent end within the tolerance on both surfaces.
    #[test]
    fn a_chamfer_rib_crossing_its_end_at_a_slant_is_built_from_its_tangent_end() {
        let end = cylinder(10.0);
        let (e, d) = (4e-4_f64, 2e-4_f64);
        let section = Vec3::new(-fmath::sin(e), 0.0, fmath::cos(e));
        let rail = Vec3::new(fmath::sin(d), fmath::cos(d), 0.0);
        let z = section.cross(rail);
        let z = z * (1.0 / z.length());
        let o = Point3::new(10.0, 0.0, 0.0);
        let frame = Frame::new(o, z, section).unwrap();
        let chamfer = Surface::Plane(Plane::new(frame));
        // the other rail, two along the section: its crossing with the cylinder
        let along = z.cross(section);
        let q = o + section * 2.0;
        let a = along.x * along.x + along.y * along.y;
        let b = q.x * along.x + q.y * along.y;
        let c = q.x * q.x + q.y * q.y - 100.0;
        let v = (-b + (b * b - a * c).sqrt()) / a;
        let far = q + along * v;
        let ends = [feet(&chamfer, &end, o), feet(&chamfer, &end, far)];
        let pair = Pair {
            s: [&chamfer, &end],
            dom: [None, None],
            tol: TOL,
            fin: None,
            touch: None,
        };
        let (f0, e0, f1) = (ends[0].1[0], ends[0].1[1], ends[1].1[0]);
        let ts = transverse_start(&pair, 0, 1, f0, e0, f1.x - f0.x, f1.y - f0.y).unwrap();
        assert!(
            ts.adaptive && 0.0 < ts.sigma_lin && ts.sigma_lin < 1.0,
            "{ts:?}"
        );
        let round = Extent2d::from_bounds(0.0, -1e3, 2.0, 1e3).unwrap();
        let mut budget = Budget::new(1_000_000);
        let m = from_tangent_end(
            &chamfer,
            &end,
            [None, None],
            &round,
            1,
            ends,
            TOL,
            1e-6,
            0.0,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(m.tangent_end && m.gap <= TOL, "{}", m.gap);
        let Curve::Nurbs(n) = &m.curve else {
            panic!("no spline")
        };
        assert!(n.points().len() < 128, "{}", n.points().len());
        for i in 0..=2000 {
            let t = f64::from(i) / 2000.0;
            let p = m.curve.point(t);
            let off_end = ((p.x * p.x + p.y * p.y).sqrt() - 10.0).abs();
            let off_chamfer = (p - o).dot(z).abs();
            assert!(
                off_end.max(off_chamfer) <= TOL,
                "{off_end:e} {off_chamfer:e} at {t}"
            );
        }
    }

    /// The untilted round touches the end cylinder: no knee.
    #[test]
    fn a_touching_round_has_no_knee() {
        let end = cylinder(10.0);
        let axis = Frame::new(
            Point3::new(9.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let round =
            Surface::Cylinder(Cylinder::new(axis, Length::from_mm(1.0), Sense::Forward).unwrap());
        let pair = Pair {
            s: [&round, &end],
            dom: [None, None],
            tol: TOL,
            fin: None,
            touch: None,
        };
        let (_, [f0, e0]) = feet(&round, &end, Point3::new(10.0, 0.0, 0.0));
        assert!(transverse_start(&pair, 0, 2, f0, e0, 1.2, 0.5).is_none());
    }

    /// The rib as `geom` asks it: marched from a tangent end, else between its ends.
    fn rib(a: &Surface, b: &Surface, ends: [(Point3, [Point2; 2]); 2], tol: f64) -> Marched {
        let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let mut budget = Budget::new(10_000_000);
        let stop = Stop::new();
        let got = from_tangent_end(
            a,
            b,
            [None, None],
            &unit,
            2,
            ends,
            tol,
            1e-6,
            0.0,
            &mut budget,
            &stop,
        );
        match got {
            Err(Miss::Declined) => between(
                a,
                b,
                [None, None],
                ends,
                tol,
                1e-6,
                None,
                &mut budget,
                &stop,
            ),
            got => got,
        }
        .unwrap_or_else(|e| panic!("{e:?}"))
    }

    /// A net on degree-1 or -2 knots without inner ones.
    fn net(rows: usize, cols: usize, pts: Vec<[f64; 3]>, w: Option<Vec<f64>>) -> Surface {
        let knots = |n: usize| {
            let mut k = vec![0.0; n];
            k.extend(vec![1.0; n]);
            KnotVector::new(n - 1, k).unwrap()
        };
        let w = w.map(|w| Net::new(rows, cols, w).unwrap());
        let pts = Net::new(rows, cols, pts).unwrap();
        let n = NurbsSurface::new(knots(rows), knots(cols), pts, w).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// The pin's fixtures of #24070 (`transverse_chamfer_surfaces`, `transverse_round_surfaces`):
    /// a rational blend over `[-10, 80]` degrees about the z axis on the cylinder of radius `r`
    /// (`u = 0` there at `z = -h`, `u = 1` on `z = 0`), a chamfer of width `h` or a round of
    /// radius `h`, and the end plane `y = r cos(angle)` as a bilinear net; with the rib's ends,
    /// on the cylinder and on `z = 0`.
    fn transverse(r: f64, h: f64, angle_deg: f64, round: bool) -> (Surface, Surface, [Point3; 2]) {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let a0 = (-10.0_f64).to_radians();
        let (s0, c0) = (fmath::sin(a0), fmath::cos(a0));
        let rows: &[(f64, f64, f64)] = if round {
            &[(r, -h, 1.0), (r, 0.0, w), (r + h, 0.0, 1.0)]
        } else {
            &[(r, -h, 1.0), (r + h, 0.0, 1.0)]
        };
        let mut pts = Vec::new();
        let mut ws = Vec::new();
        for &(rho, z, wu) in rows {
            let (p0, p2) = ([rho * s0, rho * c0], [rho * c0, -rho * s0]);
            pts.extend([
                [p0[0], p0[1], z],
                [p0[0] + p2[0], p0[1] + p2[1], z],
                [p2[0], p2[1], z],
            ]);
            ws.extend([wu, wu * w, wu]);
        }
        let blend = net(rows.len(), 3, pts, Some(ws));
        let theta = angle_deg.to_radians();
        let y = r * fmath::cos(theta);
        let (x0, x1) = (-0.5 * r, r + h + 0.5 * r);
        let (z0, z1) = (-h - 0.5 * r, 0.5 * r);
        let end = net(
            2,
            2,
            vec![[x0, y, z0], [x0, y, z1], [x1, y, z0], [x1, y, z1]],
            None,
        );
        let start = Point3::new(r * fmath::sin(theta), y, -h);
        let other = Point3::new(((r + h) * (r + h) - y * y).max(0.0).sqrt(), y, 0.0);
        (blend, end, [start, other])
    }

    /// The pin's `a_chamfer_rib_at_a_shallow_transverse_crossing_certifies_cleanly` and
    /// `a_round_rib_at_a_shallow_transverse_crossing_certifies_cleanly` (#24070): a chamfer and
    /// a round on a cylinder meeting an end plane tangent to the cylinder (0 degrees) or across
    /// it at a shallow angle. Every rib is built within the tolerance, its point on both
    /// surfaces at their pcurves. A round within a thousandth of a radian of tangent is marched
    /// from its tangent end (the knee halved where it is off); a chamfer's ends are never
    /// tangent (its surface leaves the cylinder at 45 degrees), and wider angles are not, so
    /// those are marched between their ends (the pin's quadratic section map for a chamfer,
    /// contact order 1, is for a chamfer that meets its end surface within the tangent angle:
    /// `a_chamfer_rib_crossing_its_end_at_a_slant_is_built_from_its_tangent_end`).
    #[test]
    fn ribs_at_a_shallow_transverse_crossing_are_built() {
        let chamfers = [(0.45, 0.25, 1e-5), (0.45, 1.0, 1e-6)]
            .map(|(r, h, tol)| (r, h, tol, false, &[0.0, 0.01, 0.05, 0.64, 2.0, 5.0][..]));
        let rounds = [(0.45, 0.2, 1e-6), (12.5, 2.0, 1e-5)]
            .map(|(r, h, tol)| (r, h, tol, true, &[0.0, 0.05, 0.64, 2.0][..]));
        for (r, h, tol, round, angles) in chamfers.into_iter().chain(rounds) {
            for &angle in angles {
                let at = format!("r {r} h {h} round {round} angle {angle}");
                let (blend, end, [p0, p1]) = transverse(r, h, angle, round);
                let ends = [feet(&blend, &end, p0), feet(&blend, &end, p1)];
                let m = rib(&blend, &end, ends, tol);
                assert!(m.gap <= tol, "{at}: {:e}", m.gap);
                // under a thousandth of a radian: from the tangent end
                assert_eq!(m.tangent_end, round && angle < 0.06, "{at}");
                let (lo, hi) = (m.over.min(), m.over.max());
                for i in 0..=400 {
                    let t = lo + (hi - lo) * f64::from(i) / 400.0;
                    let q = m.curve.point(t);
                    for (s, pc) in [&blend, &end].into_iter().zip(&m.on) {
                        let off = (s.point(pc.point(t)) - q).length();
                        assert!(off <= 2.0 * tol, "{at}: {off:e} at {t}");
                    }
                }
            }
        }
    }

    /// The plane `z = 0` as the round, `S(u, v) = (2v - 1/2, u, 0)` (its section along `u`),
    /// and the end surface `z = x^2 - y^3` (a bicubic net over `x` in `[-1/2, 3/2]`, `y` in
    /// `[-1/5, 6/5]`): they touch at the origin, and the round stands off the end surface as
    /// `y^3` along its section, contact of order 3. The rib is `x = y^(3/2)`, from the tangent
    /// end at the origin to `(1, 1, 0)`; in `t` with `y = t^2` it is the cubic `(t^3, t^2, 0)`.
    fn cubic_contact_surfaces() -> (Surface, Surface) {
        let round = net(
            2,
            2,
            vec![
                [-0.5, 0.0, 0.0],
                [1.5, 0.0, 0.0],
                [-0.5, 1.0, 0.0],
                [1.5, 1.0, 0.0],
            ],
            None,
        );
        // z = f(x) + g(y), each in Bernstein form over its parameter
        let (x0, lx, y0, ly) = (-0.5, 2.0, -0.2, 1.4);
        let fx = [x0 * x0, x0 * x0 + x0 * lx, (x0 + lx) * (x0 + lx)];
        let (c0, c1, c2, c3) = (
            -y0 * y0 * y0,
            -3.0 * y0 * y0 * ly,
            -3.0 * y0 * ly * ly,
            -ly * ly * ly,
        );
        let gy = [
            c0,
            c0 + c1 / 3.0,
            c0 + 2.0 * c1 / 3.0 + c2 / 3.0,
            c0 + c1 + c2 + c3,
        ];
        let mut pts = Vec::new();
        for (i, f) in fx.iter().enumerate() {
            for (j, g) in gy.iter().enumerate() {
                let x = x0 + lx * i as f64 / 2.0;
                let y = y0 + ly * j as f64 / 3.0;
                pts.push([x, y, f + g]);
            }
        }
        (round, net(3, 4, pts, None))
    }

    /// The fork's tangency-labs/smlib@cd47efd (the pin's `tangent_end_rib_with`, row
    /// `PF1287`): at an odd contact order the rib is taken at `s = t^2` with zero speed at the
    /// tangent end, its second derivative there `2 (s1 - s0) dX/ds`. On
    /// [`cubic_contact_surfaces`] that rib is a cubic in `t`, so the first stations hold it;
    /// every point lies on `x = y^(3/2)`, `z = 0`, and the curve leaves the origin with zero
    /// speed along `y`.
    #[test]
    fn a_rib_of_odd_contact_order_leaves_its_tangent_end_with_zero_speed() {
        let (round, end) = cubic_contact_surfaces();
        let o = feet(&round, &end, Point3::ORIGIN);
        let far = feet(&round, &end, Point3::new(1.0, 1.0, 0.0));
        let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let mut budget = Budget::new(1_000_000);
        let m = from_tangent_end(
            &round,
            &end,
            [None, None],
            &unit,
            3,
            [o, far],
            TOL,
            1e-6,
            0.0,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(m.tangent_end && m.gap <= TOL, "{}", m.gap);
        let Curve::Nurbs(n) = &m.curve else {
            panic!("no spline")
        };
        assert!(n.points().len() <= 12, "{}", n.points().len());
        let [p0, p1] = [n.points()[0], n.points()[1]];
        let apart = (0..3).map(|k| (p1[k] - p0[k]).abs()).fold(0.0, f64::max);
        assert!(
            apart <= 1e-15,
            "zero speed at the tangent end: {p0:?} {p1:?}"
        );
        for i in 0..=400 {
            let t = f64::from(i) / 400.0;
            let q = m.curve.point(t);
            let off = (q.x - {
                let y = q.y.max(0.0);
                y * y.sqrt()
            })
            .abs()
            .max(q.z.abs());
            assert!(off <= TOL, "{off:e} at {t}");
        }
        // the round's section run linearly (an even order's) needs far more stations
        let lin = from_tangent_end(
            &round,
            &end,
            [None, None],
            &unit,
            2,
            [o, far],
            TOL,
            1e-6,
            0.0,
            &mut budget,
            &Stop::new(),
        );
        if let Ok(lin) = lin {
            let Curve::Nurbs(l) = &lin.curve else {
                panic!("no spline")
            };
            assert!(
                l.points().len() > 4 * n.points().len(),
                "{}",
                l.points().len()
            );
        }
    }

    /// The pin's `a_zero_speed_rib_at_a_singular_end_surface_is_not_built`: an end surface
    /// whose row `u = 0` collapses to the tangent end has no tangent plane there, so no
    /// zero-speed rib is solved from it (the pin's `TangentEndSingular`).
    #[test]
    fn a_zero_speed_rib_at_a_singular_end_surface_is_not_built() {
        let (round, _) = cubic_contact_surfaces();
        // E(u, v) = (u - 1/2, u, (2v - 1) u): its row u = 0 is the point (-1/2, 0, 0)
        let end = net(
            2,
            2,
            vec![
                [-0.5, 0.0, 0.0],
                [-0.5, 0.0, 0.0],
                [0.5, 1.0, -1.0],
                [0.5, 1.0, 1.0],
            ],
            None,
        );
        let pair = Pair {
            s: [&round, &end],
            dom: [None, None],
            tol: TOL,
            fin: None,
            touch: None,
        };
        assert!(
            zero_speed_ends(&pair, 0, 1.0, Point2::new(0.0, 0.0), Point2::new(0.0, 0.5)).is_none()
        );
        // the same at a regular point of the end surface (u = 1/2) is solved
        let flat = cubic_contact_surfaces().1;
        let pair = Pair {
            s: [&round, &flat],
            dom: [None, None],
            tol: TOL,
            fin: None,
            touch: None,
        };
        let (x2, on, uv) = zero_speed_ends(
            &pair,
            0,
            1.0,
            Point2::new(0.0, 0.25),
            Point2::new(0.25, 1.0 / 7.0),
        )
        .unwrap();
        assert_eq!(on, [2.0, 0.0]);
        assert!((x2[1] - 2.0).abs() < 1e-12 && x2[0].abs() < 1e-12 && x2[2].abs() < 1e-12);
        assert!(
            uv[0].abs() < 1e-12 && (uv[1] - 2.0 / 1.4).abs() < 1e-12,
            "{uv:?}"
        );
    }

    /// The pin's `standoff_surfaces` (#20421): the quarter cylinder `z = r - sqrt(r^2 - x^2)`
    /// (section `u`, along `v`) and the biquadratic `z = x^2 / (4 r) + y^2 / r + d` touching it
    /// at the origin when `d` is 0, lifted by `d` along its normal there, as the end face of a
    /// seam held as a touch stands off the tangent end. They meet on
    /// `y^2 = r z - x^2 / 4 - r d`, which misses the origin. Returned with the rib's other
    /// end, on the rail `x = z = r`.
    fn standoff_surfaces(r: f64, d: f64) -> (Surface, Surface, Point3) {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let (y0, y1) = (-r, r);
        let mut pts = Vec::new();
        for q in [[0.0, 0.0], [r, 0.0], [r, r]] {
            pts.push([q[0], y0, q[1]]);
            pts.push([q[0], y1, q[1]]);
        }
        let fillet = net(3, 2, pts, Some(vec![1.0, 1.0, w, w, 1.0, 1.0]));
        let (c, b) = (1.0 / (4.0 * r), 1.0 / r);
        let bern =
            |k: f64, x0: f64, h: f64| [k * x0 * x0, k * x0 * (x0 + h), k * (x0 + h) * (x0 + h)];
        let (x0, hx, hy) = (-0.25 * r, 1.5 * r, 2.0 * r);
        let (zx, zy) = (bern(c, x0, hx), bern(b, y0, hy));
        let halves = [0.0, 0.5, 1.0];
        let mut pts = Vec::new();
        for (fx, zi) in halves.iter().zip(zx) {
            for (fy, zj) in halves.iter().zip(zy) {
                pts.push([x0 + hx * fx, y0 + hy * fy, zi + zj + d]);
            }
        }
        let end = net(3, 3, pts, None);
        let other = Point3::new(r, ((r - c * r * r - d) / b).sqrt(), r);
        (fillet, end, other)
    }

    /// A tangent end whose end surface stands off it by `d`, past the tolerance, either way
    /// (the pin's `a_rib_at_a_standoff_within_what_the_model_allows_is_the_rib_of_that_standoff`,
    /// at a tolerance under `|d|`: scx keeps the plain rib within it). With no standoff
    /// allowed, or less than the surface's, no rib from it is solved. With the standoff
    /// allowed it is the rib of the end surface moved to the tangent end, the move taken off
    /// toward the other rail (`lambda(t) = lambda0 (1 - t^2)`, contact order 2): from the
    /// tangent end to the other end exactly, the curve and the round's pcurve within the
    /// tolerance of the closed-form rib at the same parameter, the end surface's within it
    /// of that rib's foot, and the gap it reports holding the standoff.
    #[test]
    fn a_rib_at_a_standoff_within_what_the_model_allows_is_the_rib_of_that_standoff() {
        let (tol, r) = (1e-6, 1.0);
        let p = Point3::new(0.0, 0.0, 0.0);
        let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        for d in [-4e-6, 4e-6] {
            let (fillet, end, other) = standoff_surfaces(r, d);
            let ends = [feet(&fillet, &end, p), feet(&fillet, &end, other)];
            let solve = |allow: f64| {
                from_tangent_end(
                    &fillet,
                    &end,
                    [None, None],
                    &unit,
                    2,
                    ends,
                    tol,
                    1e-6,
                    allow,
                    &mut Budget::new(10_000_000),
                    &Stop::new(),
                )
            };
            for allow in [0.0, 0.5 * f64::abs(d)] {
                assert_eq!(solve(allow).err(), Some(Miss::Declined), "{d:e} {allow:e}");
            }
            let m = solve(2e-5).unwrap_or_else(|e| panic!("{d:e}: {e:?}"));
            let lambda0 = m.standoff.unwrap();
            assert!(
                (lambda0.abs() - d.abs()).abs() <= 1e-15,
                "{d:e}: {lambda0:e}"
            );
            assert!(
                m.gap >= d.abs() && m.gap <= tol + d.abs(),
                "{d:e}: {:e}",
                m.gap
            );
            // (the ends to the interpolation's rounding)
            for (t, q) in [(m.over.min(), p), (m.over.max(), other)] {
                let off = (m.curve.point(t) - q).length();
                assert!(off <= 1e-15, "{d:e} at {t}: {off:e}");
            }
            for i in 0..=1000 {
                let t = f64::from(i) / 1000.0;
                // the closed-form rib: on the round's section `t`, with the point
                // `d (1 - t^2)` above it on the end surface
                let q = fillet.point(Point2::new(t, 0.5));
                let y2 = r * q.z - q.x * q.x / 4.0 - r * d * t * t;
                let x = Point3::new(q.x, y2.max(0.0).sqrt(), q.z);
                let foot = x + Vec3::new(0.0, 0.0, d * (1.0 - t * t));
                let [on_a, on_b] = [fillet.point(m.on[0].point(t)), end.point(m.on[1].point(t))];
                let off = (m.curve.point(t) - x)
                    .length()
                    .max((on_a - x).length())
                    .max((on_b - foot).length());
                assert!(off <= tol, "{d:e} at {t}: {off:e}");
            }
        }
    }

    /// The pin's `an_endpoint_slightly_past_an_open_boundary_traces_without_leaving_domain`
    /// (#23575, `surface_plane_curve`): the patch `(u, v, u^2 / 10)` over the unit square,
    /// bounded there, cut by the plane `x + 1e-5 y = 0`, from `(0, 0, 0)` on its open side
    /// `u = 0` to `(-1e-5, 1, 1e-11)`, just behind it, well within the tolerance `4e-5` (as a
    /// projection onto the plane places a rib's end at a shallow concave mitre). The end's
    /// parameters widen the domain the march keeps to (the pin's: the accepted ends' widen
    /// its trace domain): the rib runs from end to end on both surfaces.
    #[test]
    fn an_end_just_past_an_open_side_of_its_domain_is_marched_to() {
        let x = |u: f64, v: f64| [u, v, 0.1 * u * u];
        // a quadratic in u (rows) by a line in v (columns)
        let a = net(
            3,
            2,
            vec![
                x(0.0, 0.0),
                x(0.0, 1.0),
                [0.5, 0.0, 0.0],
                [0.5, 1.0, 0.0],
                x(1.0, 0.0),
                x(1.0, 1.0),
            ],
            None,
        );
        let q = a.point(Point2::new(0.3, 0.6));
        assert!(
            (q - Point3::new(0.3, 0.6, 0.009)).length() <= 1e-12,
            "{q:?}"
        );
        let b = plane(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 1e-5, 0.0));
        let tol = 4e-5;
        let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let (start, end) = (Point3::new(0.0, 0.0, 0.0), Point3::new(-1e-5, 1.0, 1e-11));
        let mut budget = Budget::new(1_000_000);
        let stop = Stop::new();
        let on = |s: &Surface, p: Point3, d: Option<&Extent2d>, budget: &mut Budget| {
            s.invert(p, None, d, budget, &stop).unwrap().into_foot().at
        };
        let ends = [start, end].map(|p| {
            (
                p,
                [
                    on(&a, p, Some(&unit), &mut budget),
                    on(&b, p, None, &mut budget),
                ],
            )
        });
        let m = between(
            &a,
            &b,
            [Some(unit), None],
            ends,
            tol,
            4.0 * tol,
            None,
            &mut budget,
            &stop,
        )
        .unwrap_or_else(|e| panic!("{e:?}"));
        let pts = rib_points(&m);
        assert!((pts[0] - start).length() <= 1e-9, "{:?}", pts[0]);
        assert!(
            (pts[pts.len() - 1] - end).length() <= 1e-9,
            "{:?}",
            pts[pts.len() - 1]
        );
        for p in &pts {
            assert!((p.x + 1e-5 * p.y).abs() <= 0.1 * tol, "{p:?}");
            assert!((p.z - 0.1 * p.x * p.x).abs() <= 0.1 * tol, "{p:?}");
        }
    }

    /// The mitre of `box_sphere_cap` (row PF6100): the cube `|x|, |y|, |z| <= 10` and the ball
    /// of radius 15 in common, its arcs rounded at radius 1. The round on `x = 10` is the
    /// torus about the x axis centred at `(9, 0, 0)`, radii `sqrt 115` and 1, the one on
    /// `y = 10` its mirror in `x = y`, and the two meet on that plane from the cube's edge
    /// `(10, 10, sqrt 15)`, where they leave their faces, to `P = 15 / 14 (9, 9, sqrt 34)`,
    /// where both touch the ball: a tangent end, both normals `P / 15`. The rib is the
    /// cubic through its states:
    /// - every reading (its states and between) on both tori and on `x = y`, and each pcurve,
    ///   lifted, on the curve at the same parameter: on the marched spans within the fit,
    ///   and, on the chord that closes on `P` ([`Land::Close`]), within the tolerance;
    /// - it ends at `P`;
    /// - its spans are a few dozen, not the polyline's 706.
    #[test]
    fn the_box_sphere_cap_mitre_is_a_cubic_closing_on_its_tangent_end() {
        let q = 115.0_f64.sqrt();
        let torus = |c: Point3, axis: Vec3, x: Vec3| {
            let frame = Frame::new(c, axis, x).unwrap();
            Surface::Torus(
                Torus::new(
                    frame,
                    Length::from_mm(q),
                    Length::from_mm(1.0),
                    Sense::Forward,
                )
                .unwrap(),
            )
        };
        let (ex, ey, ez) = (
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let a = torus(Point3::new(9.0, 0.0, 0.0), ex, ey);
        let b = torus(Point3::new(0.0, 9.0, 0.0), ey, ez);
        // the distance of `p` from the tube about the x axis, and from the one about the y axis
        let tube = |p: Point3, along: usize| {
            let (h, r) = if along == 0 {
                (p.x - 9.0, (p.y * p.y + p.z * p.z).sqrt())
            } else {
                (p.y - 9.0, (p.x * p.x + p.z * p.z).sqrt())
            };
            (((r - q) * (r - q) + h * h).sqrt() - 1.0).abs()
        };
        let side = Point3::new(10.0, 10.0, 15.0_f64.sqrt());
        let touch = Point3::new(
            9.0 * 15.0 / 14.0,
            9.0 * 15.0 / 14.0,
            34.0_f64.sqrt() * 15.0 / 14.0,
        );
        let tol = 5e-6;
        for flip in [false, true] {
            let mut ends = [feet(&a, &b, side), feet(&a, &b, touch)];
            if flip {
                ends.reverse();
            }
            let m = between(
                &a,
                &b,
                [None, None],
                ends,
                tol,
                1e-6,
                None,
                &mut Budget::new(1_000_000),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{e:?}"));
            assert!(m.tangent_end && m.owed.is_none());
            let fit = FIT * tol;
            assert!(m.gap <= tol, "{:e}", m.gap);
            let knots = rib_knots(&m);
            assert!(knots.len() <= 65, "{} spans", knots.len() - 1);
            // the close is the last span toward `P`
            let n = knots.len() - 1;
            for (i, w) in knots.windows(2).enumerate() {
                let closing = if flip { i == 0 } else { i + 1 == n };
                let most = if closing { tol } else { fit };
                for t in (0..=8).map(|i| w[0] + (w[1] - w[0]) * f64::from(i) / 8.0) {
                    let p = m.curve.point(t);
                    let off = tube(p, 0).max(tube(p, 1)).max((p.x - p.y).abs());
                    assert!(off <= most, "{off:e} off the cut at {t}");
                    for (s, on) in [&a, &b].into_iter().zip(&m.on) {
                        let lift = (s.point(on.point(t)) - p).length();
                        assert!(lift <= most, "{lift:e} lifted off at {t}");
                    }
                }
            }
            let at_p = if flip { m.over.min() } else { m.over.max() };
            assert!(m.curve.point(at_p).distance(touch) <= 1e-9);
        }
    }

    /// A marched rib's distinct knots, one at each state.
    fn rib_knots(m: &Marched) -> Vec<f64> {
        let Curve::Nurbs(c) = &m.curve else {
            panic!("a spline")
        };
        let mut k: Vec<f64> = c.knots().to_vec();
        k.dedup();
        k
    }

    /// The points of a marched rib at its states.
    fn rib_points(m: &Marched) -> Vec<Point3> {
        rib_knots(m).into_iter().map(|t| m.curve.point(t)).collect()
    }

    /// A marched rib's points between its states, at the eighths of each span.
    fn rib_readings(m: &Marched) -> Vec<Point3> {
        let k = rib_knots(m);
        k.windows(2)
            .flat_map(|w| (1..8).map(move |i| w[0] + (w[1] - w[0]) * f64::from(i) / 8.0))
            .map(|t| m.curve.point(t))
            .collect()
    }

    /// Row `PF8620`: at a resolution far under the default the zone the first trial step is held
    /// to is many tolerances. The cut bows 4e-8 off its chord beside one end, then runs straight.
    /// On one 1.2e-6 long a first step of the zone's length landed on the far end, on one 1e-5
    /// long it ended on the straight part: either way the bow was passed over. From the bow's end
    /// of the shorter cut no step over 5e-9 fits, so at that tolerance the march refuses.
    ///
    /// The longer cut marched from its straight end, where the last step would land past the bow
    /// whatever the first was, is row `PF8995`'s (`a_step_does_not_pass_over_a_bow_between_two_knots`).
    #[test]
    fn a_first_step_does_not_pass_over_a_bow_beside_its_end() {
        for (l, q, tol, back) in [
            (1.2e-6, 3e-7, 5e-9, true),
            (1.2e-6, 3e-7, 2e-9, false),
            (1.2e-6, 3e-7, 2e-9, true),
            (1e-5, 2.5e-7, 2e-9, false),
        ] {
            let (off, highest) = past_a_bow([l, 0.0, q, BOW], tol, back).unwrap();
            assert!(off <= tol, "{l:e} long, back {back}: {off:e} off the cut");
            assert!((highest - BOW).abs() <= tol, "{l:e} long: {highest:e}");
        }
        let fast = past_a_bow([1.2e-6, 0.0, 3e-7, BOW], 5e-9, false);
        assert!(matches!(fast, Err(Miss::Declined)), "{fast:?}");
        // at the default tolerance, a first step raised to the pole zone would start past the
        // whole bow or shift the later ones past it, and the rib be its chord, four tolerances
        // off (reviews 1288L, 1290J)
        for high in HIGH {
            let near = past_a_bow(high, 5e-6, false);
            assert!(matches!(near, Err(Miss::Declined)), "{high:?}: {near:?}");
        }
    }

    /// The high bows marched to from their straight end: the last steps land past them, whatever
    /// the first is, and the span over a bow is read at its own pieces (row `PF8995`).
    #[test]
    fn a_landing_does_not_pass_over_a_bow_beside_the_end() {
        let off: Vec<_> = HIGH
            .into_iter()
            .map(|high| (high, past_a_bow(high, 5e-6, true)))
            .filter(|(high, rib)| {
                rib.as_ref().is_ok_and(|(off, highest)| {
                    !(*off <= 5e-6 && (highest - high[3]).abs() <= 5e-6)
                })
            })
            .collect();
        assert!(off.is_empty(), "PF8995: the rib is off the cut: {off:?}");
    }

    /// The wall's cut runs from `x = 0` out over its knots at `v = a` and `b` and back, bowing
    /// 2e-5 between them, where its first partials at both ends reach neither: a first step of the
    /// pole zone took the chord. On a net of more than one span the march keeps its thirty-second,
    /// and refuses (review 1292X).
    #[test]
    fn a_first_step_does_not_pass_over_a_bow_between_knots_far_off() {
        let (l, b) = (20.1e-6, 185e-6);
        for wide in [5e-8, 1e-7, 1.5e-7, 2e-7, 2.5e-7] {
            let a = b - wide;
            let v = [&[-1e-3; 5][..], &[a; 3], &[b; 3], &[1e-3; 5]].concat();
            let points: Vec<[f64; 3]> = (0..5_u8)
                .flat_map(|i| {
                    let out = if i == 2 { 16.0 * b / 6.0 } else { 0.0 };
                    v.windows(4).skip(1).take(11).map(move |w| {
                        let bow = if *w == [a, a, b, b] {
                            16.0 * 2e-5 / 6.0
                        } else {
                            0.0
                        };
                        let at = w.iter().sum::<f64>() / 4.0;
                        [f64::from(i) * l / 4.0, bow, at - out]
                    })
                })
                .collect();
            let wall = NurbsSurface::new(
                KnotVector::new(4, [[0.0; 5], [l; 5]].concat()).unwrap(),
                KnotVector::new(4, v.clone()).unwrap(),
                Net::new(5, 11, points).unwrap(),
                None,
            )
            .unwrap();
            let rib = between(
                &Surface::Nurbs(Arc::new(wall)),
                &plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0)),
                [None, None],
                [0.0, l].map(|x| (Point3::new(x, 0.0, 0.0), [Point2::new(x, 0.0); 2])),
                5e-6,
                5e-6,
                None,
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            assert!(matches!(rib, Err(Miss::Declined)), "{wide:e}: {rib:?}");
        }
    }

    /// Row `PF9100`, review 1302B: a flat wall whose parameter lines run 2,000 times as fast at half
    /// the first span as at its ends and wherever the fit is read. One cubic for the first two spans
    /// moves the pcurve by 1e-8 there and its lift by 2e-5; with no such peak it stays within the
    /// fit. The joined pcurve's lift holds to the rib either way.
    #[test]
    fn a_short_join_must_hold_the_lift_between_readings() {
        let h = 6.4e-7;
        let f = |x: f64| -> (f64, f64) {
            let (t, d) = if x <= 1. {
                (x, 1.)
            } else if x <= 2.5 {
                ((2.5 - x) / 1.5, -1. / 1.5)
            } else {
                (0., 0.)
            };
            (2e-8 * t * t * (3. - 2. * t), 2e-8 * 6. * t * (1. - t) * d)
        };
        for peak in [1., 2000.] {
            let s = |x: f64| if x == 0.5 { peak } else { 1. };
            let mut p = Vec::new();
            let mut k = vec![0.; 5];
            for ab in [0., 0.4, 0.5, 0.6, 1., 2.5, 32.].windows(2) {
                let (a, b) = (ab[0], ab[1]);
                let w = b - a;
                k.extend([b * h; 4]);
                let (l, dl) = f(a);
                let (r, dr) = f(b);
                let q = [l, l + dl * w / 3., r - dr * w / 3., r];
                for j in usize::from(a != 0.)..=4usize {
                    let t = j as f64 / 4.;
                    for v in [-1e-5, 1e-5] {
                        let z = (1. - t) * s(a) * (v - q[j.min(3)])
                            + t * s(b) * (v - q[j.saturating_sub(1)]);
                        p.push([(a + t * w) * h, 0., z]);
                    }
                }
            }
            k.push(32. * h);
            let net = NurbsSurface::new(
                KnotVector::new(4, k).unwrap(),
                KnotVector::new(1, vec![-1e-5, -1e-5, 1e-5, 1e-5]).unwrap(),
                Net::new(p.len() / 2, 2, p).unwrap(),
                None,
            )
            .unwrap();
            let wall = Surface::Nurbs(Arc::new(net));
            let flat = plane(Point3::ORIGIN, Vec3::new(0., 0., 1.));
            let ends = [0., 32. * h].map(|x| (Point3::new(x, 0., 0.), [Point2::new(x, 0.); 2]));
            let rib = between(
                &wall,
                &flat,
                [None, None],
                ends,
                5e-6,
                5e-6,
                None,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let t = 0.5 * h;
            let actual = (wall.point(rib.on[0].point(t)) - rib.curve.point(t)).length();
            assert!(
                actual <= FIT * 5e-6,
                "peak {peak}, read {}, actual {actual}",
                rib.gap
            );
        }
    }

    /// Row `PF9100`, review 1304D: a closed wall whose two end rows are 2e-5 apart, within what its
    /// period's proof allows at that distance. The first two spans' pcurves stay above the cut, and
    /// one cubic for both dips 1e-10 below it between the readings, where the lift is the other
    /// end's: the spans stay. On equal end rows the same cubic is as good as the two, and is taken.
    #[test]
    fn a_short_join_does_not_step_over_a_cut() {
        let h = 6.4e-7;
        let far = 32_768.0;
        // the pcurve along the wall at `x h`, and its rate
        let f = |x: f64| {
            if x == 1.0 {
                1e-9
            } else {
                1e-8 * (x - 1.0) * (x - 1.0) - 1e-10
            }
        };
        let rate = |x: f64| 2e-8 * (x - 1.0) / h;
        for (step, left) in [(2e-5, 3), (0.0, 2)] {
            let mut points = Vec::new();
            for (a, b) in [(0.0, 1.0), (1.0, 2.5)] {
                let w = (b - a) * h;
                let bezier = [
                    f(a),
                    f(a) + rate(a) * w / 3.0,
                    f(b) - rate(b) * w / 3.0,
                    f(b),
                ];
                assert!(bezier.iter().all(|&v| v > 0.0), "{bezier:?}");
                for (j, v) in bezier.into_iter().enumerate().skip(usize::from(a != 0.0)) {
                    let x = a * h + j as f64 * w / 3.0;
                    for (y, z) in [
                        (0.0, 0.0),
                        (0.0, 1.0),
                        (1.0, 0.0),
                        (0.0, step - 1.0),
                        (0.0, step),
                    ] {
                        points.push([x, far + y, z - v]);
                    }
                }
            }
            let across = [
                0.0,
                0.0,
                0.0,
                0.0,
                h,
                h,
                h,
                2.5 * h,
                2.5 * h,
                2.5 * h,
                2.5 * h,
            ];
            let net = NurbsSurface::new(
                KnotVector::new(3, across.to_vec()).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
                Net::new(7, 5, points).unwrap(),
                None,
            )
            .unwrap()
            .with_period(ParamAxis::V)
            .unwrap();
            let wall = Surface::Nurbs(Arc::new(net));
            let flat = plane(Point3::new(0.0, far, 0.0), Vec3::Z);
            let pair = Pair {
                s: [&wall, &flat],
                dom: [None, None],
                tol: 5e-6,
                fin: None,
                touch: None,
            };
            let states = [0.0, 1.0, 2.5].map(|x| {
                pair.state([Point2::new(x * h, f(x)), Point2::new(x * h, 0.0)])
                    .unwrap()
            });
            let [a, m, b] = [0.0, 1.0, 2.5].map(|x| Rate {
                t: Vec3::X,
                uv: [Point2::new(1.0, rate(x)), Point2::new(1.0, 0.0)],
            });
            let mut rib = Rib {
                states: states.to_vec(),
                leads: vec![[a, m], [m, b]],
                gap: 0.0,
                retried: false,
            };
            rib.join_short_start(&pair);
            // the one cubic's lift at the inner state, against the state
            let off = (wall.point(Point2::new(h, -1e-10)) - Point3::new(h, far, 0.0)).length();
            assert_eq!(rib.states.len(), left, "step {step}: the lift is {off} off");
            assert!(
                (off - step).abs() < 2e-9,
                "step {step}: the lift is {off} off"
            );
        }
    }

    /// Row `PF9100`: on a net of two spans a cut 2.06e-5 long starts with a step of a
    /// thirty-second, 6.4e-7, whose poles the curve check reads as one point. The first two spans
    /// are made one: the curve passes, and it is on the cut (a circle of radius 1).
    #[test]
    fn a_short_start_on_a_net_of_two_spans_is_no_inner_pole() {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        // the half circle of radius 1 about the z axis by two quarters
        let points = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [-1.0, 1.0], [-1.0, 0.0]];
        let net = NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
            KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap(),
            Net::new(
                5,
                2,
                points
                    .iter()
                    .flat_map(|q| [-1.0, 1.0].map(|z| [q[0], q[1], z]))
                    .collect(),
            )
            .unwrap(),
            Some(Net::new(5, 2, vec![1.0, 1.0, w, w, 1.0, 1.0, w, w, 1.0, 1.0]).unwrap()),
        )
        .unwrap();
        let wall = Surface::Nurbs(Arc::new(net));
        let flat = plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
        let len = 2.06e-5;
        let ends = [0.4, 0.4 + len / 1.645].map(|u| {
            let p = wall.point(Point2::new(u, 0.0));
            (p, [Point2::new(u, 0.0), Point2::new(p.x, p.y)])
        });
        let long = (ends[1].0 - ends[0].0).length();
        assert!((2.0e-5..2.13e-5).contains(&long), "{long:e}");
        let rib = between(
            &wall,
            &flat,
            [None, None],
            ends,
            5e-6,
            5e-6,
            None,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let k = rib_knots(&rib);
        assert!(k[1] - k[0] > INNER_POLE_ZONE, "{k:?}");
        for p in rib_points(&rib).into_iter().chain(rib_readings(&rib)) {
            assert!((fmath::hypot(p.x, p.y) - 1.0).abs() <= 1e-9 && p.z.abs() <= 1e-9);
        }
    }

    /// A net is one piece where it has a single span each way, a plane always.
    #[test]
    fn a_net_is_one_piece_of_a_single_span_each_way() {
        let wall = |knots: Vec<f64>| {
            let row = |x: f64| [[x, 0.0, 0.0], [x, 0.0, 1.0]];
            let count = knots.len() - 2;
            let points = knots.iter().skip(1).take(count).flat_map(|x| row(*x));
            let net = NurbsSurface::new(
                KnotVector::new(1, knots.clone()).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(count, 2, points.collect()).unwrap(),
                None,
            );
            Surface::Nurbs(Arc::new(net.unwrap()))
        };
        assert!(one_piece(&wall(vec![0.0, 0.0, 2.0, 2.0])));
        assert!(!one_piece(&wall(vec![0.0, 0.0, 1.0, 2.0, 2.0])));
        assert!(one_piece(&plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0))));
    }

    /// The height of [`past_a_bow`]'s low bow.
    const BOW: f64 = 4e-8;

    /// The high ones, four default tolerances over a cut five of them long: at its end, and past
    /// where a first step of the pole zone lands.
    const HIGH: [[f64; 4]; 2] = [
        [2.4e-5, 0.0, 2.4e-7, 2e-5],
        [2.4e-5, 1.02e-6, 1.26e-6, 2e-5],
    ];

    /// The rib between `z = 0` and a wall over `y = f(x)`, `l` long, that bows by `bow` from
    /// `x = a` to `b` and is straight beside it, marched at `tol` from `x = 0` or `back` to it:
    /// the farthest of 401 places on it from the cut, and the highest `y` of them.
    fn past_a_bow([l, a, b, bow]: [f64; 4], tol: f64, back: bool) -> Result<(f64, f64), Miss> {
        // `16 bow u^2 (1 - u)^2`, `u = (x - a) / (b - a)`: a quartic, `x` its parameter
        let first: &[f64] = if a > 0.0 { &[a; 3] } else { &[] };
        let knots = [&[0.0; 5], first, &[b; 3], &[l; 5]].concat();
        let count = knots.len() - 5;
        let points: Vec<[f64; 3]> = knots
            .windows(4)
            .skip(1)
            .take(count)
            .flat_map(|w| {
                let x = w.iter().sum::<f64>() / 4.0;
                let y = if *w == [a, a, b, b] {
                    16.0 * bow / 6.0
                } else {
                    0.0
                };
                [[x, y, -1.0], [x, y, 1.0]]
            })
            .collect();
        let wall = NurbsSurface::new(
            KnotVector::new(4, knots).unwrap(),
            KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap(),
            Net::new(count, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let wall = Surface::Nurbs(Arc::new(wall));
        let flat = plane(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let f = |x: f64| {
            let u = ((x - a) / (b - a)).clamp(0.0, 1.0);
            let v = u * (1.0 - u);
            16.0 * bow * v * v
        };
        let at = |x: f64| (Point3::new(x, 0.0, 0.0), [Point2::new(x, 0.0); 2]);
        let ends = if back {
            [at(l), at(0.0)]
        } else {
            [at(0.0), at(l)]
        };
        let m = between(
            &wall,
            &flat,
            [None, None],
            ends,
            tol,
            tol,
            None,
            &mut Budget::unlimited(),
            &Stop::new(),
        )?;
        let (lo, hi) = (m.over.min(), m.over.max());
        let (mut off, mut highest) = (0.0_f64, 0.0_f64);
        for i in 0..=400 {
            let p = m.curve.point(lo + (hi - lo) * f64::from(i) / 400.0);
            off = off.max((p.y - f(p.x)).abs()).max(p.z.abs());
            highest = highest.max(p.y);
        }
        Ok((off, highest))
    }

    /// The wall over the profile `y = f(x)`, quartic pieces between the knots `at` with the Bezier
    /// heights `high` of each, at `x` the knot less `from`; the middle Bezier points of the second
    /// piece weigh `heavy`.
    fn a_wall(at: &[f64], high: &[[f64; 5]], from: f64, heavy: f64) -> Surface {
        let (l0, l1) = (at[0], at[at.len() - 1]);
        let inner = at[1..at.len() - 1].iter().flat_map(|k| [*k; 4]);
        let knots: Vec<f64> = [l0; 5].into_iter().chain(inner).chain([l1; 5]).collect();
        let x0 = l0 - from;
        let mut points = vec![[x0, high[0][0], -1.0], [x0, high[0][0], 1.0]];
        for (w, h) in at.windows(2).zip(high) {
            for i in 1..5_u8 {
                let x = (w[0] - from) + (w[1] - w[0]) * f64::from(i) / 4.0;
                let y = h[usize::from(i)];
                points.extend([[x, y, -1.0], [x, y, 1.0]]);
            }
        }
        let rows = points.len() / 2;
        let weights = (heavy != 1.0).then(|| {
            let of = |i| if i / 2 == 6 { heavy } else { 1.0 };
            Net::new(rows, 2, (0..2 * rows).map(of).collect()).unwrap()
        });
        let wall = NurbsSurface::new(
            KnotVector::new(4, knots).unwrap(),
            KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap(),
            Net::new(rows, 2, points).unwrap(),
            weights,
        )
        .unwrap();
        Surface::Nurbs(Arc::new(wall))
    }

    /// The rib of the plane `z = 0` and [`a_wall`], marched from the first of `at` to the last or
    /// `back`.
    fn on_a_wall(
        at: &[f64],
        high: &[[f64; 5]],
        from: f64,
        heavy: f64,
        tol: f64,
        back: bool,
    ) -> Result<Marched, Miss> {
        let end = |u: f64| {
            let x = u - from;
            (
                Point3::new(x, 0.0, 0.0),
                [Point2::new(u, 0.0), Point2::new(x, 0.0)],
            )
        };
        let mut ends = [end(at[0]), end(at[at.len() - 1])];
        if back {
            ends.reverse();
        }
        between(
            &a_wall(at, high, from, heavy),
            &plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0)),
            [None, None],
            ends,
            tol,
            tol,
            None,
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
    }

    /// Row `PF8995`: a wall straight but for one bow between two of its knots, shorter than the
    /// steps that pass it, beside either end or in the middle. The rib follows the bow, either
    /// way along, held to the profile at 4000 places on it and to the bow's height; where the
    /// tolerance lets no step in (the bow is steeper than the shortest step reads), it declines.
    /// The pin passes over it (`bug:surface-march-passes-over-a-short-bow`).
    #[test]
    fn a_step_does_not_pass_over_a_bow_between_two_knots() {
        // the cut's length, the bow's ends, its height, the tolerance, and whether it is followed
        for (l, a, b, bow, tol, built) in [
            (1e-5, 0.0, 2.5e-7, 4e-8, 2e-9, true),
            (1e-5, 0.0, 2.5e-7, 4e-8, 1e-9, true),
            (1e-5, 0.0, 2.5e-7, 4e-8, 5e-9, false),
            (2.4e-5, 0.0, 2.4e-7, 2e-5, 5e-6, false),
            (1.0, 0.61, 0.62, 1e-3, 5e-6, true),
            (1.0, 0.0, 0.01, 1e-3, 5e-6, true),
        ] {
            let places: Vec<f64> = if a > 0.0 {
                vec![0.0, a, b, l]
            } else {
                vec![0.0, b, l]
            };
            let high: Vec<[f64; 5]> = places
                .windows(2)
                .map(|w| {
                    let h = if w[0] == a { 16.0 * bow / 6.0 } else { 0.0 };
                    [0.0, 0.0, h, 0.0, 0.0]
                })
                .collect();
            let f = |x: f64| {
                let u = ((x - a) / (b - a)).clamp(0.0, 1.0);
                16.0 * bow * fmath::powi(u * (1.0 - u), 2)
            };
            for back in [false, true] {
                let what = format!("{l:e} long, bow {a:e} to {b:e}, back {back}, at {tol:e}");
                let m = match on_a_wall(&places, &high, 0.0, 1.0, tol, back) {
                    Ok(m) => m,
                    Err(e) => {
                        assert!(!built, "{what}: {e:?}");
                        assert_eq!(e, Miss::Declined, "{what}");
                        continue;
                    }
                };
                let mut most = 0.0_f64;
                for i in 0..=4000 {
                    let s = f64::from(i) / 4000.0;
                    let p = m.curve.point(m.over.min() + m.over.length() * s);
                    let off = (p.y - f(p.x)).abs().max(p.z.abs());
                    assert!(off <= tol, "{what}: {off:e} off at {p:?}");
                    most = most.max(p.y);
                }
                assert!((most - bow).abs() <= tol, "{what}: {most:e} high");
            }
        }
    }

    /// The largest distance over a piece between two knots is read whole up to the fourth power,
    /// its ends included.
    #[test]
    fn a_pieces_largest_difference_is_read_with_its_ends() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let one = |f: &dyn Fn(f64) -> f64| {
            let [p, q, r] = PIECE_READ;
            piece_largest([-1.0, p, q, r, 1.0].map(|y| up * f(y)))
        };
        // the largest over [-1, 1] by hand: at an end; at 0.5; at sqrt(0.6)
        for (f, most) in [
            (&(|y: f64| 1.0 + y) as &dyn Fn(f64) -> f64, 2.0),
            (&|y: f64| (1.0 - y * y) * (1.0 + 2.0 * y * y), 1.125),
            (&|y: f64| y - y * y * y, 2.0 / 27.0_f64.sqrt()),
        ] {
            let got = one(f);
            assert!(got >= most && got <= most * 1.04, "{got} for {most}");
        }
    }

    /// The knots a pcurve crosses are the net's inner ones: not its ends, past which the end
    /// piece goes on.
    #[test]
    fn a_nets_pieces_meet_at_its_inner_knots() {
        let knots = vec![0.0, 0.0, 1.0, 2.0, 5.0, 5.0];
        let points = (0..4_u8).flat_map(|i| [0.0, 1.0].map(|z| [f64::from(i), 0.0, z]));
        let net = NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(4, 2, points.collect()).unwrap(),
            None,
        )
        .unwrap();
        let on = |axis, lo, hi| lines_within(&net, axis, (lo, hi)).unwrap().crossed;
        let within = |lo, hi| on(ParamAxis::U, lo, hi);
        assert_eq!(within(-1.0, 6.0), [1.0, 2.0]);
        assert_eq!(within(1.0, 2.0), [0.0; 0]);
        assert_eq!(within(0.5, 2.0), [1.0]);
        assert_eq!(on(ParamAxis::V, -1.0, 2.0), [0.0; 0]);
    }

    /// A piece between two knots with no parameter between them (review 1303G): no reading gets
    /// inside it, so a span and a closing chord across it hold only where the piece's own points
    /// say it moves too little to matter. A bow 1e-3 high there is declined both ways along,
    /// wherever `x` starts; one an eighth of what a span may be off (its middle Bezier point 16/6
    /// as high, counted twice: two thirds of that) and none at all are built, the last with
    /// weights too.
    #[test]
    fn a_piece_no_reading_gets_inside_counts_by_its_points() {
        let tol = 5e-6;
        for origin in [0.0, 1.0, 1024.0] {
            let a: f64 = origin + 0.625;
            let at = [origin, a, a.next_up(), origin + 1.0];
            let heavy = 1.0 + 1.0 / 16384.0;
            for (bow, heavy, built) in [
                (1e-3, 1.0, false),
                (FIT * tol / 8.0, 1.0, true),
                (0.0, 1.0, true),
                (1e-3, heavy, false),
                (0.0, heavy, true),
            ] {
                let mut high = [[0.0; 5]; 3];
                high[1][2] = 16.0 * bow / 6.0;
                let wall = a_wall(&at, &high, a, heavy);
                let floor = plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
                let pair = Pair {
                    s: [&wall, &floor],
                    dom: [None, None],
                    tol,
                    fin: None,
                    touch: None,
                };
                let state = |u: f64| {
                    let uv = [Point2::new(u, 0.0), Point2::new(u - a, 0.0)];
                    pair.state(uv).unwrap()
                };
                for back in [false, true] {
                    let what =
                        format!("knots from {origin}, bow {bow:e}, weight {heavy}, back {back}");
                    match on_a_wall(&at, &high, a, heavy, tol, back) {
                        Ok(m) => {
                            assert!(built && m.gap >= bow, "{what}: gap {:e}", m.gap);
                            let mid = m.curve.point(m.over.min() + 0.5 * m.over.length());
                            assert!(mid.y.abs() <= tol && mid.z.abs() <= tol, "{what}: {mid:?}");
                        }
                        Err(e) => {
                            assert!(!built, "{what}: {e:?}");
                            assert_eq!(e, Miss::Declined, "{what}");
                        }
                    }
                    let mut ends = [state(at[0]), state(at[3])];
                    if back {
                        ends.reverse();
                    }
                    let chord = close_in(&pair, &ends[0], &ends[1], 1, None);
                    assert_eq!(chord.is_some(), built, "{what}: the chord");
                }
            }
        }
    }

    /// How far a net moves across a piece no reading gets inside, against its motion by hand
    /// (review 1305G). Two rows, one quartic piece from 0.625 to the next `f64`, linear across.
    /// - Weights that turn a point 2^40 out by 2.289e-5, less than its products round to: the
    ///   bound is no less.
    /// - Past an open end by 2^-40, where weights 1 and `2^40 - 1` all but cancel: declined, as
    ///   any net with weights is there. Without weights it is the bow's own.
    /// - Points that lie still under weights that differ do not move, but for rounding.
    #[test]
    fn a_weighted_piece_moves_no_further_than_its_bound() {
        let (a, d) = (0.625_f64, 1.0 / (1_u64 << 40) as f64);
        let b = a.next_up();
        let moved = |rows: &dyn Fn(f64, bool) -> [[f64; 3]; 2], w: [[f64; 2]; 2], v: f64| {
            let on = (0..5_u8).map(|i| ((b - a) * f64::from(i) / 4.0, i == 2));
            let points = on.clone().flat_map(|(x, mid)| rows(x, mid)).collect();
            let weights = on.flat_map(|(_, mid)| w[usize::from(mid)]).collect();
            let plain = w == [[1.0; 2]; 2];
            let net = NurbsSurface::new(
                KnotVector::new(4, [[a; 5], [b; 5]].concat()).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(5, 2, points).unwrap(),
                (!plain).then(|| Net::new(5, 2, weights).unwrap()),
            )
            .unwrap();
            let narrow = lines_within(&net, ParamAxis::U, (0.0, 1.0)).unwrap().narrow;
            assert_eq!(narrow, [a]);
            moved_over(&net, ParamAxis::U, a, (v, v))
        };
        let turn = 1.0 / 16384.0;
        let heavy = [[1.0; 2], [1.0 + turn; 2]];
        let far = (1_u64 << 40) as f64 + 1.0;
        let level = |y: f64| move |x: f64, _: bool| [[x, y, 0.0], [x, y, 1e-4]];
        let by_hand = 0.375 * turn / (1.0 + 0.375 * turn);
        let got = moved(&level(far), heavy, 0.5).unwrap();
        assert!(got >= by_hand, "{got:e} for {by_hand:e}");
        let got = moved(&level(1.0), heavy, 0.5).unwrap();
        assert!(got <= 1e-14, "{got:e} for a point that lies still");
        assert_eq!(moved(&level(1.0), heavy, -d), None);

        let bow = d / 256.0;
        let row = |x: f64, mid: bool| {
            let y = if mid { bow } else { 0.0 };
            [[x, y, 0.0], [x * d, 0.0, d]]
        };
        assert_eq!(moved(&row, [[1.0, 1.0 / d - 1.0]; 2], -d), None);
        let got = moved(&row, [[1.0; 2]; 2], -d).unwrap();
        assert!(
            got >= 0.375 * bow * (1.0 + d) && got <= 1e-14,
            "{got:e} for {bow:e}"
        );
    }

    /// A net that repeats has its seam and its inner knots in every period; a range over more
    /// lines than a span is read between, or more copies than can be told, has none to give, and
    /// is not walked: 1e15 periods here.
    #[test]
    fn a_repeating_nets_lines_are_told_up_to_a_limit() {
        let ring = [[2.0, 0.0], [2.0, 3.0], [-2.0, 3.0], [-2.0, 0.0], [2.0, 0.0]];
        let points = ring
            .iter()
            .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]));
        let net = NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(5, 2, points.collect()).unwrap(),
            None,
        )
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
        let lines = |lo, hi| lines_within(&net, ParamAxis::U, (lo, hi)).map(|l| l.crossed);
        assert_eq!(lines(-1.5, 1.5).unwrap(), [-1.0, 0.0, 1.0]);
        assert_eq!(lines(5.5, 9.5).unwrap(), [6.0, 7.0, 8.0, 9.0]);
        assert_eq!(lines(0.5, 255.5).unwrap().len(), 255);
        assert_eq!(lines(0.5, 300.5), None);
        assert_eq!(lines(0.0, 3e15), None);
        assert_eq!(lines(0.0, f64::INFINITY), None);
        assert_eq!(lines(f64::NAN, 1.0), None);
    }

    /// The rib over the plane `z = 0` of `z = f(x) y`, `f` by its Bezier heights over `x` from -1
    /// to 1, between two places of the plane.
    fn over_flat(f: &[f64], ends: [Point3; 2]) -> Result<Marched, Miss> {
        over_flat_at(f, 0.0, ends, None)
    }

    /// [`over_flat`] over the plane `z = high`, its tangent end over the fin `fin`.
    fn over_flat_at(
        f: &[f64],
        high: f64,
        ends: [Point3; 2],
        fin: Option<Fin>,
    ) -> Result<Marched, Miss> {
        let flat = plane(Point3::new(0.0, 0.0, high), Vec3::new(0.0, 0.0, 1.0));
        let last = (f.len() - 1) as f64;
        let rows = f.iter().enumerate().flat_map(|(i, c)| {
            let x = 2.0 * i as f64 / last - 1.0;
            [[x, -1.0, -c], [x, 1.0, *c]]
        });
        let sheet = net(f.len(), 2, rows.collect(), None);
        between_past_fin(
            &sheet,
            &flat,
            [None, None],
            ends.map(|q| feet(&sheet, &flat, q)),
            5e-6,
            1e-6,
            None,
            fin,
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
    }

    /// Row `PF9032`: a march from a readable crossing closes on an end under the march's
    /// thousandth of a radian only where its own branch of the cut ends there. The chord to
    /// another branch lies within the tolerance of both surfaces, and ten times it from either
    /// branch. On `z = c x y` the end `(1e-4, 0)` is a crossing on the other line `y = 0`; on
    /// `z = c x (x - 1e-4) y` it is a touch, where the lines `x = 1e-4` and `y = 0` meet.
    /// The pin joins two there (`bug:surface-march-joins-two-branches`).
    #[test]
    fn a_close_does_not_join_two_branches() {
        let p = Point3::new;
        let (from, a) = (p(0.0, 0.1, 0.0), 1e-4);
        for f in [
            &[-0.02, 0.02][..],
            &[200.0 * (1.0 + a), -200.0, 200.0 * (1.0 - a)],
        ] {
            for ends in [[from, p(a, 0.0, 0.0)], [p(a, 0.0, 0.0), from]] {
                let got = over_flat(f, ends);
                assert_eq!(got.err(), Some(Miss::Declined), "{f:?} {ends:?}");
            }
        }
    }

    /// The same march to an end of its own branch, the line `x = 0`: the touch where the two lines
    /// cross, and crossings on the way to it too shallow for the march to land on.
    #[test]
    fn a_close_joins_its_own_branch() {
        let p = Point3::new;
        let from = p(0.0, 0.1, 0.0);
        for y in [0.0, 1e-4, 0.04] {
            for ends in [[from, p(0.0, y, 0.0)], [p(0.0, y, 0.0), from]] {
                let m = over_flat(&[-0.02, 0.02], ends).unwrap_or_else(|e| panic!("{y}: {e:?}"));
                assert!(m.tangent_end && m.gap < 1e-8, "{y}: {m:?}");
                for i in 0..=8 {
                    let f = f64::from(i) / 8.0;
                    let x = m.curve.point(m.over.min() + m.over.length() * f);
                    assert!((x - ends[0].lerp(ends[1], f)).length() < 1e-9, "{y}: {x:?}");
                }
            }
        }
    }

    /// A plane `1e-7` over the touch of `z = 0.02 x y`: the cut `x y = 5e-6` turns off before the
    /// touch and passes it by `sqrt(2 * 5e-6) = 3.2e-3`, but the plane moved by what stands between
    /// them there leaves the line `x = 0`, which has the touch on it. An end on the other line with
    /// the same standoff is not joined where it is farther off than that standoff may move the
    /// touch: `1e-7` over the angle where the march closes, at least a thousandth, so `1e-4`.
    #[test]
    fn a_close_over_a_standoff_asks_the_cut_without_it() {
        let p = Point3::new;
        let (f, high) = ([-0.02, 0.02], 1e-7);
        let from = p(high / (0.02 * 0.1), 0.1, high);
        for (x, joined) in [(0.0, true), (2e-4, false)] {
            let end = p(x, 0.0, 0.5 * high);
            for ends in [[from, end], [end, from]] {
                let got = over_flat_at(&f, high, ends, None);
                assert_eq!(got.is_ok(), joined, "{x} {ends:?}: {got:?}");
            }
        }
    }

    /// Over a fin the cut may come to the rail line anywhere along the fin: on `z = 0.02 x y` the cut
    /// along `x = 0` comes to the origin, so an end at `(1e-4, 0)` is joined over a fin that
    /// reaches to there or past it, and over none that stops short of it or runs the other way.
    #[test]
    fn a_close_over_a_fin_comes_ashore_along_it() {
        let p = Point3::new;
        let ends = [p(0.0, 0.1, 0.0), p(1e-4, 0.0, 0.0)];
        for (to, joined) in [(-1e-4, true), (-2e-4, true), (-5e-5, false), (1e-4, false)] {
            let fin = Fin {
                depth: 1e-9,
                length: f64::abs(to),
                across: Vec3::new(to, 0.0, 0.0),
                slope: 4e-9 / f64::abs(to),
            };
            let got = over_flat_at(&[-0.02, 0.02], 0.0, ends, Some(fin));
            assert_eq!(got.is_ok(), joined, "{to}: {got:?}");
        }
    }

    /// The rib over the plane `z = 0` of the sheet of degree one each way over `x` from -1 to 1 and
    /// `y` from 0 to 0.1, `rows` its places `y` with the heights `z = a + b x` there, between
    /// `(0, 0.1, 0)` and the origin, both ways.
    fn over_rows(rows: [(f64, [f64; 2]); 5]) -> [Result<Marched, Miss>; 2] {
        let flat = plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
        let y = rows.map(|(y, _)| y);
        let points = [-1.0, 1.0]
            .iter()
            .flat_map(|x| rows.map(|(y, [a, b])| [*x, y, a + b * x]))
            .collect();
        let ku = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, [&y[..1], &y[..], &y[4..]].concat()).unwrap();
        let net = Net::new(2, 5, points).unwrap();
        let sheet = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
        let end = |y: f64| (Point3::new(0.0, y, 0.0), [Point2::new(0.0, y); 2]);
        [[end(0.1), end(0.0)], [end(0.0), end(0.1)]].map(|ends| {
            between(
                &sheet,
                &flat,
                [None, None],
                ends,
                5e-6,
                1e-6,
                None,
                &mut Budget::new(1_000_000),
                &Stop::new(),
            )
        })
    }

    /// [`Pair::lines_between`] the two ends of `run`, with work to spare.
    fn lines_of(pair: &Pair<'_>, run: [[Point2; 2]; 2], own: f64) -> Option<Vec<f64>> {
        let budget = &mut Budget::new(1_000_000);
        pair.lines_between(run[0], run[1], own, budget, &Stop::new())
            .unwrap()
    }

    /// Review 1314P: a net that repeats with its last row `gap` off its first, 1e6 mm out where its
    /// period is still proved. A run over the cut takes that step however short it is, and so does
    /// one that comes to the cut from below and stands on it, which reads the row above; one
    /// that goes on upward from there takes none. With no gap the run counts as along the line.
    #[test]
    fn a_run_over_a_cut_that_steps_crosses_it() {
        for (gap, step) in [(1e-4, true), (0.0, false)] {
            let rows = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, gap]];
            let points = rows
                .iter()
                .flat_map(|[x, y]| [0.0, 1.0].map(|z| [1e6 + x, *y, z]))
                .collect();
            let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
            let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let ring = NurbsSurface::new(ku, kv, Net::new(5, 2, points).unwrap(), None).unwrap();
            let ring = Surface::Nurbs(Arc::new(ring.with_period(ParamAxis::U).unwrap()));
            let pair = Pair {
                s: [&ring, &ring],
                dom: [None, None],
                tol: 5e-6,
                fin: None,
                touch: None,
            };
            let own = 1e-4 * pair.tol;
            for cut in [0.0, 4.0, -4.0, 40.0] {
                let run = |a: f64, b: f64| [cut + a, cut + b].map(|u| [Point2::new(u, 0.5); 2]);
                for (a, b, over) in [
                    (-1e-9, 1e-9, true),
                    (1e-9, -1e-9, true),
                    (-1e-9, 0.0, true),
                    (0.0, -1e-9, true),
                    (0.0, 1e-9, false),
                    (1e-9, 0.0, false),
                    (0.0, 0.0, false),
                ] {
                    for own in [0.0, own] {
                        let lines = lines_of(&pair, run(a, b), own).unwrap();
                        assert_eq!(
                            lines.len(),
                            usize::from(step && over),
                            "{gap} {cut} {a} {b}"
                        );
                    }
                }
            }
        }
    }

    /// Review 1316N: the last row of a net that repeats is `2e-8` off its first at the end of a
    /// piece `1e-8` long, and `1e-7` past that end, where the piece is carried on, eleven times that.
    /// A run over the cut there takes a step [`NurbsSurface::cut_gap`] does not count; inside the
    /// domain it does. With the rows equal nothing parts. The same with the parameters exchanged.
    #[test]
    fn a_step_at_a_cut_is_not_bounded_past_an_open_end() {
        for gap in [2e-8, 0.0] {
            let v = [0.0, 0.99999999, 1.0];
            let rows = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
            let points = rows
                .iter()
                .enumerate()
                .flat_map(|(i, [x, y])| {
                    let last = if i == 4 { gap } else { 0.0 };
                    [(v[0], 0.0), (v[1], 0.0), (v[2], last)].map(|(z, off)| [1e6 + x, y + off, z])
                })
                .collect();
            let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
            let kv = KnotVector::new(1, [&v[..1], &v[..], &v[2..]].concat()).unwrap();
            let ring = NurbsSurface::new(ku, kv, Net::new(5, 3, points).unwrap(), None).unwrap();
            let ring = ring.with_period(ParamAxis::U).unwrap();
            for (net, swapped) in [(ring.clone(), false), (ring.swapped(), true)] {
                let ring = Surface::Nurbs(Arc::new(net));
                let pair = Pair {
                    s: [&ring, &ring],
                    dom: [None, None],
                    tol: 5e-6,
                    fin: None,
                    touch: None,
                };
                for (a, b, over) in [
                    (-1e-9, 1e-9, true),
                    (1e-9, -1e-9, true),
                    (-1e-9, 0.0, true),
                    (0.0, -1e-9, true),
                    (0.0, 1e-9, false),
                    (1e-9, 0.0, false),
                ] {
                    for (v, past) in [(0.5, false), (1.0, false), (1.0000001, true)] {
                        let at = |u: f64| if swapped { [v, u] } else { [u, v] };
                        let run = [a, b].map(|u| [Point2::new(at(u)[0], at(u)[1]); 2]);
                        let lines = lines_of(&pair, run, 0.0).unwrap();
                        let count = usize::from(gap > 0.0 && past && over);
                        assert_eq!(lines.len(), count, "{gap} {swapped} {a} {b} {v}");
                    }
                }
            }
        }
    }

    /// Review 1314P: the pieces read to tell a run along a line are the march's work. One line in
    /// `u` under `n` in `v` is `2 (n + 1)` pieces, all but the first charged, once for both axes;
    /// more than [`MOST_LINES`] past the first are not read and the line counts; a caller that has
    /// not enough left, or stops, is told so.
    #[test]
    fn the_pieces_a_run_is_read_over_are_charged() {
        let flat = plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
        let asked = |n: u32, limit: u64, stop: &Stop| {
            let rows = f64::from(n + 1);
            let v: Vec<f64> = (0..=n + 1).map(|i| f64::from(i) / rows).collect();
            let points = [-1.0, 0.0, 1.0]
                .iter()
                .flat_map(|x| v.iter().map(|y| [*x, *y, 0.0]))
                .collect();
            let net = Net::new(3, v.len(), points).unwrap();
            let ku = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
            let kv = KnotVector::new(1, [&[0.0], &v[..], &[1.0]].concat()).unwrap();
            let sheet = NurbsSurface::new(ku, kv, net, None).unwrap();
            let sheet = Surface::Nurbs(Arc::new(sheet));
            let pair = Pair {
                s: [&sheet, &flat],
                dom: [None, None],
                tol: 5e-6,
                fin: None,
                touch: None,
            };
            let run = [(-1e-9, 1e-4), (1e-9, 0.9999)].map(|(u, v)| [Point2::new(u, v); 2]);
            let mut budget = Budget::new(limit);
            let lines = pair.lines_between(run[0], run[1], 0.0, &mut budget, stop);
            (lines.map(|l| l.unwrap().len()), budget.used())
        };
        let go = Stop::new();
        assert_eq!(asked(127, 1000, &go), (Ok(127), 255));
        // the line in `u` beside the 130
        assert_eq!(asked(130, 1000, &go), (Ok(131), 0));
        assert!(matches!(asked(127, 254, &go).0, Err(Miss::Exhausted(e)) if e.limit == 254));
        let stop = Stop::new();
        stop.set();
        assert_eq!(asked(127, 1000, &stop), (Err(Miss::Stopped), 0));
    }

    /// A run across a knot line crosses it; one along it, off to either side by less than a place
    /// is found to (`5e-8` here), does not.
    #[test]
    fn a_run_along_a_knot_line_does_not_cross_it() {
        let points = [-1.0, 0.0, 1.0]
            .iter()
            .flat_map(|x| [[*x, 0.0, 0.0], [*x, 1.0, 0.0]])
            .collect();
        let ku = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let sheet = NurbsSurface::new(ku, kv, Net::new(3, 2, points).unwrap(), None).unwrap();
        let (sheet, flat) = (
            Surface::Nurbs(Arc::new(sheet)),
            plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0)),
        );
        let pair = Pair {
            s: [&sheet, &flat],
            dom: [None, None],
            tol: 5e-6,
            fin: None,
            touch: None,
        };
        for (off, lines) in [(1e-9, vec![]), (1e-6, vec![0.5])] {
            let run = [Point2::new(-off, 0.5), Point2::new(off, 0.1)].map(|q| [q; 2]);
            assert_eq!(lines_of(&pair, run, 0.0), Some(lines), "{off}");
        }
    }

    /// Review 1310S: the cut comes down `x = 0` to a strip `h <= y <= 2h` where the sheet stands
    /// `1e-8` over the plane and nothing is cut. Its places before the strip are in line with the
    /// origin, and say nothing of what lies past the strip's knots.
    #[test]
    fn a_close_is_not_foretold_across_a_knot() {
        for h in [5e-5, 1e-4, 2e-4, 4e-4, 8e-4] {
            let (off, on) = ([1e-8, 0.0], [0.0, 0.002]);
            let rows = [
                (0.0, [0.0; 2]),
                (h, off),
                (2.0 * h, off),
                (2.1 * h, on),
                (0.1, on),
            ];
            for got in over_rows(rows) {
                assert_eq!(got.err(), Some(Miss::Declined), "{h}");
            }
        }
    }

    /// Review 1313F: one row of the net stands `1e-8` over the plane, and the cut is found at the
    /// middle of the pieces on both sides of it. It is asked for at the row too.
    #[test]
    fn a_close_does_not_step_over_one_raised_row() {
        let (h, low, on) = (1e-4, [0.0, 1e-4], [0.0, 0.002]);
        for (row, joined) in [([1e-8, 0.0], false), (on, true)] {
            let rows = [
                (0.0, low),
                (h, row),
                (1.2 * h, on),
                (1.3 * h, on),
                (0.1, on),
            ];
            for got in over_rows(rows) {
                assert_eq!(got.is_ok(), joined, "{row:?}: {got:?}");
            }
        }
    }

    /// Review 1313F: a run over `2e-4` and three lines, on a net that stands nearly still beside
    /// both its ends: they count, whatever the net moves at there.
    #[test]
    fn a_run_over_lines_counts_them_where_its_ends_stand_still() {
        let v = [0.0, 1e-4, 2e-4, 3e-4, 4e-4];
        let y = [0.0, 1e-9, 1e-4, 2e-4, 2e-4 + 1e-9];
        let points = [-1.0, 1.0]
            .iter()
            .flat_map(|x| {
                [0, 1, 2, 3, 4].map(|i| [*x, y[i], if i == 2 { 1e-8 } else { 0.002 * x }])
            })
            .collect();
        let ku = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, [&v[..1], &v[..], &v[4..]].concat()).unwrap();
        let sheet = NurbsSurface::new(ku, kv, Net::new(2, 5, points).unwrap(), None).unwrap();
        let (sheet, flat) = (
            Surface::Nurbs(Arc::new(sheet)),
            plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0)),
        );
        let pair = Pair {
            s: [&sheet, &flat],
            dom: [None, None],
            tol: 5e-6,
            fin: None,
            touch: None,
        };
        let run = [0.0, 4e-4].map(|v| [Point2::new(0.0, v); 2]);
        for (from, to) in [(run[0], run[1]), (run[1], run[0])] {
            let lines = lines_of(&pair, [from, to], 1e-4 * pair.tol).unwrap();
            assert_eq!(lines.len(), 3, "{lines:?}");
        }
    }

    /// The same where the strip is narrower than a step, wherever a step may fall, and the sheet
    /// crosses the plane again below it, at `1e-4` rad, on a cut of its own that ends at the origin.
    /// With no strip, the sheet through the same knots, the cut is `x = 0` all along and is joined.
    #[test]
    fn a_close_does_not_step_over_a_strip_the_cut_ends_at() {
        for i in 0..24 {
            let h = 1e-4 * f64::from(100 + 5 * i) / 100.0;
            let (low, on) = ([0.0, 1e-4], [0.0, 0.002]);
            for (strip, joined) in [([1e-10, 0.0], false), (low, true)] {
                let rows = [
                    (0.0, low),
                    (h, strip),
                    (1.2 * h, strip),
                    (1.3 * h, on),
                    (0.1, on),
                ];
                for got in over_rows(rows) {
                    assert_eq!(got.is_ok(), joined, "{h} {strip:?}: {got:?}");
                }
            }
        }
    }

    /// Review CAA1, item 1: the unit cylinder cut by the plane `z = k x + y` from `(1, 0, k)`
    /// to the quarter's other end, given 4e-7 off the cut (within the reach). The cut's
    /// tangent at the start, `(0, 1, 1)`, stands square to the chord to within 2e-7, on one
    /// side of the given chord and the other of the corrected one: the corrected ends' chord
    /// names the side, and the rib is the first quadrant's arc, not its complement, with no
    /// round box (the pin's two-point trace heads along the chord between its corrected
    /// points). The reviewer's repro: `k` just under 2, the far end given just inside the
    /// circle.
    #[test]
    fn a_rib_heads_along_its_corrected_ends_chord() {
        let a = cylinder(1.0);
        for (k, qy) in [(1.999_999_8, 1.0 - 4e-7)] {
            let b = plane(Point3::ORIGIN, Vec3::new(-k, -1.0, 1.0));
            let ends = [
                feet(&a, &b, Point3::new(1.0, 0.0, k)),
                feet(&a, &b, Point3::new(0.0, qy, 1.0)),
            ];
            let mut budget = Budget::unlimited();
            let m = between(
                &a,
                &b,
                [None, None],
                ends,
                1e-7,
                1e-6,
                None,
                &mut budget,
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("k {k}: {e:?}"));
            for p in rib_points(&m) {
                assert!(
                    p.x >= -1e-6 && p.y >= -1e-6,
                    "k {k}: {p:?} off the first quadrant"
                );
            }
        }
    }

    /// Review CAA1, item 2: the unit cylinder cut by a degree (1, 2) Bezier patch whose
    /// section `y = (1/2 + e) z^2 - e z` follows the cylinder's rail `u = 0` from `(1, 0, 0)`
    /// and turns off it into the band toward `(sqrt 0.75, 0.5, 1)`, its first rate across
    /// the rail `-e` (it retreats about 2e-13 before turning). The side is the one whose
    /// first step lands in the band (the other runs out of the patch through `z = 0`), so
    /// the rib marches both ways for every small `e`, and whatever the round box's padding.
    #[test]
    fn a_rib_along_a_rail_keeps_its_side_whatever_its_first_rate() {
        let a = cylinder(1.0);
        let dom = Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)).unwrap();
        for e in [6.4e-7, 6.5e-7, 1e-6] {
            let row = |x: f64| [[x, 0.0, 0.0], [x, -0.5 * e, 0.5], [x, 0.5, 1.0]];
            let pts: Vec<[f64; 3]> = row(0.0).into_iter().chain(row(1.5)).collect();
            let b = net(2, 3, pts, None);
            for re in [
                Extent2d::from_corners(Point2::new(-0.134, -1.0), Point2::new(0.670, 2.0)),
                Extent2d::from_corners(Point2::new(-0.144, -1.0), Point2::new(0.680, 2.0)),
            ] {
                let re = re.unwrap();
                let start = feet(&a, &b, Point3::new(1.0, 0.0, 0.0));
                let end = feet(&a, &b, Point3::new(0.75_f64.sqrt(), 0.5, 1.0));
                for ends in [[start, end], [end, start]] {
                    let mut budget = Budget::unlimited();
                    let m = between(
                        &a,
                        &b,
                        [None, Some(dom)],
                        ends,
                        1e-7,
                        1e-6,
                        Some(&re),
                        &mut budget,
                        &Stop::new(),
                    )
                    .unwrap_or_else(|x| panic!("e {e:e}: {x:?}"));
                    for p in rib_points(&m) {
                        assert!(
                            p.z >= -1e-6 && p.z <= 1.0 + 1e-6 && p.y >= -1e-6,
                            "e {e:e}: {p:?} off the patch's cut"
                        );
                    }
                }
            }
        }
    }
    /// Row `PF5973`: the unit cylinder as one net that repeats, its cut at `u = 0`, against a plane
    /// that leans over it: the rib between two points either side of the cut goes the short way
    /// across it, whichever is first.
    #[test]
    fn a_rib_runs_on_across_the_cut_of_a_net_that_repeats() {
        let turn = Extent2d::from_bounds(0.0, -2.0, core::f64::consts::TAU, 2.0).unwrap();
        let net = cylinder(1.0).to_nurbs(&turn).unwrap();
        let net = net.with_period(ParamAxis::U).unwrap();
        let dom = Some(net.domain());
        let a = Surface::Nurbs(Arc::new(net));
        let b = plane(Point3::new(1.0, 0.0, 0.0), Vec3::new(0.0, -0.6, 0.8));
        let at = |t: f64| {
            let (s, c) = fmath::sin_cos(t);
            Point3::new(c, s, 0.75 * s)
        };
        let [p, q] = [-0.5, 0.3].map(|t| feet(&a, &b, at(t)));
        for ends in [[p, q], [q, p]] {
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            let m = between(&a, &b, [dom, None], ends, TOL, 1e-6, None, budget, stop)
                .unwrap_or_else(|x| panic!("{ends:?}: {x:?}"));
            let on = rib_points(&m);
            for r in &on {
                assert!(r.x > 0.87 && (r.z - 0.75 * r.y).abs() < 1e-6, "{r:?}");
            }
            assert!(on.iter().any(|r| r.y.abs() < 0.1), "{on:?}");
        }
    }

    /// Row `PF9315`: a curve run on has ended ([`Onward::Runs`]) only at a side of a wall's domain.
    /// Asked for 42 tolerances round a cylinder of 19 cut square, the step grows past the turn it
    /// may take and is halved under the tolerance after one span, the wall going all the way round:
    /// asked for 46 it comes ten times as far. Neither has ended. Cut by a net that stops at
    /// `y = 1/2`, a cylinder of 1 has ended there for any length past it, and not short of it.
    #[test]
    fn a_curve_run_on_has_ended_only_at_a_side_of_a_wall() {
        let on = |r: f64, flat: &Surface, dom, len: f64, tol: f64| {
            let wall = cylinder(r);
            let start = Point3::new(r, 0.0, 0.0);
            let at = feet(&wall, flat, start).1;
            let along = Vec3::new(0.0, 1.0, 0.0);
            let mut budget = Budget::unlimited();
            let (a, b, stop) = (&wall, flat, &Stop::new());
            match onward(
                a,
                b,
                [None, dom],
                (start, at),
                along,
                len,
                tol,
                &mut budget,
                stop,
            ) {
                Ok(Onward::Runs { on, ended }) => {
                    (on.over.max(), on.curve.point(on.over.max()), ended)
                }
                _ => panic!("the walls cross"),
            }
        };
        let t = 1e-5;
        let level = plane(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
        let [short, long] = [42.0, 46.0].map(|k| on(19.0 * t, &level, None, k * t, t));
        assert!(
            short.0 < 2.0 * t && long.0 > 10.0 * t,
            "{} {}",
            short.0,
            long.0
        );
        assert!(!short.2 && !long.2, "the wall goes on");

        let (lo, hi) = ([0.0, -1.0], [2.0, 0.5]);
        let pts = vec![
            [lo[0], lo[1], 0.0],
            [lo[0], hi[1], 0.0],
            [hi[0], lo[1], 0.0],
            [hi[0], hi[1], 0.0],
        ];
        let patch = net(2, 2, pts, None);
        let dom = Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        for len in [0.6, 1.0, 3.0] {
            let (_, p, ended) = on(1.0, &patch, dom, len, t);
            assert!(ended && (p.y - 0.5).abs() < 3.0 * t, "{len}: {p:?} {ended}");
        }
        let (_, p, ended) = on(1.0, &patch, dom, 0.3, t);
        assert!(!ended && p.y < 0.4, "{p:?}");
    }

    /// Review 1322F: a place with a second coordinate under a 1024th of the first is moved to in
    /// two exact moves, and the walk to a tangent end there takes both.
    #[test]
    fn a_far_place_is_moved_to_until_every_coordinate_is_small() {
        let (far, less) = (fmath::powi(2.0, 30), fmath::powi(2.0, 19));
        let q = Point3::new(far, less, 0.0);
        let level = plane(q, Vec3::new(0.0, 0.0, 1.0));
        let lean = plane(q, Vec3::new(0.0, 0.6, 0.8));
        let of = |s| Pair {
            s,
            dom: [None, None],
            tol: 5e-6,
            fin: None,
            touch: None,
        };
        let pair = of([&level, &lean]);
        let ([a, b], first) = pair.moved_beside(q).unwrap();
        assert_eq!(first, Point3::new(far, 0.0, 0.0));
        let left = Point3::ORIGIN + (q - first);
        let moved = of([&a, &b]);
        let ([a, b], second) = moved.moved_beside(left).unwrap();
        assert_eq!(second, Point3::new(0.0, less, 0.0));
        let here = Point3::ORIGIN + (left - second);
        assert_eq!(here, Point3::ORIGIN);
        assert!(of([&a, &b]).beside(here).is_none());

        // the planes meet along x: from 1 mm off, the cut leads to `q` one way only
        let at = |x: f64| pair.state([Point2::new(x, 0.0); 2]).unwrap();
        let (cur, end) = (at(1.0), at(0.0));
        let back = Vec3::new(-1.0, 0.0, 0.0);
        for (t, leads) in [(back, true), (-back, false)] {
            let mut budget = Budget::new(1_000_000);
            let got = pair.leads_to(&cur, &end, t, &mut budget, &Stop::new());
            assert_eq!(got, Ok(leads), "{t:?}");
        }
    }

    /// A frame's origin whose difference from the place is not a float leaves both surfaces
    /// where they are, whichever of the two it is on.
    #[test]
    fn no_move_where_a_frames_origin_would_round() {
        let far = fmath::powi(2.0, 30);
        let q = Point3::new(far, 0.0, 0.0);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let level = plane(q, up);
        for (x, moves) in [(0.25, true), (1.0 / 3.0, false)] {
            let other = plane(Point3::new(x, 0.0, 0.0), up);
            for s in [[&level, &other], [&other, &level]] {
                let pair = Pair {
                    s,
                    dom: [None, None],
                    tol: 5e-6,
                    fin: None,
                    touch: None,
                };
                assert_eq!(pair.beside(q).is_some(), moves, "{x}");
            }
        }
    }

    /// Row `PF9581`: a net far out is read less the place by the few control points about each foot, not
    /// moved whole: a flat one of 32769 rows 2.6e5 mm out is marched in a few steps, and the march hears
    /// a stop.
    #[test]
    fn a_dense_net_far_out_is_marched_in_few_steps() {
        let far = fmath::powi(2.0, 18);
        let o = Point3::new(far, 0.0, 0.0);
        let level = plane(o, Vec3::new(0.0, 0.0, 1.0));
        let sheet = |rows: usize| {
            let at = |i: usize| i as f64 / (rows - 1) as f64;
            let mut k: Vec<f64> = (0..rows).map(at).collect();
            k.insert(0, 0.0);
            k.push(1.0);
            // the rows run beside the cut, the middle of a span on it
            let pts = (0..rows).flat_map(|i| {
                let z = 16.0 * at(i) - 8.0 + 8.0 / (rows - 1) as f64;
                [far - 8.0, far + 8.0].map(|x| [x, 0.0, z])
            });
            let pts = Net::new(rows, 2, pts.collect()).unwrap();
            let ends = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let n = NurbsSurface::new(KnotVector::new(1, k).unwrap(), ends, pts, None).unwrap();
            Surface::Nurbs(Arc::new(n))
        };
        let dense = sheet(32769);
        let (_, feet) = feet(&level, &dense, o);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let run = |stop: &Stop| {
            let budget = &mut Budget::new(64);
            onward(
                &level,
                &dense,
                [None, None],
                (o, feet),
                x,
                4.0,
                5e-6,
                budget,
                stop,
            )
        };
        let ran = run(&Stop::new());
        assert!(matches!(ran, Ok(Onward::Runs { .. })), "{:?}", ran.err());
        let stop = Stop::new();
        stop.set();
        assert!(matches!(run(&stop), Err(Miss::Stopped)));
    }

    /// Row `PF9581`: two flat nets with weights, 60 degrees apart, whose cut is sought at places 5e6 mm
    /// out, where a coordinate is rounded by twice the length a step stops at. Every place settles, on
    /// the cut. On the nets where they stand one of them did not, by its last bits.
    #[test]
    fn a_cut_of_two_weighted_nets_settles_far_out() {
        let tol = 5e-6;
        let w = Some(vec![1.0, 0.7, 0.9, 1.3]);
        let mut lost = Vec::new();
        for i in 0..200 {
            let k = f64::from(i);
            let o = Point3::new(4.1e6 + 0.37 * k, -2.3e6 - 0.11 * k, 1.7e6 + 0.053 * k);
            // the cut runs along `c`, each net from it along its own `a`
            let c = unit(Vec3::new(1.0, 0.3 + 1e-3 * k, 0.2)).unwrap();
            let x = unit(c.cross(Vec3::new(0.0, 0.0, 1.0))).unwrap();
            let y = c.cross(x);
            let flat = |a: Vec3| {
                let at = |u: f64, v: f64| {
                    let p = o + a * u + c * v;
                    [p.x, p.y, p.z]
                };
                let pts = vec![at(-9.0, -9.0), at(-9.0, 9.0), at(9.0, -9.0), at(9.0, 9.0)];
                net(2, 2, pts, w.clone())
            };
            let (a, b) = (flat(x), flat(x * 0.5 + y * 0.75_f64.sqrt()));
            let pair = Pair {
                s: [&a, &b],
                dom: [None, None],
                tol,
                fin: None,
                touch: None,
            };
            match pair.correct([Point2::new(0.45, 0.55); 2], o, c) {
                Some(st) => assert!((st.p - o).length() < 1e-2 * tol, "{i}: {:?}", st.p),
                None => lost.push(i),
            }
        }
        assert!(lost.is_empty(), "{} of 200: {lost:?}", lost.len());
    }

    /// Review 1408U: `z = s(x) y (y - d) / d` on the plane `z = 0`, its cuts the lines `y = 0` and
    /// `y = d` three resolutions apart, crossed at the angle `s`, `h` at `x = 0` and `steep` at `x = 0.1`.
    fn two_straight_cuts(h: f64, steep: f64) -> (Surface, Surface) {
        let s = |x: f64| h + (steep - h) * x / 0.1;
        let rows = [0.0, 0.2].into_iter().flat_map(|x| {
            [(-APART, 2.0), (0.5 * APART, -2.5), (2.0 * APART, 2.0)]
                .map(|(y, z)| [x, y, APART * s(x) * z])
        });
        (
            net(2, 3, rows.collect(), None),
            plane(Point3::ORIGIN, Vec3::Z),
        )
    }

    const APART: f64 = 3e-5;

    fn on_cuts(x: f64, y: f64) -> (Point3, [Point2; 2]) {
        let on = [
            Point2::new(x / 0.2, (y + APART) / (3.0 * APART)),
            Point2::new(x, y),
        ];
        (Point3::new(x, y, 0.0), on)
    }

    /// A march along one of two cuts does not end on the other, however small the angle the
    /// surfaces cross at there.
    #[test]
    fn a_march_along_one_cut_does_not_end_on_the_one_beside_it() {
        for steep in [0.00125, 0.0005] {
            for h in [5e-7, 1.5e-6] {
                let (sheet, flat) = two_straight_cuts(h, steep);
                for (y, own) in [(0.0, true), (APART, false)] {
                    let got = between(
                        &sheet,
                        &flat,
                        [None, None],
                        [on_cuts(0.1, 0.0), on_cuts(0.0, y)],
                        1e-5,
                        1e-5,
                        None,
                        &mut Budget::new(1_000_000),
                        &Stop::new(),
                    );
                    // both ends readable crossings under a thousandth: neither is a tangent
                    // end to march to, and the cut's own end is declined too
                    let crossings = steep < TOUCH && h > EFF_ZERO_SQRT;
                    assert_eq!(got.is_ok(), own && !crossings, "steep {steep} h {h} y {y}");
                }
            }
        }
    }

    /// The same asked of the close alone; the allowance for a touch is the caller's word for one
    /// place and holds at no other.
    #[test]
    fn a_close_onto_the_cut_beside_is_refused_unless_the_caller_has_them_touch_there() {
        let back = Vec3::new(-1.0, 0.0, 0.0);
        for steep in [0.00125, 0.0005] {
            for h in [5e-7, 1.5e-6] {
                let (sheet, flat) = two_straight_cuts(h, steep);
                let ask = |y: f64, touch: Option<f64>| {
                    let pair = Pair {
                        s: [&sheet, &flat],
                        dom: [None, None],
                        tol: 1e-5,
                        fin: None,
                        touch: touch.map(|y| Point3::new(0.0, y, 0.0)),
                    };
                    let [cur, end] =
                        [(0.1, 0.0), (0.0, y)].map(|(x, y)| pair.state(on_cuts(x, y).1).unwrap());
                    let (budget, stop) = (&mut Budget::new(1_000_000), &Stop::new());
                    let leads = pair.leads_to(&cur, &end, back, budget, stop).unwrap();
                    let run = close(&pair, &cur, &end, back, Pieces::One, budget, stop).unwrap();
                    (leads, run.is_some())
                };
                let what = format!("steep {steep} h {h}");
                assert_eq!(ask(0.0, None), (true, true), "{what}");
                assert_eq!(ask(APART, None), (false, false), "{what}");
                assert_eq!(
                    ask(APART, Some(0.0)),
                    (false, false),
                    "{what}, a touch at the other"
                );
            }
        }
    }
}
