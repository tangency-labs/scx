// Written for solidcorex. Apache-2.0.
//! The least setbacks at a corner on any supports, and the setbacks' sections (row `PF6266`,
//! slices 1 and 2): the rails beside each face solved on the faces themselves, so a corner
//! on NURBS faces (a body's NURBS twin, a free-form face) has the least and the setbacks its
//! analytic partner has, with no face read as a plane or a quadric. The pin refuses these
//! corners (`CornerUnsupported`); the closed forms ([`super::super::clearing`] between planes,
//! [`super::Ring::least`] beside quadrics) stay for the corners they take ([`takes`] chooses
//! up front, from the faces' surfaces).
//!
//! **The ring.** The corner's rounds and its other edges in [`super::ring_parts`]: a sharp
//! edge is a round of radius zero, its rail the edge itself, as [`super::super::clearing`]
//! takes one. Each face is beside two of them, `a` and `b`, and each of those has one other
//! face, `A` and `B`. Every surface is read with its normal `n` out of the material.
//!
//! **The crossing.** On face `i` the rails of `a` and `b` cross at the point `P = S_i(u_i,
//! v_i)` whose ball centres `P - s r_a n_i(P)` and `P - s r_b n_i(P)` are the centres of
//! balls touching `A` and `B` too: `Q_a - s r_a n_A(Q_a)` and `Q_b - s r_b n_B(Q_b)` for
//! feet `Q_a` on `A` and `Q_b` on `B` (`s` 1 for a convex round, -1 for a concave one). Six
//! equations in the six parameters of `P`, `Q_a` and `Q_b`, solved by Newton in those
//! parameters from the vertex's feet on the three surfaces (each the surface's nearest point
//! to the vertex, [`Surface::invert`]), the Jacobian from the surfaces' second derivatives
//! (the normal's partials by Weingarten's form), at most [`STEPS`] steps, to `1e-13` of the
//! corner's size. A radius of zero makes `P` the foot on the other face: the rail meets the
//! sharp edge. A face between two sharp edges has no rail on it.
//!
//! **What is checked.** Newton's stopping target only ends the iteration; an answer is taken
//! on checks of its own, each to the body's resolution, with what the arithmetic may be out
//! by ([`Side::strays`], an estimate) charged inside it and refused where it is not under it
//! (`CrossingMiss::Unresolved`). For each round of positive radius that the crossing lies
//! ahead on: the two centres agree; every foot lies in its surface's domain, the crossing on
//! its face, trimmed ([`scx_bodyq::point_on_face`]), and the ball's other contact on its face
//! where the round's least is taken (at the nearer of its two crossings that contact may lie
//! past the other face's edge, or past the end of its net, the rail not being on the face yet:
//! such a crossing is taken only where the other is checked farther on); each of the ball's faces is at the radius
//! from its centre and no nearer (the certified nearest point, [`Surface::invert`], so a fold
//! or a far sheet of a face that comes nearer is refused, not read as a contact), held to
//! that round's own radius, never the corner's largest. Where a rail meets an edge left
//! sharp, the point lies on that edge between its ends. Each ball's centre has a station on
//! its round's edge ([`super::Round::station`], the pin's `along_edge`, an arc length, the
//! centre in the plane square to the edge there), and a round's least is the farther of its
//! two faces'. Whether a crossing lies ahead is read from the pair's own two edges ([`ahead`]):
//! one within what they and the solve leave open claims as far as it may lie.
//!
//! **The section** (slice 2, [`ends`]). At the setback `d` chosen along a round's edge
//! (the least, the far end's claim, the default and the room as beside quadrics) the ball's
//! feet `Q_0`, `Q_1` on its two faces solve `Q_0 - s r n_0(Q_0) = Q_1 - s r n_1(Q_1)` with the
//! centre in the plane square to the edge at its point `d` along it: Newton in the feet's
//! four parameters, from the faces' certified nearest points to the centre their tangent
//! planes at the edge's point give. Checked as a crossing, and the ball's path there
//! (`n_0 x n_1`, refused where the normals are the same or opposed and it has no direction)
//! known to `tol` over the radius: the round ends on the ball's contact circle, square to that
//! path, which may lean off the edge as beside quadrics (row `PF6529`), short of square to it
//! (`CrossingMiss::Oblique`). A far corner on a
//! face that is no quadric claims its own least along the edge, solved here too. The hole's
//! springs are built on planes and on nets proved to hold them ([`crate::setback::flat_on`]);
//! a corner with any other face is refused up front (`SpringWhy::General`), before any
//! setback is solved.
//!
//! **What is owed** ([`Owed::CrossingNewton`](scx_num::cert::Owed::CrossingNewton), a
//! pending site: Prove takes the same solve). Newton finds a crossing, and a section, on the
//! branch it starts on, from the vertex; that no other crossing lies nearer the vertex is not
//! proved, nor that the rounding the checks allow ([`Side::strays`]) bounds it.
//! Every least and setback found here says so on the result (`EdgeSetback::owed`,
//! `LeastSetback::owed`), in either proof mode, so the public queries never give a sampled
//! length as a proved one (t2 review 1221zzSC).
//!
//! **Where.** Every surface and edge is moved to the corner's vertex before it is read, so
//! the solve and its checks work in coordinates of the corner's own size: a corner far from
//! the origin is solved and held as one at it. What is left is the rounding of the
//! coordinates the body holds, which no reading undoes. The feet are set back in the body's
//! place at the end.
//!
//! **What is refused.** A corner whose edges and faces are not a ring
//! ([`SetbackError::NotRing`]); a crossing Newton does not find or a check above fails
//! ([`SetbackError::NoCrossing`] naming the face and the step); the budget or a stop.

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_bodyq::BodyqError;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::matrix::Matrix;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::arc_length::AtLength;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Surface, SurfaceError};

use super::{Along, CurvedEnd, STEPS, ring_bend, ring_parts, sign_of};
use crate::corner::{
    BlendOptions, CrossingMiss, EdgeSetback, ROOM_MARGIN, SetbackError, default_within,
};
use crate::{BlendAsk, Corner, Plan};

/// The proof every least and section solved here owes (module docs, **What is owed**): a
/// pending site, so Prove takes the same solve and reports it as Sample does
/// ([`crate::EdgeSetback::owed`], [`crate::LeastSetback::owed`]).
pub(crate) const OWED: Owed = Owed::CrossingNewton;

/// The rounding of a point read off a surface or a curve, over the largest coordinate it is
/// read from: 64 ulps, an estimate from the operations of a rational de Boor evaluation at the
/// degrees a body holds, not a bound. It decides only whether a check can be made
/// ([`CrossingMiss::Unresolved`]) and is charged inside the resolution the check is held to,
/// never added to it.
pub(super) const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// How far past the nearest distance a NURBS surface's certified foot may lie, over its
/// net's diagonal and that distance ([`Surface::invert`]).
const INVERT_GAP: f64 = 1e-12;

/// The kinds of the faces at `corner`, read from their planned surfaces ([`takes`]).
#[derive(Debug, Clone, Copy)]
struct Kinds {
    /// Every face is a plane.
    planes: bool,
    /// Every face is a quadric (or a plane).
    quadrics: bool,
    /// The first face whose own surface is neither a plane nor a net.
    unbuilt: Option<FaceId>,
}

/// The kinds of the faces at `corner`; `None` where an edge or a face is not in `body`.
fn kinds(body: &Brep, plan: &Plan, corner: &Corner) -> Option<Kinds> {
    let mut k = Kinds {
        planes: true,
        quadrics: true,
        unbuilt: None,
    };
    for &e in corner.blended().iter().chain(corner.others()) {
        for fin in body.edge(e)?.fins() {
            let face = body.face(fin.face)?;
            match plan.surface_of(fin.face, face.surface()) {
                Surface::Plane(_) => continue,
                Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) => k.planes = false,
                Surface::Nurbs(_) => {
                    (k.planes, k.quadrics) = (false, false);
                    continue;
                }
                _ => (k.planes, k.quadrics) = (false, false),
            }
            // a net the plan reads as a quadric is a net still: the hole's edge is proved on
            // the body's own face, promoted or not
            if !matches!(face.surface(), Surface::Nurbs(_)) {
                k.unbuilt = k.unbuilt.or(Some(fin.face));
            }
        }
    }
    Some(k)
}

/// Whether `corner`'s least is solved on its faces here rather than in a closed form: some
/// face at it is not a plane, and either some face is no quadric (a NURBS, a torus, a
/// procedural surface) or an edge at it is left sharp, which the quadrics' ring does not
/// take. Read from the faces' planned surfaces, before anything is solved.
pub(crate) fn takes(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    kinds(body, plan, corner)
        .is_some_and(|k| !(k.planes || (k.quadrics && corner.others().is_empty())))
}

/// Whether some face at `corner` is no quadric (a NURBS, a torus, a procedural surface):
/// where a far corner's claim on a round is solved here ([`super::claim`]), the quadrics'
/// far ring not reading such a face. Read from the faces' planned surfaces.
pub(crate) fn free_form(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    kinds(body, plan, corner).is_some_and(|k| !k.quadrics)
}

/// The first face at `corner` that is neither a plane nor a net, where [`takes`] holds: no
/// spring is built on it, and a hole there names it (`HoleError::Spring`,
/// `SpringWhy::General`). On a net the flat spring is built where the net is proved to hold it
/// ([`crate::setback::flat_on`]).
pub(crate) fn unbuilt_face(body: &Brep, plan: &Plan, corner: &Corner) -> Option<FaceId> {
    if !takes(body, plan, corner) {
        return None;
    }
    kinds(body, plan, corner)?.unbuilt
}

/// One face at the corner: its surface moved to the corner's vertex, `1` or `-1` turning
/// `S_u x S_v` out of the material, and the vertex's foot on it.
struct Side {
    id: FaceId,
    surface: Surface,
    out: f64,
    seed: Point2,
    /// The largest coordinate the surface is read from ([`reach`]).
    reach: f64,
}

/// The net a surface is read from, `None` for a plane, a quadric and a torus.
fn net_under(surface: &Surface) -> Option<&NurbsSurface<3>> {
    match surface {
        Surface::Nurbs(n) => Some(n),
        Surface::Procedural(p) => Some(p.net()),
        _ => None,
    }
}

/// The largest coordinate `surface` is read from: its net's, or its frame's origin's (what
/// is read about it is no farther than the origin and the point together).
fn reach(surface: &Surface) -> f64 {
    let frame = match surface {
        Surface::Plane(k) => k.frame(),
        Surface::Cylinder(k) => k.frame(),
        Surface::Cone(k) => k.frame(),
        Surface::Sphere(k) => k.frame(),
        Surface::Torus(k) => k.frame(),
        _ => {
            return net_under(surface).map_or(f64::INFINITY, |n| {
                n.points()
                    .points()
                    .iter()
                    .flatten()
                    .fold(0.0_f64, |m, x| m.max(x.abs()))
            });
        }
    };
    2.0 * frame.origin().to_vec().length()
}

/// A surface's point (from the corner's vertex: local coordinates), partials and unit
/// normal out of the material, and the normal's partials, at a parameter.
struct Station {
    p: Vec3,
    d: [Vec3; 2],
    n: Vec3,
    dn: [Vec3; 2],
}

impl Station {
    /// The ball centre `s r` in from the point along the normal, and its partials.
    fn centre(&self, sr: f64) -> (Vec3, [Vec3; 2]) {
        let [du, dv] = self.d;
        let [nu, nv] = self.dn;
        (self.p - self.n * sr, [du - nu * sr, dv - nv * sr])
    }

    /// The unit direction the foot moves in as the ball's centre moves along the unit `path`
    /// (square to the normal here): the rail's tangent. The centre's partials span the plane
    /// square to the normal, and the foot's partials move with the same coefficients. `None`
    /// where the centre stands still along some way (a ball as tight as the face's own bend).
    fn rail(&self, sr: f64, path: Vec3) -> Option<Vec3> {
        let (_, [cu, cv]) = self.centre(sr);
        let across = cu.cross(cv);
        let det = across.dot(across);
        if !(det > 0.0 && det.is_finite()) {
            return None;
        }
        let a = path.cross(cv).dot(across) / det;
        let b = cu.cross(path).dot(across) / det;
        let [du, dv] = self.d;
        Some((du * a + dv * b).normalized()?.as_vec())
    }
}

/// A round's end at its setback ([`Net::section`]), from the corner's vertex.
struct End {
    /// The ball's centre.
    centre: Vec3,
    /// The edge's unit tangent there, away from the vertex.
    along: Vec3,
    /// The ball path's unit direction, away from the vertex.
    path: Vec3,
    /// The ball's feet on the round's faces.
    feet: [Vec3; 2],
    /// The rails' unit tangents at the feet, away from the vertex.
    rails: [Vec3; 2],
    /// The edge curve's parameter and point at the setback.
    param: f64,
    point: Vec3,
}

impl Side {
    /// The station at `uv`; `None` where the partials are not finite or their cross product
    /// vanishes.
    fn at(&self, uv: Point2) -> Option<Station> {
        // the span inside the domain: from below at a bounded direction's upper end
        let side = |d: ParamDomain, x: f64| match d {
            ParamDomain::Bounded(e) if x >= e.max() => Approach::Below,
            _ => Approach::Above,
        };
        let dom = self.surface.domain();
        let j = self
            .surface
            .jet::<2>(uv, [side(dom.u, uv.x), side(dom.v, uv.y)]);
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
        let big = su.cross(sv);
        let len = big.length();
        if !(len > 0.0 && len.is_finite()) {
            return None;
        }
        let n = big * (1.0 / len);
        // Weingarten: the unit normal's partial is the cross product's, less its part along
        // the normal, over its length
        let turn = |b: Vec3| (b - n * n.dot(b)) * (self.out / len);
        let dn = [
            turn(suu.cross(sv) + su.cross(suv)),
            turn(suv.cross(sv) + su.cross(svv)),
        ];
        Some(Station {
            p: j.point(),
            d: [su, sv],
            n: n * self.out,
            dn,
        })
    }

    /// Whether `uv` lies in the surface's domain, to `tol` on the surface: a foot on a
    /// face's boundary (a sharp edge's rail is the edge) lands a rounding either side.
    fn holds(&self, uv: Point2, tol: f64) -> bool {
        let Some(st) = self.at(uv) else {
            return false;
        };
        let within = |d: ParamDomain, x: f64, speed: f64| match d {
            ParamDomain::Bounded(e) => {
                let slack = tol / speed;
                x >= e.min() - slack && x <= e.max() + slack
            }
            _ => d.holds(x),
        };
        let d = self.surface.domain();
        let [du, dv] = st.d;
        within(d.u, uv.x, du.length()) && within(d.v, uv.y, dv.length())
    }

    /// About how far the point and the unit normal read at `uv` (`st`) may be out:
    /// [`ROUNDING`] of the coordinates read for the point. A plane's, a quadric's or a torus's
    /// normal is read from its frame's axes, to [`ROUNDING`]; a net's from its partials, each
    /// out by its degree over its knot span, twice, of the point's (the derivative's
    /// coefficients are such differences), by the net's largest weight over its least (the
    /// quotient's), against the partial's length and the sine between the two. An estimate; not
    /// finite where the surface is singular there.
    fn strays(&self, uv: Point2, st: &Station) -> [f64; 2] {
        let point = ROUNDING * (self.reach + st.p.length());
        let Some(net) = net_under(&self.surface) else {
            return [point, ROUNDING];
        };
        let weights = net.weights().map_or(1.0, |w| {
            let (lo, hi) = w
                .points()
                .iter()
                .fold((f64::INFINITY, 0.0_f64), |(lo, hi), &x| {
                    (lo.min(x), hi.max(x))
                });
            hi / lo
        });
        let [du, dv] = st.d;
        let (lu, lv) = (du.length(), dv.length());
        let turn = |axis: ParamAxis, x: f64, len: f64| {
            let knots = net.knots(axis);
            let spans = || {
                knots
                    .iter()
                    .zip(knots.iter().skip(1))
                    .filter(|(a, b)| a < b)
            };
            // the span holding `x`, the shorter of two at a knot; the shortest of all for a
            // foot a rounding outside the domain
            let of = |held: bool| {
                spans()
                    .filter(|&(&a, &b)| !held || (a <= x && x <= b))
                    .fold(f64::INFINITY, |m, (a, b)| m.min(b - a))
            };
            let held = of(true);
            let span = if held.is_finite() { held } else { of(false) };
            #[allow(clippy::cast_precision_loss)]
            let degree = net.degree(axis) as f64;
            2.0 * degree * weights / (span * len)
        };
        let sine = du.cross(dv).length() / (lu * lv);
        let turns = turn(ParamAxis::U, uv.x, lu) + turn(ParamAxis::V, uv.y, lv);
        [point, (ROUNDING + point * turns) / sine]
    }

    /// Checks that the ball of radius `r` about `c` touches this side at `uv` (`st`): the
    /// side's certified nearest distance from `c` is `r` to `tol`, what the arithmetic may be
    /// out by charged inside it.
    ///
    /// # Errors
    ///
    /// `miss` of [`CrossingMiss::Unresolved`] where that is not under `tol`, or `r` is not
    /// over it; of [`CrossingMiss::NearerFoot`] and [`CrossingMiss::NotFound`] for a side
    /// nearer or farther than `r`; [`SetbackError::Exhausted`] and [`SetbackError::Stopped`].
    #[allow(clippy::too_many_arguments)]
    fn touches(
        &self,
        uv: Point2,
        st: &Station,
        c: Vec3,
        r: f64,
        tol: f64,
        miss: &dyn Fn(CrossingMiss) -> SetbackError,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), SetbackError> {
        let near = self
            .surface
            .invert(Point3::ORIGIN + c, None, None, budget, stop)
            .map_err(|e| surface_miss(e, miss(CrossingMiss::NoFoot)))?
            .foot()
            .distance;
        let [point, normal] = self.strays(uv, st);
        let gap = if net_under(&self.surface).is_some() {
            // the net's diagonal is under four times its largest coordinate
            INVERT_GAP * (4.0 * self.reach + near)
        } else {
            0.0
        };
        let left = tol - (point + r * normal + gap);
        if !(left > 0.0 && r > tol) {
            return Err(miss(CrossingMiss::Unresolved));
        }
        if !(near >= r - left) {
            return Err(miss(CrossingMiss::NearerFoot));
        }
        if !(near <= r + left) {
            return Err(miss(CrossingMiss::NotFound));
        }
        Ok(())
    }
}

/// Where a crossing lies along a round's edge from the edge's own start ([`ahead`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Ahead {
    /// Ahead: it claims its station of the round.
    Yes,
    /// Behind: it claims nothing.
    Behind,
    /// Not told from behind, and no farther ahead than this.
    Within(f64),
    /// How well it is known is not known.
    Unresolved,
}

/// Which side of a round's own start a crossing `along` its edge lies, known to `slack`.
///
/// `slack` is what two lines' crossing moves by along either where each line moves by a part
/// of `apart` across itself: `apart` over the sine of their angle, `apart` how far the pair's
/// two edges miss the vertex a join merged them at, and the solve's own accuracy with it.
/// It is only an accuracy: a crossing that cannot be told from behind is not dropped, it
/// claims as far as it may lie.
fn ahead(along: f64, slack: f64) -> Ahead {
    if !(along.is_finite() && slack.is_finite() && slack >= 0.0) {
        Ahead::Unresolved
    } else if along > slack {
        Ahead::Yes
    } else if along < -slack {
        Ahead::Behind
    } else {
        Ahead::Within(along + slack)
    }
}

/// What the crossings of one round hold it clear of: as far as those not told from behind may
/// lie, and the farthest that was checked, with its contact. Apart, as only the second says
/// where a crossing is.
#[derive(Debug, Clone, Copy)]
struct Claim<C> {
    /// The farthest a crossing not told from behind may lie ([`Ahead::Within`]).
    within: f64,
    /// The farthest checked crossing's station, and its contact.
    checked: Option<(f64, C)>,
}

impl<C> Default for Claim<C> {
    fn default() -> Self {
        Self {
            within: 0.0,
            checked: None,
        }
    }
}

impl<C: Copy> Claim<C> {
    /// Adds a crossing that may lie as far ahead as `reach`.
    fn within(&mut self, reach: f64) {
        self.within = self.within.max(reach);
    }

    /// Adds a crossing checked at the station `d`, its ball's contact `at`. Of two at one
    /// station the first is kept.
    fn checked(&mut self, d: f64, at: C) {
        if self.checked.is_none_or(|(far, _)| d > far) {
            self.checked = Some((d, at));
        }
    }

    /// Whether a checked crossing lies farther on than `d` by more than `tol`. How far one not
    /// told from behind may lie says nothing here: it may lie behind.
    fn clears(&self, d: f64, tol: f64) -> bool {
        self.checked.is_some_and(|(far, _)| far > d + tol)
    }

    /// The farthest checked crossing's contact.
    fn contact(&self) -> Option<C> {
        self.checked.map(|(_, at)| at)
    }

    /// The least setback that clears every crossing.
    fn least(&self) -> f64 {
        self.checked
            .map_or(self.within, |(d, _)| d.max(self.within))
    }
}

/// The lesser of two sines; not a number where either is not, which `f64::min` would drop.
fn lesser_sine(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.min(b)
    }
}

/// The sine of the angle between two directions; not a number where one has no length.
fn sine_between([a, b]: [Vec3; 2]) -> f64 {
    a.cross(b).length() / (a.length() * b.length())
}

/// Checks that a ball of radius `r` with the unit contact normals `n` has a path, square to
/// both, whose direction is known to `tol` over `r` and runs one way along the unit `along`;
/// `stray` is about how far the two normals may be out together.
///
/// # Errors
///
/// [`CrossingMiss::NoPath`] where the normals are the same or opposed, as near as they are
/// known; [`CrossingMiss::Unresolved`] where the path's direction is not known to `tol` over
/// `r`; [`CrossingMiss::Oblique`] where it runs square to `along`, as near as it is known.
fn runs_along(n: [Vec3; 2], stray: f64, along: Vec3, r: f64, tol: f64) -> Result<(), CrossingMiss> {
    let [n0, n1] = n;
    let path = n0.cross(n1);
    let len = path.length();
    if !(len > stray && len > 0.0) {
        return Err(CrossingMiss::NoPath);
    }
    if !(r * stray < tol * len) {
        return Err(CrossingMiss::Unresolved);
    }
    if !(path.dot(along).abs() > stray) {
        return Err(CrossingMiss::Oblique);
    }
    Ok(())
}

/// The body errors a check passes on as the setback's, any other as `miss`.
fn body_miss(e: &BodyqError, miss: SetbackError) -> SetbackError {
    match *e {
        BodyqError::Exhausted { limit } => SetbackError::Exhausted(Exhausted { limit }),
        BodyqError::Cancelled => SetbackError::Stopped,
        _ => miss,
    }
}

/// `m x = f` for the `n` by `n` `m` in row-major order ([`Matrix::solve_linear_system`]);
/// `None` where it is near singular.
fn solve(n: usize, m: Vec<f64>, f: &[f64]) -> Option<Vec<f64>> {
    let m = Matrix::from_row_major(n, n, m).ok()?;
    let x = m.solve_linear_system(f).ok()?;
    (!x.near_singular && x.x.iter().all(|v| v.is_finite())).then_some(x.x)
}

/// The surface errors a solve passes on as the setback's, any other as `miss`.
fn surface_miss(e: SurfaceError, miss: SetbackError) -> SetbackError {
    match e {
        SurfaceError::Exhausted(e) => SetbackError::Exhausted(e),
        SurfaceError::Stopped => SetbackError::Stopped,
        _ => miss,
    }
}

/// The surface errors a crossing's solve on `face` passes on as the setback's.
fn from_surface(e: SurfaceError, face: FaceId) -> SetbackError {
    surface_miss(
        e,
        SetbackError::NoCrossing {
            face,
            why: CrossingMiss::NoFoot,
        },
    )
}

/// The corner's ring on its faces ([`net`]): its rounds and faces, each face's surface and
/// each round's edge moved to the vertex, the vertex's certified foot on each face, the body's
/// resolution, and what Newton stops at:
/// `1e-13` of the rounds' largest radius (at least 1), and the rounding of what it reads.
struct Net<'a> {
    body: &'a Brep,
    vertex: VertexId,
    parts: super::Parts,
    sides: Vec<Side>,
    /// Each round's side ([`super::sign_of`]), in the ring's order.
    signs: Vec<f64>,
    tol: f64,
    target: f64,
}

/// `corner`'s ring on its faces, each face seeded by the vertex's certified foot on it.
///
/// # Errors
///
/// [`SetbackError::NotRing`] where the corner is no ring of rounds and faces of one
/// convexity; [`SetbackError::NoCrossing`] where the vertex has no foot on a face;
/// [`SetbackError::Exhausted`] and [`SetbackError::Stopped`].
fn net<'a>(
    body: &'a Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Net<'a>, SetbackError> {
    let not_ring = SetbackError::NotRing {
        vertex: corner.vertex(),
    };
    let (parts, signs) = ring_signs(body, plan, asks, corner).ok_or(not_ring)?;
    net_of(body, plan, corner, signs, parts, budget, stop)
}

/// The ring of `corner` and each round's side: its rounds all of one bend ([`ring_bend`]), or
/// every edge there rounded, convex and concave alike (a ridge crossing's). `None` elsewhere.
fn ring_signs(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Option<(super::Parts, Vec<f64>)> {
    let one = ring_bend(plan, corner);
    if one.is_none() && !corner.others().is_empty() {
        return None;
    }
    let parts = ring_parts(body, plan, asks, corner)?;
    let signs = parts
        .rounds
        .iter()
        .map(|r| {
            one.or_else(|| super::super::bend_of(plan, r.edge))
                .map(sign_of)
        })
        .collect::<Option<Vec<f64>>>()?;
    Some((parts, signs))
}

/// [`net`] from the rounds' sides and ring parts, found up front ([`net`], [`far_claim`]).
///
/// # Errors
///
/// As [`net`], but for the ring's shape.
fn net_of<'a>(
    body: &'a Brep,
    plan: &Plan,
    corner: &Corner,
    signs: Vec<f64>,
    mut parts: super::Parts,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Net<'a>, SetbackError> {
    let v = corner.vertex();
    let not_ring = SetbackError::NotRing { vertex: v };
    let home = Affine::translation(Point3::ORIGIN - parts.at);
    let mut sides = Vec::with_capacity(parts.faces.len());
    for &id in &parts.faces {
        let face = body.face(id).ok_or(not_ring)?;
        let unresolved = SetbackError::NoCrossing {
            face: id,
            why: CrossingMiss::Unresolved,
        };
        // perf: a copy of each face's surface at the vertex (a NURBS net's points mapped, a
        // procedural surface's net built again), once a corner solved here
        let (surface, _) = plan
            .surface_of(id, face.surface())
            .transformed(&home)
            .map_err(|e| surface_miss(e, unresolved))?;
        let out = super::face_out(body, id).ok_or(not_ring)?;
        let seed = surface
            .invert(Point3::ORIGIN, None, None, budget, stop)
            .map_err(|e| from_surface(e, id))?
            .foot()
            .at;
        let reach = reach(&surface);
        sides.push(Side {
            id,
            surface,
            out,
            seed,
            reach,
        });
    }
    for round in &mut parts.rounds {
        let unresolved = SetbackError::NoSection {
            edge: round.edge,
            why: CrossingMiss::Unresolved,
        };
        let (curve, shift) = round.curve.transformed(&home).map_err(|_| unresolved)?;
        round.interval = shift.extent(round.interval).ok_or(unresolved)?;
        round.curve = curve;
    }
    let tol = body.resolution().approx().mm();
    let size = parts.rounds.iter().fold(1.0_f64, |m, r| m.max(r.radius));
    let far = sides.iter().fold(size, |m, side| m.max(side.reach));
    Ok(Net {
        body,
        vertex: v,
        parts,
        sides,
        signs,
        tol,
        target: 1e-13 * size + ROUNDING * far,
    })
}

/// The least setbacks of `corner`'s rounds solved on its faces (module docs), in the order
/// of its blended edges.
///
/// # Errors
///
/// [`SetbackError::NotRing`] where the corner is no ring of rounds and faces of one
/// convexity; [`SetbackError::NoCrossing`] where a crossing is not found or fails a check;
/// [`SetbackError::Exhausted`] and [`SetbackError::Stopped`].
pub(crate) fn least(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, SetbackError> {
    let net = net(body, plan, asks, corner, budget, stop)?;
    let mut least = net.least(budget, stop)?;
    least.truncate(corner.blended().len());
    Ok(least)
}

/// One of the two rounds whose rails cross on a face ([`Cross`]): its ball there.
struct Beside<'n> {
    /// The round's index in the ring.
    k: usize,
    round: &'n super::Round,
    /// Its radius with its side's sign.
    sr: f64,
    /// Its other face, the ball's foot on it and the station there.
    other: &'n Side,
    foot: Point2,
    contact: Station,
    /// The ball's centre, read from the crossing, and how far the other foot's is from it.
    centre: Vec3,
    off: Vec3,
}

/// Where the rails of the two rounds beside a face cross on it ([`Net::cross`]): the
/// parameter, the face's station there, and the two rounds.
struct Cross<'n> {
    uv: Point2,
    at: Station,
    on: [Beside<'n>; 2],
}

impl Net<'_> {
    /// The least of each of the ring's rounds ([`least`]), sharp edges' too (zero).
    fn least(&self, budget: &mut Budget, stop: &Stop) -> Result<Vec<f64>, SetbackError> {
        let Self {
            parts,
            sides,
            tol,
            target,
            ..
        } = self;
        let (tol, target) = (*tol, *target);
        let not_ring = SetbackError::NotRing {
            vertex: self.vertex,
        };
        // what each round is held clear of; a checked crossing carries the ball's contact with
        // the round's other face, and the face whose rounds cross there
        let mut claims: Vec<Claim<(FaceId, &Side, Vec3)>> =
            parts.rounds.iter().map(|_| Claim::default()).collect();
        // a round's crossings whose ball's other contact lies past its face's net: the round,
        // how far along its edge, and the refusal should its least not come from farther on
        let mut nearer: Vec<(usize, f64, SetbackError)> = Vec::new();
        for (i, side) in sides.iter().enumerate() {
            let miss = |why| SetbackError::NoCrossing { face: side.id, why };
            let Some(cross) = self.cross(i, budget, stop)? else {
                continue;
            };
            let Cross {
                uv: here,
                at: pi,
                on,
            } = &cross;
            let [a, b] = on;
            // a crossing behind the vertex along a round's edge claims nothing of it (as
            // `clearing`'s least is at least zero): a face whose rounds' crossings both lie
            // behind adds nothing, and its feet (on the faces continued past the vertex) are
            // not read. Decided from this pair's own edges alone ([`ahead`])
            let apart = [a, b]
                .map(|b| b.round.first().0.length())
                .iter()
                .sum::<f64>();
            let sine = {
                let [(_, da), (_, db)] = [a.round, b.round].map(super::Round::first);
                // at the vertex the edges' angle; at the crossing the balls' paths', the rails'
                // own where the faces bend
                let paths = [a, b].map(|b| pi.n.cross(b.contact.n));
                lesser_sine(sine_between([da, db]), sine_between(paths))
            };
            let slack = 1e-3 * tol + (apart + target) / sine;
            let ways = [a, b].map(|b| {
                let (at, d) = b.round.first();
                (
                    b.k,
                    b.round.radius > 0.0,
                    (b.centre - at).dot(d) / d.length(),
                )
            });
            let mut counts = [false; 2];
            for (counts, (k, rounded, along)) in counts.iter_mut().zip(ways) {
                if !rounded {
                    continue;
                }
                match ahead(along, slack) {
                    Ahead::Yes => *counts = true,
                    Ahead::Behind => {}
                    // the round is held clear of as far as the crossing may lie
                    Ahead::Within(reach) => claims.get_mut(k).ok_or(not_ring)?.within(reach),
                    Ahead::Unresolved => return Err(miss(CrossingMiss::Unresolved)),
                }
            }
            if counts == [false; 2] {
                continue;
            }
            if !side.holds(*here, tol) {
                return Err(miss(CrossingMiss::OffDomain));
            }
            self.on_face(side, pi.p, &miss, budget, stop)?;
            // where a rail meets an edge left sharp, on that edge between its ends
            for Beside { round, .. } in on {
                if !(round.radius > 0.0) {
                    self.on_edge(round.edge, pi.p, &miss, budget, stop)?;
                }
            }
            for (b, counts) in on.iter().zip(counts) {
                if !counts {
                    continue;
                }
                let (d, held) = self.stands(side, &cross, b, budget, stop)?;
                // past the net's end: the ball is not on that face yet, and nothing is read of
                // the net there. It may only be the nearer of the round's two crossings (below)
                if !held {
                    nearer.push((b.k, d, miss(CrossingMiss::OffDomain)));
                    continue;
                }
                claims
                    .get_mut(b.k)
                    .ok_or(not_ring)?
                    .checked(d, (side.id, b.other, b.contact.p));
            }
        }
        // the crossings past a net's end claim nothing where a checked crossing of the round is
        // farther on, by more than the points are told apart by; else its least is not known
        for (k, d, off) in nearer {
            if !claims.get(k).is_some_and(|c| c.clears(d, tol)) {
                return Err(off);
            }
        }
        // a round clears the corner at the farther of its two faces' crossings: there its
        // ball touches both faces. At the nearer one the rail on the other face has not yet
        // met that face's own next edge, and the contact there may lie past it. Every contact
        // a crossing was let off by above is among these
        for (face, f, p) in claims.iter().filter_map(Claim::contact) {
            let miss = |why| SetbackError::NoCrossing { face, why };
            self.on_face(f, p, &miss, budget, stop)?;
        }
        Ok(claims.iter().map(Claim::least).collect())
    }

    /// Where the rails of the two rounds beside face `i` cross on it (module docs, **The
    /// crossing**): Newton's answer, checked by nothing yet ([`Net::stands`]). `None` for a
    /// face between two sharp edges, which holds no rail.
    ///
    /// # Errors
    ///
    /// [`SetbackError::NotRing`] and [`SetbackError::NoCrossing`]; [`SetbackError::Exhausted`]
    /// and [`SetbackError::Stopped`].
    fn cross(
        &self,
        i: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Cross<'_>>, SetbackError> {
        stop.check().map_err(|_| SetbackError::Stopped)?;
        let Self {
            parts,
            sides,
            signs,
            target,
            ..
        } = self;
        let target = *target;
        let not_ring = SetbackError::NotRing {
            vertex: self.vertex,
        };
        let side = sides.get(i).ok_or(not_ring)?;
        let miss = |why| SetbackError::NoCrossing { face: side.id, why };
        // the two rounds beside face i, and each one's other face
        let mut beside = parts
            .rounds
            .iter()
            .enumerate()
            .filter(|(_, r)| r.faces.contains(&i));
        let (Some((ka, ra)), Some((kb, rb))) = (beside.next(), beside.next()) else {
            return Err(not_ring);
        };
        if !(ra.radius > 0.0 || rb.radius > 0.0) {
            return Ok(None);
        }
        let other = |r: &super::Round| -> Result<&Side, SetbackError> {
            let [f0, f1] = r.faces;
            sides.get(if f0 == i { f1 } else { f0 }).ok_or(not_ring)
        };
        let (fa, fb) = (other(ra)?, other(rb)?);
        let sign = |k: usize| signs.get(k).copied().ok_or(not_ring);
        let (sa, sb) = (sign(ka)? * ra.radius, sign(kb)? * rb.radius);
        let mut x = [
            side.seed.x,
            side.seed.y,
            fa.seed.x,
            fa.seed.y,
            fb.seed.x,
            fb.seed.y,
        ];
        let uv = |x: &[f64; 6], k: usize| {
            Point2::new(
                x.get(2 * k).copied().unwrap_or(f64::NAN),
                x.get(2 * k + 1).copied().unwrap_or(f64::NAN),
            )
        };
        let mut found = None;
        for _ in 0..STEPS {
            budget.charge(1).map_err(SetbackError::Exhausted)?;
            let (Some(pi), Some(pa), Some(pb)) =
                (side.at(uv(&x, 0)), fa.at(uv(&x, 1)), fb.at(uv(&x, 2)))
            else {
                return Err(miss(CrossingMiss::Singular));
            };
            let (ci_a, di_a) = pi.centre(sa);
            let (ci_b, di_b) = pi.centre(sb);
            let (ca, da) = pa.centre(sa);
            let (cb, db) = pb.centre(sb);
            let (ra3, rb3) = (ci_a - ca, ci_b - cb);
            let f = [ra3.x, ra3.y, ra3.z, rb3.x, rb3.y, rb3.z];
            if f.iter().map(|x| x.abs()).sum::<f64>() <= target {
                found = Some((pi, [(ci_a, ra3, pa), (ci_b, rb3, pb)]));
                break;
            }
            let mut m = vec![0.0; 36];
            let mut put = |row: usize, col: usize, w: Vec3| {
                for (r, x) in [w.x, w.y, w.z].into_iter().enumerate() {
                    if let Some(slot) = m.get_mut((row + r) * 6 + col) {
                        *slot = x;
                    }
                }
            };
            for (k, ((ia, ib), (a, b))) in di_a
                .into_iter()
                .zip(di_b)
                .zip(da.into_iter().zip(db))
                .enumerate()
            {
                put(0, k, ia);
                put(3, k, ib);
                put(0, 2 + k, -a);
                put(3, 4 + k, -b);
            }
            let dx = solve(6, m, &f).ok_or_else(|| miss(CrossingMiss::Singular))?;
            for (xk, d) in x.iter_mut().zip(dx) {
                *xk -= d;
            }
        }
        let (pi, [(ca, off_a, pa), (cb, off_b, pb)]) =
            found.ok_or_else(|| miss(CrossingMiss::NotFound))?;
        let beside = |k, round, sr, other, foot, contact, centre, off| Beside {
            k,
            round,
            sr,
            other,
            foot,
            contact,
            centre,
            off,
        };
        Ok(Some(Cross {
            uv: uv(&x, 0),
            at: pi,
            on: [
                beside(ka, ra, sa, fa, uv(&x, 1), pa, ca, off_a),
                beside(kb, rb, sb, fb, uv(&x, 2), pb, cb, off_b),
            ],
        }))
    }

    /// Checks that round `b` stands at the crossing `cross` on `side` (module docs, **What is
    /// checked**): its two centres agree and both feet are its ball's contacts. Gives the ball's
    /// station along its edge, and whether its other foot lies in that surface's domain: past
    /// the net's end nothing is read of the net there.
    ///
    /// # Errors
    ///
    /// [`SetbackError::NoCrossing`] for a check that fails; [`SetbackError::NoSetback`] for a
    /// station past the edge's end; [`SetbackError::Exhausted`] and [`SetbackError::Stopped`].
    fn stands(
        &self,
        side: &Side,
        cross: &Cross<'_>,
        b: &Beside<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, bool), SetbackError> {
        let tol = self.tol;
        let miss = |why| SetbackError::NoCrossing { face: side.id, why };
        let r = b.round;
        if !(b.off.length() <= tol) {
            return Err(miss(CrossingMiss::NotFound));
        }
        // the feet found are the ball's contacts, not a fold's or a far sheet's
        side.touches(
            cross.uv, &cross.at, b.centre, r.radius, tol, &miss, budget, stop,
        )?;
        let held = b.other.holds(b.foot, tol);
        if held {
            b.other.touches(
                b.foot, &b.contact, b.centre, r.radius, tol, &miss, budget, stop,
            )?;
        }
        match r.station(Point3::ORIGIN + b.centre, tol) {
            Along::At(d) => Ok((d, held)),
            Along::PastEnd => Err(SetbackError::NoSetback { edge: r.edge }),
            Along::Behind | Along::Unresolved => Err(miss(CrossingMiss::NoStation)),
        }
    }

    /// Checks that `p` (from the vertex) lies on `side`'s face, inside its edges or on one.
    ///
    /// # Errors
    ///
    /// `miss` of [`CrossingMiss::OffFace`] where it does not, or the face cannot say;
    /// [`SetbackError::Exhausted`] and [`SetbackError::Stopped`].
    fn on_face(
        &self,
        side: &Side,
        p: Vec3,
        miss: &dyn Fn(CrossingMiss) -> SetbackError,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), SetbackError> {
        let off = miss(CrossingMiss::OffFace);
        let tol = Length::from_mm(self.tol);
        scx_bodyq::point_on_face(self.body, side.id, self.parts.at + p, tol, budget, stop)
            .map_err(|e| body_miss(&e, off))?
            .map(|_| ())
            .ok_or(off)
    }

    /// Checks that `p` (from the vertex) lies on `edge` between its ends, to the body's
    /// resolution or the accuracy the edge records.
    ///
    /// # Errors
    ///
    /// `miss` of [`CrossingMiss::OffEdge`] where it does not;
    /// [`SetbackError::Exhausted`] and [`SetbackError::Stopped`].
    fn on_edge(
        &self,
        edge: EdgeId,
        p: Vec3,
        miss: &dyn Fn(CrossingMiss) -> SetbackError,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), SetbackError> {
        let off = miss(CrossingMiss::OffEdge);
        let e = self.body.edge(edge).ok_or(off)?;
        let within = self.tol.max(crate::chain::accuracy(self.body, e));
        let d = scx_bodyq::edge_distance(self.body, edge, self.parts.at + p, budget, stop)
            .map_err(|e| body_miss(&e, off))?;
        if !(d.mm() <= within) {
            return Err(off);
        }
        Ok(())
    }
}

/// The ends of `corner`'s rounds solved on its faces (module docs, **The section**), in
/// the order of its blended edges: each round's least ([`least`]), its default and room as
/// beside quadrics (`curved_setbacks`: the far end's claim, [`super::claim`], the default
/// `max(1.5 r, least + r/4)` held to the room; a far corner on a face that is no quadric
/// solved on its faces, [`far_claim`]), the setback asked or chosen, and its ball's
/// feet, path and rails at that station ([`Net::section`]).
///
/// # Errors
///
/// As [`least`]; [`SetbackError::TooShort`] for an asked setback under the least,
/// [`SetbackError::TooLong`] for one past the room or a default that shrinks under the
/// least; [`SetbackError::NoSection`] where a round's end is not found or fails a check.
pub(crate) fn ends(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurvedEnd>, SetbackError> {
    let net = net(body, plan, asks, corner, budget, stop)?;
    let least = net.least(budget, stop)?;
    let v = net.vertex;
    let not_ring = SetbackError::NotRing { vertex: v };
    let mut out = Vec::with_capacity(corner.blended().len());
    for (k, (round, &least)) in net
        .parts
        .rounds
        .iter()
        .zip(&least)
        .take(corner.blended().len())
        .enumerate()
    {
        let e = round.edge;
        let r = round.radius;
        let Lengths {
            default,
            chosen,
            room,
            cut,
        } = net.lengths(plan, asks, opts, round, least, budget, stop)?;
        let at = net.section(k, chosen, budget, stop)?;
        let [f0, f1] = round.faces;
        let face = |i: usize| net.parts.faces.get(i).copied().ok_or(not_ring);
        let home = |p: Vec3| net.parts.at + p;
        out.push(CurvedEnd {
            set: EdgeSetback {
                edge: e,
                least: Length::from_mm(least),
                default: Length::from_mm(default),
                chosen: Length::from_mm(chosen),
                faces: [face(f0)?, face(f1)?],
                section: at.feet.map(home),
                owed: Some(OWED),
            },
            radius: r,
            centre: home(at.centre),
            along: at.along,
            path: at.path,
            rails: at.rails,
            room,
            cut,
            run: [round.start(), at.param],
            point: home(at.point),
        });
    }
    Ok(out)
}

/// What a round takes of its edge ([`Net::lengths`]).
struct Lengths {
    /// Its default setback.
    default: f64,
    /// The one taken.
    chosen: f64,
    /// The most the edge leaves it.
    room: f64,
    /// How much of the far end's claim is where the far corner's rails cut the round.
    cut: f64,
}

impl Net<'_> {
    /// What `round`, whose least is `least`, takes of its edge: the setback taken is the asked
    /// one, else the default held to the room its edge leaves (`curved_setbacks`' rule, the
    /// far end's claim [`far_claim`]).
    ///
    /// # Errors
    ///
    /// [`SetbackError::TooShort`] and [`SetbackError::TooLong`] as [`ends`];
    /// [`SetbackError::NoSection`] for an edge of no length; [`far_claim`]'s.
    #[allow(clippy::too_many_arguments)]
    fn lengths(
        &self,
        plan: &Plan,
        asks: &[BlendAsk],
        opts: &BlendOptions,
        round: &super::Round,
        least: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Lengths, SetbackError> {
        let (body, v) = (self.body, self.vertex);
        let (e, r) = (round.edge, round.radius);
        let edge = body.edge(e).ok_or(SetbackError::NotRing { vertex: v })?;
        let [a, b] = edge.ends();
        let far = if a == v { b } else { a };
        let length = round
            .curve
            .length_bracket(round.interval, self.tol)
            .map_err(|_| SetbackError::NoSection {
                edge: e,
                why: CrossingMiss::NoStation,
            })?
            .lower;
        let (claim, cut) = far_claim(body, plan, asks, opts, e, far, budget, stop)?;
        let room = length - claim - ROOM_MARGIN * crate::chain::accuracy(body, edge);
        let default = (1.5 * r).max(least + 0.25 * r);
        let chosen = match opts.asked(e, v) {
            Some(d) if !(d.mm() >= least * (1.0 - 1e-12)) => {
                return Err(SetbackError::TooShort {
                    edge: e,
                    least: Length::from_mm(least),
                });
            }
            Some(d) if !(d.mm() <= room) => {
                return Err(SetbackError::TooLong {
                    edge: e,
                    largest: Length::from_mm(room),
                });
            }
            Some(d) => d.mm(),
            None => default_within(
                e,
                default,
                room,
                r,
                least,
                opts.asked(e, far).filter(|_| far != v),
            )?,
        };
        Ok(Lengths {
            default,
            chosen,
            room,
            cut,
        })
    }
}

/// The far end's claim on round `e`'s edge from `far` ([`super::claim`]): where a face at the
/// far corner is no quadric, its least along the edge solved on its faces ([`least`]; the
/// quadrics' far ring reads none of them), else as beside quadrics; and how much of it is
/// where the far corner's rails cut the round.
///
/// # Errors
///
/// [`least`]'s, at the far corner.
#[allow(clippy::too_many_arguments)]
fn far_claim(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    e: EdgeId,
    far: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, f64), SetbackError> {
    // decided up front, as `super::far_ring`: a far corner on a free-form face is solved
    // on its faces only where it is a ring (every face beside two of its edges, one bend or every edge rounded);
    // elsewhere its rounds' rails meet no ring and it claims as beside quadrics (none)
    if opts.asked(e, far).is_none()
        && let Some(c) = plan.corners().iter().find(|c| c.vertex() == far)
        && free_form(body, plan, c)
        && let Some((parts, signs)) = ring_signs(body, plan, asks, c)
    {
        let least = net_of(body, plan, c, signs, parts, budget, stop)?.least(budget, stop)?;
        let k = c.blended().iter().position(|&x| x == e);
        let cut = k.and_then(|k| least.get(k).copied()).unwrap_or(0.0);
        return Ok((cut, cut));
    }
    let c = super::claim(body, plan, asks, opts, e, far)?;
    Ok((c.mm(), c.cut()))
}

impl Net<'_> {
    /// Round `k`'s end at the setback `d` (module docs, **The section**): its ball's feet on
    /// its two faces (fin order), the ball's centre in the plane square to the edge `d`
    /// along it. Newton in the feet's four parameters on the centre's three equations and the
    /// plane's, from the faces' certified nearest points to the centre the faces' tangent
    /// planes at the edge's point give, at most [`STEPS`] steps; then checked as a crossing
    /// (module docs, **What is checked**), and for the ball's path, square to both feet's
    /// normals ([`runs_along`]).
    fn section(
        &self,
        k: usize,
        d: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<End, SetbackError> {
        let not_ring = SetbackError::NotRing {
            vertex: self.vertex,
        };
        let round = self.parts.rounds.get(k).ok_or(not_ring)?;
        let e = round.edge;
        let miss = |why| SetbackError::NoSection { edge: e, why };
        let length = if round.forward { d } else { -d };
        let Ok(AtLength::Reached { param: t, .. }) =
            round
                .curve
                .parameter_at_length(round.interval, round.start(), length, 1e-3 * self.tol)
        else {
            return Err(miss(CrossingMiss::NoStation));
        };
        let j = round.curve.jet::<1>(t, round.walked(t));
        let [d1] = j.d;
        let along = (if round.forward { d1 } else { -d1 })
            .normalized()
            .ok_or_else(|| miss(CrossingMiss::Singular))?
            .as_vec();
        let point = j.point;
        let [f0, f1] = round.faces;
        let (s0, s1) = (
            self.sides.get(f0).ok_or(not_ring)?,
            self.sides.get(f1).ok_or(not_ring)?,
        );
        let sr = self.signs.get(k).ok_or(not_ring)? * round.radius;
        let foot = |side: &Side, x: Point3, budget: &mut Budget| {
            side.surface
                .invert(x, None, None, budget, stop)
                .map(|i| i.foot().at)
                .map_err(|err| surface_miss(err, miss(CrossingMiss::NoFoot)))
        };
        // the start: the centre were both faces their tangent planes at the edge's point
        let (n0, n1) = (
            s0.at(foot(s0, point, budget)?)
                .ok_or_else(|| miss(CrossingMiss::Singular))?
                .n,
            s1.at(foot(s1, point, budget)?)
                .ok_or_else(|| miss(CrossingMiss::Singular))?
                .n,
        );
        let guess = point - (n0 + n1) * (sr / (1.0 + n0.dot(n1)));
        let (g0, g1) = (foot(s0, guess, budget)?, foot(s1, guess, budget)?);
        let mut x = [g0.x, g0.y, g1.x, g1.y];
        let uv = |x: &[f64; 4], i: usize| {
            Point2::new(
                x.get(2 * i).copied().unwrap_or(f64::NAN),
                x.get(2 * i + 1).copied().unwrap_or(f64::NAN),
            )
        };
        let station = point.to_vec();
        let mut found = None;
        for _ in 0..STEPS {
            budget.charge(1).map_err(SetbackError::Exhausted)?;
            let (Some(p0), Some(p1)) = (s0.at(uv(&x, 0)), s1.at(uv(&x, 1))) else {
                return Err(miss(CrossingMiss::Singular));
            };
            let (c0, dc0) = p0.centre(sr);
            let (c1, dc1) = p1.centre(sr);
            let gap = c0 - c1;
            let f = [gap.x, gap.y, gap.z, (c0 - station).dot(along)];
            if f.iter().map(|x| x.abs()).sum::<f64>() <= self.target {
                found = Some((c0, f, p0, p1));
                break;
            }
            let mut m = vec![0.0; 16];
            for (i, (a, b)) in dc0.into_iter().zip(dc1).enumerate() {
                for (r, (ya, yb)) in [(a.x, b.x), (a.y, b.y), (a.z, b.z)].into_iter().enumerate() {
                    if let Some(slot) = m.get_mut(r * 4 + i) {
                        *slot = ya;
                    }
                    if let Some(slot) = m.get_mut(r * 4 + 2 + i) {
                        *slot = -yb;
                    }
                }
                if let Some(slot) = m.get_mut(12 + i) {
                    *slot = a.dot(along);
                }
            }
            let dx = solve(4, m, &f).ok_or_else(|| miss(CrossingMiss::Singular))?;
            for (xk, d) in x.iter_mut().zip(dx) {
                *xk -= d;
            }
        }
        let (c, f, p0, p1) = found.ok_or_else(|| miss(CrossingMiss::NotFound))?;
        let feet = [(s0, uv(&x, 0), p0), (s1, uv(&x, 1), p1)];
        if !feet
            .iter()
            .all(|(side, foot, _)| side.holds(*foot, self.tol))
        {
            return Err(miss(CrossingMiss::OffDomain));
        }
        if !(f.iter().map(|x| x.abs()).sum::<f64>() <= self.tol) {
            return Err(miss(CrossingMiss::NotFound));
        }
        let mut stray = 0.0;
        for (side, foot, p) in &feet {
            side.touches(*foot, p, c, round.radius, self.tol, &miss, budget, stop)?;
            self.on_face(side, p.p, &miss, budget, stop)?;
            let [_, normal] = side.strays(*foot, p);
            stray += normal;
        }
        // the ball's path, which its contact circle is square to
        let n = feet.each_ref().map(|(_, _, p)| p.n);
        runs_along(n, stray, along, round.radius, self.tol).map_err(miss)?;
        let singular = || miss(CrossingMiss::Singular);
        let [n0, n1] = n;
        let path = n0.cross(n1).normalized().ok_or_else(singular)?.as_vec();
        let path = if path.dot(along) < 0.0 { -path } else { path };
        let [r0, r1] = feet.each_ref().map(|(_, _, p)| p.rail(sr, path));
        Ok(End {
            centre: c,
            along,
            path,
            feet: feet.map(|(_, _, p)| p.p),
            rails: [r0.ok_or_else(singular)?, r1.ok_or_else(singular)?],
            param: t,
            point: station,
        })
    }
}

/// A round at one of a corner's crossings ([`crossings`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct RailAt {
    /// Its edge.
    pub(crate) edge: EdgeId,
    /// Its ball's radius.
    pub(crate) radius: Length,
    /// Its ball's centre there.
    pub(crate) centre: Point3,
    /// The unit direction of the centre's path, away from the vertex.
    pub(crate) path: Vec3,
    /// The velocity of its contact on the face, its rail's, where the centre moves at `path`.
    pub(crate) rail: Vec3,
    /// The arc length along its edge from the vertex to the centre's station.
    pub(crate) station: f64,
}

/// Where the rails of the two rounds beside a face cross on it ([`crossings`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct CrossingAt {
    /// The face.
    pub(crate) face: FaceId,
    /// The crossing.
    pub(crate) at: Point3,
    /// The two rounds.
    pub(crate) rounds: [RailAt; 2],
}

/// The crossings of the rails at a corner every edge of which is rounded, of either
/// convexity, one for each face (row `PF6552`), and each round's setback, in the order of the
/// corner's blended edges. The crossings are solved on the faces and checked as [`least`]'s
/// are (module docs, **The crossing**, **What is checked**), each round with its own sign on
/// both its contacts, and every crossing ahead of the vertex on both its rounds. What is owed
/// is the same ([`OWED`]). A round's least is the farther of its two crossings; its section is
/// the two crossings, and what it takes of its edge its least, as between planes
/// ([`crate::mixed::convex_nxn`]).
///
/// # Errors
///
/// As [`ends`], and [`Net::rail_at`]'s.
pub(crate) fn crossings(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<CrossingAt>, Vec<EdgeSetback>), SetbackError> {
    let not_ring = SetbackError::NotRing {
        vertex: corner.vertex(),
    };
    let net = net(body, plan, asks, corner, budget, stop)?;
    let mut found = Vec::with_capacity(net.sides.len());
    for (i, side) in net.sides.iter().enumerate() {
        let miss = |why| SetbackError::NoCrossing { face: side.id, why };
        let cross = net.cross(i, budget, stop)?.ok_or(not_ring)?;
        if !side.holds(cross.uv, net.tol) {
            return Err(miss(CrossingMiss::OffDomain));
        }
        net.on_face(side, cross.at.p, &miss, budget, stop)?;
        let [a, b] = &cross.on;
        found.push(CrossingAt {
            face: side.id,
            at: net.parts.at + cross.at.p,
            rounds: [
                net.rail_at(side, &cross, a, budget, stop)?,
                net.rail_at(side, &cross, b, budget, stop)?,
            ],
        });
    }
    let mut sets = Vec::with_capacity(net.parts.rounds.len());
    for round in &net.parts.rounds {
        let e = round.edge;
        let [f0, f1] = round.faces;
        // the round's crossing on each of its faces, in fin order
        let on = |i: usize| -> Result<(&CrossingAt, f64), SetbackError> {
            let c = found.get(i).ok_or(not_ring)?;
            let r = c.rounds.iter().find(|r| r.edge == e).ok_or(not_ring)?;
            Ok((c, r.station))
        };
        let ((c0, d0), (c1, d1)) = (on(f0)?, on(f1)?);
        let least = d0.max(d1);
        let Lengths { default, .. } = net.lengths(plan, asks, opts, round, least, budget, stop)?;
        sets.push(EdgeSetback {
            edge: e,
            least: Length::from_mm(least),
            default: Length::from_mm(default),
            chosen: Length::from_mm(least),
            faces: [c0.face, c1.face],
            section: [c0.at, c1.at],
            owed: Some(OWED),
        });
    }
    Ok((found, sets))
}

impl Net<'_> {
    /// Round `b` at the crossing `cross` on `side`, checked to stand there ([`Net::stands`])
    /// and its other contact on its face.
    ///
    /// The rail's velocity is the contact's on the face where the centre moves along its own
    /// path `T`, the common direction of the two contacts' tangent planes: `C = P - s r n(P)`,
    /// so `dP` solves `dP - s r dn(dP) = T` in the face's partials ([`rail_of`]). `dP . T`, by
    /// which the rib divides, is proved clear of zero ([`rail_speed`]).
    ///
    /// # Errors
    ///
    /// [`Net::stands`]'s; [`moves`]' for a contact not proved to move with its centre.
    fn rail_at(
        &self,
        side: &Side,
        cross: &Cross<'_>,
        b: &Beside<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<RailAt, SetbackError> {
        let miss = |why| SetbackError::NoCrossing { face: side.id, why };
        let (station, held) = self.stands(side, cross, b, budget, stop)?;
        if !held {
            return Err(miss(CrossingMiss::OffDomain));
        }
        self.on_face(b.other, b.contact.p, &miss, budget, stop)?;
        let r = b.round.radius;
        let along = b
            .round
            .leaves()
            .ok_or_else(|| miss(CrossingMiss::Singular))?;
        let [_, n0] = side.strays(cross.uv, &cross.at);
        let [_, n1] = b.other.strays(b.foot, &b.contact);
        runs_along([cross.at.n, b.contact.n], n0 + n1, along, r, self.tol).map_err(miss)?;
        let path = cross
            .at
            .n
            .cross(b.contact.n)
            .normalized()
            .ok_or_else(|| miss(CrossingMiss::NoPath))?
            .as_vec();
        let path = if path.dot(along) < 0.0 { -path } else { path };
        let sr = b.sr;
        let (_, centre) = cross.at.centre(sr);
        let rail = rail_of(cross.at.d, centre, path).ok_or_else(|| miss(CrossingMiss::Singular))?;
        // the rib divides by this very number ([`crate::mixed::convex_nxn`]), and so it is held to
        // the same bound as the enclosure about the contact it was read at
        moves(Some(Ivl::from(rail.dot(path))), r, self.tol).map_err(miss)?;
        let speed = rail_speed([(side, cross.uv), (b.other, b.foot)], sr, self.tol);
        moves(speed, r, self.tol).map_err(miss)?;
        Ok(RailAt {
            edge: b.round.edge,
            radius: Length::from_mm(r),
            centre: self.parts.at + b.centre,
            path,
            rail,
            station,
        })
    }
}

/// The point's velocity `dP` where the centre's is `path`: `d` the point's partials and
/// `centre` the centre's, in one tangent plane. `None` where the centre's are dependent.
fn rail_of(d: [Vec3; 2], centre: [Vec3; 2], path: Vec3) -> Option<Vec3> {
    let ([du, dv], [cu, cv]) = (d, centre);
    let (g, m, h) = (cu.dot(cu), cu.dot(cv), cv.dot(cv));
    let det = g * h - m * m;
    if !(det > 0.0 && det.is_finite()) {
        return None;
    }
    let (x, y) = (cu.dot(path), cv.dot(path));
    Some(du * ((h * x - m * y) / det) + dv * ((g * y - m * x) / det))
}

/// Checks that a contact moves with its ball's centre, `speed` its rail's [`rail_speed`]. A
/// ball of radius `r` in contact has `dP . T` above zero: `1 / (1 - s r k)` along a principal
/// direction of curvature `k`. It is small only on a face bent far sharper than the ball, and
/// a point that moves less than `tol` as the centre turns by `r` is not resolved.
///
/// # Errors
///
/// [`CrossingMiss::Unresolved`] where that is not proved, or the contact's equations are not
/// proved regular (a face that bends as the ball does, along which the centre stands still).
fn moves(speed: Option<Ivl>, r: f64, tol: f64) -> Result<(), CrossingMiss> {
    if speed.is_some_and(|s| s.lo * r > tol) {
        Ok(())
    } else {
        Err(CrossingMiss::Unresolved)
    }
}

/// An enclosure of `dP . T` ([`Net::rail_at`]) at the contact found on the first side and the
/// ball's other contact on the second, and over a box of parameters about each: as far each way
/// as moves the point by `tol` at the speed it has there. It is not every contact within `tol` in
/// space: where the two partials are nearly parallel, or the face passes twice, others lie
/// outside the box, and nothing is said of them. The rib is made at the contact found and
/// nowhere else. In intervals, from both surfaces' certified jets. `sr` is the round's signed
/// radius.
/// `None` where a surface is not enclosed or the equations are not proved regular there.
fn rail_speed(sides: [(&Side, Point2); 2], sr: f64, tol: f64) -> Option<Ivl> {
    let enclosed = |(side, uv): (&Side, Point2)| {
        let [du, dv] = side.at(uv)?.d;
        let dom = side.surface.domain();
        let reach = |d: ParamDomain, x: f64, speed: f64| {
            let k = tol / speed;
            let (lo, hi) = match d {
                ParamDomain::Bounded(e) => ((x - k).max(e.min()), (x + k).min(e.max())),
                _ => (x - k, x + k),
            };
            Extent1d::new(lo, hi)
        };
        let uv = Extent2d::from_intervals(
            reach(dom.u, uv.x, du.length())?,
            reach(dom.v, uv.y, dv.length())?,
        );
        side.surface.jet_over(uv)
    };
    let [near, far] = sides;
    let (j, k) = (enclosed(near)?, enclosed(far)?);
    let len = |v: Vec3<Ivl>| (v.x.square() + v.y.square() + v.z.square()).sqrt();
    let unit = |v: Vec3<Ivl>| {
        let l = len(v);
        l.is_positive().then(|| v.map(|c| c / l))
    };
    let big = j.su.cross(j.sv);
    let size = len(big);
    let n = unit(big)?;
    let out = Ivl::from(near.0.out);
    // the path along the two tangent planes' line; its sign does not matter to `dP . T`
    let path = unit(n.cross(unit(k.su.cross(k.sv))?))?;
    let offset = |d: Vec3<Ivl>, db: Vec3<Ivl>| {
        // Weingarten, as `Side::at`
        let along = n.dot(db);
        let dn = (db - n.map(|c| c * along)).map(|c| c * out / size);
        d - dn.map(|c| c * Ivl::from(sr))
    };
    let cu = offset(j.su, j.suu.cross(j.sv) + j.su.cross(j.suv));
    let cv = offset(j.sv, j.suv.cross(j.sv) + j.su.cross(j.svv));
    let (g, m, h) = (cu.dot(cu), cu.dot(cv), cv.dot(cv));
    let det = g * h - m.square();
    if !det.is_positive() {
        return None;
    }
    let (x, y) = (cu.dot(path), cv.dot(path));
    let speed = ((h * x - m * y) * j.su.dot(path) + (g * y - m * x) * j.sv.dot(path)) / det;
    speed.is_finite().then_some(speed)
}

#[cfg(test)]
mod tests;
