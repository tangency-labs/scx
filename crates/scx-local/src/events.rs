// Written for solidcorex. Apache-2.0.
//! The topology events a rigid move of planar faces causes, and when, before anything is
//! built ([`local_events`]): the pin's `local_events` query (#33272, step L2 of its local
//! operation design, §3.2 to §3.4 there).
//!
//! A motion is taken at a fraction `t` of itself: a turn by `t` times its angle about its axis,
//! or a move by `t` times its translation. Every quantity of a vertex of three planes is then
//! `c0 + c1 g1 + c2 g2`, with `(g1, g2) = (t, 0)` for a translation and
//! `(cos(t angle), sin(t angle))` for a turn, and the coefficients are held exactly
//! ([`Expansion`], Shewchuk 1997). A vertex where three planes meet moves as a ratio of such
//! waves (Cramer's rule), and an edge's length along its line, scaled by its ends'
//! denominators, is one wave: its sign changes in `(0, 1]` are the edge's vanishings (E1),
//! exact under a translation and certified by enclosures around a closed-form candidate under a
//! turn. A face of one loop whose edges vanish together closes to a point (E4), or to an edge
//! when all but two that share no vertex do (E3). A moved plane that comes to lie on a
//! neighbour's plane, normals the same way, is E7; a face that closes between them makes two
//! faces neighbours. What cannot be followed is named in [`LocalEvents::unclassified`].
//!
//! Ported from the pin's `solidcore::topology::brep::local_events` (`classify_planar` and its
//! helpers) with the ops-level `solidcore_ops::offset::local_events` folded in (its argument
//! checks; its record indices are not needed, scx's ids are the caller's).
//!
//! Deviations from the pin, each where scx's arithmetic or types make a pin branch empty:
//! - scx's expansions have unbounded exponents ([`Expansion`]), so no exact product leaves its
//!   range: the pin's `OutOfRange` and `OutOfRangeFaces` items do not arise, and the proof that
//!   a face's edges vanish together holds for coefficients near `1e308` too (the pin names
//!   those closures [`Decision::Ambiguous`]; docs/12 `local-events-closure-past-the-doubles`).
//!   A vertex where two turning planes meet, whose path the pin's construction cannot form
//!   either, is named [`Unclassified::TurningPlanes`] (the pin files it under its out-of-range
//!   item, which shares the construction's `None`).
//! - An axis is a unit vector ([`Motion::Rotate`]), so the pin's refusal of a turn with no axis is the type's.
//! - A face's outward side is its material's (a solid on one side); a sheet's face faces along
//!   its surface's normal; a face with solid on both sides has no known outward side
//!   ([`Unclassified::Orientation`], the pin's face use of unknown orientation).
//!
//! Proofs: every event is decided by exact signs, by certified enclosures, or is labelled
//! [`Decision::Ambiguous`] (counted as an event): nothing is sampled.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use scx_brep::{Brep, EdgeId, Face, FaceId, FaceSide, VertexId};
use scx_num::budget::Stop;
use scx_num::expansion::Expansion;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::{LocalError, LocalRefusal, Motion, MoveRefusal};

/// What [`local_events`] found: the events in order of their fraction of the motion, and what
/// it could not follow.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct LocalEvents {
    /// The events in `(0, 1]` of the motion, earliest first (ties by kind, then id).
    pub events: Vec<LocalEvent>,
    /// What could not be followed, each once.
    pub unclassified: Vec<Unclassified>,
}

/// One topology event of a face move.
#[derive(Clone, Debug, PartialEq)]
pub struct LocalEvent {
    /// What happens.
    pub kind: EventKind,
    /// The fraction of the motion at which it happens, enclosed.
    pub at: Ivl,
    /// How it was decided.
    pub decided: Decision,
}

/// A topology event (the pin's design §3.2 numbering).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EventKind {
    /// E1: an edge shrinks to a point (and, past it, E2: it would turn inside out).
    EdgeVanishes {
        /// The edge.
        edge: EdgeId,
    },
    /// E3: a face closes to an edge.
    FaceToEdge {
        /// The face.
        face: FaceId,
    },
    /// E4: a face closes to a point.
    FaceToPoint {
        /// The face.
        face: FaceId,
    },
    /// E7: two faces come to lie on one plane.
    Cosurface {
        /// The faces: the moved one, then the neighbour.
        faces: [FaceId; 2],
    },
}

/// How an event was decided.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Decision {
    /// By exact signs.
    Exact,
    /// By a certified enclosure of a single root.
    Certified,
    /// Its enclosure cannot tell the event from none: count it as an event.
    Ambiguous,
}

/// What [`local_events`] could not follow.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Unclassified {
    /// A face at a moved vertex is not a plane.
    NotPlanar {
        /// The face.
        face: FaceId,
    },
    /// A moved vertex where other than three faces meet: its path is not one closed form.
    VertexDegree {
        /// The vertex.
        vertex: VertexId,
        /// How many faces meet there.
        degree: usize,
    },
    /// The planes at a moved vertex become parallel during the motion, so it leaves for
    /// infinity.
    Degenerate {
        /// The vertex.
        vertex: VertexId,
    },
    /// An edge whose length is not of the closed form here (its line turns, or both its ends
    /// move under a turn).
    NotClosedForm {
        /// The edge.
        edge: EdgeId,
    },
    /// A moved vertex where two or more of the planes turn: its path is not of the closed
    /// form here.
    TurningPlanes {
        /// The vertex.
        vertex: VertexId,
    },
    /// A turn and a move together, a turn of more than a full turn, or an offset (not a rigid
    /// motion).
    Motion,
    /// A face of other than one loop that loses edges: whether it closes is not followed.
    Loops {
        /// The face.
        face: FaceId,
    },
    /// A face with solid on both sides, so which way it faces is not known.
    Orientation {
        /// The face.
        face: FaceId,
    },
}

/// The topology events of moving the planar faces `faces` of `body` by `by`, and how much of
/// the motion each needs, without building anything (module docs). Only a translation or a
/// turn is followed; an empty `faces` has no events. The body is only read.
///
/// # Errors
///
/// [`LocalRefusal::NoFace`] for a face not in the body; [`LocalRefusal::Move`] with
/// [`MoveRefusal::NotFinite`] for a motion with a number that is not finite;
/// [`LocalError::Stopped`].
pub fn local_events(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    stop: &Stop,
) -> Result<LocalEvents, LocalError> {
    for &f in faces {
        body.face(f).ok_or(LocalRefusal::NoFace(f))?;
    }
    let finite = match by {
        Motion::Translate(d) => d.is_finite(),
        Motion::Rotate { point, angle, .. } => point.to_vec().is_finite() && angle.is_finite(),
        Motion::TurnThenShift {
            point,
            angle,
            shift,
            ..
        } => point.to_vec().is_finite() && angle.is_finite() && shift.is_finite(),
        Motion::Offset(d) => d.mm().is_finite(),
    };
    if !finite {
        return Err(MoveRefusal::NotFinite.into());
    }
    classify_planar(body, faces, by, stop)
}

/// How a motion's fraction `t` enters a quantity: the basis `(g1, g2)` of its waves.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Basis {
    /// `(t, 0)`.
    Translation,
    /// `(cos(t angle), sin(t angle))`.
    Turn { angle: f64 },
}

/// A motion of the faces at a fraction of itself, with the parts each basis needs.
#[derive(Debug, Clone, Copy)]
struct Path {
    basis: Basis,
    translate: Vec3,
    origin: Vec3,
    axis: Vec3,
}

impl Path {
    /// The path of `by`, or `None` for a turn and a move together (their vertex paths are not
    /// of the closed form here) or an offset. As the pin's `FaceMotion`: no turn is a
    /// translation (of nothing, for a turn by zero).
    fn of(by: Motion) -> Option<Self> {
        let (translate, origin, axis, angle) = match by {
            Motion::Translate(d) => (d, Vec3::ZERO, Vec3::Z, 0.0),
            Motion::Rotate { point, axis, angle } => {
                (Vec3::ZERO, point.to_vec(), axis.as_vec(), angle)
            }
            Motion::TurnThenShift {
                point,
                axis,
                angle,
                shift,
            } => (shift, point.to_vec(), axis.as_vec(), angle),
            Motion::Offset(_) => return None,
        };
        let basis = if angle == 0.0 {
            Basis::Translation
        } else if translate == Vec3::ZERO {
            Basis::Turn { angle }
        } else {
            return None;
        };
        Some(Self {
            basis,
            translate,
            origin,
            axis,
        })
    }
}

/// `a . b`, exactly.
fn dot_exact(a: Vec3, b: Vec3) -> Expansion {
    let p = |x: f64, y: f64| Expansion::of(x).mul(&Expansion::of(y));
    p(a.x, b.x).add(&p(a.y, b.y)).add(&p(a.z, b.z))
}

/// `a x b`, exactly.
fn cross_exact(a: Vec3, b: Vec3) -> [Expansion; 3] {
    let p = |x: f64, y: f64| Expansion::of(x).mul(&Expansion::of(y));
    [
        p(a.y, b.z).sub(&p(a.z, b.y)),
        p(a.z, b.x).sub(&p(a.x, b.z)),
        p(a.x, b.y).sub(&p(a.y, b.x)),
    ]
}

/// `c0 + c1 g1 + c2 g2`, every coefficient exact.
#[derive(Debug, Clone, Default, PartialEq)]
struct Wave([Expansion; 3]);

impl Wave {
    fn constant(c: Expansion) -> Self {
        Self([c, Expansion::default(), Expansion::default()])
    }

    fn is_constant(&self) -> bool {
        self.0[1].sign() == 0 && self.0[2].sign() == 0
    }

    fn add(&self, o: &Self) -> Self {
        let ([a0, a1, a2], [b0, b1, b2]) = (&self.0, &o.0);
        Self([a0.add(b0), a1.add(b1), a2.add(b2)])
    }

    fn sub(&self, o: &Self) -> Self {
        let ([a0, a1, a2], [b0, b1, b2]) = (&self.0, &o.0);
        Self([a0.sub(b0), a1.sub(b1), a2.sub(b2)])
    }

    /// The product, where one factor is constant; `None` otherwise (the product leaves the
    /// basis).
    fn mul(&self, o: &Self) -> Option<Self> {
        let (c, w) = if self.is_constant() {
            (&self.0[0], o)
        } else if o.is_constant() {
            (&o.0[0], self)
        } else {
            return None;
        };
        let [w0, w1, w2] = &w.0;
        Some(Self([c.mul(w0), c.mul(w1), c.mul(w2)]))
    }

    /// The three coefficients enclosed.
    fn coefficients(&self) -> [Ivl; 3] {
        let [c0, c1, c2] = &self.0;
        [c0.enclosure(), c1.enclosure(), c2.enclosure()]
    }

    /// The value at fraction `t` of `basis`, enclosed.
    fn at(&self, basis: Basis, t: Ivl) -> Ivl {
        let [c0, c1, c2] = self.coefficients();
        match basis {
            Basis::Translation => c0 + c1 * t,
            Basis::Turn { angle } => {
                let (s, c) = t.times_point(angle).sin_cos();
                c0 + c1 * c + c2 * s
            }
        }
    }
}

/// A vector of waves.
type WVec = [Wave; 3];

fn constant_vec(v: Vec3) -> WVec {
    [v.x, v.y, v.z].map(|c| Wave::constant(Expansion::of(c)))
}

fn dot(a: &WVec, b: &WVec) -> Option<Wave> {
    let ([a0, a1, a2], [b0, b1, b2]) = (a, b);
    Some(a0.mul(b0)?.add(&a1.mul(b1)?).add(&a2.mul(b2)?))
}

fn cross(a: &WVec, b: &WVec) -> Option<WVec> {
    let ([a0, a1, a2], [b0, b1, b2]) = (a, b);
    let c = |p: &Wave, q: &Wave, r: &Wave, s: &Wave| -> Option<Wave> {
        Some(p.mul(q)?.sub(&r.mul(s)?))
    };
    Some([c(a1, b2, a2, b1)?, c(a2, b0, a0, b2)?, c(a0, b1, a1, b0)?])
}

fn scaled(v: &WVec, s: &Wave) -> Option<WVec> {
    let [v0, v1, v2] = v;
    Some([v0.mul(s)?, v1.mul(s)?, v2.mul(s)?])
}

fn sum(a: &WVec, b: &WVec) -> WVec {
    let ([a0, a1, a2], [b0, b1, b2]) = (a, b);
    [a0.add(b0), a1.add(b1), a2.add(b2)]
}

/// A plane along a path: `normal(t) . x = offset(t)`.
#[derive(Debug, Clone)]
struct PlaneWave {
    normal: WVec,
    offset: Wave,
}

impl PlaneWave {
    /// A plane that stays.
    fn fixed(n: Vec3, q: Vec3) -> Self {
        Self {
            normal: constant_vec(n),
            offset: Wave::constant(dot_exact(n, q)),
        }
    }

    /// The plane with unit normal `n` through `q`, moved along `path`.
    fn moved(n: Vec3, q: Vec3, path: &Path) -> Self {
        match path.basis {
            Basis::Translation => Self {
                normal: constant_vec(n),
                offset: Wave([
                    dot_exact(n, q),
                    dot_exact(n, path.translate),
                    Expansion::default(),
                ]),
            },
            Basis::Turn { .. } => {
                // n(phi) = a (a.n) + (n - a (a.n)) cos phi + (a x n) sin phi
                let a = path.axis;
                let an = dot_exact(a, n);
                let along = [a.x, a.y, a.z].map(|c| an.mul(&Expansion::of(c)));
                let [turn_x, turn_y, turn_z] = cross_exact(a, n);
                let [along_x, along_y, along_z] = along;
                let normal: WVec = [
                    Wave([along_x.clone(), Expansion::of(n.x).sub(&along_x), turn_x]),
                    Wave([along_y.clone(), Expansion::of(n.y).sub(&along_y), turn_y]),
                    Wave([along_z.clone(), Expansion::of(n.z).sub(&along_z), turn_z]),
                ];
                // offset(phi) = n.q - n.o + n(phi).o: the plane turns about the axis through o
                let at_origin = normal_dot_point(&normal, path.origin);
                let rest = dot_exact(n, q).sub(&dot_exact(n, path.origin));
                Self {
                    normal,
                    offset: at_origin.add(&Wave::constant(rest)),
                }
            }
        }
    }
}

/// `normal . o` for a fixed point `o`: a constant factor, so always of the basis.
fn normal_dot_point(normal: &WVec, o: Vec3) -> Wave {
    let [n0, n1, n2] = normal;
    let by = |w: &Wave, c: f64| {
        let c = Expansion::of(c);
        let [w0, w1, w2] = &w.0;
        Wave([w0.mul(&c), w1.mul(&c), w2.mul(&c)])
    };
    by(n0, o.x).add(&by(n1, o.y)).add(&by(n2, o.z))
}

/// The point where three planes meet along a path: `numerator(t) / denominator(t)`, Cramer's
/// rule with the coefficients kept exact.
#[derive(Debug, Clone)]
struct PlaneTrack {
    numerator: WVec,
    denominator: Wave,
}

impl PlaneTrack {
    /// The meeting point of three plane waves; `None` where it is not of this form (two planes
    /// turning at one vertex).
    fn of(planes: [&PlaneWave; 3]) -> Option<Self> {
        let [p1, p2, p3] = planes;
        let n23 = cross(&p2.normal, &p3.normal)?;
        let n31 = cross(&p3.normal, &p1.normal)?;
        let n12 = cross(&p1.normal, &p2.normal)?;
        let numerator = sum(
            &sum(&scaled(&n23, &p1.offset)?, &scaled(&n31, &p2.offset)?),
            &scaled(&n12, &p3.offset)?,
        );
        let denominator = dot(&p1.normal, &n23)?;
        Some(Self {
            numerator,
            denominator,
        })
    }

    /// The point at fraction `t`, enclosed; `None` where the denominator's enclosure holds 0.
    fn at(&self, basis: Basis, t: Ivl) -> Option<[Ivl; 3]> {
        let d = self.denominator.at(basis, t);
        if holds_zero(d) {
            return None;
        }
        Some(self.numerator.each_ref().map(|w| w.at(basis, t) / d))
    }
}

/// Whether an enclosure may hold zero (a NaN end may).
fn holds_zero(v: Ivl) -> bool {
    v.lo.is_nan() || v.hi.is_nan() || (v.lo <= 0.0 && 0.0 <= v.hi)
}

/// A vertex's path: where it is at each fraction of the move.
enum VertexPath {
    /// It moves along a track; `all_moved` when every face there moves, so it moves rigidly.
    Moving {
        track: Box<PlaneTrack>,
        all_moved: bool,
    },
    /// It moves, but why it cannot be followed is reported.
    Unknown,
}

/// The unit normal and origin of `f`'s plane, or `None` for a face that is not a plane.
fn face_plane(f: Face<'_>) -> Option<(Vec3, Vec3)> {
    let Surface::Plane(p) = f.surface() else {
        return None;
    };
    Some((p.frame().z().as_vec(), p.frame().origin().to_vec()))
}

/// The fractions in `(0, 1]` at which `w` changes sign, with how each was decided.
fn sign_changes(w: &Wave, basis: Basis) -> Vec<(Ivl, Decision)> {
    match basis {
        Basis::Translation => {
            let start = w.0[0].sign();
            let end = w.0[0].add(&w.0[1]).sign();
            if start == 0 {
                Vec::new()
            } else if end == 0 {
                vec![(Ivl::from(1.0), Decision::Exact)]
            } else if end == -start {
                let t = Ivl::from(0.0) - w.0[0].enclosure() / w.0[1].enclosure();
                vec![(Ivl::new(t.lo.max(0.0), t.hi.min(1.0)), Decision::Exact)]
            } else {
                Vec::new()
            }
        }
        Basis::Turn { angle } => {
            if w.0[0].add(&w.0[1]).sign() == 0 {
                return Vec::new();
            }
            trig_roots(w.coefficients(), angle)
        }
    }
}

/// The half width, in the turned angle, of the first bracket that certifies a root of a turn's
/// wave (the pin's constant). A bracket that does not certify is widened by
/// [`BRACKET_GROWTH`], at most [`BRACKET_TRIES`] times in all: the certificate is the same at
/// every width (opposite signs of certified enclosures at the bracket's ends), so a wider
/// bracket only encloses the root less tightly; nothing is loosened.
const BRACKET: f64 = 1e-13;
/// The pin's widening factor of a bracket that did not certify.
const BRACKET_GROWTH: f64 = 100.0;
/// The pin's number of bracket widths tried.
const BRACKET_TRIES: i32 = 4;

/// The largest turn followed: one full turn. A larger one is [`Unclassified::Motion`] (its
/// roots would be many, and its candidates' integer turns would leave the doubles' exact
/// integers).
const FULL_TURN: f64 = core::f64::consts::TAU;

/// The fractions `t` in `(0, 1]` at which `c0 + c1 cos(t angle) + c2 sin(t angle)` changes sign,
/// in order, for a turn of at most [`FULL_TURN`] (none for a larger one). A candidate root comes
/// from the closed form `R cos(phi - psi) = -c0`; it is [`Decision::Certified`] when the
/// certified enclosures at the ends of a bracket around it have opposite signs, the bracket
/// [`BRACKET`] wide in the angle and widened while it does not certify, and
/// [`Decision::Ambiguous`] otherwise when an end's enclosure holds zero (a touching root, or one
/// the enclosures cannot tell from zero). An ambiguous bracket is the narrowest one tried.
fn trig_roots(c: [Ivl; 3], angle: f64) -> Vec<(Ivl, Decision)> {
    let [e0, e1, e2] = c;
    let at = |t: f64| -> Ivl {
        let (s, co) = Ivl::from(t).times_point(angle).sin_cos();
        e0 + e1 * co + e2 * s
    };
    let [c0, c1, c2] = c.map(Ivl::mid);
    let r = fmath::hypot(c1, c2);
    if r.is_nan() || r <= 0.0 || !angle.is_finite() || angle == 0.0 || angle.abs() > FULL_TURN {
        return Vec::new();
    }
    let ratio = -c0 / r;
    // the pin's slack on a ratio past one: a root the rounded coefficients put just past reach
    if ratio.is_nan() || ratio.abs() > 1.0 + 1e-9 {
        return Vec::new();
    }
    let psi = fmath::atan2(c2, c1);
    let half = fmath::acos(ratio.clamp(-1.0, 1.0));
    let tau = core::f64::consts::TAU;
    let step = BRACKET / angle.abs();
    let (lo_phi, hi_phi) = if angle > 0.0 {
        (0.0, angle)
    } else {
        (angle, 0.0)
    };
    let mut candidates: Vec<f64> = Vec::new();
    for base in [psi + half, psi - half] {
        // the integer turns k with base + k tau in [lo_phi, hi_phi], one either side spare;
        // |angle| <= tau and |base| <= 2 pi keep this to a handful
        let mut k = ((lo_phi - base) / tau).floor() - 1.0;
        let last = ((hi_phi - base) / tau).ceil() + 1.0;
        while k <= last {
            let t = (base + k * tau) / angle;
            if t > 0.0
                && t <= 1.0 + step
                && !candidates.iter().any(|&u| (u - t).abs() <= 2.0 * step)
            {
                candidates.push(t);
            }
            k += 1.0;
        }
    }
    candidates.sort_by(f64::total_cmp);
    let mut out = Vec::new();
    for t in candidates {
        let mut ambiguous = None;
        let mut certified = None;
        let mut width = step;
        // the pin's widening bracket (see BRACKET): one certificate tried at growing widths
        for _ in 0..BRACKET_TRIES {
            let (lo, hi) = ((t - width).max(0.0), (t + width).min(1.0));
            let (a, b) = (at(lo), at(hi));
            if (a.hi < 0.0 && b.lo > 0.0) || (a.lo > 0.0 && b.hi < 0.0) {
                certified = Some(Ivl::new(lo, hi));
                break;
            }
            if ambiguous.is_none() && (holds_zero(a) || holds_zero(b)) {
                ambiguous = Some(Ivl::new(lo, hi));
            }
            width *= BRACKET_GROWTH;
        }
        if let Some(at) = certified {
            out.push((at, Decision::Certified));
        } else if let Some(at) = ambiguous {
            out.push((at, Decision::Ambiguous));
        }
    }
    out
}

/// The distinct faces of the edges at `v`, in id order.
fn vertex_faces(body: &Brep, v: VertexId) -> BTreeSet<FaceId> {
    body.vertex(v)
        .into_iter()
        .flat_map(scx_brep::Vertex::edges)
        .flat_map(|e| e.fins().map(|fin| fin.face).collect::<Vec<_>>())
        .collect()
}

/// The edges at `v`.
fn vertex_edges(body: &Brep, v: VertexId) -> Vec<EdgeId> {
    body.vertex(v)
        .into_iter()
        .flat_map(|v| v.edges().map(scx_brep::Edge::id))
        .collect()
}

/// The vertices of `f`'s loops, each once.
fn face_vertices(f: Face<'_>) -> BTreeSet<VertexId> {
    f.uses().map(|u| u.start().id()).collect()
}

/// The edges of `f`'s loops, each once.
fn face_edges(f: Face<'_>) -> BTreeSet<EdgeId> {
    f.uses().map(|u| u.edge().id()).collect()
}

/// The recorded accuracy of `v`, mm (0 within the body's resolution).
fn vertex_accuracy(body: &Brep, v: VertexId) -> f64 {
    body.vertex(v)
        .and_then(scx_brep::Vertex::accuracy)
        .map_or(0.0, |r| r.acc.length().mm())
}

/// The topology events of moving the planar faces `faces` of `body` by `by`, without building
/// anything: each edge at a moved vertex whose length reaches zero in `(0, 1]` of the move (E1),
/// each face whose edges vanish together, so it closes to an edge or a point (E3, E4), each
/// moved plane that comes to lie on a neighbour's plane (E7), and what could not be decided.
fn classify_planar(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    stop: &Stop,
) -> Result<LocalEvents, LocalError> {
    let mut report = LocalEvents::default();
    if faces.is_empty() {
        return Ok(report);
    }
    let Some(path) = Path::of(by) else {
        report.unclassified.push(Unclassified::Motion);
        return Ok(report);
    };
    if let Basis::Turn { angle } = path.basis
        && angle.abs() > FULL_TURN
    {
        report.unclassified.push(Unclassified::Motion);
        return Ok(report);
    }
    let zone = body.resolution().zone().mm();
    let moved: BTreeSet<FaceId> = faces.iter().copied().collect();
    let face = |f: FaceId| body.face(f).ok_or(LocalRefusal::NoFace(f));
    // perf: a face contributes the same exact plane to each incident vertex and edge.
    let mut planes: BTreeMap<FaceId, Option<Rc<PlaneWave>>> = BTreeMap::new();
    let mut plane_wave =
        |f: FaceId, report: &mut LocalEvents| -> Result<Option<Rc<PlaneWave>>, LocalError> {
            if let Some(p) = planes.get(&f) {
                return Ok(p.clone());
            }
            let wave = match face_plane(face(f)?) {
                None => {
                    report
                        .unclassified
                        .push(Unclassified::NotPlanar { face: f });
                    None
                }
                Some((n, q)) if moved.contains(&f) => Some(PlaneWave::moved(n, q, &path)),
                Some((n, q)) => Some(PlaneWave::fixed(n, q)),
            };
            let wave = wave.map(Rc::new);
            planes.insert(f, wave.clone());
            Ok(wave)
        };

    // every vertex of a moved face, with its path
    let mut paths: BTreeMap<VertexId, VertexPath> = BTreeMap::new();
    for &f in &moved {
        for v in face_vertices(face(f)?) {
            if paths.contains_key(&v) {
                continue;
            }
            stop.check().map_err(|_| LocalError::Stopped)?;
            let around: Vec<FaceId> = vertex_faces(body, v).into_iter().collect();
            let [f1, f2, f3] = around[..] else {
                report.unclassified.push(Unclassified::VertexDegree {
                    vertex: v,
                    degree: around.len(),
                });
                paths.insert(v, VertexPath::Unknown);
                continue;
            };
            let waves = [
                plane_wave(f1, &mut report)?,
                plane_wave(f2, &mut report)?,
                plane_wave(f3, &mut report)?,
            ];
            let [Some(w1), Some(w2), Some(w3)] = waves else {
                paths.insert(v, VertexPath::Unknown);
                continue;
            };
            let all_moved = around.iter().all(|f| moved.contains(f));
            let Some(track) = PlaneTrack::of([&w1, &w2, &w3]) else {
                // two planes turning at one vertex: its path is not of this form (the pin names
                // it with its out-of-range item, there the same `None`)
                report
                    .unclassified
                    .push(Unclassified::TurningPlanes { vertex: v });
                paths.insert(v, VertexPath::Unknown);
                continue;
            };
            if !track.denominator.is_constant()
                && !sign_changes(&track.denominator, path.basis).is_empty()
            {
                report
                    .unclassified
                    .push(Unclassified::Degenerate { vertex: v });
            }
            paths.insert(
                v,
                VertexPath::Moving {
                    track: Box::new(track),
                    all_moved,
                },
            );
        }
    }

    // every edge at a moved vertex; those whose length is not followed are kept apart, as a
    // face's closure cannot rest on them
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    let mut unmeasured: BTreeSet<EdgeId> = BTreeSet::new();
    for (&v, p) in &paths {
        if matches!(p, VertexPath::Unknown) {
            unmeasured.extend(vertex_edges(body, v));
        } else {
            edges.extend(vertex_edges(body, v));
        }
    }
    // the scaled length of each edge event, beside it: how a face's edges are proven to vanish
    // at one fraction
    let mut roots: Vec<Option<Wave>> = Vec::new();
    for e in edges {
        stop.check().map_err(|_| LocalError::Stopped)?;
        let Some(view) = body.edge(e) else {
            unmeasured.insert(e);
            continue;
        };
        let (v1, v2) = (view.start().id(), view.end().id());
        // perf: share the exact coefficients of a moving vertex across its incident edges.
        let end = |v: VertexId| -> Option<(Cow<'_, PlaneTrack>, bool)> {
            match paths.get(&v) {
                Some(VertexPath::Moving { track, all_moved }) => {
                    Some((Cow::Borrowed(track.as_ref()), *all_moved))
                }
                Some(VertexPath::Unknown) => None,
                None => {
                    let p = body.vertex(v)?.point();
                    Some((
                        Cow::Owned(PlaneTrack {
                            numerator: constant_vec(p.to_vec()),
                            denominator: Wave::constant(Expansion::of(1.0)),
                        }),
                        false,
                    ))
                }
            }
        };
        let (Some((a, rigid1)), Some((b, rigid2))) = (end(v1), end(v2)) else {
            unmeasured.insert(e);
            continue;
        };
        let (x1, d1) = (&a.numerator, &a.denominator);
        let (x2, d2) = (&b.numerator, &b.denominator);
        let sides = body.edge_faces(e);
        let [g1, g2] = sides[..] else {
            unmeasured.insert(e);
            continue;
        };
        if rigid1 && rigid2 && moved.contains(&g1) && moved.contains(&g2) {
            continue;
        }
        let (Some(p1), Some(p2)) = (plane_wave(g1, &mut report)?, plane_wave(g2, &mut report)?)
        else {
            unmeasured.insert(e);
            continue;
        };
        // the signed length along the edge's direction, times the two denominators
        let dir = cross(&p1.normal, &p2.normal);
        let length = dir
            .as_ref()
            .and_then(|dir| Some(dot(x1, dir)?.mul(d2)?.sub(&dot(x2, dir)?.mul(d1)?)));
        let (Some(dir), Some(length)) = (dir, length) else {
            report
                .unclassified
                .push(Unclassified::NotClosedForm { edge: e });
            unmeasured.insert(e);
            continue;
        };
        let found = report.events.len();
        for (at, decided) in sign_changes(&length, path.basis) {
            // a zero where an end leaves for infinity is not a length's zero: that vertex is
            // reported as degenerate
            if [d1, d2].iter().any(|d| holds_zero(d.at(path.basis, at))) {
                continue;
            }
            report.events.push(LocalEvent {
                kind: EventKind::EdgeVanishes { edge: e },
                at,
                decided,
            });
            roots.push(Some(length.clone()));
        }
        // a length that ends within tolerance of zero is decided as zero (the pin's §3.4): the
        // exact signs above are those of the rounded planes and points
        if report.events.len() == found {
            let tol = vertex_accuracy(body, v1)
                .max(vertex_accuracy(body, v2))
                .max(zone);
            if ends_within(&length, &dir, [d1, d2], path.basis, tol) {
                report.events.push(LocalEvent {
                    kind: EventKind::EdgeVanishes { edge: e },
                    at: Ivl::from(1.0),
                    decided: Decision::Ambiguous,
                });
                roots.push(None);
            }
        }
    }

    // E3 and E4: a face whose edges vanish at one fraction of the move; a face of other than
    // one loop that loses edges is named, not followed
    let mut losing = BTreeSet::new();
    for e in &report.events {
        if let EventKind::EdgeVanishes { edge } = e.kind {
            losing.extend(body.edge_faces(edge));
        }
    }
    for &f in &losing {
        if face(f)?.loops().len() != 1 {
            report.unclassified.push(Unclassified::Loops { face: f });
        }
    }
    let closures = face_closures(body, &report.events, &roots, path.basis, &unmeasured)?;
    report.events.extend(closures);

    // E7: a moved plane that comes to lie on a neighbour's plane, the neighbours counted across
    // a face that closes between them
    let closed: BTreeSet<FaceId> = report
        .events
        .iter()
        .filter_map(|e| match e.kind {
            EventKind::FaceToEdge { face } | EventKind::FaceToPoint { face } => Some(face),
            _ => None,
        })
        .collect();
    for &m in &moved {
        // a moved face that is not a plane is named at its vertices already
        let (nm, qm) = match outward_plane(face(m)?) {
            Facing::Plane(n, q) => (n, q),
            Facing::NotPlane => continue,
            Facing::Unknown => {
                report
                    .unclassified
                    .push(Unclassified::Orientation { face: m });
                continue;
            }
        };
        let wave = PlaneWave::moved(nm, qm, &path);
        // the moved face's corners at the start and at the end of the move, where it follows
        // every one of them
        let mut start = Vec::new();
        let mut end = Vec::new();
        let mut tol = zone;
        for v in face_vertices(face(m)?) {
            tol = tol.max(vertex_accuracy(body, v));
            let Some(p) = body.vertex(v).map(scx_brep::Vertex::point) else {
                continue;
            };
            start.push(point_ivl(p));
            match paths.get(&v) {
                Some(VertexPath::Moving { track, .. }) => {
                    if let Some(at) = track.at(path.basis, Ivl::from(1.0)) {
                        end.push(at);
                    }
                }
                Some(VertexPath::Unknown) => {}
                None => end.push(point_ivl(p)),
            }
        }
        let followed = end.len() == start.len();
        let near = neighbours(body, face(m)?);
        let mut candidates = near.clone();
        for &c in near.intersection(&closed) {
            candidates.extend(neighbours(body, face(c)?));
        }
        for g in candidates {
            if moved.contains(&g) {
                continue;
            }
            stop.check().map_err(|_| LocalError::Stopped)?;
            let (n, q) = match outward_plane(face(g)?) {
                Facing::Plane(n, q) => (n, q),
                Facing::NotPlane => continue,
                Facing::Unknown => {
                    // a neighbour of several moved faces is named once
                    let item = Unclassified::Orientation { face: g };
                    if !report.unclassified.contains(&item) {
                        report.unclassified.push(item);
                    }
                    continue;
                }
            };
            let mut found = coplanar(&wave, n, q, path.basis);
            // a face that ends within tolerance of the neighbour's plane, facing its way, and
            // did not start there, is one plane with it at the end (the pin's §3.4)
            if found.is_empty()
                && followed
                && on_plane(&end, n, q, tol)
                && !on_plane(&start, n, q, tol)
                && facing_same_way(&wave, n, path.basis)
            {
                found.push((Ivl::from(1.0), Decision::Ambiguous));
            }
            for (at, decided) in found {
                report.events.push(LocalEvent {
                    kind: EventKind::Cosurface { faces: [m, g] },
                    at,
                    decided,
                });
            }
        }
    }
    report.events.sort_by(|a, b| {
        a.at.lo
            .total_cmp(&b.at.lo)
            .then_with(|| event_key(&a.kind).cmp(&event_key(&b.kind)))
    });
    Ok(report)
}

/// A point as three point intervals.
fn point_ivl(p: Point3) -> [Ivl; 3] {
    [p.x, p.y, p.z].map(Ivl::from)
}

/// The plane of a face as the face sees it: its outward normal and a point.
enum Facing {
    Plane(Vec3, Vec3),
    NotPlane,
    /// A plane with solid on both sides.
    Unknown,
}

/// The outward unit normal of `f`'s plane and its origin: the surface's normal turned away from
/// the solid side; a sheet's face (no solid side) by its surface's normal.
fn outward_plane(f: Face<'_>) -> Facing {
    let Some((n, q)) = face_plane(f) else {
        return Facing::NotPlane;
    };
    let solid = |side| f.shell(side).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (true, true) => Facing::Unknown,
        (true, false) => Facing::Plane(-n, q),
        (false, _) => Facing::Plane(n, q),
    }
}

/// Whether every one of `points` may lie within `tol` of the plane with normal `n` through `q`.
fn on_plane(points: &[[Ivl; 3]], n: Vec3, q: Vec3, tol: f64) -> bool {
    let [nx, ny, nz] = [n.x, n.y, n.z].map(Ivl::from);
    let length = (nx * nx + ny * ny + nz * nz).sqrt();
    if length.lo <= 0.0 || length.lo.is_nan() {
        return false;
    }
    points.iter().all(|&[x, y, z]| {
        let d = ((x - Ivl::from(q.x)) * nx + (y - Ivl::from(q.y)) * ny + (z - Ivl::from(q.z)) * nz)
            / length;
        d.lo <= tol && -tol <= d.hi
    })
}

/// Whether the moved plane's normal at the end of the move points the way of `n`, certified.
fn facing_same_way(moved: &PlaneWave, n: Vec3, basis: Basis) -> bool {
    let end = Ivl::from(1.0);
    let [x, y, z] = moved.normal.each_ref().map(|w| w.at(basis, end));
    let along = x * Ivl::from(n.x) + y * Ivl::from(n.y) + z * Ivl::from(n.z);
    along.lo > 0.0
}

/// How two edge events stand in time.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Together {
    /// Their scaled lengths are exactly proportional, so their zeros are the same.
    Proven,
    /// Their enclosures overlap, and nothing proves them equal.
    Maybe,
    /// Apart.
    Apart,
}

/// Whether events `a` and `b`, with the scaled lengths whose zeros they are (where they have
/// them), are at one fraction of the move. Lengths exactly proportional have the same zeros;
/// under a translation a length is `c0 + c1 t`, so lengths that are not have different ones.
fn together(
    a: (&LocalEvent, Option<&Wave>),
    b: (&LocalEvent, Option<&Wave>),
    basis: Basis,
) -> Together {
    let (x, y) = (a.0.at, b.0.at);
    if !(x.lo <= y.hi && y.lo <= x.hi) {
        return Together::Apart;
    }
    if let (Some(w), Some(v)) = (a.1, b.1) {
        let ([w0, w1, w2], [v0, v1, v2]) = (&w.0, &v.0);
        let minor = |a: &Expansion, b: &Expansion, c: &Expansion, d: &Expansion| {
            a.mul(d).sub(&b.mul(c)).sign() == 0
        };
        if minor(w0, w1, v0, v1) && minor(w0, w2, v0, v2) && minor(w1, w2, v1, v2) {
            return Together::Proven;
        }
        if basis == Basis::Translation {
            return Together::Apart;
        }
    }
    Together::Maybe
}

/// The weaker of two decisions.
fn weaker(a: Decision, b: Decision) -> Decision {
    let rank = |d: Decision| match d {
        Decision::Exact => 0,
        Decision::Certified => 1,
        Decision::Ambiguous => 2,
    };
    if rank(a) >= rank(b) { a } else { b }
}

/// The faces across an edge from `f`.
fn neighbours(body: &Brep, f: Face<'_>) -> BTreeSet<FaceId> {
    face_edges(f)
        .into_iter()
        .flat_map(|e| body.edge_faces(e))
        .filter(|&g| g != f.id())
        .collect()
}

/// The faces of one loop that close at one fraction of the move (the pin's §3.2): to a point
/// (E4) when every edge of the loop vanishes there, and to an edge (E3) when every edge but two
/// that share no vertex does, so that those two meet. A closure is decided as the weakest of
/// its edges' events when their fractions are proven equal (their scaled lengths are exactly
/// proportional), and [`Decision::Ambiguous`] when only their enclosures overlap or an edge of
/// the loop is in `unmeasured` (its length is not followed).
fn face_closures(
    body: &Brep,
    events: &[LocalEvent],
    roots: &[Option<Wave>],
    basis: Basis,
    unmeasured: &BTreeSet<EdgeId>,
) -> Result<Vec<LocalEvent>, LocalError> {
    let vanishing = |i: usize| match events.get(i).map(|e| e.kind) {
        Some(EventKind::EdgeVanishes { edge }) => Some(edge),
        _ => None,
    };
    let faces: BTreeSet<FaceId> = (0..events.len())
        .filter_map(vanishing)
        .flat_map(|e| body.edge_faces(e))
        .collect();
    let ends = |e: EdgeId| {
        body.edge(e)
            .map(|v| [v.start().id(), v.end().id()])
            .ok_or(LocalRefusal::NoEdge(e))
    };
    let mut out = Vec::new();
    for f in faces {
        let view = body.face(f).ok_or(LocalRefusal::NoFace(f))?;
        if view.loops().len() != 1 {
            continue;
        }
        let loop_edges = face_edges(view);
        let mine: Vec<usize> = (0..events.len())
            .filter(|&i| vanishing(i).is_some_and(|e| loop_edges.contains(&e)))
            .collect();
        let mut used: BTreeSet<usize> = BTreeSet::new();
        for &i in &mine {
            let (Some(anchor), Some(anchor_root)) = (events.get(i), roots.get(i)) else {
                continue;
            };
            if used.contains(&i) {
                continue;
            }
            let mut members = vec![i];
            let mut proven = true;
            for &j in &mine {
                let (Some(other), Some(other_root)) = (events.get(j), roots.get(j)) else {
                    continue;
                };
                if j == i {
                    continue;
                }
                match together(
                    (anchor, anchor_root.as_ref()),
                    (other, other_root.as_ref()),
                    basis,
                ) {
                    Together::Proven => members.push(j),
                    Together::Maybe => {
                        members.push(j);
                        proven = false;
                    }
                    Together::Apart => {}
                }
            }
            let covered: BTreeSet<EdgeId> = members.iter().filter_map(|&j| vanishing(j)).collect();
            let rest: Vec<EdgeId> = loop_edges.difference(&covered).copied().collect();
            let kind = match rest[..] {
                [] => EventKind::FaceToPoint { face: f },
                [e1, e2] => {
                    let (a, b) = (ends(e1)?, ends(e2)?);
                    if a.iter().any(|v| b.contains(v)) {
                        continue;
                    }
                    EventKind::FaceToEdge { face: f }
                }
                _ => continue,
            };
            let mut at = anchor.at;
            let mut decided = anchor.decided;
            for e in members.iter().filter_map(|&j| events.get(j)) {
                at = Ivl::new(at.lo.min(e.at.lo), at.hi.max(e.at.hi));
                decided = weaker(decided, e.decided);
            }
            // a closure that rests on an edge whose length is not followed is not decided
            if !proven || loop_edges.iter().any(|e| unmeasured.contains(e)) {
                decided = Decision::Ambiguous;
            }
            used.extend(members);
            out.push(LocalEvent { kind, at, decided });
        }
    }
    Ok(out)
}

/// The fractions at which the moved plane `moved` and the fixed plane with normal `n` through
/// `q` become one plane, normals the same way (E7): exact under a translation, where the
/// normals stay and are parallel by exact signs or never; [`Decision::Ambiguous`] under a turn,
/// where a zero of the gap between them is kept when the normals' cross product's enclosures
/// all hold zero there (two conditions at once, which one sign change cannot certify).
fn coplanar(moved: &PlaneWave, n: Vec3, q: Vec3, basis: Basis) -> Vec<(Ivl, Decision)> {
    let fixed = constant_vec(n);
    let nn = Wave::constant(dot_exact(n, n));
    let d = Wave::constant(dot_exact(n, q));
    // the fixed factor is constant, so these stay in the basis
    let (Some(across), Some(along)) = (cross(&moved.normal, &fixed), dot(&moved.normal, &fixed))
    else {
        return Vec::new();
    };
    // N = s n and O = s d for one s > 0 exactly when N x n = 0, N.n > 0 and O (n.n) = d (N.n)
    let (Some(a), Some(b)) = (moved.offset.mul(&nn), along.mul(&d)) else {
        return Vec::new();
    };
    let gap = a.sub(&b);
    if gap.is_constant() {
        return Vec::new();
    }
    match basis {
        Basis::Translation => {
            if !across.iter().all(|w| w.is_constant() && w.0[0].sign() == 0)
                || along.0[0].sign() <= 0
            {
                return Vec::new();
            }
            sign_changes(&gap, basis)
        }
        Basis::Turn { .. } => sign_changes(&gap, basis)
            .into_iter()
            .filter(|&(at, _)| {
                across.iter().all(|w| {
                    let v = w.at(basis, at);
                    v.lo <= 0.0 && 0.0 <= v.hi
                }) && along.at(basis, at).hi > 0.0
            })
            .map(|(at, _)| (at, Decision::Ambiguous))
            .collect(),
    }
}

/// Whether the edge's true length at the end of the move, `length / (D1 D2 |dir|)`, may be
/// within `tol` of zero; never where a denominator's enclosure holds zero.
fn ends_within(length: &Wave, dir: &WVec, ds: [&Wave; 2], basis: Basis, tol: f64) -> bool {
    let end = Ivl::from(1.0);
    let [dx, dy, dz] = dir.each_ref().map(|w| w.at(basis, end));
    let across = (dx * dx + dy * dy + dz * dz).sqrt();
    let scale = ds[0].at(basis, end) * ds[1].at(basis, end) * across;
    if holds_zero(scale) {
        return false;
    }
    let true_length = length.at(basis, end) / scale;
    true_length.lo <= tol && -tol <= true_length.hi
}

/// A total order of event kinds, for a deterministic report.
fn event_key(kind: &EventKind) -> (u8, FaceOrEdge) {
    match *kind {
        EventKind::EdgeVanishes { edge } => (0, FaceOrEdge::Edge(edge)),
        EventKind::FaceToEdge { face } => (1, FaceOrEdge::Face(face)),
        EventKind::FaceToPoint { face } => (2, FaceOrEdge::Face(face)),
        EventKind::Cosurface { faces } => (3, FaceOrEdge::Face(faces[0])),
    }
}

/// An event's entity, for [`event_key`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum FaceOrEdge {
    Edge(EdgeId),
    Face(FaceId),
}

#[cfg(test)]
mod tests;

/// For the tests: the vertex where the moved plane `moved` meets the two fixed planes, as a
/// function of the fraction of `by`, with the basis it is in.
#[cfg(test)]
fn vertex_track(
    moved: (Vec3, Vec3),
    fixed: [(Vec3, Vec3); 2],
    by: Motion,
) -> Option<(PlaneTrack, Basis)> {
    let path = Path::of(by)?;
    let m = PlaneWave::moved(moved.0, moved.1, &path);
    let [(na, qa), (nb, qb)] = fixed;
    let (a, b) = (PlaneWave::fixed(na, qa), PlaneWave::fixed(nb, qb));
    Some((PlaneTrack::of([&m, &a, &b])?, path.basis))
}
