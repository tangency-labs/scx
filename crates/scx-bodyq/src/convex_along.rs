// Written for solidcorex. Apache-2.0.
//! [`convex_along`]: whether an edge is convex, concave or tangent at every point of it,
//! proved over the whole edge (research 74 §87); [`descent_along`]: whether one of its faces goes
//! down from it, proved the same way over the part of it in a box; and [`opens_under_half_turn`]: the
//! same side of two faces among more at one edge, with no body asked for its material.
//!
//! [`convex_at`](crate::convex_at) proves the side at one end, [`convex_mid`](crate::convex_mid)
//! at the middle; on a line or circle between analytic faces the side does not change along
//! the edge, so three readings serve. On any other edge they are samples. Where the faces are
//! tangent at an end (two rim tubes crossing on a Steinmetz ellipse: tangent where the tubes
//! leave the top face, concave between), the end reads `Tangent` and the middle `Concave`, and
//! no sample says what lies between.
//!
//! **First, by form.** Where the edge and both faces share a symmetry that carries the edge
//! onto itself, the faces' angle is the same at every point of it, and one reading
//! ([`convex_mid`](crate::convex_mid)) is the answer for all of it: a line whose faces' normals
//! are constant along it (a plane, a cylinder along its ruling, a cone along a ruling through
//! its apex), and a circle whose faces are surfaces of revolution about its own axis (a
//! plane square to it; a cylinder, cone or torus on that axis; a sphere centred on it). A seam,
//! one surface on both sides, has the same normal from each at every point. That is every
//! edge of a rounded block or cylinder, at the cost of one reading.
//!
//! Otherwise this answers from the interior with a certificate. Its first pass, one
//! enclosure per piece of the curve, decides an edge whose faces are not tangent anywhere;
//! only a piece that cannot be decided is split. The edge is cut into pieces; on each,
//! the edge curve is a Taylor model (`along`'s), and through each face's closed-form normal
//! field so are the faces' normals into the material `m_a`, `m_b` and the directions `w_a`,
//! `w_b` from the edge into each face. A piece is
//!
//! - **tangent** where each coordinate of `m_a - m_b` is enclosed below the smooth angle's
//!   chord over `sqrt 3`,
//! - **convex** or **concave** where `w_b . m_a` or `w_a . m_b` is enclosed away from 0, the
//!   other not of the other sign (the knife-edge rule of `convex_at`, over the piece),
//! - otherwise split in two.
//!
//! The side `w_b . m_a` is zero only where the faces are tangent (or fold back on each
//! other), so near a tangent end its enclosure straddles 0 on the piece that holds the end;
//! that piece is decided by the angle instead, once short enough that the normals stay within
//! the smooth angle over it. Every point of the edge lies in a decided piece, so the answer
//! is a proof over the closed edge, ends included, with no sample and no end reading.

use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Fin};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_num::vector3d::{Point3, Vec3 as V3};
use scx_surface::Surface;

use crate::along::{self, Edge, Field, Num, Tm, thresholds};
use crate::error::{BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::form::Form;
use crate::joint::{Convexity, convex_mid};
use crate::net_use::NetUse;
use crate::runs_on::{AtEdge, pair_cost};

/// How deep a piece is split before the edge is left undecided: `2^-40` of a first piece.
/// A tangent end needs the piece holding it short enough that the normals turn less than
/// the smooth angle over it, about `log2(rate / smooth)` levels (17 on the rounded L's
/// crease); a fold or a side that changes sign without tangency never decides.
const DEPTH: u8 = 40;

/// What an edge's two faces do along all of it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ConvexAlong {
    /// Proved at every point: convex, or within the smooth angle; convex somewhere.
    Convex,
    /// Proved at every point: concave, or within the smooth angle; concave somewhere.
    Concave,
    /// Proved at every point: the faces' normals into the material are within the smooth
    /// angle of each other.
    Tangent,
    /// Proved convex over a piece about one parameter and concave over a piece about
    /// another: the side changes along the edge.
    Mixed {
        /// A parameter of the edge's curve where it is convex.
        convex: f64,
        /// A parameter where it is concave.
        concave: f64,
    },
    /// A piece about `at` could not be decided down to the depth: the faces fold back on
    /// each other there, or the side changes without tangency, or the enclosures are too
    /// wide.
    Undecided {
        /// The parameter of the edge's curve.
        at: f64,
    },
    /// A face of the edge does not bound material on exactly one side.
    NoMaterial {
        /// The face.
        face: FaceId,
    },
}

/// How one face's normal is read along the edge.
enum Normal<'a> {
    /// A closed-form field of the curve's point: its `n0`.
    Field(Field),
    /// A face with no field (a NURBS face, a blend): its natural unit normal read at its use's
    /// pcurve point on its NURBS form, the pin's route (`convex_at`'s `face_use_normal`).
    Use(along::Side<'a>),
}

/// One face across the edge: how its normal is read and the signs that turn the read normal
/// `n` (a field's `n0`, a use's natural normal) into the face's normal into the material
/// and into its natural normal times the edge's run along its use.
pub(crate) struct Side<'a> {
    normal: Normal<'a>,
    /// `m = into * n`.
    into: f64,
    /// `w = n x C' * cross`: the face's natural normal crossed with the edge's direction
    /// along its use.
    cross: f64,
}

/// What one piece's enclosures say.
enum Piece {
    Tangent,
    Convex,
    Concave,
    Open,
}

/// Whether `edge` is convex, concave or tangent along all of it (module docs): the faces
/// across it meet at less than 180 degrees inside the material at every point where they
/// are not within `smooth` (radians, in `(0, pi / 2)`) of tangent, or more, or are tangent
/// everywhere.
///
/// A proof, not a sample: every answer but `Undecided` covers every point of the edge, its
/// ends included. Each piece's enclosure charges one unit to `budget`; a line between two
/// planes is one unit, a crease tangent at its ends about `4 log2(rate / smooth)`.
///
/// # Errors
///
/// Refused for an edge the body does not have, a collapsed edge, an edge with fewer than
/// two faces, a smooth angle out of range ([`Tolerance`](BodyqRefusal::Tolerance)).
/// Unsupported for more than two faces, or a face with neither a closed-form field nor a
/// NURBS form read through its use's pcurve. Exhausted or cancelled by `budget` and `stop`.
///
/// A NURBS face (or a blend, its surface its placed net) is read through its use, as the
/// pin's `query::edge_turn::convex_at` reads `face_use_normal`: its natural normal at the
/// pcurve's point, enclosed over each piece as a Taylor model ([`crate::net_use`]), the
/// pieces cut at the pcurves' knots too. The same knife-edge rule decides each piece; a
/// piece that does not decide down to the depth is `Undecided`, never a sample.
pub fn convex_along(
    body: &Brep,
    edge: EdgeId,
    smooth: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ConvexAlong, BodyqError> {
    if !(smooth > 0.0 && smooth < core::f64::consts::FRAC_PI_2) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let run = Edge::of(body, edge)?;
    let e = body
        .edge(edge)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Edge(edge),
        }))?;
    let fins: Vec<Fin> = e.fins().collect();
    let [fa, fb] = match fins.as_slice() {
        [a, b] => [*a, *b],
        _ => {
            return Err(BodyqError::Unsupported(BodyqUnsupported::NonManifold {
                at: Entity::Edge(edge),
            }));
        }
    };
    let side = |fin| side_of(body, edge, fin);
    let sides = match (side(fa)?, side(fb)?) {
        (Ok(a), Ok(b)) => [a, b],
        (Err(c), _) | (_, Err(c)) => return Ok(c),
    };
    let surfaces = [fa, fb].map(|f| body.face(f.face).map(scx_brep::Face::surface));
    if let (EdgeShape::Curve { curve, .. }, [Some(a), Some(b)]) = (e.shape(), surfaces)
        && (a == b || (symmetric(curve, a) && symmetric(curve, b)))
    {
        stop.check()?;
        budget.charge(1)?;
        match convex_mid(body, edge, smooth)? {
            Convexity::Convex => return Ok(ConvexAlong::Convex),
            Convexity::Concave => return Ok(ConvexAlong::Concave),
            Convexity::Tangent => return Ok(ConvexAlong::Tangent),
            Convexity::NoMaterial { face } => return Ok(ConvexAlong::NoMaterial { face }),
            // undecided at the middle (a knife edge): the proof below reads it
            _ => {}
        }
    }
    // The normals are within the smooth angle where `|m_a - m_b| < 2 sin(smooth / 2)`; each
    // coordinate of the difference is held below that over `sqrt 3`, a bound linear in the
    // enclosures' width (the squared length is quadratic in it, and needs pieces far
    // shorter to reach the same angle).
    let (chord2, _) = thresholds(smooth);
    let reach = (Ivl::from(chord2.lo).sqrt() / Ivl::from(3.0).sqrt()).lo;

    let uses: Vec<&along::Side<'_>> = sides
        .iter()
        .filter_map(|s| match &s.normal {
            Normal::Use(u) => Some(u),
            Normal::Field(_) => None,
        })
        .collect();
    let first = run.pieces_with(uses, budget, stop)?;
    let mut stack: Vec<(f64, f64, u8)> = first
        .into_iter()
        .rev()
        .map(|(lo, hi)| (lo, hi, 0))
        .collect();
    let (mut convex, mut concave): (Option<f64>, Option<f64>) = (None, None);
    while let Some((lo, hi, depth)) = stack.pop() {
        stop.check()?;
        budget.charge(1)?;
        let m = 0.5 * (lo + hi);
        match on_piece(&run, &sides, reach, lo, hi) {
            Piece::Tangent => {}
            Piece::Convex => {
                convex.get_or_insert(m);
            }
            Piece::Concave => {
                concave.get_or_insert(m);
            }
            Piece::Open if depth < DEPTH && lo < m && m < hi => {
                stack.push((m, hi, depth + 1));
                stack.push((lo, m, depth + 1));
            }
            Piece::Open => return Ok(ConvexAlong::Undecided { at: m }),
        }
        if let (Some(convex), Some(concave)) = (convex, concave) {
            return Ok(ConvexAlong::Mixed { convex, concave });
        }
    }
    Ok(match (convex, concave) {
        (Some(_), _) => ConvexAlong::Convex,
        (None, Some(_)) => ConvexAlong::Concave,
        (None, None) => ConvexAlong::Tangent,
    })
}

/// Whether two uses of the edge on `curve` over `interval` open by less than a half turn all along it,
/// counted from `a` round to `b` the way the edge's uses run round it (`Some(true)`), or by more all
/// along it (`Some(false)`); `None` where neither is proved: they pass the half turn, where the faces
/// run straight on, or are folded on each other, or the proof does not reach.
///
/// A proof over the whole edge, by the pieces and the side of [`convex_along`] with the space from `a`
/// to `b` for the material, and with no smooth angle: a hair past the half turn is past it. A unit and
/// what is stored of the edge and of each image is charged to `budget` before it is read, then what is
/// walked to cut the edge into its first pieces, each line of a net an image may cross among it, as it
/// is walked, and a unit for each piece; the stop is asked before each charge.
///
/// # Errors
///
/// Exhausted or cancelled by `budget` and `stop`; unsupported for a face with neither a closed-form
/// field nor a NURBS form and an image.
pub fn opens_under_half_turn(
    curve: &Curve,
    interval: Extent1d,
    [a, b]: [&AtEdge<'_>; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BodyqError> {
    let (run, sides, first) =
        round_pieces(curve, interval, [a, b], &mut along::metered(budget, stop))?;
    let mut stack: Vec<(f64, f64, u8)> = first.into_iter().map(|(lo, hi)| (lo, hi, 0)).collect();
    let mut under = None;
    while let Some((lo, hi, depth)) = stack.pop() {
        stop.check()?;
        budget.charge(1)?;
        let m = 0.5 * (lo + hi);
        let here = match on_piece(&run, &sides, 0.0, lo, hi) {
            Piece::Convex => true,
            Piece::Concave => false,
            Piece::Open if depth < DEPTH && lo < m && m < hi => {
                stack.push((m, hi, depth + 1));
                stack.push((lo, m, depth + 1));
                continue;
            }
            Piece::Open | Piece::Tangent => return Ok(None),
        };
        if *under.get_or_insert(here) != here {
            return Ok(None);
        }
    }
    Ok(under)
}

/// An edge, two of its uses as the sides of the space from the first round to the second, and its first
/// pieces between them.
type Round<'a> = (Edge<'a>, [Side<'a>; 2], Vec<(f64, f64)>);

/// What [`opens_under_half_turn`] reads before it proves anything, `pay` asked before each step of it.
pub(crate) fn round_pieces<'a>(
    curve: &'a Curve,
    interval: Extent1d,
    [a, b]: [&AtEdge<'a>; 2],
    pay: along::Pay<'_>,
) -> Result<Round<'a>, BodyqError> {
    pay(pair_cost(curve, a, b))?;
    let sides = [
        round_edge(a, 1.0, interval, pay)?,
        round_edge(b, -1.0, interval, pay)?,
    ];
    let run = Edge::across_metered(curve, interval.min(), interval.max(), along::Faces::Same);
    let uses: Vec<&along::Side<'_>> = sides
        .iter()
        .filter_map(|s| match &s.normal {
            Normal::Use(u) => Some(u),
            Normal::Field(_) => None,
        })
        .collect();
    let first = run.pieces_paid(uses, pay)?;
    Ok((run, sides, first))
}

/// A use of an edge as a side of the space from it round to the next use (`round` 1) or from the last
/// one round to it (`-1`): round the edge from a face is the side of its use's sense times its natural
/// normal. `pay` is asked for the pieces of its image as they are walked.
fn round_edge<'a>(
    at: &AtEdge<'a>,
    round: f64,
    interval: Extent1d,
    pay: along::Pay<'_>,
) -> Result<Side<'a>, BodyqError> {
    let run = at.sense.sign();
    let (normal, sense) = if let Some((field, sense)) = Field::of(at.surface) {
        (Normal::Field(field), sense)
    } else if let (Some(net), Some((image, on))) = (Form::of(at.surface), at.image) {
        let on = NetUse::paid(net, image, interval, on, 1.0, &mut |n| pay(n))?;
        (Normal::Use(along::Side::Net(on)), 1.0)
    } else {
        let at = Entity::Face(at.face);
        return Err(BodyqError::Unsupported(BodyqUnsupported::Nurbs { at }));
    };
    Ok(Side {
        normal,
        into: sense * run * round,
        cross: sense * run,
    })
}

/// How `fin`'s face is read along `edge`; the verdict for a face without material on exactly one side.
fn side_of(
    body: &Brep,
    edge: EdgeId,
    fin: Fin,
) -> Result<Result<Side<'_>, ConvexAlong>, BodyqError> {
    let face = body
        .face(fin.face)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(fin.face),
        }))?;
    let (front, back) = (
        face.shell(FaceSide::Front).region().is_solid(),
        face.shell(FaceSide::Back).region().is_solid(),
    );
    if front == back {
        return Ok(Err(ConvexAlong::NoMaterial { face: fin.face }));
    }
    let run = if fin.sense == Sense::Forward {
        1.0
    } else {
        -1.0
    };
    // a use's normal is read natural (sign 1), a field's `n0` turned by its sense
    let (normal, sense) = match Field::of(face.surface()) {
        Some((field, sense)) => (Normal::Field(field), sense),
        None => (Normal::Use(along::Side::net(body, edge, fin, 1.0)?), 1.0),
    };
    Ok(Ok(Side {
        normal,
        into: if front { sense } else { -sense },
        cross: sense * run,
    }))
}

/// How a face goes from one of its edges ([`descent_along`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Descent {
    /// Down at every point read, but for points where it is level.
    Down,
    /// Up at every point read, but for points where it is level.
    Up,
    /// Level at every point read: its slope square to the edge is within the smooth angle.
    Level,
    /// Down at one parameter of the edge's curve and up at the other.
    Mixed {
        /// Where it goes down.
        down: f64,
        /// Where it goes up.
        up: f64,
    },
    /// Not proved at this parameter.
    Undecided {
        /// The parameter.
        at: f64,
    },
    /// No part of the edge is in the box.
    Clear,
}

/// Whether `face` goes down against the unit direction `up` as it leaves `edge`, square to it: proved
/// at every point of the part of the edge in `within` (all of it for `None`), its ends included. A
/// slope of less than `smooth` radians is level.
///
/// The heights of the edge and of the face do not say this where the edge slopes: a face
/// that rises from a sloping edge can lie wholly under the edge's upper end. The direction from the
/// edge into the face is `n x C'`, the face's normal by the edge's direction along its use, and its
/// share along `up` has one sign or is within the angle on each piece of the edge, by the Taylor models
/// of [`convex_along`]. Each piece charges one unit to `budget`.
///
/// # Errors
///
/// Those of [`convex_along`]; refused for a `face` the edge is not one side of.
pub fn descent_along(
    body: &Brep,
    edge: EdgeId,
    face: FaceId,
    (up, smooth): (V3, f64),
    within: Option<&Extent3d>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Descent, BodyqError> {
    if !(smooth > 0.0 && smooth < core::f64::consts::FRAC_PI_2) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let run = Edge::of(body, edge)?;
    let missing = || {
        BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        })
    };
    let fins: Vec<Fin> = body
        .edge(edge)
        .into_iter()
        .flat_map(|e| e.fins().collect::<Vec<_>>())
        .filter(|f| f.face == face)
        .collect();
    let [fin] = fins[..] else {
        return Err(missing());
    };
    let side = side_of(body, edge, fin)?.map_err(|_| missing())?;
    let uses = match &side.normal {
        Normal::Use(u) => vec![u],
        Normal::Field(_) => Vec::new(),
    };
    let mut stack: Vec<(f64, f64, u8)> = run
        .pieces_with(uses, budget, stop)?
        .into_iter()
        .rev()
        .map(|(lo, hi)| (lo, hi, 0))
        .collect();
    let (mut down, mut rise, mut level) = (None, None, false);
    while let Some((lo, hi, depth)) = stack.pop() {
        stop.check()?;
        budget.charge(1)?;
        let m = 0.5 * (lo + hi);
        let pd = run.piece(lo, hi);
        if let (Some((p, _)), Some(b)) = (&pd, within) {
            let apart = |c: Tm, lo: f64, hi: f64| c.range().hi < lo || c.range().lo > hi;
            if apart(p.x, b.min().x, b.max().x)
                || apart(p.y, b.min().y, b.max().y)
                || apart(p.z, b.min().z, b.max().z)
            {
                continue;
            }
        }
        match slope_over(&side, pd.as_ref(), up, smooth, lo, hi) {
            Some(Slope::Level) => level = true,
            Some(Slope::Down) => {
                down.get_or_insert(m);
            }
            Some(Slope::Up) => {
                rise.get_or_insert(m);
            }
            None if depth < DEPTH && lo < m && m < hi => {
                stack.push((m, hi, depth + 1));
                stack.push((lo, m, depth + 1));
            }
            None => return Ok(Descent::Undecided { at: m }),
        }
        if let (Some(down), Some(up)) = (down, rise) {
            return Ok(Descent::Mixed { down, up });
        }
    }
    Ok(match (down, rise) {
        (Some(_), _) => Descent::Down,
        (None, Some(_)) => Descent::Up,
        (None, None) if level => Descent::Level,
        (None, None) => Descent::Clear,
    })
}

/// What a face does square to one piece of an edge.
enum Slope {
    Down,
    Up,
    Level,
}

/// `side`'s slope against `up` square to the edge over `[lo, hi]`; `None` where the piece does not decide.
fn slope_over(
    side: &Side<'_>,
    pd: Option<&(Vec3<Tm>, Vec3<Tm>)>,
    up: V3,
    smooth: f64,
    lo: f64,
    hi: f64,
) -> Option<Slope> {
    let (p, dp) = pd?;
    let n = match &side.normal {
        Normal::Field(f) => f.foot(*p)?.n0,
        Normal::Use(u) => u.normal_model(pd, lo, hi)?,
    };
    let into = n.cross(*dp) * Tm::num(side.cross);
    let along = Vec3::new(Tm::num(up.x), Tm::num(up.y), Tm::num(up.z));
    let rise = into.dot(along).range();
    // The normal is a unit one square to the edge, so `into` is as long as the edge's derivative. Its
    // sine against `up`'s level is then `rise` over that length.
    let square = |t: Tm| {
        let r = t.range();
        if r.lo > 0.0 || r.hi < 0.0 {
            let least = r.lo.abs().min(r.hi.abs());
            least * least
        } else {
            0.0
        }
    };
    let speed = (square(dp.x) + square(dp.y) + square(dp.z)).sqrt();
    // 2 / pi of an angle is no more than its sine, up to a right angle.
    if rise.mag() < smooth * (2.0 / core::f64::consts::PI) * speed * (1.0 - 1e-12) {
        Some(Slope::Level)
    } else if rise.hi < 0.0 {
        Some(Slope::Down)
    } else if rise.lo > 0.0 {
        Some(Slope::Up)
    } else {
        None
    }
}

/// The piece `[lo, hi]`'s verdict from its Taylor models.
fn on_piece(run: &Edge<'_>, sides: &[Side<'_>; 2], reach: f64, lo: f64, hi: f64) -> Piece {
    let pd = run.piece(lo, hi);
    let Some(([gx, gy, gz], [ab, ba])) = measure(sides, pd.as_ref(), lo, hi) else {
        return Piece::Open;
    };
    if [gx, gy, gz].iter().all(|g| g.range().mag() < reach) {
        return Piece::Tangent;
    }
    let sign = |x: Tm| {
        let r = x.range();
        if r.lo > 0.0 {
            Some(true)
        } else if r.hi < 0.0 {
            Some(false)
        } else {
            None
        }
    };
    // Both readings are the side; one proved and the other not against it decides.
    match (sign(ab), sign(ba)) {
        (Some(x), Some(y)) if x != y => Piece::Open,
        (Some(true), _) | (_, Some(true)) => Piece::Convex,
        (Some(false), _) | (_, Some(false)) => Piece::Concave,
        (None, None) => Piece::Open,
    }
}

/// `m_a - m_b`'s coordinates, and `w_b . m_a` and `w_a . m_b`, over `[lo, hi]` from the
/// curve's point and derivative models `pd`; `None` where a normal has no direction there.
fn measure(
    sides: &[Side<'_>; 2],
    pd: Option<&(Vec3<Tm>, Vec3<Tm>)>,
    lo: f64,
    hi: f64,
) -> Option<([Tm; 3], [Tm; 2])> {
    let (_, dp) = pd?;
    let normal = |s: &Side<'_>| match &s.normal {
        Normal::Field(f) => Some(f.foot(pd?.0)?.n0),
        Normal::Use(u) => u.normal_model(pd, lo, hi),
    };
    let [a, b] = sides;
    let (na, nb) = (normal(a)?, normal(b)?);
    let (ma, mb) = (na * Tm::num(a.into), nb * Tm::num(b.into));
    let (wa, wb) = (
        na.cross(*dp) * Tm::num(a.cross),
        nb.cross(*dp) * Tm::num(b.cross),
    );
    let gap = ma - mb;
    Some(([gap.x, gap.y, gap.z], [wb.dot(ma), wa.dot(mb)]))
}

/// How far from parallel (as a sine) and from on the axis (relative to the coordinates) two
/// elements may be and still be taken as sharing the symmetry: rounding of exact
/// constructions, far below what moves the faces' angle by the smooth angle.
const SAME: f64 = 1e-9;

/// Whether `surface`'s normal along `curve` is carried with the curve by a motion that maps
/// both onto themselves (module docs): along a line, the normal is constant; about a
/// circle's axis, the surface is one of revolution about it.
fn symmetric(curve: &Curve, surface: &Surface) -> bool {
    let parallel = |a: V3, b: V3| a.cross(b).length() <= SAME;
    // `p` on the line through `o` along the unit `z`
    let on_axis = |p: Point3, o: Point3, z: V3| {
        let d = p - o;
        let scale = 1.0
            + V3::new(p.x, p.y, p.z)
                .length()
                .max(V3::new(o.x, o.y, o.z).length());
        (d - z * d.dot(z)).length() <= SAME * scale
    };
    match curve {
        Curve::Line(l) => {
            let d = l.direction();
            let Some((_, d)) = d.length_and_unit() else {
                return false;
            };
            let d = d.as_vec();
            match surface {
                Surface::Plane(_) => true,
                Surface::Cylinder(c) => parallel(d, c.frame().z().as_vec()),
                Surface::Cone(c) => on_axis(c.pole().point, l.origin(), d),
                _ => false,
            }
        }
        Curve::Circle(k) => {
            let (o, z) = (k.frame().origin(), k.frame().z().as_vec());
            let coaxial = |f: &scx_num::frame::Frame| {
                parallel(z, f.z().as_vec()) && on_axis(f.origin(), o, z)
            };
            match surface {
                Surface::Plane(p) => parallel(z, p.frame().z().as_vec()),
                Surface::Cylinder(c) => coaxial(c.frame()),
                Surface::Cone(c) => coaxial(c.frame()),
                Surface::Torus(t) => coaxial(t.frame()),
                Surface::Sphere(s) => on_axis(s.frame().origin(), o, z),
                _ => false,
            }
        }
        _ => false,
    }
}
