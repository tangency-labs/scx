// Written for solidcorex. Apache-2.0.
//! A chamfer of a distance and an angle whose feet stand past the faces beside its edge (row
//! `PF9530`).
//!
//! **The law.** In the plane square to the edge the chamfer's line leaves the foot that stands
//! the distance from the edge along the face it is asked on, measured on over that face's smooth
//! far edges (rulings D50, D59), at the angle asked to the face that foot is on, there, turned
//! from the way back to the edge towards the other face. It ends where it first meets the other
//! face or the ones that follow it smoothly. The distance and the angle are on the face named
//! (`along`): the same numbers on the edge's other face are another chamfer wherever the two
//! sides or the angles at the two feet differ.
//!
//! Where the section square to the edge is lines and circles, the same all along the edge, the second
//! foot is as far from the edge at every station. It is where one motion, a slide or a turn, takes
//! the edge's faces and every face the feet cross onto themselves ([`SectionMotion`]), the smooth
//! edges crossed run under it as far as the edge does, and no other smooth edge of those faces comes
//! by ([`Sides::steady`]). There the chamfer *is* the one of two distances ([`Chamfer::Distances`]),
//! which is held on the faces beyond by row `PF9405`: [`settled`] finds the second distance in closed
//! form and asks for that. So it does where both feet stand on the edge's own faces and those bend
//! so that no one pair of offsets says where ([`crate::chamfer_section::offsets_hold_angle`]).
//! Elsewhere the second distance varies along the edge and nothing here holds it (row `PF5618`): a
//! side that would roll over is refused ([`SizeError::AngleNotHeld`],
//! [`crate::tangent_roll::decide`]).
//!
//! **solidcore** turns the distance and the angle into two offsets on the edge's own faces, or at
//! their wedge, and rolls the ball of those offsets onto the faces beyond (`prepare_sized_offsets`,
//! `tangent_rollover_supports`), where neither the distance nor the angle is kept. It has no law of
//! its own there to port.
//!
//! [`SectionMotion`]: scx_surface::blend::SectionMotion

mod strip;

pub(crate) use strip::{Own, Passed, one_surface, passed};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::{Curve, Property, PropertyError, Zero};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Section, SectionMotion};

use core::f64::consts::PI;

use crate::chain::curvature_vector;
use crate::chamfer_section::STRAIGHT;
use crate::plan::{BlendAsk, Character};
use crate::size::{Chamfer, Size, SizeError};
use crate::{InsertError, PlanError, TraceError};

/// The most faces a side's section is followed over.
const PIECES: usize = 16;

/// How far off the motion's direction the plane may be square to the edge: the section it reads is
/// stretched by the square of it.
const SQUARE: f64 = 1e-7;

/// A stretch of a side's section on one face, a line or a circle's arc.
#[derive(Clone, Copy, Debug)]
struct Piece {
    /// Its start, and its unit directions there: away from the edge along the face, and square to
    /// that towards the other side.
    q: Vec2,
    t: Vec2,
    m: Vec2,
    /// How far it bends towards `m` (1/length).
    kappa: f64,
    /// How far along the side it starts, and its length.
    from: f64,
    len: f64,
}

impl Piece {
    fn bend(&self) -> f64 {
        if self.kappa.abs() < STRAIGHT {
            0.0
        } else {
            self.kappa
        }
    }

    /// The point `s` along it.
    fn point(&self, s: f64) -> Vec2 {
        let k = self.bend();
        if k == 0.0 {
            return self.q + self.t * s;
        }
        // 1 - cos(ks) as 2 sin^2(ks / 2): no cancellation for a small bend
        let half = fmath::sin(0.5 * k * s);
        self.q + self.t * (fmath::sin(k * s) / k) + self.m * (2.0 * half * half / k)
    }

    /// Its directions `s` along it.
    fn directions(&self, s: f64) -> [Vec2; 2] {
        let (sn, c) = fmath::sin_cos(self.bend() * s);
        [self.t * c + self.m * sn, self.m * c - self.t * sn]
    }

    /// How far along its line or circle, ahead of its start, the point `p` of it is; a point behind
    /// the start by no more than `tol` is at it.
    fn along(&self, p: Vec2, tol: f64) -> f64 {
        let k = self.bend();
        let (x, y) = ((p - self.q).dot(self.t), (p - self.q).dot(self.m));
        if k == 0.0 {
            return x;
        }
        let s = fmath::atan2(k * x, 1.0 - k * y) / k;
        if s < -tol { s + 2.0 * PI / k.abs() } else { s }
    }

    /// Where the ray from `p` along the unit `dir` meets it first, more than `tol` on: how far
    /// along the ray, and along the piece.
    fn meets(&self, p: Vec2, dir: Vec2, tol: f64) -> Option<[f64; 2]> {
        let (k, w) = (self.bend(), p - self.q);
        // the piece's points are `k |P|^2 / 2 - P . m = 0` from its start
        let a = 0.5 * k;
        let b = k * w.dot(dir) - dir.dot(self.m);
        let c = 0.5 * k * w.dot(w) - w.dot(self.m);
        let roots = if a == 0.0 {
            [-c / b, f64::NAN]
        } else {
            let root = (b * b - 4.0 * a * c).sqrt();
            let q = -0.5 * (b + b.signum() * root);
            [q / a, c / q]
        };
        roots
            .into_iter()
            .filter(|l| l.is_finite() && *l > tol)
            .map(|l| [l, self.along(p + dir * l, tol)])
            .filter(|[_, s]| (-tol..=self.len + tol).contains(s))
            .min_by(|x, y| x[0].total_cmp(&y[0]))
    }
}

/// A face a side's section crosses, and the edges it comes in and goes out by.
#[derive(Clone, Copy, Debug)]
struct Crossed {
    face: FaceId,
    from: EdgeId,
    to: EdgeId,
}

/// A side's section, the faces it is on, and whether it is known to its end.
type Walked = (Vec<Piece>, Vec<Crossed>, bool);

/// The section of an edge's faces, the asked face's side first.
struct Sides {
    lines: [Vec<Piece>; 2],
    /// The faces the pieces are on.
    over: [Vec<Crossed>; 2],
    plane: Plane,
    /// Whether both sides are known to their ends.
    whole: bool,
    /// Below this two points of the section are one.
    tol: f64,
    /// The faces' wedge at the edge.
    wedge: f64,
    /// Whether the edge is a line: past its faces a turned section mostly does not build.
    straight: bool,
}

/// Where a chamfer's line ends.
struct Landing {
    /// The second foot's distance from the edge along its side.
    second: f64,
    /// Which stretch of each side the feet stand on.
    on: [usize; 2],
}

/// [`Sides::landing`] on two sides' pieces, points of them told apart by `tol`.
fn landing_on([a, b]: [&[Piece]; 2], d: f64, angle: f64, tol: f64) -> Option<Landing> {
    let i = a.iter().position(|x| d <= x.from + x.len)?;
    let own = a.get(i)?;
    let p = own.point(d - own.from);
    let [t, m] = own.directions(d - own.from);
    let (sn, c) = fmath::sin_cos(angle);
    let dir = m * sn - t * c;
    let (j, [far, s]) = b
        .iter()
        .enumerate()
        .filter_map(|(j, x)| Some((j, x.meets(p, dir, tol)?)))
        .min_by(|x, y| x.1[0].total_cmp(&y.1[0]))?;
    // the side it leaves, up to the foot
    let crossed = a.iter().take(i + 1).any(|x| {
        x.meets(p, dir, 16.0 * tol)
            .is_some_and(|[l, s]| l < far - tol && x.from + s < d - tol)
    });
    (!crossed).then(|| Landing {
        second: b.get(j).map_or(s, |x| x.from + s),
        on: [i, j],
    })
}

impl Sides {
    /// The chamfer of `d` at `angle`; `None` where its foot is past the end of its side, or its line
    /// meets nothing of the other side, or its own side first.
    fn landing(&self, d: f64, angle: f64) -> Option<Landing> {
        let [a, b] = &self.lines;
        landing_on([a, b], d, angle, self.tol)
    }

    /// Whether the section is the same at every station of edge `e` as far as the pieces `upto` of the
    /// two sides: each smooth edge crossed before them runs under the motion as far as `e` does, or as
    /// far as the faces `e` itself ends at ([`ends_at_caps`]), and no other smooth edge of the faces
    /// crossed comes between the edge's ends.
    fn steady(
        &self,
        body: &Brep,
        e: EdgeId,
        upto: [usize; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let plane = &self.plane;
        let near = 16.0 * self.tol;
        let slack = match plane.motion {
            SectionMotion::Along(_) => near,
            SectionMotion::About(o, a) => near / a.cross(plane.p - o).length(),
        };
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape)
        else {
            return Ok(false);
        };
        let Some([lo, hi]) = plane.run(curve, *interval, plane.p) else {
            return Ok(false);
        };
        for ((pieces, over), last) in self.lines.iter().zip(&self.over).zip(upto) {
            for (i, (piece, crossed)) in pieces.iter().zip(over).take(last + 1).enumerate() {
                for x in edges_of(body, crossed.face) {
                    if x == crossed.from {
                        continue;
                    }
                    let Some(EdgeShape::Curve { curve, interval }) =
                        body.edge(x).map(scx_brep::Edge::shape)
                    else {
                        return Ok(false);
                    };
                    if x == crossed.to {
                        let q = piece.point(piece.len);
                        let end = plane.p + plane.x * q.x + plane.y * q.y;
                        let run = plane.run(curve, *interval, end);
                        let whole = run.is_some_and(|[a, b]| {
                            b - a >= 2.0 * PI - slack
                                && matches!(plane.motion, SectionMotion::About(..))
                                || a <= lo + slack && b >= hi - slack
                        });
                        if whole
                            || i == last && run.is_some()
                            || run.is_some() && ends_at_caps(body, e, x, crossed.face)
                        {
                            continue;
                        }
                        if i < last {
                            return Ok(false);
                        }
                    }
                    let between = [lo + 4.0 * slack, hi - 4.0 * slack];
                    if plane.apart(curve, *interval, between, budget, stop)? {
                        continue;
                    }
                    match crate::plan::character(body, x, plane.scale, budget, stop) {
                        Ok(Character::Smooth) => return Ok(false),
                        Ok(_) => {}
                        Err(cause) => {
                            return halted(cause).map_or(Ok(false), Err);
                        }
                    }
                }
            }
        }
        Ok(true)
    }

    /// Whether both feet of the chamfer of `d` at `angle` stand on the edge's own faces and one pair
    /// of offsets holds it there.
    fn own(&self, d: f64, angle: f64) -> bool {
        self.landing(d, angle).is_some_and(|at| at.on == [0, 0]) && self.offsets_hold(d, angle)
    }

    /// Whether one pair of offsets holds that chamfer on the edge's own surfaces.
    fn offsets_hold(&self, d: f64, angle: f64) -> bool {
        crate::chamfer_section::offsets_hold_angle(self.wedge, self.bends(), d, angle)
    }

    /// How far the edge's own surfaces bend towards each other there.
    fn bends(&self) -> [f64; 2] {
        let own = |s: &Vec<Piece>| s.first().map_or(0.0, Piece::bend);
        self.lines.each_ref().map(own)
    }

    /// A distance under `d` to name for the angle, 0 where none down to a millionth is found: the
    /// largest whose line ends on the other side, `past` the edge's own faces, else the largest
    /// they hold; found by halving, less a thousandth, as the largest itself ends on the edge where the
    /// side does. An estimate, built before it is named.
    fn smaller(&self, d: f64, angle: f64, past: bool) -> f64 {
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            let holds = if past {
                self.landing(d * mid, angle).is_some()
            } else {
                self.own(d * mid, angle)
            };
            if holds {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        if lo > 1e-6 { 0.999 * lo * d } else { 0.0 }
    }
}

/// What an edge's distance and angle come to.
enum Found {
    /// Not read here: the section is not known to be exact, or the faces beside the edge hold it or
    /// refuse it by themselves. With the second distance, where there is one.
    Keep(Option<f64>),
    /// The chamfer whose other foot stands this far from the edge, and the refusal that
    /// names the largest distance the edge's own faces hold, where one past them is not to be named.
    Second(f64, Option<InsertError>),
}

fn halted(cause: PlanError) -> Option<InsertError> {
    match cause {
        PlanError::Exhausted(x) => Some(InsertError::Exhausted(x)),
        PlanError::Stopped => Some(InsertError::Stopped),
        _ => None,
    }
}

/// The asks of a blend with each distance and angle past its edge's faces asked as the two
/// distances it is (module docs).
pub(crate) struct Settled {
    pub(crate) asks: Vec<BlendAsk>,
    /// Each ask's index in the asks given.
    pub(crate) given: Vec<usize>,
    /// The work of the reading, for the result's report.
    pub(crate) work: u64,
    /// The distance to name at an edge where it is not read from the refusal ([`Found::Second`]).
    named: Vec<(EdgeId, InsertError)>,
}

impl Settled {
    /// The refusal at `edge` of the two distances asked, the larger too large where `fits` fits, as
    /// one of the distance and the angle asked: `fits` as the same share of the distance. The caller
    /// builds it before it is named.
    pub(crate) fn too_large(
        &self,
        edge: EdgeId,
        fits: f64,
        site: Option<crate::insert::FitSite>,
    ) -> InsertError {
        if let Some((_, named)) = self.named.iter().find(|(e, _)| *e == edge) {
            return named.clone();
        }
        let ask = self.asks.iter().find(|a| a.edges.contains(&edge));
        let fits = match ask.map(|a| (&a.size, a.size.scale().mm())) {
            Some((Size::Chamfer(Chamfer::Distances { first, .. }), largest)) if largest > 0.0 => {
                fits * first.mm() / largest
            }
            _ => fits,
        };
        // no smaller size was found: the angle itself is what fails
        if fits <= 0.0 {
            return not_held(edge);
        }
        InsertError::too_large_at(edge, fits, site)
    }
}

/// The refusal of an angle at `edge` that nothing holds.
fn not_held(edge: EdgeId) -> InsertError {
    of_size(edge, SizeError::AngleNotHeld { edge })
}

/// The refusal of the size asked at `edge`.
fn of_size(edge: EdgeId, cause: SizeError) -> InsertError {
    InsertError::Plan(PlanError::Read {
        edge,
        cause: TraceError::Size { edge, cause },
    })
}

/// The refusal of a chamfer at `angle` too large at `edge` where one of `fits` fits: by the angle
/// where none smaller fits because the line runs clear of the other face at the edge, and without a size
/// where none is found for another reason.
fn refusal(edge: EdgeId, angle: f64, fits: f64, wedge: f64) -> InsertError {
    let room = PI - wedge;
    if fits > 0.0 {
        return InsertError::too_large(edge, fits);
    }
    if angle < room {
        return not_held(edge);
    }
    of_size(edge, SizeError::AngleTooLarge { edge, angle, room })
}

/// `asks` with each chamfer of a distance and an angle whose feet stand past the faces beside its
/// edge asked by its two distances (module docs); `None` where there is none.
///
/// # Errors
///
/// [`InsertError::TooLarge`] where the line ends on no face of the other side, or the distance runs
/// past the end of its own, with an estimate of a distance that does not;
/// [`SizeError::AngleTooLarge`] where no smaller distance has a chamfer at the angle either;
/// [`SizeError::AngleOutOfRange`] for an angle not inside `(0, π)`; the budget's and the stop's.
// perf: for a chamfer of a distance and an angle only: the edge read once at its middle, and each
// edge of the faces its section crosses met with the plane there
pub(crate) fn settled(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Settled>, InsertError> {
    let angled = |a: &BlendAsk| match a.size {
        Size::Chamfer(Chamfer::DistanceAngle {
            distance,
            angle,
            along,
        }) if a.section == Section::Chord
            && distance.mm().is_finite()
            && distance.mm() > 0.0
            && crate::size::angle_in_range(angle).is_ok() =>
        {
            Some((distance, angle, along))
        }
        _ => None,
    };
    // every route reads the angle's sine or cosine, so one out of range is refused before them
    for a in asks {
        if let (Size::Chamfer(Chamfer::DistanceAngle { angle, .. }), Some(&edge)) =
            (&a.size, a.edges.first())
        {
            crate::size::angle_in_range(*angle).map_err(|cause| of_size(edge, cause))?;
        }
    }
    if !asks.iter().any(|a| angled(a).is_some()) {
        return Ok(None);
    }
    let promotes = cx.promotes();
    let stop = cx.stop;
    let mut budget = cx.budget();
    let same = body.resolution().zone().mm();
    let mut out = Settled {
        asks: Vec::with_capacity(asks.len()),
        given: Vec::with_capacity(asks.len()),
        work: 0,
        named: Vec::new(),
    };
    let mut any = false;
    for (i, ask) in asks.iter().enumerate() {
        // the edges left as asked, and those of each second distance
        let mut kept: Vec<(EdgeId, Option<f64>)> = Vec::new();
        let mut held: Vec<(f64, Vec<EdgeId>)> = Vec::new();
        if let Some((distance, angle, along)) = angled(ask) {
            for &e in &ask.edges {
                let of = (distance.mm(), angle, along);
                match read(body, e, of, promotes, &mut budget, stop)? {
                    Found::Keep(second) => kept.push((e, second)),
                    Found::Second(s, own) => {
                        out.named.extend(own.map(|own| (e, own)));
                        match held.iter_mut().find(|(x, _)| (*x - s).abs() <= same) {
                            Some((_, edges)) => edges.push(e),
                            None => held.push((s, vec![e])),
                        }
                    }
                }
            }
            if !held.is_empty() {
                any = true;
                // an edge its own faces hold goes with the others of its size: a chain is one ask
                kept.retain(|&(e, second)| {
                    let with = held
                        .iter_mut()
                        .find(|(x, _)| second.is_some_and(|s| (*x - s).abs() <= same));
                    with.map(|(_, edges)| edges.push(e)).is_none()
                });
                for (second, edges) in held {
                    out.given.push(i);
                    out.asks.push(BlendAsk {
                        edges,
                        size: Size::Chamfer(Chamfer::Distances {
                            first: distance,
                            second: Length::from_mm(second),
                            along,
                        }),
                        section: ask.section,
                    });
                }
                if !kept.is_empty() {
                    out.given.push(i);
                    out.asks.push(BlendAsk {
                        edges: kept.into_iter().map(|(e, _)| e).collect(),
                        ..ask.clone()
                    });
                }
                continue;
            }
        }
        out.given.push(i);
        out.asks.push(ask.clone());
    }
    out.work = budget.used();
    if any {
        cx.scratch.note_charged(out.work);
    } else {
        cx.scratch.note_unreported(out.work);
    }
    Ok(any.then_some(out))
}

/// The exact section of edge `e`'s faces at its middle; `None` where it is not known to be exact, or
/// does not read. `along` is the first face, or either where `None`; `scale` the size asked.
fn section(
    body: &Brep,
    e: EdgeId,
    along: Option<FaceId>,
    scale: f64,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Sides>, InsertError> {
    let Some((_, m)) = crate::insert::edge_ball(body, e, scale, budget, stop)? else {
        return Ok(None);
    };
    let Ok(r) = &m.reading else {
        return Ok(None);
    };
    let ([f0, f1], [i0, i1]) = (r.faces, r.into);
    let (faces, [x, z]) = match along {
        Some(f) if f == f1 => ([f1, f0], [i1, i0]),
        Some(f) if f != f0 => return Ok(None),
        _ => ([f0, f1], [i0, i1]),
    };
    let Some(y) = (z - x * x.dot(z))
        .normalized()
        .map(scx_num::math::UnitVec3::as_vec)
    else {
        return Ok(None);
    };
    let square = x.cross(y);
    let tol = body.resolution().zone().mm();
    let [a, b] = faces;
    let (Some(s0), Some(s1)) = (
        surface(body, a, promotes, budget, stop)?,
        surface(body, b, promotes, budget, stop)?,
    ) else {
        return Ok(None);
    };
    let Some(motion) = SectionMotion::of([&s0, &s1], [r.p, r.p]) else {
        return Ok(None);
    };
    // the plane is the motion's own there
    if motion
        .direction(r.p)
        .is_none_or(|d| d.cross(square).length() > SQUARE)
    {
        return Ok(None);
    }
    let plane = Plane {
        p: r.p,
        x,
        y,
        square,
        motion,
        tol,
        scale,
        promotes,
    };
    let t = Vec2::new(z.dot(x), z.dot(y));
    let starts = [
        Start {
            face: a,
            edge: e,
            t: Vec2::new(1.0, 0.0),
            m: Vec2::new(0.0, 1.0),
        },
        Start {
            face: b,
            edge: e,
            t,
            m: Vec2::new(t.y, -t.x),
        },
    ];
    let [first, second] = starts;
    let (Some((first, first_over, a_whole)), Some((second, second_over, b_whole))) = (
        plane.walk(body, &first, budget, stop)?,
        plane.walk(body, &second, budget, stop)?,
    ) else {
        return Ok(None);
    };
    Ok(Some(Sides {
        lines: [first, second],
        over: [first_over, second_over],
        whole: a_whole && b_whole,
        tol,
        wedge: fmath::acos(x.dot(z).clamp(-1.0, 1.0)),
        straight: crate::chain::curve_of(body, e).is_ok_and(|(c, _)| matches!(c, Curve::Line(_))),
        plane,
    }))
}

/// Whether a chamfer of distances at edge `e` has a foot past the face beside the edge, on a
/// smooth one beyond it, by the exact section of the faces (row `PF9531`): it is held there, and
/// tried there, by its distances. `false` where the section is not known to be exact.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn past_faces(
    body: &Brep,
    e: EdgeId,
    size: &Size,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let (distances, along) = match *size {
        Size::Chamfer(Chamfer::Equal(d)) => ([d.mm(), d.mm()], None),
        Size::Chamfer(Chamfer::Distances {
            first,
            second,
            along,
        }) => ([first.mm(), second.mm()], Some(along)),
        _ => return Ok(false),
    };
    let scale = size.scale().mm();
    let halt = |cause| match cause {
        InsertError::Exhausted(x) => PlanError::Exhausted(x),
        _ => PlanError::Stopped,
    };
    let Some(sides) = section(body, e, along, scale, false, budget, stop).map_err(halt)? else {
        return Ok(false);
    };
    let [a, b] = &sides.lines;
    let on = |side: &[Piece], d: f64| {
        let foot = side.iter().position(|x| d <= x.from + x.len + sides.tol);
        foot.unwrap_or_else(|| side.len().saturating_sub(1))
    };
    let [d0, d1] = distances;
    let upto = [on(a, d0), on(b, d1)];
    Ok(upto != [0, 0] && sides.steady(body, e, upto, budget, stop).map_err(halt)?)
}

/// The refusal that names the largest distance the own faces of an edge that is no line hold
/// ([`Found::Second`]).
fn named_of(e: EdgeId, angle: f64, d: f64, sides: &Sides) -> Option<InsertError> {
    (!sides.straight).then(|| refusal(e, angle, sides.smaller(d, angle, false), sides.wedge))
}

/// What the chamfer of `(distance, angle)` on `along` at edge `e` comes to.
fn read(
    body: &Brep,
    e: EdgeId,
    (d, angle, along): (f64, f64, FaceId),
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, InsertError> {
    // the feet on the edge's own surfaces, run on: right all along a line or an arc where no smooth edge
    // onto another comes between it and them, whatever is known of the section past them; any other edge
    // is asked at its middle alone
    let own = Own::read(body, e, Some(along), d, budget, stop)?;
    let mut past = false;
    let mut second = None;
    if let Some(own) = &own
        && let Some(feet) = own.feet(d, angle)
    {
        past = own.crossed(body, feet, budget, stop)?;
        second = Some(feet[1]);
    }
    // a net has no section to hold it by past a smooth edge: the trace holds the distance and the angle
    // at every station of what it rolls on (row PF9077), and feet it puts past such an edge are refused
    // where they are read (`crate::cone_wall`, row PF10343)
    if past && on_a_net(body, e) {
        return Ok(Found::Keep(None));
    }
    let Some(sides) = section(body, e, Some(along), d, promotes, budget, stop)? else {
        // offsets that fold there are no matter: the trace holds the angle at every station
        return if past {
            Err(not_held(e))
        } else {
            Ok(Found::Keep(None))
        };
    };
    let own_holds = second.is_some() && sides.offsets_hold(d, angle);
    if !past && own_holds {
        // on planes the offsets are the feet themselves, split or not; on a round split in two whose
        // split runs as far as the edge does the foot is held by its two distances
        let bent = sides.bends().iter().any(|k| *k != 0.0);
        let beyond = sides.landing(d, angle).filter(|at| bent && at.on != [0, 0]);
        return Ok(match beyond {
            Some(at) if sides.whole && sides.steady(body, e, at.on, budget, stop)? => {
                Found::Second(at.second, named_of(e, angle, d, &sides))
            }
            _ => Found::Keep(second),
        });
    }
    match sides.landing(d, angle) {
        // on the edge's own surfaces all along it, whose offsets do not say where
        Some(at) if at.on == [0, 0] && second.is_some() && !past => {
            Ok(Found::Second(at.second, named_of(e, angle, d, &sides)))
        }
        Some(at) if sides.whole && sides.steady(body, e, at.on, budget, stop)? => {
            Ok(Found::Second(at.second, named_of(e, angle, d, &sides)))
        }
        None if sides.whole && sides.lines.iter().all(|s| s.len() == 1) => Ok(Found::Keep(None)),
        None if sides.whole => {
            let fits = sides.smaller(d, angle, sides.straight);
            Err(refusal(e, angle, fits, sides.wedge))
        }
        // a foot past the edge's own surfaces, or none on them, and what holds it there is not known
        _ => Err(not_held(e)),
    }
}

/// Whether smooth edge `x` of `face` runs from one face edge `e` ends at to one at its other end: a cap
/// that leans cuts it shorter or longer than `e`, and past its end the part ends at the cap, not at a
/// wall that goes on.
fn ends_at_caps(body: &Brep, e: EdgeId, x: EdgeId, face: FaceId) -> bool {
    let (Some(e), Some(x)) = (body.edge(e), body.edge(x)) else {
        return false;
    };
    // main's trace builds nets there that the two distances do not
    if on_a_net(body, e.id()) {
        return false;
    }
    let beside: Vec<FaceId> = (e.fins().chain(x.fins()))
        .map(|fin| fin.face)
        .chain([face])
        .collect();
    let caps = |v: scx_brep::VertexId| -> Vec<FaceId> {
        body.vertex(v).map_or_else(Vec::new, |v| {
            v.edges()
                .flat_map(scx_brep::Edge::fins)
                .map(|fin| fin.face)
                .filter(|f| !beside.contains(f))
                .collect()
        })
    };
    let [a, b] = [e.start().id(), e.end().id()].map(caps);
    let [p, q] = [x.start().id(), x.end().id()].map(caps);
    let meet = |s: &[FaceId], t: &[FaceId]| s.iter().any(|f| t.contains(f));
    meet(&a, &p) && meet(&b, &q) || meet(&a, &q) && meet(&b, &p)
}

/// Whether a face of edge `e` is a net.
fn on_a_net(body: &Brep, e: EdgeId) -> bool {
    body.edge(e).is_some_and(|x| {
        x.fins()
            .filter_map(|fin| body.face(fin.face))
            .any(|f| matches!(f.surface(), Surface::Nurbs(_)))
    })
}

/// The surface of face `f`, or the analytic one the whole face stands for where it `promotes`.
pub(crate) fn surface(
    body: &Brep,
    f: FaceId,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Surface>, InsertError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    if promotes && let Some(acc) = scx_num::units::Accuracy::new(body.resolution().approx()) {
        // a reading refused is no analytic surface: the net itself is not exact, and the edge
        // is left as asked
        match crate::stand_in::stands_for_whole(&face, acc, budget, stop) {
            Ok(found) => {
                if let Some(s) = found.value {
                    return Ok(Some(s.surface().clone()));
                }
            }
            Err(cause) => match halted(cause) {
                Some(x) => return Err(x),
                None => return Ok(None),
            },
        }
    }
    Ok(Some(face.surface().clone()))
}

/// The plane square to the edge at its middle, in the asked face's frame.
struct Plane {
    p: Point3,
    /// Into the asked face, towards the other one, and along the edge.
    x: Vec3,
    y: Vec3,
    square: Vec3,
    /// What the edge's faces are taken onto themselves by.
    motion: SectionMotion,
    tol: f64,
    /// The distance asked: the scale an edge is read smooth at.
    scale: f64,
    promotes: bool,
}

/// Where a side's section starts.
struct Start {
    face: FaceId,
    edge: EdgeId,
    t: Vec2,
    m: Vec2,
}

impl Plane {
    fn flat(&self, p: Point3) -> Vec2 {
        let v = p - self.p;
        Vec2::new(v.dot(self.x), v.dot(self.y))
    }

    /// The side's section from `start` on over smooth far edges, to its end, or as far as it is
    /// known: `false` where the motion of the edge's own faces does not take the next face onto itself,
    /// or that face or an edge of it does not read; `None` where that is the edge's own face.
    fn walk(
        &self,
        body: &Brep,
        start: &Start,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Walked>, InsertError> {
        let Start {
            mut face,
            mut edge,
            mut t,
            mut m,
        } = *start;
        let mut q = Vec2::new(0.0, 0.0);
        let mut from = 0.0;
        let mut pieces: Vec<Piece> = Vec::new();
        let mut over: Vec<Crossed> = Vec::new();
        // the section as far as it was read, past the edge's own face
        let known = |pieces: Vec<Piece>, over: Vec<Crossed>| {
            Ok((!pieces.is_empty()).then_some((pieces, over, false)))
        };
        loop {
            let Some(surface) = surface(body, face, self.promotes, budget, stop)? else {
                return known(pieces, over);
            };
            let at = self.p + self.x * q.x + self.y * q.y;
            if !self.motion.holds(&surface, at) {
                return known(pieces, over);
            }
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let uv = match surface.invert(at, None, None, budget, stop) {
                Ok(i) => i.foot().at,
                Err(scx_surface::SurfaceError::Exhausted(x)) => {
                    return Err(InsertError::Exhausted(x));
                }
                Err(scx_surface::SurfaceError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => return known(pieces, over),
            };
            let Some(bend) = curvature_vector(&surface, uv, self.x * t.x + self.y * t.y) else {
                return known(pieces, over);
            };
            let mut piece = Piece {
                q,
                t,
                m,
                kappa: Vec2::new(bend.dot(self.x), bend.dot(self.y)).dot(m),
                from,
                len: f64::INFINITY,
            };
            let Some((len, far)) = self.leaves(body, face, edge, &piece, budget, stop)? else {
                return known(pieces, over);
            };
            piece.len = len;
            pieces.push(piece);
            over.push(Crossed {
                face,
                from: edge,
                to: far,
            });
            let beyond: Vec<FaceId> = body
                .edge(far)
                .into_iter()
                .flat_map(|x| x.fins().map(|f| f.face).collect::<Vec<_>>())
                .filter(|f| *f != face)
                .collect();
            let &[next] = beyond.as_slice() else {
                return Ok(Some((pieces, over, true)));
            };
            let smooth = match crate::plan::character(body, far, self.scale, budget, stop) {
                Ok(c) => c == Character::Smooth,
                Err(cause) => match halted(cause) {
                    Some(x) => return Err(x),
                    None => return known(pieces, over),
                },
            };
            if smooth && pieces.len() == PIECES {
                return known(pieces, over);
            }
            if !smooth || over.iter().any(|o| o.face == next) {
                return Ok(Some((pieces, over, true)));
            }
            q = piece.point(len);
            [t, m] = piece.directions(len);
            from += len;
            (face, edge) = (next, far);
        }
    }

    /// Where `piece`, entered over `edge`, leaves `face`: how far along, and the edge; `None` where it
    /// does not, or where whether an edge crosses the plane before that is not told: a touch, or an
    /// end on the plane.
    fn leaves(
        &self,
        body: &Brep,
        face: FaceId,
        edge: EdgeId,
        piece: &Piece,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, EdgeId)>, InsertError> {
        let near = 16.0 * self.tol;
        let mut first: Option<(f64, EdgeId)> = None;
        // how far along the nearest touch may be
        let mut touched = f64::INFINITY;
        for x in edges_of(body, face).into_iter().filter(|x| *x != edge) {
            let Some(EdgeShape::Curve { curve, interval }) =
                body.edge(x).map(scx_brep::Edge::shape)
            else {
                return Ok(None);
            };
            let Some(zeros) =
                self.crossings(curve, *interval, self.p, self.square, budget, stop)?
            else {
                return Ok(None);
            };
            for zero in zeros {
                let on = |u: f64| self.flat(curve.point(u));
                let p = on(0.5 * (zero.start() + zero.end()));
                let spread = (on(zero.start()) - p).length() + (on(zero.end()) - p).length();
                let s = piece.along(p, near);
                // a crossing of another branch of the face's section is not on this one
                if (piece.point(s) - p).length() > near + spread {
                    continue;
                }
                let end = [interval.min(), interval.max()]
                    .map(|u| curve.point(u))
                    .iter()
                    .any(|q| (*q - curve.point(zero.start())).length() <= near);
                if end || !matches!(zero, Zero::At(_)) {
                    touched = touched.min(s - spread);
                } else if s > self.tol + spread {
                    if first.is_none_or(|(l, _)| s < l) {
                        first = Some((s, x));
                    }
                } else if s >= -self.tol - spread {
                    // at the start: whether the section leaves there is not told
                    touched = touched.min(s - spread);
                }
            }
        }
        Ok(first.filter(|(s, _)| touched > s + near))
    }

    /// Every place `curve` over `over` meets the plane through `at` square to `n`; `None` where the
    /// search does not read it.
    fn crossings(
        &self,
        curve: &Curve,
        over: Extent1d,
        at: Point3,
        n: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Zero>>, InsertError> {
        let Some(normal) = n.normalized() else {
            return Ok(None);
        };
        let plane = Property::Plane { origin: at, normal };
        read_off(curve.property_zeros(over, plane, self.tol, budget, stop))
    }

    /// How far `curve` over `over` runs under the motion each way from its point nearest `p`, a length
    /// or an angle; `None` where it leaves the path of `p` by more than sixteen zones.
    fn run(&self, curve: &Curve, over: Extent1d, p: Point3) -> Option<[f64; 2]> {
        let near = 16.0 * self.tol;
        match self.motion {
            SectionMotion::Along(e) => {
                let ends = [over.min(), over.max()].map(|u| curve.point(u));
                let [a, b] = ends.map(|q| (q - p).dot(e));
                let off = |q: Point3| (q - p).cross(e).length() <= near;
                // the hull of its control points holds a NURBS curve
                let on = match curve {
                    Curve::Line(_) => ends.into_iter().all(off),
                    Curve::Nurbs(c) => c.points().iter().all(|q| off(Point3::from(*q))),
                    _ => false,
                };
                on.then(|| [a.min(b), a.max(b)])
            }
            SectionMotion::About(o, a) => {
                let Curve::Circle(c) = curve else {
                    return None;
                };
                let mid = c.frame().origin();
                let (w, q, r) = (mid - o, p - mid, c.radius().mm());
                let up = q.dot(a);
                let on = c.frame().z().cross(a).length() * r <= self.tol
                    && (w - a * w.dot(a)).length() <= near
                    && up.abs() <= near
                    && ((q - a * up).length() - r).abs() <= near;
                // its parameter is the angle, one way or the other
                let [x, y] = [0.0, 0.5 * PI].map(|t| c.point(t) - mid);
                let u = fmath::atan2(q.dot(y), q.dot(x));
                let slack = near / r;
                let least = over.min() - slack;
                let u = u + 2.0 * PI * ((least - u) / (2.0 * PI)).ceil();
                let way = x.cross(y).dot(a).signum();
                let [l, h] = [over.min(), over.max()].map(|t| way * (t - u));
                (on && u <= over.max() + slack).then(|| [l.min(h), l.max(h)])
            }
        }
    }

    /// Whether `curve` over `over` stays off the stations between those `at`, lengths or angles under
    /// the motion from the plane.
    fn apart(
        &self,
        curve: &Curve,
        over: Extent1d,
        at: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let [lo, hi] = at;
        let start = curve.point(over.min());
        let outside = match self.motion {
            SectionMotion::Along(e) => {
                let s = (start - self.p).dot(e);
                s <= lo || s >= hi
            }
            SectionMotion::About(o, a) => {
                let ([u, v], w) = (self.turned(o, a, 0.0), start - o);
                let s = fmath::atan2(w.dot(v), w.dot(u));
                hi - lo < 2.0 * PI
                    && [s - 2.0 * PI, s, s + 2.0 * PI]
                        .iter()
                        .all(|s| *s <= lo || *s >= hi)
            }
        };
        if !outside {
            return Ok(false);
        }
        for s in at {
            let (p, n, half) = match self.motion {
                SectionMotion::Along(e) => (self.p + e * s, e, None),
                SectionMotion::About(o, a) => {
                    let [u, v] = self.turned(o, a, s);
                    (o, v, Some(u))
                }
            };
            let Some(zeros) = self.crossings(curve, over, p, n, budget, stop)? else {
                return Ok(false);
            };
            // a turn's station is half of its plane
            let there =
                |t: f64| half.is_none_or(|u| (curve.point(t) - p).dot(u) > -16.0 * self.tol);
            if zeros.iter().any(|z| there(z.start()) || there(z.end())) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Away from the axis through `o` along `a`, and the way of the turn, `s` round from the plane.
    fn turned(&self, o: Point3, a: Vec3, s: f64) -> [Vec3; 2] {
        let w = self.p - o;
        let out = w - a * w.dot(a);
        let u = out.normalized().map_or(self.x, |u| *u);
        let v = a.cross(u);
        let (sn, c) = fmath::sin_cos(s);
        [u * c + v * sn, v * c - u * sn]
    }
}

/// The edges of `face`, each once.
fn edges_of(body: &Brep, face: FaceId) -> Vec<EdgeId> {
    let mut edges: Vec<EdgeId> = body
        .face(face)
        .into_iter()
        .flat_map(|f| f.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .collect();
    edges.sort_unstable();
    edges.dedup();
    edges
}

/// What a search of a curve found; `None` where it gave no answer.
fn read_off<T>(found: Result<T, PropertyError>) -> Result<Option<T>, InsertError> {
    match found {
        Ok(x) => Ok(Some(x)),
        Err(PropertyError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(PropertyError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::{Span, extrude};
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    use super::*;

    /// The section read at the middle of the edge `x` from -10 to 10 at `y = z = 0`, of the plate 10
    /// deep on `outline`, `x` across and `z` up, less `holes`.
    fn read_at_middle(outline: &[[f64; 2]], holes: Vec<Vec<Segment>>) -> Option<Sides> {
        let doc = Document::default();
        let corners: Vec<Point2> = outline.iter().map(|p| Point2::new(p[0], p[1])).collect();
        let next = corners.iter().cycle().skip(1);
        let outer = corners.iter().zip(next).map(|(p, q)| Segment::line(*p, *q));
        let region = Region::new(outer.collect(), holes, doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        let span = Span::new(Length::from_mm(-10.0), Length::from_mm(0.0));
        let body = extrude(&region, &frame, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let edge = body
            .edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => [interval.min(), interval.max()]
                    .iter()
                    .all(|u| curve.point(*u).y.abs() + curve.point(*u).z.abs() < 1e-9),
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        section(&body, edge, None, 1.0, false, &mut budget, &stop).unwrap()
    }

    /// A hole of 1 in the wall reaches 0.001 past the plane of the section, between two of the 33
    /// places a scan of its rim in equal steps would read: the wall's section ends at it, where the
    /// rim crosses the plane, `4 - sqrt(1 - 0.999^2)` up, and not at the wall's top.
    #[test]
    fn a_rim_that_barely_crosses_the_section_ends_it() {
        let centre = Point2::new(-0.999, 4.0);
        let (sn, c) = fmath::sin_cos(-PI / 32.0);
        let seam = Point2::new(centre.x + c, centre.y + sn);
        let rim = Segment::circle_seamed_at(centre, 1.0, seam, Sense::Reversed).unwrap();
        let sides = read_at_middle(
            &[[-10.0, 0.0], [10.0, 0.0], [10.0, 8.0], [-10.0, 8.0]],
            vec![vec![rim]],
        )
        .unwrap();
        let ends = sides.lines.each_ref().map(|l| l[0].len);
        let wall = 4.0 - (1.0 - 0.999_f64 * 0.999).sqrt();
        assert!(ends.iter().any(|x| (x - wall).abs() < 1e-7), "{ends:?}");
    }

    /// The wall's top comes to a corner on the plane of the section: two edges end there and neither
    /// is told to cross it, so the section is not known.
    #[test]
    fn a_section_through_a_corner_of_the_wall_is_not_read() {
        let peaked = [
            [-10.0, 0.0],
            [10.0, 0.0],
            [10.0, 5.0],
            [0.0, 6.0],
            [-10.0, 5.0],
        ];
        assert!(read_at_middle(&peaked, vec![]).is_none());
    }

    /// A hole in the wall starts a few zones above the edge and ends 80 above it: its near side is
    /// where the section leaves the wall, however near, or the section is not read; never its far one.
    #[test]
    fn a_hole_a_few_zones_from_the_edge_ends_the_section_at_its_near_side() {
        let zone = Document::default().resolution().zone().mm();
        for at in [8.0, 15.0, 17.0] {
            let [lo, hi] = [at * zone, 80.0 * zone];
            let corners =
                [[-1.0, lo], [-1.0, hi], [1.0, hi], [1.0, lo]].map(|p| Point2::new(p[0], p[1]));
            let next = corners.iter().cycle().skip(1);
            let hole = corners.iter().zip(next).map(|(p, q)| Segment::line(*p, *q));
            let plate = [[-10.0, 0.0], [10.0, 0.0], [10.0, 8.0], [-10.0, 8.0]];
            let Some(sides) = read_at_middle(&plate, vec![hole.collect()]) else {
                continue;
            };
            let ends = sides.lines.each_ref().map(|l| l[0].len);
            assert!(ends.iter().any(|x| (x - lo).abs() < zone), "{at}: {ends:?}");
        }
    }
}
