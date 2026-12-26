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
//! Where the section square to the edge is lines and circles, the same all along the edge
//! ([`sections_exact`], for every face the feet cross), the second foot is as far from the edge at
//! every station, so the chamfer *is* the one of two distances ([`Chamfer::Distances`]), which is
//! held on the faces beyond by row `PF9405`: [`settled`] finds the second distance in closed form
//! and asks for that. So it does where both feet stand on the edge's own faces and those bend so
//! that no one pair of offsets says where ([`crate::chamfer_section::offsets_hold_angle`]). Elsewhere the second distance varies along the edge and nothing here holds
//! it (row `PF5618`): a side that would roll over is refused ([`SizeError::AngleNotHeld`],
//! [`crate::tangent_roll::decide`]).
//!
//! **solidcore** turns the distance and the angle into two offsets on the edge's own faces, or at
//! their wedge, and rolls the ball of those offsets onto the faces beyond (`prepare_sized_offsets`,
//! `tangent_rollover_supports`), where neither the distance nor the angle is kept. It has no law of
//! its own there to port.
//!
//! [`sections_exact`]: scx_surface::blend::sections_exact

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::chain::curvature_vector;
use crate::chamfer_section::STRAIGHT;
use crate::plan::{BlendAsk, Character};
use crate::size::{Chamfer, Size, SizeError};
use crate::{InsertError, PlanError, TraceError};

/// The most faces a side's section is followed over.
const PIECES: usize = 16;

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
        if s < -tol {
            s + 2.0 * core::f64::consts::PI / k.abs()
        } else {
            s
        }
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

/// The section of an edge's faces, the asked face's side first.
struct Sides {
    lines: [Vec<Piece>; 2],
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

impl Sides {
    /// The chamfer of `d` at `angle`; `None` where its foot is past the end of its side, or its line
    /// meets nothing of the other side, or its own side first.
    fn landing(&self, d: f64, angle: f64) -> Option<Landing> {
        let [a, b] = &self.lines;
        let i = a.iter().position(|x| d <= x.from + x.len)?;
        let own = a.get(i)?;
        let p = own.point(d - own.from);
        let [t, m] = own.directions(d - own.from);
        let (sn, c) = fmath::sin_cos(angle);
        let dir = m * sn - t * c;
        let (j, [far, s]) = b
            .iter()
            .enumerate()
            .filter_map(|(j, x)| Some((j, x.meets(p, dir, self.tol)?)))
            .min_by(|x, y| x.1[0].total_cmp(&y.1[0]))?;
        // the side it leaves, up to the foot
        let crossed = a.iter().take(i + 1).any(|x| {
            x.meets(p, dir, 16.0 * self.tol)
                .is_some_and(|[l, s]| l < far - self.tol && x.from + s < d - self.tol)
        });
        (!crossed).then(|| Landing {
            second: b.get(j).map_or(s, |x| x.from + s),
            on: [i, j],
        })
    }

    /// Whether both feet of the chamfer of `d` at `angle` stand on the edge's own faces and one pair
    /// of offsets holds it there.
    fn own(&self, d: f64, angle: f64) -> bool {
        let bends = self
            .lines
            .each_ref()
            .map(|s| s.first().map_or(0.0, Piece::bend));
        self.landing(d, angle).is_some_and(|at| at.on == [0, 0])
            && crate::chamfer_section::offsets_hold_angle(self.wedge, bends, d, angle)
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
        InsertError::too_large_at(edge, fits, site)
    }
}

/// The refusal of a chamfer at `angle` too large at `edge` where one of `fits` fits: by the angle
/// where none smaller fits because the line runs clear of the other face at the edge.
fn refusal(edge: EdgeId, angle: f64, fits: f64, wedge: f64) -> InsertError {
    let room = core::f64::consts::PI - wedge;
    if fits > 0.0 || angle < room {
        return InsertError::too_large(edge, fits);
    }
    let cause = SizeError::AngleTooLarge { edge, angle, room };
    InsertError::Plan(PlanError::Read {
        edge,
        cause: TraceError::Size { edge, cause },
    })
}

/// `asks` with each chamfer of a distance and an angle whose feet stand past the faces beside its
/// edge asked by its two distances (module docs); `None` where there is none.
///
/// # Errors
///
/// [`InsertError::TooLarge`] where the line ends on no face of the other side, or the distance runs
/// past the end of its own, with an estimate of a distance that does not;
/// [`SizeError::AngleTooLarge`] where no smaller distance has a chamfer at the angle either; the
/// budget's and the stop's.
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
            && angle > 0.0
            && angle < core::f64::consts::PI =>
        {
            Some((distance, angle, along))
        }
        _ => None,
    };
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

/// The exact section of edge `e`'s faces at its middle; `None` where it is not known to be exact, or does not read. `along` is the first
/// face, or either where `None`; `scale` the size asked.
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
    let plane = Frame2 {
        p: r.p,
        x,
        y,
        square: x.cross(y),
        tol: body.resolution().zone().mm(),
        scale,
        promotes,
    };
    let [a, b] = faces;
    let (Some(s0), Some(s1)) = (
        plane.surface(body, a, budget, stop)?,
        plane.surface(body, b, budget, stop)?,
    ) else {
        return Ok(None);
    };
    if !scx_surface::blend::sections_exact([&s0, &s1], [r.p, r.p]) {
        return Ok(None);
    }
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
    let (Some((first, a_whole)), Some((second, b_whole))) = (
        plane.walk(body, &first, [&s0, &s1], budget, stop)?,
        plane.walk(body, &second, [&s0, &s1], budget, stop)?,
    ) else {
        return Ok(None);
    };
    Ok(Some(Sides {
        lines: [first, second],
        whole: a_whole && b_whole,
        tol: plane.tol,
        wedge: fmath::acos(x.dot(z).clamp(-1.0, 1.0)),
        straight: crate::chain::curve_of(body, e)
            .is_ok_and(|(c, _)| matches!(c, scx_curve::Curve::Line(_))),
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
    let read =
        section(body, e, along, scale, false, budget, stop).map_err(|cause| match cause {
            InsertError::Exhausted(x) => PlanError::Exhausted(x),
            _ => PlanError::Stopped,
        })?;
    Ok(read.is_some_and(|sides| {
        sides.lines.iter().zip(distances).any(|(side, d)| {
            side.len() > 1 && side.first().is_some_and(|own| d > own.len + sides.tol)
        })
    }))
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
    let Some(sides) = section(body, e, Some(along), d, promotes, budget, stop)? else {
        return Ok(Found::Keep(None));
    };
    let Some(at) = sides.landing(d, angle) else {
        if !sides.whole || sides.lines.iter().all(|s| s.len() == 1) {
            return Ok(Found::Keep(None));
        }
        let fits = sides.smaller(d, angle, sides.straight);
        return Err(refusal(e, angle, fits, sides.wedge));
    };
    Ok(if sides.own(d, angle) {
        Found::Keep(Some(at.second))
    } else {
        let own = (!sides.straight)
            .then(|| refusal(e, angle, sides.smaller(d, angle, false), sides.wedge));
        Found::Second(at.second, own)
    })
}

/// The plane square to the edge at its middle, in the asked face's frame.
struct Frame2 {
    p: Point3,
    /// Into the asked face, towards the other one, and along the edge.
    x: Vec3,
    y: Vec3,
    square: Vec3,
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

impl Frame2 {
    fn flat(&self, p: Point3) -> Vec2 {
        let v = p - self.p;
        Vec2::new(v.dot(self.x), v.dot(self.y))
    }

    /// The surface of face `f`, or the analytic one it stands for where the operation promotes.
    fn surface(
        &self,
        body: &Brep,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Surface>, InsertError> {
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        if self.promotes
            && let Some(acc) = scx_num::units::Accuracy::new(body.resolution().approx())
        {
            // a reading refused is no analytic surface: the net itself is not exact, and the edge
            // is left as asked
            match crate::stand_in::stands_for(&face, acc, budget, stop) {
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

    /// The side's section from `start` on over smooth far edges, to its end, or as far as it is
    /// known: `false` where the next face does not hold an exact section with the edge's own faces
    /// `own`, or does not read; `None` where that is the edge's own face.
    fn walk(
        &self,
        body: &Brep,
        start: &Start,
        own: [&Surface; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Vec<Piece>, bool)>, InsertError> {
        let Start {
            mut face,
            mut edge,
            mut t,
            mut m,
        } = *start;
        let mut q = Vec2::new(0.0, 0.0);
        let mut from = 0.0;
        let mut pieces: Vec<Piece> = Vec::new();
        let mut seen = vec![face];
        // the section as far as it was read, past the edge's own face
        let known = |pieces: Vec<Piece>| Ok((!pieces.is_empty()).then_some((pieces, false)));
        loop {
            let Some(surface) = self.surface(body, face, budget, stop)? else {
                return known(pieces);
            };
            let at = self.p + self.x * q.x + self.y * q.y;
            let exact = own
                .iter()
                .any(|s| scx_surface::blend::sections_exact([&surface, s], [at, self.p]));
            // the edge's own faces were read together
            if !(pieces.is_empty() || exact) {
                return known(pieces);
            }
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let uv = match surface.invert(at, None, None, budget, stop) {
                Ok(i) => i.foot().at,
                Err(scx_surface::SurfaceError::Exhausted(x)) => {
                    return Err(InsertError::Exhausted(x));
                }
                Err(scx_surface::SurfaceError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => return known(pieces),
            };
            let Some(bend) = curvature_vector(&surface, uv, self.x * t.x + self.y * t.y) else {
                return known(pieces);
            };
            let mut piece = Piece {
                q,
                t,
                m,
                kappa: Vec2::new(bend.dot(self.x), bend.dot(self.y)).dot(m),
                from,
                len: f64::INFINITY,
            };
            let Some((len, far)) = self.leaves(body, face, edge, &piece, budget)? else {
                return known(pieces);
            };
            piece.len = len;
            pieces.push(piece);
            let beyond: Vec<FaceId> = body
                .edge(far)
                .into_iter()
                .flat_map(|x| x.fins().map(|f| f.face).collect::<Vec<_>>())
                .filter(|f| *f != face)
                .collect();
            let &[next] = beyond.as_slice() else {
                return Ok(Some((pieces, true)));
            };
            let smooth = match crate::plan::character(body, far, self.scale, budget, stop) {
                Ok(c) => c == Character::Smooth,
                Err(cause) => match halted(cause) {
                    Some(x) => return Err(x),
                    None => return known(pieces),
                },
            };
            if smooth && pieces.len() == PIECES {
                return known(pieces);
            }
            if !smooth || seen.contains(&next) {
                return Ok(Some((pieces, true)));
            }
            q = piece.point(len);
            [t, m] = piece.directions(len);
            from += len;
            (face, edge) = (next, far);
            seen.push(next);
        }
    }

    /// Where `piece`, entered over `edge`, leaves `face`: how far along, and the edge.
    fn leaves(
        &self,
        body: &Brep,
        face: FaceId,
        edge: EdgeId,
        piece: &Piece,
        budget: &mut Budget,
    ) -> Result<Option<(f64, EdgeId)>, InsertError> {
        const STEPS: u32 = 32;
        let mut first: Option<(f64, EdgeId)> = None;
        let Some(f) = body.face(face) else {
            return Ok(None);
        };
        let mut edges: Vec<EdgeId> = f.uses().map(|u| u.edge().id()).collect();
        edges.sort_unstable();
        edges.dedup();
        for x in edges.into_iter().filter(|x| *x != edge) {
            let Some(EdgeShape::Curve { curve, interval }) =
                body.edge(x).map(scx_brep::Edge::shape)
            else {
                continue;
            };
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let (lo, hi) = (interval.min(), interval.max());
            let height = |u: f64| (curve.point(u) - self.p).dot(self.square);
            // a line crosses once
            let steps = if matches!(curve, scx_curve::Curve::Line(_)) {
                1
            } else {
                STEPS
            };
            let at = |i: u32| lo + (hi - lo) * f64::from(i) / f64::from(steps);
            for i in 0..steps {
                let (mut u, mut v) = (at(i), at(i + 1));
                let (hu, hv) = (height(u), height(v));
                if !(hu <= 0.0 && hv > 0.0 || hu >= 0.0 && hv < 0.0) {
                    continue;
                }
                for _ in 0..60 {
                    let mid = 0.5 * (u + v);
                    if (height(mid) > 0.0) == (hv > 0.0) {
                        v = mid;
                    } else {
                        u = mid;
                    }
                }
                let p = self.flat(curve.point(0.5 * (u + v)));
                let s = piece.along(p, 16.0 * self.tol);
                // a crossing of another branch of the face's section is not on this one
                let on = (piece.point(s) - p).length() <= 16.0 * self.tol;
                if on && s > 16.0 * self.tol && first.is_none_or(|(l, _)| s < l) {
                    first = Some((s, x));
                }
            }
        }
        Ok(first)
    }
}
