// Written for solidcorex. Apache-2.0.
//! Both long edges of a step lower than their two rounds (row `PF9073`, the pin's #38561).
//!
//! **The case.** A flat riser between a convex edge, the step's top, and a concave one, its
//! foot, both picked and rounded. While the two rounds' bands fit side by side on the riser
//! each touches it and they are two rounds. On a lower step nothing of the riser is left: the
//! top's ball, in the material, and the foot's, outside it, touch each other, and the two
//! rounds meet in one line, tangent there. The top's ball rolls on the upper face and the foot's
//! on the lower, which leaves one freedom, how far the two stand along the step's width.
//!
//! **The law.** The top's round stays where it is without the foot's, touching the riser's
//! plane, and the foot's rolls on it. In the section, with the step `h` high at `x = 0`, the
//! material on `x > 0`, and radii `t` and `f`, `h < t + f`: the centres are `(t, h - t)` and
//! `(t - w, f)`, `w^2 = (t + f)^2 - (t + f - h)^2`. It is so at every height, unequal radii
//! too, and at `h = t + f` it is the two rounds side by side. The pin places them so where its
//! caller rounds the top first; its `paired_riser`, asked for only where that is refused, keeps
//! the foot's round in place instead and is not ported.
//!
//! **Decided** ([`find`]) from closed forms before anything is built: two picked lines, parallel
//! and beside each other along a length, on one plane face, one convex and one concave, both
//! constant circular rounds, whose bands across that face reach further together than the
//! edges are apart. A band's reach is that of the ball touching the riser and the other face
//! of its edge, a plane or a cylinder along the edge ([`reach`]).
//!
//! **A lower flat too narrow** for the foot's ball to touch it there ([`Place`]) keeps the shape
//! built without the law, the foot's ball resting on the flat's far edge and the top's round on
//! it, and says so ([`WarningKind::StepFootKeptItsPlace`]; the owner's D165).
//!
//! **A foot on a narrow ledge** (row `PF10632`): a concave pick on planes wider than the flat before it, whose
//! far edge is sharp and convex, rests on that edge ([`crate::on_edge`]), alone. Asked together with
//! other picks it was cut flat at the ledge's edge, or refused, as that roll takes a blend of such feet only. Such feet are built
//! first and the other picks after them ([`Steps::ledges`]), so that together is as one after the other. That is the shape a foot
//! that keeps its place has too, and the notice stays. Not where another pick meets the foot, or is the ledge's
//! edge itself, nor beside a step the law builds: those are answered as before.
//!
//! **Not at a corner.** A step whose picks, or what runs on smoothly from them, end where another
//! pick meets them at an angle (a boss's loops with its uprights) is answered as without the law
//! ([`cornered`]): the corner is made of all its rounds at once, and a turn holds only some.
//!
//! **With geometry promotion off** no step is found from a net that is a plane, nor from a net's
//! edge that is a line: such a step is answered as without the law ([`read_as_other`]).
//!
//! **Built** in two turns ([`Steps::turns`]): every other pick, then the feet with the concave
//! picks that run on from them, each turn with the turn rules of its own picks ([`rules_on`]).
//! Nothing is tried a second way: a turn's refusal is the answer.

use core::f64::consts::TAU;
use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done, Mm, Warning, WarningKind, marked};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Entity, FaceId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::carry_on::concave_edge;
use crate::flat::{Halt, trims_paid};
use crate::flat_corner::two_faces;
use crate::insert::{pieces_of, reported};
use crate::keep_features::carry_made;
use crate::on_edge::walk;
use crate::{BlendAsk, BlendOptions, Blended, EdgeTurn, InsertError, MadeFace, Size};

/// A picked straight edge asked as a constant circular round.
#[derive(Debug, Clone, Copy)]
struct Pick {
    edge: EdgeId,
    faces: [FaceId; 2],
    r: f64,
    /// A point of the edge, its unit direction and the stretch along it.
    at: Point3,
    along: Vec3,
    span: [f64; 2],
}

/// Edge `e` as a line, a point of it and its unit direction, within `tol`; `pay` is asked before each pole of
/// a spline is read, so one that leaves its line at its last pole is paid for to there.
fn line<E>(
    body: &Brep,
    e: EdgeId,
    tol: f64,
    pay: &mut impl FnMut() -> Result<(), E>,
) -> Result<Option<(Point3, Vec3)>, E> {
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape) else {
        return Ok(None);
    };
    curve.line_within_paid(*interval, tol, pay)
}

impl Pick {
    fn read<E>(
        body: &Brep,
        ask: &BlendAsk,
        edge: EdgeId,
        tol: f64,
        pay: &mut impl FnMut() -> Result<(), E>,
    ) -> Result<Option<Self>, E> {
        let (Size::Radius(r), Section::Circle) = (&ask.size, ask.section) else {
            return Ok(None);
        };
        let (Some(faces), Some(e)) = (two_faces(body, edge), body.edge(edge)) else {
            return Ok(None);
        };
        let Some((at, along)) = line(body, edge, tol, pay)? else {
            return Ok(None);
        };
        let s = [e.start(), e.end()].map(|v| (v.point() - at).dot(along));
        Ok(Some(Self {
            edge,
            faces,
            r: r.mm(),
            at,
            along,
            span: [s[0].min(s[1]), s[0].max(s[1])],
        }))
    }

    /// The face across the edge from `face`.
    fn across(&self, face: FaceId) -> FaceId {
        let [a, b] = self.faces;
        if a == face { b } else { a }
    }

    /// The part of `v` square to the edge.
    fn square(&self, v: Vec3) -> Vec3 {
        v - self.along * v.dot(self.along)
    }

    /// From this line square to that of `edge`, where the two are parallel and stand beside each
    /// other along a length.
    fn to<E>(
        &self,
        body: &Brep,
        edge: EdgeId,
        tol: f64,
        pay: &mut impl FnMut() -> Result<(), E>,
    ) -> Result<Option<Vec3>, E> {
        let (Some((_, along)), Some(e)) = (line(body, edge, tol, pay)?, body.edge(edge)) else {
            return Ok(None);
        };
        let ends = [e.start(), e.end()].map(|v| v.point() - self.at);
        let s = ends.map(|v| v.dot(self.along));
        let from = s[0].min(s[1]).max(self.span[0]);
        let to = s[0].max(s[1]).min(self.span[1]);
        let [a, b] = ends.map(|v| self.square(v));
        let beside = along.cross(self.along).length() * (self.span[1] - self.span[0]) <= tol
            && (a - b).length() <= tol
            && to - from > tol;
        Ok(beside.then_some(a))
    }
}

/// A riser between its two picks.
#[derive(Debug, Clone, Copy)]
struct Step {
    top: Pick,
    foot: Pick,
    riser: FaceId,
    /// The lower face.
    floor: FaceId,
}

/// Where the law puts the foot's round on the lower flat.
#[derive(Debug, Clone, Copy)]
enum Place {
    /// It touches the flat: the law's.
    Fits,
    /// The flat ends `has` from the riser, short of where the round touches it, `needs`.
    Narrow { needs: f64, has: f64 },
    /// No ball touches the flat and the top's.
    Nowhere,
}

/// A foot whose round keeps its place, its lower flat too narrow for the law.
#[derive(Debug, Clone, Copy)]
struct Kept {
    foot: EdgeId,
    needs: f64,
    has: f64,
}

/// The low steps of a request ([`find`]) and how it is built in turns.
#[derive(Debug, Default)]
pub(crate) struct Steps {
    pairs: Vec<Step>,
    /// The feet the law leaves where they are.
    kept: Vec<Kept>,
    /// The feet on a narrow ledge, built in the first turn; none beside a pair.
    ledges: BTreeSet<EdgeId>,
    /// The picks of the second turn: the feet and the concave picks that run on from them, or every
    /// pick but the `ledges`.
    later: BTreeSet<EdgeId>,
    /// What finding them charged.
    work: u64,
}

/// The unit normal out of the material of the plane `face`, a net proved one included, the stored trims
/// the proof reads paid for before.
fn plane_of(
    body: &Brep,
    face: FaceId,
    acc: Accuracy,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec3>, InsertError> {
    trims_paid(body, face, budget, cx.stop)?;
    crate::touching_faces::outward(body, face, acc, budget, cx.stop)
        .map(|p| p.map(|(_, out)| out))
        .map_err(InsertError::Plan)
}

/// How far from `pick`'s edge its ball touches the plane whose unit normal out of the material
/// is `n`, along the unit direction `u` in that plane square to the edge; `other` is the unit
/// normal of the edge's other face where that is a plane. The ball is in the material at a
/// convex edge and outside it at a `concave` one, tangent to both faces. `None` where the other
/// face is neither a plane nor a cylinder along the edge, or no ball touches both.
fn reach(
    body: &Brep,
    pick: &Pick,
    (n, u): (Vec3, Vec3),
    (across, other): (FaceId, Option<Vec3>),
    concave: bool,
    tol: f64,
) -> Option<f64> {
    let side = if concave { pick.r } else { -pick.r };
    if let Some(m) = other {
        let turn = u.dot(m);
        return (turn != 0.0).then(|| side * (1.0 - n.dot(m)) / turn);
    }
    let Surface::Cylinder(c) = body.face(across)?.surface() else {
        return None;
    };
    let length = pick.span[1] - pick.span[0];
    if c.frame().z().as_vec().cross(pick.along).length() * length > tol {
        return None;
    }
    let from = pick.square(pick.at - c.frame().origin());
    let m = crate::cliff::outward_at(body, across, pick.at)?;
    // the ball's middle, outside the cylinder or inside it, at `u * s` past `start`
    let far = c.radius().mm() + pick.r.copysign(side * m.dot(from));
    if far <= 0.0 {
        return None;
    }
    let start = from + n * side;
    let b = u.dot(start);
    let root = (b * b - start.dot(start) + far * far).sqrt();
    [-b - root, -b + root].into_iter().find(|&s| s > 0.0)
}

/// Where the law's foot round touches the lower face, a plane whose unit normal out of the
/// material is `low` or a cylinder along the edge, against that face's far side: past it the round
/// would lean on the far edge, which on the top's round is not built, and the request is answered
/// as without the law. This is the one place that says which steps the law takes. The upper face
/// is not asked: a round wider than it takes it whole and ends on the face beyond, by the same
/// law. `riser` is the riser's unit normal and `up` the way from the foot's line to the top's.
fn place(
    body: &Brep,
    step: &Step,
    (riser, low): (Vec3, Option<Vec3>),
    reach_top: f64,
    up: Vec3,
    tol: f64,
    pay: &mut impl FnMut() -> Result<(), Halt>,
) -> Result<Place, Halt> {
    let Step {
        top, foot, floor, ..
    } = step;
    // the top's ball's middle, from the foot's line
    let height = up.length();
    let middle = up * ((height - reach_top) / height) - riser * top.r;
    let apart = top.r + foot.r;
    let Some(face) = body.face(*floor) else {
        return Ok(Place::Nowhere);
    };
    // the lower face's other sides along the foot, from the foot's line
    let mut sides = Vec::new();
    for u in face.uses() {
        let e = u.record().edge;
        if e != foot.edge {
            sides.extend(foot.to(body, e, tol, pay)?);
        }
    }
    let nearest = |across: &dyn Fn(Vec3) -> f64| {
        sides
            .iter()
            .map(|&v| across(v))
            .filter(|&d| d > tol)
            .fold(f64::INFINITY, f64::min)
    };
    let (needs, has) = if let Some(low) = low {
        // the lower face away from the riser
        let out = riser - low * riser.dot(low);
        let out = out / out.length();
        let rise = foot.r - middle.dot(low);
        let square = apart * apart - rise * rise;
        if square <= 0.0 {
            return Ok(Place::Nowhere);
        }
        let needs = middle.dot(out) + square.sqrt();
        (needs, nearest(&|v| v.dot(out)))
    } else {
        let Surface::Cylinder(c) = face.surface() else {
            return Ok(Place::Nowhere);
        };
        // the foot's line and the top's middle from the axis
        let line = foot.square(foot.at - c.frame().origin());
        let Some(m) = crate::cliff::outward_at(body, *floor, foot.at) else {
            return Ok(Place::Nowhere);
        };
        let high = line + middle;
        // the foot's middle is `far` from the axis and `apart` from the top's: of the two such
        // places, the one before the riser
        let far = c.radius().mm() + foot.r.copysign(m.dot(line));
        let d2 = high.dot(high);
        let k = (d2 + far * far - apart * apart) / (2.0 * d2);
        let square = far * far / d2 - k * k;
        if far <= 0.0 || square <= 0.0 {
            return Ok(Place::Nowhere);
        }
        let side = foot.along.cross(high) * square.sqrt();
        let side = if side.dot(riser) < 0.0 { -side } else { side };
        let at = high * k + side;
        // round the axis from the foot's line, away from the riser
        let from = line / line.length();
        let out = riser - from * riser.dot(from);
        let out = out / out.length();
        let turn = |v: Vec3| fmath::atan2(v.dot(out), v.dot(from));
        let r = c.radius().mm();
        let has = nearest(&|v| r * turn(line + v).rem_euclid(TAU));
        (r * turn(at), has)
    };
    Ok(if needs <= has {
        Place::Fits
    } else {
        Place::Narrow { needs, has }
    })
}

/// The low steps among the picks (module docs).
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF9073: on two round picks or more on one face, their lines; where two are parallel on
// a plane, the bends at both
pub(crate) fn find(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Steps, InsertError> {
    // a setback or a corner's style is asked of one corner of all the rounds
    if !opts.setbacks.is_empty() || !opts.corner_at.is_empty() {
        return Ok(Steps::default());
    }
    let mut budget = cx.budget();
    let found = steps_of(body, asks, &mut budget, cx).and_then(|(pairs, kept)| {
        let mut later = later(body, asks, &pairs, &mut budget, cx)?;
        let mut feet = BTreeSet::new();
        if pairs.is_empty() {
            feet = ledges(body, asks, &mut budget, cx)?;
            if !feet.is_empty() {
                for e in asks.iter().flat_map(|a| a.edges.iter().copied()) {
                    walk(1, &mut budget, cx.stop)?;
                    if !feet.contains(&e) {
                        later.insert(e);
                    }
                }
            }
        }
        Ok(Steps {
            pairs,
            kept,
            ledges: feet,
            later,
            work: 0,
        })
    });
    let work = budget.used();
    match found {
        Ok(steps) => {
            // where there is none, the blend that follows has it in its report
            if !steps.is_empty() {
                cx.scratch.note_charged(work);
            }
            Ok(Steps { work, ..steps })
        }
        Err(e) => {
            cx.scratch.note_unreported(work);
            Err(e)
        }
    }
}

fn steps_of(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Vec<Step>, Vec<Kept>), InsertError> {
    let resolution = cx.doc.resolution().approx();
    let tol = resolution.mm();
    let Some(acc) = Accuracy::new(resolution) else {
        return Ok((Vec::new(), Vec::new()));
    };
    let mut picks: Vec<Pick> = Vec::new();
    for (a, e) in asks
        .iter()
        .flat_map(|a| a.edges.iter().map(move |&e| (a, e)))
    {
        picks.extend(Pick::read(body, a, e, tol, &mut || {
            walk(1, budget, cx.stop)
        })?);
    }
    let (mut steps, mut kept) = (Vec::new(), Vec::new());
    for (i, a) in picks.iter().enumerate() {
        for b in picks.iter().skip(i + 1) {
            let Some(riser) = a.faces.into_iter().find(|f| b.faces.contains(f)) else {
                continue;
            };
            // `Pick::read` may have read a line of either already; no step is found from it
            let mut other = false;
            for &f in a.faces.iter().chain(&b.faces).filter(|_| !cx.promotes()) {
                other = other || read_as_other(body, f, &mut || walk(1, budget, cx.stop))?;
            }
            if other {
                continue;
            }
            let Some(gap) = a.to(body, b.edge, tol, &mut || walk(1, budget, cx.stop))? else {
                continue;
            };
            let Some(n) = plane_of(body, riser, acc, budget, cx)? else {
                continue;
            };
            let bends = [
                concave_edge(body, a.edge, a.r, budget, cx)?,
                concave_edge(body, b.edge, b.r, budget, cx)?,
            ];
            // `up` from the foot's line to the top's
            let (top, foot, up) = match bends {
                [Some(false), Some(true)] => (*a, *b, -gap),
                [Some(true), Some(false)] => (*b, *a, gap),
                _ => continue,
            };
            let height = up.length();
            if height <= tol {
                continue;
            }
            let u = up / height;
            let (upper, floor) = (top.across(riser), foot.across(riser));
            let high = plane_of(body, upper, acc, budget, cx)?;
            let low = plane_of(body, floor, acc, budget, cx)?;
            let Some(t) = reach(body, &top, (n, -u), (upper, high), false, tol) else {
                continue;
            };
            let Some(f) = reach(body, &foot, (n, u), (floor, low), true, tol) else {
                continue;
            };
            let step = Step {
                top,
                foot,
                riser,
                floor,
            };
            if t + f <= height + tol {
                continue;
            }
            if cornered(body, asks, &step) {
                continue;
            }
            let mut pay = || walk(1, budget, cx.stop);
            match place(body, &step, (n, low), t, up, tol, &mut pay)? {
                Place::Fits => steps.push(step),
                Place::Narrow { needs, has } => kept.push(Kept {
                    foot: foot.edge,
                    needs,
                    has,
                }),
                Place::Nowhere => {}
            }
        }
    }
    // a foot another step moves has not kept its place: a stair's narrow tread, read as the riser
    // between the next foot and its own top
    kept.retain(|k| steps.iter().all(|s| s.foot.edge != k.foot));
    Ok((steps, kept))
}

/// The picked feet that rest on the far edge of a narrow ledge, where other picks are asked with them (module docs);
/// none where every pick is one, which one blend builds.
// perf: PF10632: on two picks or more, at each concave round one between planes the lines of its two faces;
// where one is nearer than the round is wide, its bend
fn ledges(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeSet<EdgeId>, InsertError> {
    let resolution = cx.doc.resolution().approx();
    let tol = resolution.mm();
    let mut feet = BTreeSet::new();
    let edges = || asks.iter().flat_map(|a| a.edges.iter().copied());
    let (Some(_), Some(acc)) = (edges().nth(1), Accuracy::new(resolution)) else {
        return Ok(feet);
    };
    let mut all: BTreeSet<EdgeId> = BTreeSet::new();
    for e in edges() {
        walk(1, budget, cx.stop)?;
        all.insert(e);
    }
    for ask in asks {
        for &e in &ask.edges {
            walk(1, budget, cx.stop)?;
            let mut pay = || walk(1, budget, cx.stop);
            let Some(foot) = Pick::read(body, ask, e, tol, &mut pay)? else {
                continue;
            };
            let mut other = false;
            for f in foot.faces.into_iter().filter(|_| !cx.promotes()) {
                other = other || read_as_other(body, f, &mut pay)?;
            }
            if other {
                continue;
            }
            if on_ledge(body, &foot, &all, acc, budget, cx)? {
                feet.insert(e);
            }
        }
    }
    // the one blend of such feet alone has them all
    if feet.len() == all.len() {
        feet.clear();
    }
    Ok(feet)
}

/// Whether the round `foot` is wider than one of its two plane faces, whose far edge is convex and, like the foot's own ends,
/// no other pick's.
fn on_ledge(
    body: &Brep,
    foot: &Pick,
    all: &BTreeSet<EdgeId>,
    acc: Accuracy,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    if concave_edge(body, foot.edge, foot.r, budget, cx)? != Some(true) {
        return Ok(false);
    }
    let [f0, f1] = foot.faces;
    for (floor, riser) in [(f0, f1), (f1, f0)] {
        let (Some(low), Some(n)) = (
            plane_of(body, floor, acc, budget, cx)?,
            plane_of(body, riser, acc, budget, cx)?,
        ) else {
            return Ok(false);
        };
        // the floor away from the riser, and how far out the ball touches it
        let Some(out) = (n - low * n.dot(low)).normalized().map(|v| *v) else {
            return Ok(false);
        };
        let Some(wide) = reach(body, foot, (low, out), (riser, Some(n)), true, tol) else {
            return Ok(false);
        };
        let mut nearest: Option<(f64, EdgeId)> = None;
        for u in body.face(floor).iter().flat_map(|f| f.uses()) {
            let mut pay = || walk(1, budget, cx.stop);
            pay()?;
            let e = u.record().edge;
            if e == foot.edge {
                continue;
            }
            let Some(far) = foot.to(body, e, tol, &mut pay)? else {
                continue;
            };
            let far = far.dot(out);
            if far > tol && nearest.is_none_or(|(d, _)| far < d) {
                nearest = Some((far, e));
            }
        }
        let Some((_, far)) = nearest.filter(|(d, _)| *d < wide - tol) else {
            continue;
        };
        if all.contains(&far) || !sharp_convex(body, far, foot.r, budget, cx)? {
            continue;
        }
        let ends = |e: EdgeId| body.edge(e).map(|e| [e.start().id(), e.end().id()]);
        let own = ends(foot.edge);
        let meets =
            |e: EdgeId| (own.zip(ends(e))).is_none_or(|(a, b)| a.iter().any(|v| b.contains(v)));
        for &e in all {
            walk(1, budget, cx.stop)?;
            if e != foot.edge && meets(e) {
                return Ok(false);
            }
        }
        return Ok(true);
    }
    Ok(false)
}

/// Whether `e` is a sharp convex edge; no where its bend is not read.
fn sharp_convex(
    body: &Brep,
    e: EdgeId,
    size: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    match crate::plan::character(body, e, size, budget, cx.stop) {
        Ok(at) => Ok(at == crate::plan::Character::Sharp(crate::Bend::Convex)),
        Err(cause) if crate::carry_on::stops(cause.kind()) || cause.kind() == ErrorKind::Defect => {
            Err(InsertError::Plan(cause))
        }
        Err(_) => Ok(false),
    }
}

/// Whether the law would read `face` or an edge of it as another form than the one it is stored in:
/// a net as a plane, a NURBS curve as a line. `pay` is asked before each use is read.
fn read_as_other<E>(
    body: &Brep,
    face: FaceId,
    pay: &mut impl FnMut() -> Result<(), E>,
) -> Result<bool, E> {
    let Some(f) = body.face(face) else {
        return Ok(true);
    };
    if matches!(f.surface(), Surface::Nurbs(_)) {
        return Ok(true);
    }
    for u in f.uses() {
        pay()?;
        if let EdgeShape::Curve {
            curve: Curve::Nurbs(_),
            ..
        } = u.edge().shape()
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The turn rules `opts` asks of the picks `of` pairs with the edges of `at` they are now, each on
/// every such edge. A rule of one end holds at the end of those edges nearest it. A rule of an edge
/// that is no pick of `of` is another turn's.
fn rules_on(body: &Brep, at: &Brep, of: &[(EdgeId, EdgeId)], opts: &BlendOptions) -> Vec<EdgeTurn> {
    let mut rules = Vec::new();
    for t in &opts.edge_turns {
        let now = of.iter().filter(|(_, asked)| *asked == t.edge);
        let now = now.map(|&(edge, _)| edge);
        let Some(v) = t.vertex else {
            rules.extend(now.map(|edge| EdgeTurn { edge, ..*t }));
            continue;
        };
        let Some(was) = body.vertex(v).map(scx_brep::Vertex::point) else {
            continue;
        };
        let ends = now
            .filter_map(|e| at.edge(e))
            .flat_map(|e| [(e.id(), e.start()), (e.id(), e.end())]);
        let far = |p: Point3| (p - was).length();
        let nearest = ends.min_by(|(_, a), (_, b)| far(a.point()).total_cmp(&far(b.point())));
        rules.extend(nearest.map(|(edge, v)| EdgeTurn {
            edge,
            vertex: Some(v.id()),
            ..*t
        }));
    }
    rules
}

/// Whether another picked edge meets a pick of `step`, or a pick that runs on smoothly from one, at
/// an angle.
fn cornered(body: &Brep, asks: &[BlendAsk], step: &Step) -> bool {
    let picked = || asks.iter().flat_map(|a| a.edges.iter().copied());
    let mut chain = vec![step.top.edge, step.foot.edge];
    let mut next = 0;
    while let Some(&e) = chain.get(next) {
        next += 1;
        let Some(edge) = body.edge(e) else {
            continue;
        };
        for v in [edge.start().id(), edge.end().id()] {
            let meets = |o: EdgeId| {
                body.edge(o)
                    .is_some_and(|o| o.start().id() == v || o.end().id() == v)
            };
            for other in picked().filter(|&o| o != e && meets(o)) {
                if !crate::chain::runs_on(body, e, other, v).unwrap_or(false) {
                    return true;
                }
                if !chain.contains(&other) {
                    chain.push(other);
                }
            }
        }
    }
    false
}

/// The feet of `steps` and every concave pick joined to one through concave picks.
fn later(
    body: &Brep,
    asks: &[BlendAsk],
    steps: &[Step],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeSet<EdgeId>, InsertError> {
    let mut feet: BTreeSet<EdgeId> = steps.iter().map(|s| s.foot.edge).collect();
    if feet.is_empty() {
        return Ok(feet);
    }
    let ends = |e: EdgeId| {
        let e = body.edge(e)?;
        Some([e.start().id(), e.end().id()])
    };
    let mut hollow = Vec::new();
    for ask in asks {
        for &e in &ask.edges {
            if !feet.contains(&e)
                && concave_edge(body, e, ask.size.scale().mm(), budget, cx)? == Some(true)
            {
                hollow.push(e);
            }
        }
    }
    loop {
        let on: BTreeSet<_> = feet.iter().filter_map(|&e| ends(e)).flatten().collect();
        let joined = |e: EdgeId| ends(e).is_some_and(|v| v.iter().any(|x| on.contains(x)));
        let more: Vec<EdgeId> = hollow
            .iter()
            .copied()
            .filter(|&e| !feet.contains(&e) && joined(e))
            .collect();
        if more.is_empty() {
            return Ok(feet);
        }
        feet.extend(more);
    }
}

impl Steps {
    /// Whether the request is built in one turn: no step by the law, no foot on a ledge beside other picks.
    pub(crate) fn is_empty(&self) -> bool {
        self.pairs.is_empty() && self.ledges.is_empty()
    }

    /// What the look for them read.
    pub(crate) const fn work(&self) -> u64 {
        self.work
    }

    /// `made`, what the request built, with the notice of each foot that kept its place, on the
    /// edge picked: once, where a blend of the body made ready said it too.
    pub(crate) fn noted(&self, mut made: Blended) -> Blended {
        let warnings = &mut made.done.report.warnings;
        for &Kept { foot, needs, has } in &self.kept {
            let entity = Entity::Edge(foot);
            let said = |w: &Warning| {
                w.entity == entity && matches!(w.kind, WarningKind::StepFootKeptItsPlace { .. })
            };
            if warnings.iter().any(said) {
                continue;
            }
            let (needs, has) = (Mm::new(needs), Mm::new(has));
            let kind = WarningKind::StepFootKeptItsPlace { needs, has };
            warnings.push(Warning { entity, kind });
        }
        made
    }

    /// The nets round the steps' edges and the planes they are, where a face of a step is a net:
    /// each turn has one of the two rounds only, so neither puts them on their planes for the
    /// other ([`crate::flat_corner::nets`], row `PF7483`).
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(crate) fn nets(
        &self,
        body: &Brep,
        cx: &mut Cx<'_>,
    ) -> Result<crate::flat::OnPlanes, InsertError> {
        // a foot on a ledge is alone in its turn or with others like it: it reads its own nets
        let picks = || self.pairs.iter().flat_map(|s| [s.top, s.foot]);
        let net = |f: FaceId| {
            body.face(f)
                .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
        };
        if !picks().flat_map(|p| p.faces).any(net) {
            return Ok(Vec::new());
        }
        let edges = picks().map(|p| p.edge).collect();
        let mut budget = cx.budget();
        let on = crate::flat::Flats::default().round_edges(body, &edges, &mut budget, cx);
        cx.scratch.note_unreported(budget.uncounted());
        on
    }

    /// The asks of the two turns, each with its place in `asks`.
    fn turns(&self, asks: &[BlendAsk]) -> [Vec<(usize, BlendAsk)>; 2] {
        [false, true].map(|late| {
            asks.iter()
                .enumerate()
                .filter_map(|(i, a)| {
                    let edges: Vec<EdgeId> = a
                        .edges
                        .iter()
                        .copied()
                        .filter(|e| self.later.contains(e) == late)
                        .collect();
                    (!edges.is_empty()).then(|| (i, BlendAsk { edges, ..a.clone() }))
                })
                .collect()
        })
    }

    /// What `edge` of `body`, picked for the second turn, is on `at`, which the first turn's edits
    /// `before` made: itself, its pieces, or the edges of the lower face against the top's round,
    /// where that took the whole riser, or against the riser along the foot's line, where a round
    /// that rolls past made the edge again. An edge that is gone is itself, for the blend to
    /// refuse by name.
    fn now(
        &self,
        edge: EdgeId,
        (body, at): (&Brep, &Brep),
        before: &Changes,
        made: &[MadeFace],
        tol: f64,
    ) -> Vec<EdgeId> {
        let pieces = pieces_of(edge, before);
        if !pieces.is_empty() {
            return pieces;
        }
        if at.edge(edge).is_some() {
            return vec![edge];
        }
        let mut edges = BTreeSet::new();
        for step in self.pairs.iter().filter(|s| s.foot.edge == edge) {
            // a face as the first turn left it, known by its surface: a round that rolls past the
            // foot makes the face again and names no origin for it
            let foot = &step.foot;
            let long = foot.span[1] - foot.span[0];
            let is = |f: FaceId, was: FaceId| {
                f == was
                    || body
                        .face(was)
                        .zip(at.face(f))
                        .is_some_and(|(a, b)| alike(a.surface(), b.surface(), foot.at, long, tol))
            };
            let round = |f: FaceId| made.iter().any(|m| m.face == f && m.edge == step.top.edge);
            for e in at.edges() {
                let on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
                let Some(&other) = on.iter().find(|&&f| !is(f, step.floor)) else {
                    continue;
                };
                let along = || {
                    let mut free = || Ok::<_, core::convert::Infallible>(());
                    let Ok(gap) = foot.to(at, e.id(), tol, &mut free);
                    gap.is_some_and(|v| v.length() <= tol)
                };
                if on.iter().any(|&f| is(f, step.floor))
                    && (round(other) || is(other, step.riser) && along())
                {
                    edges.insert(e.id());
                }
            }
        }
        if edges.is_empty() {
            return vec![edge];
        }
        edges.into_iter().collect()
    }
}

/// Whether `b` is the surface `a`: the same, or a plane within `tol` of the plane `a` as far as
/// `length` from `near`, a point of `a`.
fn alike(a: &Surface, b: &Surface, near: Point3, length: f64, tol: f64) -> bool {
    let (Surface::Plane(p), Surface::Plane(q)) = (a, b) else {
        return a == b;
    };
    let (n, m) = (p.frame().z().as_vec(), q.frame().z().as_vec());
    let off = (q.frame().origin() - near).dot(m).abs();
    off + n.cross(m).length() * length <= tol
}

/// `asks` on `body` in the turns of `found` (module docs), each as `turn` builds it with `opts` and
/// the turn rules of its own picks.
///
/// # Errors
///
/// A turn's refusal, naming the edge asked.
pub(crate) fn build(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    found: &Steps,
    cx: &mut Cx<'_>,
    mut turn: impl FnMut(&Brep, &[BlendAsk], &BlendOptions, &mut Cx<'_>) -> Result<Blended, InsertError>,
) -> Result<Blended, InsertError> {
    let [first, second] = found.turns(asks);
    let place = |of: &[(usize, BlendAsk)], made: &mut [MadeFace]| {
        for m in made {
            m.ask = of.get(m.ask).map_or(m.ask, |(i, _)| *i);
        }
    };
    let only = |of: &[(usize, BlendAsk)]| of.iter().map(|(_, a)| a.clone()).collect::<Vec<_>>();
    let with = |edge_turns| BlendOptions {
        edge_turns,
        ..opts.clone()
    };
    let own = |t: &&EdgeTurn| first.iter().any(|(_, a)| a.edges.contains(&t.edge));
    let rules = opts.edge_turns.iter().filter(own).copied().collect();
    let Blended {
        done,
        mut made,
        mut corners,
        ends: _,
    } = turn(body, &only(&first), &with(rules), cx)?;
    place(&first, &mut made);
    let at = done.body;
    let tol = cx.doc.resolution().approx().mm();
    let mut of: Vec<(EdgeId, EdgeId)> = Vec::new();
    let mut asked = only(&second);
    for ask in &mut asked {
        let mut edges = Vec::new();
        for &e in &ask.edges {
            let now = found.now(e, (body, &at), &done.changes, &made, tol);
            of.extend(now.iter().map(|&x| (x, e)));
            edges.extend(now);
        }
        ask.edges = edges;
    }
    let rules = rules_on(body, &at, &of, opts);
    // each pick's choice of what closes its ends goes on to what it became (row PF9455)
    let then = BlendOptions {
        edge_extensions: opts.extensions_on(body, &at, of.iter().copied()),
        ..with(rules)
    };
    let next = turn(&at, &asked, &then, cx).map_err(|e| {
        let picks = of.iter().copied().collect();
        let chains = made.iter().map(|m| m.chain + 1).max().unwrap_or(0);
        as_asked(e, &of, body).end_as_asked(body, (&at, &done.changes), &picks, chains)
    })?;
    let work = found.work + done.report.work + next.done.report.work;
    let out = next.done.body;
    // what the first turn says of a pick it used up stands; the rest goes on to what it became
    let (mut said, on): (Vec<Warning>, Vec<Warning>) = done
        .report
        .warnings
        .iter()
        .partition(|w| matches!(w.entity, Entity::Edge(e) if at.edge(e).is_none()));
    said.extend(scx_brep::op::carried(&on, None, &next.done.changes, &out));
    // the second turn's name the edge asked
    said.extend(next.done.report.warnings.into_iter().map(|mut w| {
        if let Entity::Edge(e) = &mut w.entity
            && let Some(&(_, asked)) = of.iter().find(|(x, _)| x == e)
        {
            *e = asked;
        }
        w
    }));
    carry_made(&mut made, &mut corners, &next.done.changes, &out);
    let corners = crate::made_corner::joined(
        corners,
        next.corners,
        &done.changes,
        &next.done.changes,
        &out,
    );
    let chains = made.iter().map(|m| m.chain + 1).max().unwrap_or(0);
    let mut more = next.made;
    place(&second, &mut more);
    for m in &mut more {
        m.chain += chains;
        if let Some(&(_, e)) = of.iter().find(|(x, _)| *x == m.edge) {
            m.edge = e;
        }
    }
    made.extend(more);
    let changes = done.changes.then(next.done.changes, &out, |o| o);
    let mut report = reported(&out, work);
    said.append(&mut report.warnings);
    report.warnings = marked(said, &out);
    report.warnings.dedup();
    Ok(Blended::new(Done::new(out, changes, report), made, corners))
}

/// The second turn's refusal `e` of a size, on the edge asked and with no face the caller's
/// body does not have.
fn as_asked(e: InsertError, of: &[(EdgeId, EdgeId)], body: &Brep) -> InsertError {
    match e {
        InsertError::TooLarge { edge, fits, site } => InsertError::TooLarge {
            edge: of
                .iter()
                .find(|(x, _)| *x == edge)
                .map_or(edge, |(_, e)| *e),
            fits,
            site: site.filter(|s| body.face(s.face).is_some()),
        },
        e => e,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    use super::*;
    use crate::corner::extension_at;
    use crate::{EdgeExtension, SurfaceExtension, TurnChoice};

    /// A foot asked to turn swept, at both ends or at one, where the blend is not: the second turn
    /// has the rule on the edge the foot is by then, at the end nearer the one named, and the first
    /// has the top's own rule or none. Before a wall nearer than the top's round is wide that round
    /// rolls past the wall's foot and uses up the edge at the step's foot: another stands for it.
    #[test]
    fn each_turn_has_the_turn_rules_of_its_own_picks() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mm = Length::from_mm;
        let block = |y, z, wide, high, cx: &mut Cx<'_>| {
            let at = Frame::new(Point3::new(0.0, y, z), Vec3::Z, Vec3::X).unwrap();
            let size = [mm(10.0), mm(wide), mm(high)];
            scx_make::block(&at, size, cx).unwrap().body
        };
        let ask = |edge| BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        for (wall, end) in [true, false]
            .into_iter()
            .flat_map(|w| [None, Some(0.0), Some(10.0)].map(|x| (w, x)))
        {
            let mut body = block(0.0, 0.0, 10.8, 3.0, cx);
            for (y, wide, high) in [(6.0, 4.8, 1.5), (6.8, 4.0, 6.5)] {
                if wall || y < 6.5 {
                    let pad = block(y, 3.0, wide, high, cx);
                    body = boolean(&body, &pad, BooleanOp::Union, cx).unwrap().body;
                }
            }
            let along = |z: f64| {
                let on = |p: Point3| (p.y - 6.0).abs() + (p.z - z).abs() < 1e-9;
                let mut e = body
                    .edges()
                    .filter(|e| on(e.start().point()) && on(e.end().point()));
                e.next().unwrap().id()
            };
            let (top, foot) = (along(4.5), along(3.0));
            // the end of an edge at `x`
            let at_x = |b: &Brep, e: EdgeId, x: f64| {
                let e = b.edge(e).unwrap();
                let two = [e.start(), e.end()].into_iter();
                let mut two = two.filter(|v| (v.point().x - x).abs() < 1e-9);
                two.next().unwrap().id()
            };
            let rule = EdgeTurn {
                vertex: end.map(|x| at_x(&body, foot, x)),
                ..EdgeTurn::new(foot, TurnChoice::Swept, 2)
            };
            // a rule of an edge no pick of the turn is stays out of it, one of an end too
            let other = BlendOptions {
                edge_turns: vec![EdgeTurn {
                    vertex: Some(at_x(&body, top, 0.0)),
                    ..EdgeTurn::new(top, TurnChoice::Swept, 1)
                }],
                ..BlendOptions::default()
            };
            assert!(rules_on(&body, &body, &[(foot, foot)], &other).is_empty());
            let own = EdgeTurn::new(top, TurnChoice::Mitre, 1);
            let tops = if wall { vec![] } else { vec![own] };
            let opts = BlendOptions {
                edge_turns: [vec![rule], tops.clone()].concat(),
                edge_overflow: crate::EdgeOverflow::RollPast,
                edge_extensions: vec![
                    EdgeExtension::new(foot, SurfaceExtension::Follow),
                    EdgeExtension::new(top, SurfaceExtension::Tangent),
                ],
                ..BlendOptions::default()
            };
            let asks = [ask(foot), ask(top)];
            let steps = find(&body, &asks, &opts, cx).unwrap();
            let mut seen = Vec::new();
            // what a swept foot builds is not this test's
            let _ = build(&body, &asks, &opts, &steps, cx, |on, asks, own, cx| {
                let edges: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.clone()).collect();
                let ends = own.edge_extensions.clone();
                seen.push((on.clone(), edges, own.edge_turns.clone(), ends));
                crate::insert::blend_as(on, asks, own, crate::plan::Earlier::default(), cx)
            });
            let what = format!("wall {wall}, end {end:?}");
            let [(_, first, before, _), (on, second, after, ends)] = seen.as_slice() else {
                panic!("{what}: {} turns", seen.len());
            };
            assert_eq!((first, before), (&vec![top], &tops), "{what}");
            let [now] = second.as_slice() else {
                panic!("{what}: {second:?}");
            };
            assert_eq!(*now != foot, wall, "{what}");
            let want = EdgeTurn {
                edge: *now,
                vertex: end.map(|x| at_x(on, *now, x)),
                ..rule
            };
            assert_eq!(after, &vec![want], "{what}");
            // and the foot's choice of what closes its ends, at both of them (row PF9455)
            let own = on.edge(*now).unwrap();
            for v in [own.start().id(), own.end().id()] {
                let own = extension_at(opts.surface_extension, ends, *now, v);
                assert_eq!(own, Some(SurfaceExtension::Follow), "{what}: {ends:?}");
            }
        }
    }

    /// An end whose place is not told in the second turn: on an edge the first turn made for the foot it is the
    /// cause of the foot's own refusal, whatever end a rule names, and where the foot is still there it is named
    /// on the part as given. No turn is made after it.
    #[test]
    fn an_unread_end_of_the_second_turn_is_told_of_the_foot_asked() {
        use crate::end_unread::with_unread_pass;
        let doc = Document::default();
        let settings = Settings::new();
        let mm = Length::from_mm;
        for (wall, end) in [true, false]
            .into_iter()
            .flat_map(|w| [None, Some(0.0), Some(10.0)].map(|x| (w, x)))
        {
            let what = format!("wall {wall}, end {end:?}");
            let body = {
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let block = |y, z, wide, high, cx: &mut Cx<'_>| {
                    let at = Frame::new(Point3::new(0.0, y, z), Vec3::Z, Vec3::X).unwrap();
                    let size = [mm(10.0), mm(wide), mm(high)];
                    scx_make::block(&at, size, cx).unwrap().body
                };
                let mut body = block(0.0, 0.0, 10.8, 3.0, cx);
                for (y, wide, high) in [(6.0, 4.8, 1.5), (6.8, 4.0, 6.5)] {
                    if wall || y < 6.5 {
                        let pad = block(y, 3.0, wide, high, cx);
                        body = boolean(&body, &pad, BooleanOp::Union, cx).unwrap().body;
                    }
                }
                body
            };
            let along = |z: f64| {
                let on = |p: Point3| (p.y - 6.0).abs() + (p.z - z).abs() < 1e-9;
                let mut e = body
                    .edges()
                    .filter(|e| on(e.start().point()) && on(e.end().point()));
                e.next().unwrap().id()
            };
            let (top, foot) = (along(4.5), along(3.0));
            let asks = [foot, top].map(|edge| BlendAsk {
                edges: vec![edge],
                size: Size::Radius(mm(1.0)),
                section: Section::Circle,
            });
            let ends = body.edge(foot).unwrap();
            let vertex = end.map(|x| {
                let mut two = [ends.start(), ends.end()].into_iter();
                let v = two.find(|v| (v.point().x - x).abs() < 1e-9);
                v.unwrap().id()
            });
            let opts = BlendOptions {
                edge_turns: vec![EdgeTurn {
                    vertex,
                    ..EdgeTurn::new(foot, TurnChoice::Swept, 2)
                }],
                edge_overflow: crate::EdgeOverflow::RollPast,
                ..BlendOptions::default()
            };
            let run = |unread| {
                let stop = Stop::new();
                with_unread_pass(&stop, unread, || {
                    let mut scratch = Scratch::new();
                    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    crate::blend_with(&body, &asks, &opts, cx).map(|_| ())
                })
            };
            let (got, passes) = run(None);
            assert_eq!(got, Ok(()), "{what}");
            if wall {
                assert_eq!(passes, 3, "{what}");
            }
            for k in 0..passes {
                let (got, came) = run(Some(k));
                let what = format!("{what}, pass {k} of {passes}");
                assert_eq!(came, k + 1, "{what}");
                let (pick, held) = match got.unwrap_err() {
                    InsertError::RunOutDefect { edge, cause } => {
                        let crate::RunOutWhy::Blend(cause) = *cause else {
                            panic!("{what}: {cause:?}");
                        };
                        assert!(cause.end_unread(), "{what}: {cause:?}");
                        (edge, true)
                    }
                    InsertError::Geom {
                        cause: crate::GeomError::EndUnread { edge, face, end },
                        ..
                    } => {
                        assert!(body.face(face).is_some(), "{what}: {face:?}");
                        assert!(body.vertex(end).is_some(), "{what}: {end:?}");
                        (edge, false)
                    }
                    e => panic!("{what}: {e:?}"),
                };
                assert!([foot, top].contains(&pick), "{what}: {pick:?}");
                if k + 1 == passes {
                    assert_eq!(pick, foot, "{what}");
                }
                // before the wall: the top's run on a part made for it, then the edge made for the foot
                if wall && k > 0 {
                    let want = if k == 1 { top } else { foot };
                    assert_eq!((pick, held), (want, true), "{what}");
                }
            }
        }
    }

    /// A ledge 1 deep before a riser, its lip a spline of many poles, straight or with its last pole but one off the
    /// line; asked are the foot and the riser's top. Every pole of the lip is paid for before it is read, wherever the
    /// spline leaves its line: a grant short of them is told as spent, never as no ledge, and a stop ends the read at
    /// the next pole.
    #[test]
    fn a_ledge_s_lip_of_many_poles_is_paid_for_pole_by_pole() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let (plain, off) = {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut block = |y, z, wide, high| {
                let at = Frame::new(Point3::new(0.0, y, z), Vec3::Z, Vec3::X).unwrap();
                let size = [mm(10.0), mm(wide), mm(high)];
                scx_make::block(&at, size, cx).unwrap().body
            };
            let (low, high) = (block(0.0, 0.0, 9.0, 3.0), block(1.0, 3.0, 8.0, 5.0));
            let body = boolean(&low, &high, BooleanOp::Union, cx).unwrap().body;
            (body, Settings::new().with_geometry_promotion_disabled(true))
        };
        let along = |y: f64, z: f64| {
            let on = |p: Point3| (p.y - y).abs() + (p.z - z).abs() < 1e-9;
            let mut e = plain
                .edges()
                .filter(|e| on(e.start().point()) && on(e.end().point()));
            e.next().unwrap().id()
        };
        let (lip, foot, top) = (along(0.0, 3.0), along(1.0, 3.0), along(1.0, 8.0));
        let asks = [BlendAsk {
            edges: vec![top, foot],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        }];
        let (a, b) = {
            let e = plain.edge(lip).unwrap();
            (e.start().point(), e.end().point())
        };
        for n in [8_u32, 128, 8192] {
            for late in [false, true] {
                let what = format!("{n} poles, late miss {late}");
                let at = |i: u32| f64::from(i) / f64::from(n - 1);
                let mut knots = vec![0.0];
                knots.extend((0..n).map(at));
                knots.push(1.0);
                let poles = (0..n).map(|i| {
                    let p = a + (b - a) * at(i);
                    // each within the resolution of the edge, the late one not of the line of the ends
                    let off = if i == n - 2 { 0.9e-5 } else { -0.9e-5 };
                    [p.x, p.y, p.z + if late { off } else { 0.0 }]
                });
                let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
                let curve = scx_nurbs::NurbsCurve::new(knots, poles.collect(), None).unwrap();
                let mut draft = plain.edit();
                let side = draft.edge_mut(lip).unwrap();
                side.shape = EdgeShape::Curve {
                    curve: Curve::Nurbs(std::sync::Arc::new(curve)),
                    interval: scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap(),
                };
                let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
                let stop = Stop::new();
                let run = |settings: &Settings, stop: &Stop, budget: &mut Budget| {
                    let mut scratch = Scratch::new();
                    let cx = &mut Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
                    ledges(&body, &asks, budget, cx)
                };
                let on = Settings::new();
                let mut all = Budget::unlimited();
                let feet = run(&on, &stop, &mut all).unwrap();
                assert_eq!(feet.contains(&foot), !late, "{what}");
                assert!(all.used() >= u64::from(n), "{what}: {}", all.used());
                for limit in [0, 1, all.used() / 2, all.used() - 1] {
                    let cut = run(&on, &stop, &mut Budget::new(limit)).unwrap_err();
                    assert_eq!(cut.kind(), ErrorKind::Exhausted, "{what}: {limit}");
                }
                // no net or spline is read as another form: the scan that finds the lip is paid too
                let mut scan = Budget::unlimited();
                assert!(run(&off, &stop, &mut scan).unwrap().is_empty(), "{what}");
                let cut = run(&off, &stop, &mut Budget::new(scan.used() - 1)).unwrap_err();
                assert_eq!(cut.kind(), ErrorKind::Exhausted, "{what}");
                // stopped while the fifth pole's turn comes
                let tol = doc.resolution().approx().mm();
                let mut free = || Ok::<_, Halt>(());
                let pick = Pick::read(&body, &asks[0], foot, tol, &mut free).unwrap();
                let (mut budget, mut seen) = (Budget::unlimited(), 0);
                let halted = pick.unwrap().to(&body, lip, tol, &mut || {
                    seen += 1;
                    if seen == 5 {
                        stop.set();
                    }
                    walk(1, &mut budget, &stop)
                });
                assert!(matches!(halted, Err(Halt::Stopped)), "{what}");
                assert_eq!(seen, 5, "{what}");
                let halted = run(&on, &stop, &mut Budget::unlimited()).unwrap_err();
                assert_eq!(halted.kind(), ErrorKind::Cancelled, "{what}");
            }
        }
    }

    /// A ledge that is a net read as its plane, each of its four sides a straight spline of many poles in uv and a line in
    /// space: the poles are paid for before the plane is read, on a body nothing has read yet. Short of them the budget is
    /// spent, never no ledge, and a stop is a stop.
    #[test]
    fn a_ledge_of_a_net_with_long_trims_is_paid_for_before_its_plane_is_read() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let settings = Settings::new();
        let plain = {
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut block = |y, z, wide, high| {
                let at = Frame::new(Point3::new(0.0, y, z), Vec3::Z, Vec3::X).unwrap();
                let size = [mm(10.0), mm(wide), mm(high)];
                scx_make::block(&at, size, cx).unwrap().body
            };
            let (low, high) = (block(0.0, 0.0, 9.0, 3.0), block(1.0, 3.0, 8.0, 5.0));
            boolean(&low, &high, BooleanOp::Union, cx).unwrap().body
        };
        let twin = scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body;
        let along = |y: f64, z: f64| {
            let on = |p: Point3| (p.y - y).abs() + (p.z - z).abs() < 1e-9;
            let mut e = twin
                .edges()
                .filter(|e| on(e.start().point()) && on(e.end().point()));
            e.next().unwrap().id()
        };
        let (lip, foot, top) = (along(0.0, 3.0), along(1.0, 3.0), along(1.0, 8.0));
        let faces = |e: EdgeId| crate::on_edge::faces_of(&twin, e);
        let mut floor = faces(foot).into_iter().filter(|f| faces(lip).contains(f));
        let floor = floor.next().unwrap();
        let net = twin.face(floor).unwrap();
        assert!(matches!(net.surface(), Surface::Nurbs(_)));
        let lines = |u: scx_brep::Use<'_>| {
            let EdgeShape::Curve { curve, .. } = u.edge().shape() else {
                return false;
            };
            matches!(curve, Curve::Line(_))
        };
        assert!(net.uses().all(lines));
        let asks = [BlendAsk {
            edges: vec![top, foot],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        }];
        for n in [8_u32, 128, 8192] {
            let mut draft = twin.edit();
            draft.edit_face(floor, |rec| {
                for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                    let scx_brep::UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                        panic!()
                    };
                    let (lo, long, hi) = (interval.min(), interval.length(), interval.max());
                    let at = |i: u32| {
                        if i + 1 == n {
                            hi
                        } else {
                            lo + long * (f64::from(i) / f64::from(n - 1))
                        }
                    };
                    let mut knots = vec![lo];
                    knots.extend((0..n).map(at));
                    knots.push(hi);
                    let poles = (0..n).map(|i| curve.point(at(i))).map(|p| [p.x, p.y]);
                    let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
                    let spline = scx_nurbs::NurbsCurve::new(knots, poles.collect(), None).unwrap();
                    *curve = scx_curve::Curve2::Nurbs(std::sync::Arc::new(spline));
                }
            });
            let run = |stop: &Stop, budget: &mut Budget| {
                // a body no reader has filled anything of
                let mut body = draft.clone().finish(&doc).map_err(|u| u.cause).unwrap().0;
                body.shed_cells();
                let mut scratch = Scratch::new();
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                ledges(&body, &asks, budget, cx)
            };
            let stop = Stop::new();
            let mut all = Budget::unlimited();
            assert!(run(&stop, &mut all).unwrap().contains(&foot), "{n}");
            assert!(all.used() >= 4 * u64::from(n), "{n}: {}", all.used());
            for limit in [0, 1, u64::from(n), all.used() / 2, all.used() - 1] {
                let cut = run(&stop, &mut Budget::new(limit)).unwrap_err();
                assert_eq!(cut.kind(), ErrorKind::Exhausted, "{n}: {limit}");
            }
            // the trims themselves: a grant one short of them, and a stop
            let body = draft.clone().finish(&doc).map_err(|u| u.cause).unwrap().0;
            let mut trims = Budget::unlimited();
            trims_paid(&body, floor, &mut trims, &stop).unwrap();
            let acc = Accuracy::new(doc.resolution().approx()).unwrap();
            let plane = |stop: &Stop, grant: u64| {
                let mut body = body.clone();
                body.shed_cells();
                let mut scratch = Scratch::new();
                let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
                plane_of(&body, floor, acc, &mut Budget::new(grant), &cx)
            };
            let cut = plane(&stop, trims.used() - 1).unwrap_err();
            assert_eq!(cut.kind(), ErrorKind::Exhausted, "{n}");
            stop.set();
            let halted = plane(&stop, u64::MAX).unwrap_err();
            assert_eq!(halted.kind(), ErrorKind::Cancelled, "{n}");
        }
    }
}
