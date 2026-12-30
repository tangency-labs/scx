// Written for solidcorex. Apache-2.0.
//! Whether the stock behind a wall that ends an edge shuts the straight run-on in (row `PF12622`, Brett D166,
//! D168): told on the part as given, for the size asked, before anything is built.
//!
//! The run-on's section goes on outwards past the plane of the face the wall stands on, and may only come out
//! there through a side seen from outside: at a step to a wider part, the side of that part. Between the end and
//! that place all that it takes of the wall is one piece of the wall's face, so the faces across the edges round
//! that piece are met on every such run-on, whatever stands farther back. Where one of them is no such side, a
//! window's back, or stands out before the wall, a window's sill, [`crate::straight_on`] always refuses.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, Vertex, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

use super::InsertError;
use crate::carry_on::{Cut, Kind, RunOut, one, one_apart, wedge_on_planes};
use crate::error::{PlanError, TraceError};
use crate::flat::{Flats, Halt, pay_boundary};
use crate::on_edge::edges_paid;
use crate::opening::pay;
use crate::outline::line_edge_paid;
use crate::plan::{Bend, Character};
use crate::straight_on::{OUT, far_rim, rest_on};
use crate::{BlendAsk, Size};

/// The outer side of the section's bound over one face of the pick.
struct Past {
    /// A point of the bound, on the face, and the unit way from it into what is taken.
    contact: Point3,
    in_cut: Vec3,
    /// The outward unit normal of the face.
    out: Vec3,
    tol: f64,
}

impl Past {
    /// That bound of `cut` over its face `side`.
    fn of(cut: &RunOut, side: usize, tol: f64) -> Option<Self> {
        let at = |c: [f64; 2]| cut.x * c[0] + cut.y * c[1];
        let (contacts, chord) = match cut.section {
            Cut::Triangle([_, a, b]) => ([at(a), at(b)], true),
            Cut::Round { t0, t1, .. } => ([at(t0), at(t1)], false),
        };
        let contact = *contacts.get(side)?;
        let in_cut = if chord {
            let along = Vec3::from((contacts[1] - contacts[0]).normalized()?);
            along * contact.dot(along) - contact
        } else {
            -contact
        };
        Some(Self {
            contact: cut.origin + contact,
            in_cut: Vec3::from(in_cut.normalized()?),
            out: *cut.normals.get(side)?,
            tol,
        })
    }

    /// How far inside the cut's bound `p` lies.
    fn inside(&self, p: Point3) -> f64 {
        (p - self.contact).dot(self.in_cut)
    }

    /// Whether `p` lies in the cut, out past the face's plane.
    fn takes(&self, p: Point3) -> bool {
        self.inside(p) > self.tol && (p - self.contact).dot(self.out) > self.tol
    }
}

/// Whether every straight run-on of `ask` past the end `vertex` of `edge` is refused for the wall that stands there
/// square on `face`, one of the edge's, its `foot` leaving that end: a section none is built with, or stock behind
/// the wall that lets it out through no outer side. Anything not read, a curved wall or outline with it, is no such
/// proof: `false`, and the run-on itself answers.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF12622: only at an end on a square wall: the wall's edges once, and the faces across those in the cut
pub(super) fn shut_in(
    body: &Brep,
    ask: &BlendAsk,
    end: (EdgeId, VertexId),
    on: (FaceId, EdgeId),
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    told(body, ask, end, on, flats, budget, cx).or_else(|cause| not_read(cause).map(|()| false))
}

/// [`shut_in`], a reading that is refused being an error still.
fn told(
    body: &Brep,
    ask: &BlendAsk,
    (edge, vertex): (EdgeId, VertexId),
    (face, foot): (FaceId, EdgeId),
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let kind = match (&ask.size, ask.section) {
        (Size::Radius(_), Section::Circle) => Kind::Round,
        (Size::Chamfer(_), Section::Chord) => Kind::Chamfer,
        _ => return Ok(true),
    };
    let mut across = |x: EdgeId| face_on(body, x, |g| g != face, budget, cx.stop);
    let (Some(wall), Some(other)) = (across(foot)?, across(edge)?) else {
        return Ok(false);
    };
    let mut with = Vec::new();
    for f in [face, other] {
        let Some(p) = plane_of(body, f, flats, budget, cx)? else {
            return Ok(false);
        };
        with.push((f, Surface::Plane(p)));
    }
    let size = ask.size.scale().mm();
    let Some(w) = wedge_on_planes(body, edge, size, &with, budget, cx)? else {
        return Ok(false);
    };
    let laid = match kind {
        Kind::Round => one(&w, kind, size),
        Kind::Chamfer => {
            crate::round_into_wall::backs_of(&w, &ask.size).and_then(|backs| one_apart(&w, backs))
        }
    };
    let Some(cut) = laid else {
        return Ok(false);
    };
    // a round may rest on a face's far edge, where that is to be kept, and have its contact there: shut in both ways
    let mut cuts = vec![cut];
    if kind == Kind::Round
        && let Some(rim) = far_rim(body, &cut, (w.end - w.start).length(), size, budget, cx)?
    {
        let mut kept = cut;
        // (with no such ball the run-on is refused)
        if rest_on(body, &mut kept, rim, size).is_some() {
            cuts.push(kept);
        }
    }
    let (Some(end), Some(foot_edge)) = (body.vertex(vertex), body.edge(foot)) else {
        return Ok(false);
    };
    let far_end = if foot_edge.start().id() == vertex {
        foot_edge.end()
    } else {
        foot_edge.start()
    };
    let away = if vertex == w.vertices[0] {
        -w.along
    } else {
        w.along
    };
    let ends = [end, far_end].map(Vertex::accuracy);
    let read = foot_edge
        .accuracy()
        .into_iter()
        .chain(ends.into_iter().flatten());
    let within = read.fold(tol, |m, r| m.max(r.acc.length().mm()));
    for cut in &cuts {
        let side = cut.faces.iter().position(|f| *f == face);
        let Some(past) = side.and_then(|side| Past::of(cut, side, tol)) else {
            return Ok(false);
        };
        let walk = Walk {
            body,
            wall,
            own: [face, other],
            past: &past,
            away,
            end: end.point(),
            margin: 4.0 * within,
            size,
        };
        // from the end the other way round, whatever the wall's shape, and up from the foot
        let shut = walk.round((wall, vertex), foot, budget, cx)?
            || walk.up((foot, far_end), flats, budget, cx)?;
        if !shut {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The walk round the piece of the wall's face that the cut takes past the plane of the pick's face.
struct Walk<'a> {
    body: &'a Brep,
    wall: FaceId,
    /// The pick's own faces.
    own: [FaceId; 2],
    past: &'a Past,
    /// The unit way the run-on goes.
    away: Vec3,
    /// The end it goes from.
    end: Point3,
    /// How far off its plane something stands before it or after it.
    margin: f64,
    size: f64,
}

/// `Ok` for a reading that `cause` says was not had; a spent budget or a stop is the operation's own.
fn not_read(cause: InsertError) -> Result<(), InsertError> {
    match cause {
        InsertError::Plan(
            PlanError::Exhausted(x)
            | PlanError::Read {
                cause: TraceError::Exhausted(x),
                ..
            },
        ) => Err(x.into()),
        InsertError::Plan(
            PlanError::Stopped
            | PlanError::Read {
                cause: TraceError::Stopped,
                ..
            },
        ) => Err(InsertError::Stopped),
        e if matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled) => Err(e),
        _ => Ok(()),
    }
}

/// The first face on the edge `x` that `is` says is meant, each use of the edge paid for before it is read.
fn face_on(
    body: &Brep,
    x: EdgeId,
    is: impl Fn(FaceId) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, Halt> {
    for fin in body.edge(x).iter().flat_map(|e| e.fins()) {
        pay(budget, stop)?;
        if is(fin.face) {
            return Ok(Some(fin.face));
        }
    }
    Ok(None)
}

/// The plane the face `f` is ([`Flats::plane`]), a net's boundary paid for before its box is made of it.
fn plane_of(
    body: &Brep,
    f: FaceId,
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Plane>, InsertError> {
    if let Some(face) = body.face(f)
        && matches!(face.surface(), Surface::Nurbs(_))
    {
        pay_boundary(face, budget, cx.stop)?;
    }
    flats.plane(body, f, 0, budget, cx)
}

/// The ends of the edge `x` where it is a straight one, a spline's poles paid for as they are read.
fn straight(
    body: &Brep,
    x: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point3; 2]>, Halt> {
    let line = line_edge_paid(body, x, || pay(budget, stop))?;
    Ok(line.map(|(_, ends)| ends))
}

/// What the face across an edge of the wall is to a run-on that takes some of the edge.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Across {
    /// A side it may come out through, or the pick's own face.
    Out,
    /// Neither, on a corner of the stock, or one that stands out before the end: it is refused.
    Shuts,
    /// The stock goes on past the edge, or the edge is not read.
    Open,
}

impl Walk<'_> {
    /// Whether the run-on is shut in, told from the `foot` of a flat wall as far as the cut goes along it.
    fn up(
        &self,
        (foot, far_end): (EdgeId, Vertex<'_>),
        flats: &mut Flats,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let past = self.past;
        let Some(plane) = plane_of(self.body, self.wall, flats, budget, cx)? else {
            return Ok(false);
        };
        if straight(self.body, foot, budget, cx.stop)?.is_none() {
            return Ok(false);
        }
        let (from, to) = (self.end, far_end.point());
        let (a, b) = (past.inside(from), past.inside(to));
        if a <= past.tol {
            return Ok(false);
        }
        // all of it, or to where the cut's bound crosses it
        let all = b > past.tol;
        let leaves = if all {
            to
        } else {
            from + (to - from) * (a / (a - b))
        };
        // a wall aslant to the edge faces the run-on, before the end or after it, and is no outer side
        if (leaves - from).dot(self.away).abs() > self.margin {
            return Ok(true);
        }
        if all {
            // the piece goes on round the wall from the foot's far end
            return self.round((self.wall, far_end.id()), foot, budget, cx);
        }
        let Some(up) = past.in_cut.cross(plane.frame().z().into()).normalized() else {
            return Ok(false);
        };
        let up = Vec3::from(up);
        let up = if up.dot(past.out) < 0.0 { -up } else { up };
        self.over(leaves, up, foot, budget, cx)
    }

    /// Whether the piece is shut in, told from the point `at` of the foot where the cut's bound leaves it `up` the
    /// wall: from the first edge met. Where the wall is in several faces of one plane it goes on in the next.
    fn over(
        &self,
        mut at: Point3,
        up: Vec3,
        foot: EdgeId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let past = self.past;
        let out = |p: Point3| (p - past.contact).dot(past.out);
        let (mut wall, mut last, mut seen) = (self.wall, foot, BTreeSet::new());
        while seen.insert(wall) {
            let mut first: Option<(f64, Point3, EdgeId, VertexId)> = None;
            for x in edges_paid(self.body, wall, budget, cx.stop)? {
                if x == last {
                    continue;
                }
                let ends = straight(self.body, x, budget, cx.stop)?;
                let (Some(ends), Some(e)) = (ends, self.body.edge(x)) else {
                    return Ok(false);
                };
                let [a, b] = ends.map(|p| past.inside(p));
                if (a > past.tol) == (b > past.tol) {
                    continue;
                }
                let p = ends[0] + (ends[1] - ends[0]) * (a / (a - b)).clamp(0.0, 1.0);
                let far = (p - at).dot(up);
                let within = if a > b { e.start().id() } else { e.end().id() };
                if far > -past.tol && first.is_none_or(|(d, ..)| far < d) {
                    first = Some((far, p, x, within));
                }
            }
            let Some((_, p, x, within)) = first else {
                return Ok(false);
            };
            let next = self.next(x, wall, budget, cx.stop)?;
            if let Some(g) = next
                && self.bend(x, budget, cx)? == Some(Character::Smooth)
            {
                // (round a bend the bound is no line)
                let turns = [wall, g].map(|f| self.body.face(f).map(scx_brep::Face::surface));
                let [Some(Surface::Plane(a)), Some(Surface::Plane(b))] = turns else {
                    return Ok(false);
                };
                let [a, b] = [a, b].map(|p| Vec3::from(p.frame().z()));
                if a.cross(b).length() > OUT {
                    return Ok(false);
                }
                (at, wall, last) = (p, g, x);
                continue;
            }
            let some = self
                .body
                .vertex(within)
                .is_some_and(|v| past.takes(v.point()));
            if !some && out(p) <= past.tol {
                return Ok(false);
            }
            return match self.across(x, wall, [within; 2], budget, cx)? {
                Across::Shuts => Ok(true),
                Across::Open => Ok(false),
                Across::Out => self.round((wall, within), x, budget, cx),
            };
        }
        Ok(false)
    }

    /// The face across `x` from `wall`, but one of the pick's own.
    fn next(
        &self,
        x: EdgeId,
        wall: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, Halt> {
        let is = |f| f != wall && !self.own.contains(&f);
        face_on(self.body, x, is, budget, stop)
    }

    /// Whether the piece is shut in, told from the corner `at` of the face `wall` in the cut on, away from its edge `last`: over
    /// a smooth edge the wall goes on in the next face, as where a window's corner is rounded.
    fn round(
        &self,
        (mut wall, mut at): (FaceId, VertexId),
        mut last: EdgeId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let mut seen = BTreeSet::new();
        loop {
            let Some(corner) = self.body.vertex(at) else {
                return Ok(false);
            };
            let mut next = None;
            for x in corner.edges() {
                pay(budget, cx.stop)?;
                if x.id() != last
                    && face_on(self.body, x.id(), |f| f == wall, budget, cx.stop)?.is_some()
                {
                    if next.is_some() {
                        return Ok(false);
                    }
                    next = Some(x);
                }
            }
            let Some(e) = next else {
                return Ok(false);
            };
            if !seen.insert((e.id(), wall)) {
                return Ok(false);
            }
            if let Some(g) = self.next(e.id(), wall, budget, cx.stop)?
                && self.bend(e.id(), budget, cx)? == Some(Character::Smooth)
            {
                (wall, last) = (g, e.id());
                continue;
            }
            let far = if e.start().id() == at {
                e.end()
            } else {
                e.start()
            };
            // (an edge along the pick's face takes nothing past it)
            if !self.past.takes(corner.point()) && !self.past.takes(far.point()) {
                return Ok(false);
            }
            match self.across(e.id(), wall, [at, far.id()], budget, cx)? {
                Across::Shuts => return Ok(true),
                Across::Open => return Ok(false),
                Across::Out => {}
            }
            if !self.past.takes(far.point()) {
                return Ok(false);
            }
            if self.stands_before(far.point()) {
                return Ok(true);
            }
            (at, last) = (far.id(), e.id());
        }
    }

    /// How the edge `x` bends; `None` where that is not read, or it has not two faces.
    fn bend(
        &self,
        x: EdgeId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Character>, InsertError> {
        if self.body.edge(x).is_none_or(|e| e.fins().len() != 2) {
            return Ok(None);
        }
        match crate::plan::character(self.body, x, self.size, budget, cx.stop) {
            Ok(bend) => Ok(Some(bend)),
            Err(e) => not_read(InsertError::Plan(e)).map(|()| None),
        }
    }

    /// Whether `p` lies before the end the run-on goes from.
    fn stands_before(&self, p: Point3) -> bool {
        (p - self.end).dot(self.away) < -self.margin
    }

    /// Whether the face `f`, which stands on the wall, stands out before the end inside the cut: one of its straight
    /// edges from `corner`, a corner of the wall in the cut, goes that way.
    fn before(
        &self,
        f: FaceId,
        x: EdgeId,
        corner: VertexId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let past = self.past;
        let Some(corner) = self.body.vertex(corner) else {
            return Ok(false);
        };
        let c = corner.point();
        if !past.takes(c) {
            return Ok(false);
        }
        for e in corner.edges() {
            pay(budget, cx.stop)?;
            if e.id() == x || face_on(self.body, e.id(), |g| g == f, budget, cx.stop)?.is_none() {
                continue;
            }
            if straight(self.body, e.id(), budget, cx.stop)?.is_none() {
                continue;
            }
            let far = if e.start().id() == corner.id() {
                e.end().point()
            } else {
                e.start().point()
            };
            // as far as the cut goes along it
            let mut t = 1.0_f64;
            let out = |p: Point3| (p - past.contact).dot(past.out);
            for (a, b) in [(past.inside(c), past.inside(far)), (out(c), out(far))] {
                if b <= past.tol {
                    t = t.min((a - past.tol) / (a - b));
                }
            }
            if self.stands_before(c + (far - c) * t) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The face across the edge `x` of the wall, as [`crate::straight_on`] reads a side past the end: `corners`
    /// those of its ends to ask whether it stands out before it.
    fn across(
        &self,
        x: EdgeId,
        wall: FaceId,
        corners: [VertexId; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Across, InsertError> {
        let Some(e) = self.body.edge(x) else {
            return Ok(Across::Open);
        };
        if face_on(self.body, x, |f| self.own.contains(&f), budget, cx.stop)?.is_some() {
            return Ok(Across::Out);
        }
        let EdgeShape::Curve { interval, .. } = e.shape() else {
            return Ok(Across::Open);
        };
        if e.fins().len() != 2 {
            return Ok(Across::Open);
        }
        let curved = straight(self.body, x, budget, cx.stop)?.is_none();
        match self.bend(x, budget, cx)? {
            Some(Character::Sharp(Bend::Convex)) => {}
            Some(Character::Sharp(Bend::Concave)) => {
                // (two uses, paid for above)
                for f in e.fins().map(|fin| fin.face).filter(|f| *f != wall) {
                    // (what a curved edge does on its way to its other end is not asked)
                    let near = if curved { 1 } else { 2 };
                    for corner in corners.into_iter().take(near) {
                        if self.before(f, x, corner, budget, cx)? {
                            return Ok(Across::Shuts);
                        }
                    }
                }
                return Ok(Across::Open);
            }
            _ => return Ok(Across::Open),
        }
        // (along a curved edge the face across turns)
        if curved {
            return Ok(Across::Open);
        }
        let read = crate::chain::read(self.body, x, interval.mid(), budget, cx.stop);
        let read = match read {
            Ok(read) => read,
            Err(cause) => {
                let cause = InsertError::Plan(PlanError::Read { edge: x, cause });
                return not_read(cause).map(|()| Across::Open);
            }
        };
        let normal = read
            .faces
            .into_iter()
            .zip(read.n)
            .find(|(f, _)| *f != wall)
            .and_then(|(f, n)| crate::chain::outward(self.body, f, n));
        let Some(n) = normal else {
            return Ok(Across::Open);
        };
        let out = n.dot(self.past.out);
        Ok(if out >= -OUT && (out > OUT || n.dot(self.away) > OUT) {
            Across::Out
        } else {
            Across::Shuts
        })
    }
}
