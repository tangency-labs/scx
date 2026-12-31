// Written for solidcorex. Apache-2.0.
//! A rail that comes to a turn before it leaves its face (row `PF12542`).
//!
//! **The case.** Two picked edges of a flat face meet at a corner with one sharp edge more, as at a
//! corner of a recess's rim. The trace runs each rail on past the corner until it leaves the face.
//! Beside a rounded wall foot it leaves over the smooth edge where the round begins, and such a
//! crossing is a double root: the rail touches the surface across, and the leave is not settled.
//! But the turn ends both rails where they cross, on the face, short of that edge. So what the rail
//! meets further on is none of the blend's, however near the corner it lies.
//!
//! **The rule** ([`turns_first`]). The rail of one round comes to the other's rail before the point
//! `q` where it leaves exactly where that other rail stands between the rail's foot beside the
//! corner and `q`. On the shared plane the other round's rail lies on its edge's own line or circle
//! moved by its setback, so this is one signed distance, read at the two points: they lie on two
//! sides of the setback. So the rail crosses that line or circle between them, once or, a circle, an
//! odd number of times; not that the crossing is on the other rail as trimmed at its far end. No size
//! is compared with the room past the corner.
//!
//! **The first departure.** `q` is where the trace, marching out along the rail, first finds it off the
//! face ([`crate::TraceEnd::Boundary`]). A rail that leaves and comes back is judged where it leaves,
//! and only a `q` past the rail's foot beside the corner is asked about: one before it stands.
//!
//! **A ball turning about the corner.** Where the shared face turns in at the corner (a recess's), and
//! both walls stand square on it, their common edge does too, and one ball that rounds both edges
//! turns about it: its contact there is the circle about the corner, and each rail ends at its own foot
//! beside it, short of where the two lines would cross. A leave behind that foot then comes after the
//! turn, if the edge it crosses keeps clear of that circle. A wall that leans gives no such circle, nor
//! do two radii, though the setbacks be equal (radii 1/√3 and 1 at 60 and 90 degrees both have 1).
//! A chamfer is mitred, and reaches where the lines cross; so is a round where that turn is asked for, or
//! the ball's is not built. The plan does not know which it will be. It leaves such a crossing unsettled
//! and says where it hangs on the ball ([`BallTurn`]); the insert settles it where that corner is made.
//!
//! **At the room itself** the other rail lies on the smooth edge and the leave on both; a leave
//! within the body's zone of the rail counts as past it.
//!
//! **Read** where the shared face is a plane, and the other edge is a line between two planes or
//! a circle of a cylinder square to it, and the other size is no law. A leave at any other
//! turn stays as it was. Every read is paid, and a spent budget or a stop is an error, never a "no".

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::fill_past_rim::{Ruling, SQUARE};
use crate::opening::pay;
use crate::plan::Bend;
use crate::round_into_wall::leaving;
use crate::{BlendAsk, Leave, Run, Size, TraceError};

/// The curve a picked edge of a plane face lies on, carried on past the edge's ends.
enum Along {
    /// A point of the line, and the unit direction in the plane, square to it, into the face.
    Line(Point3, Vec3),
    /// The circle's centre and radius, and whether the face lies outside it.
    Circle(Point3, f64, bool),
}

impl Along {
    /// How far `p`, a point of the plane, lies from the curve, to the face's side positive.
    fn off(&self, p: Point3) -> f64 {
        match *self {
            Self::Line(at, into) => (p - at).dot(into),
            Self::Circle(centre, radius, outside) => {
                let d = (p - centre).length() - radius;
                if outside { d } else { -d }
            }
        }
    }

    /// The unit direction into the face at `p`, a point of the curve.
    fn inward(&self, p: Point3) -> Option<Vec3> {
        match *self {
            Self::Line(_, into) => Some(into),
            Self::Circle(centre, _, outside) => {
                let out = Vec3::from((p - centre).normalized()?);
                Some(if outside { out } else { -out })
            }
        }
    }

    /// The point `back` into the face from `p`, a point of the curve.
    fn foot(&self, p: Point3, back: f64) -> Option<Point3> {
        Some(match *self {
            Self::Line(_, into) => p + into * back,
            Self::Circle(centre, _, outside) => {
                let out = Vec3::from((p - centre).normalized()?);
                p + out * if outside { back } else { -back }
            }
        })
    }
}

/// The picked edges of a blend, by edge and by vertex, as the plan holds them.
#[derive(Clone, Copy)]
pub(crate) struct Picks<'a> {
    pub(crate) asks: &'a [BlendAsk],
    /// The ask of each picked edge.
    pub(crate) ask_of: &'a BTreeMap<EdgeId, usize>,
    /// The picked edges at each vertex.
    pub(crate) at: &'a BTreeMap<VertexId, Vec<EdgeId>>,
    pub(crate) bend_of: &'a BTreeMap<EdgeId, Bend>,
}

impl Picks<'_> {
    /// The two picked edges at `v` where they and one edge more are all that meet there. No more than
    /// four edges are looked at.
    pub(crate) fn turn(&self, body: &Brep, v: VertexId) -> Option<[EdgeId; 2]> {
        let &[a, b] = self.at.get(&v)?.as_slice() else {
            return None;
        };
        (body.vertex(v)?.edges().take(4).count() == 3).then_some([a, b])
    }

    fn ask(&self, e: EdgeId) -> Option<&BlendAsk> {
        self.asks.get(*self.ask_of.get(&e)?)
    }
}

/// The contact line of a picked edge's blend on a plane face beside a corner.
struct Contact {
    /// The edge's own line or circle.
    along: Along,
    /// How far from it, into the face, the contact line runs.
    back: f64,
    /// Whether the edge's other face stands square on the plane.
    square: bool,
    /// The end of the edge away from the corner.
    far: Point3,
    /// The ball's radius, of a round of one radius along a convex edge.
    ball: Option<f64>,
}

/// The contact line on the plane face `on` of the blend of the picked edge `e`, beside its end `v`.
/// `None` where it is not read (the module docs).
fn contact(
    body: &Brep,
    (e, on, v): (EdgeId, FaceId, VertexId),
    picks: &Picks<'_>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<Contact>, TraceError> {
    pay(budget, stop).map_err(halted)?;
    let (Some(edge), Some(ask), Some(&bend)) = (body.edge(e), picks.ask(e), picks.bend_of.get(&e))
    else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    // (a line's walk along its poles is the only read here that grows with the part)
    let tol = body.resolution().approx().mm();
    let straight = curve.line_within_paid(*interval, tol, || pay(budget, stop));
    let straight = straight.map_err(halted)?.is_some();
    let read = || {
        let up = crate::runout::outward(body, on)?;
        let corner = body.vertex(v)?.point();
        let concave = bend == Bend::Concave;
        let mut fins = edge.fins().map(|f| f.face);
        let faces = [fins.next()?, fins.next()?];
        if fins.next().is_some() || !faces.contains(&on) {
            return None;
        }
        let [first, second] = faces;
        let wall = if first == on { second } else { first };
        // the direction into a face, from an edge along `t`: against the other's outward normal at a
        // convex edge, along it at a concave one
        let into = |n: Vec3, t: Vec3, other: Vec3| {
            let across = Vec3::from(n.cross(t).normalized()?);
            Some(if (across.dot(other) > 0.0) == concave {
                across
            } else {
                -across
            })
        };
        let (along, angle, square) = match Ruling::of(body.face(wall)?.surface())? {
            Ruling::Plane { .. } if straight => {
                let t = edge.end().point() - edge.start().point();
                let out = crate::runout::outward(body, wall)?;
                let (here, there) = (into(up, t, out)?, into(out, t, up)?);
                let cos = here.dot(there).clamp(-1.0, 1.0);
                let along = Along::Line(corner, here);
                (along, fmath::acos(cos), cos.abs() <= SQUARE)
            }
            Ruling::Axis { axis, .. } if axis.cross(up).length() <= SQUARE => {
                let Curve::Circle(c) = curve else {
                    return None;
                };
                let toward = scx_bodyq::cylinder_face(body, wall)
                    .ok()?
                    .material_toward_axis;
                // the wall's outward normal leads out where its material lies toward the axis
                let outside = toward == concave;
                let along = Along::Circle(c.frame().origin(), c.radius().mm(), outside);
                (along, std::f64::consts::FRAC_PI_2, true)
            }
            _ => return None,
        };
        let [on_first, on_second] = match &ask.size {
            Size::Radius(r) => [r.mm() / fmath::tan(0.5 * angle); 2],
            Size::Law(_) => return None,
            size => size.setbacks(e, faces, angle).ok()??,
        };
        let back = if first == on { on_first } else { on_second };
        let ball = match (&ask.size, ask.section) {
            (Size::Radius(r), Section::Circle) if bend == Bend::Convex => Some(r.mm()),
            _ => None,
        };
        let far = if edge.start().id() == v {
            edge.end().point()
        } else {
            edge.start().point()
        };
        (back.is_finite() && back > 0.0).then_some(Contact {
            along,
            back,
            square,
            far,
            ball,
        })
    };
    Ok(read())
}

const fn halted(h: crate::flat::Halt) -> TraceError {
    match h {
        crate::flat::Halt::Exhausted(x) => TraceError::Exhausted(x),
        crate::flat::Halt::Stopped => TraceError::Stopped,
    }
}

/// Whether one ball rounds both edges and turns about the edge their walls share: both convex, of one
/// radius to `zone`, both walls square on the plane, so that shared edge is too.
fn ball_turns([a, b]: [&Contact; 2], zone: f64) -> bool {
    let one = matches!((a.ball, b.ball), (Some(a), Some(b)) if (a - b).abs() <= zone);
    one && a.square && b.square
}

/// Whether the line or circle the edge `e` lies on keeps farther than `room` from `p` everywhere, by the
/// resolution or more. Nearer, the face between would close to a point there. `false` for any other
/// curve.
fn clear_of(
    body: &Brep,
    e: EdgeId,
    p: Point3,
    room: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let tol = body.resolution().approx().mm();
    let Some(edge) = body.edge(e) else {
        return Ok(false);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(false);
    };
    // a net taken for a line may bend from its chord by this much, which the room must hold too
    let bend = match curve {
        Curve::Nurbs(_) => STRAIGHT * tol,
        _ => 0.0,
    };
    let line = curve.line_within_paid(*interval, STRAIGHT * tol, || pay(budget, stop));
    let far = if line.map_err(halted)?.is_some() {
        let (a, z) = (edge.start().point(), edge.end().point());
        let way = (z - a).normalized().map(Vec3::from);
        way.map(|way| (p - a).cross(way).length())
    } else if let Curve::Circle(c) = curve {
        // within the circle's plane: what `p` lies off it only adds to the distance
        let (from, axis) = (p - c.frame().origin(), c.frame().z().as_vec());
        let within = from - axis * from.dot(axis);
        Some((within.length() - c.radius().mm()).abs())
    } else {
        None
    };
    // (the distance is a difference of coordinates: it is known to their own rounding, no better)
    let size = [p.x, p.y, p.z, room]
        .into_iter()
        .fold(1.0, |m: f64, x| m.max(x.abs()));
    let rounding = 16.0 * f64::EPSILON * size;
    Ok(far.is_some_and(|d| d - room >= tol + bend - rounding))
}

/// The share of the resolution an edge's net may bend from its chord and be read as a line.
const STRAIGHT: f64 = 1e-3;

/// A run with a leave that comes after the turn at `vertex` only if the ball turns there.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct BallTurn {
    pub(crate) chain: usize,
    pub(crate) run: usize,
    pub(crate) vertex: VertexId,
}

/// Whether a rail's leave comes after the turn at its end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Turned {
    /// It does not, or that is not read.
    No,
    /// It does if the corner made there is the ball's ([`BallTurn`]).
    ByBall,
    /// It does: the rail comes to the other's first.
    Yes,
}

/// Whether the rail of `run` that leaves its face at `l`, toward the run's end `v`, comes to the rail of
/// the other blend asked at `v` before it (the module docs). `No` where `v` is no turn of two
/// asked edges and one more, where the two run on smoothly into each other, or the other rail is not read.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn turns_first(
    body: &Brep,
    picks: &Picks<'_>,
    run: &Run,
    l: &Leave,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Turned, TraceError> {
    pay(budget, stop).map_err(halted)?;
    let Some([a, b]) = picks.turn(body, v) else {
        return Ok(Turned::No);
    };
    let mine = run.at_vertex(body, v);
    let other = if mine == a { b } else { a };
    // (edges that run on smoothly into each other make one rail, and no turn)
    if ![a, b].contains(&mine)
        || run.covers(other)
        || crate::plan::continues_at(body, mine, other, v)
    {
        return Ok(Turned::No);
    }
    let on = run.faces().get(l.rail()).copied();
    let corner = body.vertex(v).map(scx_brep::Vertex::point);
    let (Some(on), Some(corner), Some(own_way)) = (on, corner, leaving(body, mine, v)) else {
        return Ok(Turned::No);
    };
    let Some(own) = contact(body, (mine, on, v), picks, (budget, stop))? else {
        return Ok(Turned::No);
    };
    let zone = body.resolution().zone().mm();
    // the rail's own foot beside the corner; what leaves the face before it leaves before the turn
    let Some(from) = own.along.foot(corner, own.back) else {
        return Ok(Turned::No);
    };
    if (l.point() - from).dot(own_way) >= zone {
        return Ok(Turned::No);
    }
    let Some(its) = contact(body, (other, on, v), picks, (budget, stop))? else {
        return Ok(Turned::No);
    };
    let off = |p: Point3| its.along.off(p) - its.back;
    let (here, there) = (off(from), off(l.point()));
    let crossed = if here <= 0.0 {
        there >= -zone
    } else {
        // the crossing stands beside the other edge itself, not past its far end
        match its.along {
            Along::Line(..) if there <= zone => {
                let at = from + (l.point() - from) * (here / (here - there.min(0.0)));
                (at - its.far).dot(corner - its.far) >= 0.0
            }
            _ => false,
        }
    };
    if crossed {
        return Ok(Turned::Yes);
    }
    // the ball turning about the corner: both rails end beside it, at their own feet
    let turned_in = its
        .along
        .inward(corner)
        .is_some_and(|into| own_way.dot(into) < -SQUARE);
    let by_ball = turned_in
        && ball_turns([&own, &its], zone)
        && clear_of(body, l.edge(), corner, its.back, budget, stop)?;
    Ok(if by_ball { Turned::ByBall } else { Turned::No })
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::Segment;
    use scx_testkit::bodies::made;

    /// A block 10 deep whose top meets its side at `degrees` in the material, and the contacts on the top
    /// of rounds of `radii` of its edges with the side and with the end, square to it.
    fn contacts(degrees: f64, radii: [f64; 2]) -> [Contact; 2] {
        let doc = Document::default();
        let (s, c) = (
            fmath::sin(degrees.to_radians()),
            fmath::cos(degrees.to_radians()),
        );
        // the outline in x and y, the top along x at y 0
        let ring = [
            [0.0, 0.0],
            [20.0 * c, -20.0 * s],
            [40.0, -20.0 * s],
            [40.0, 0.0],
        ];
        let p = |i: usize| {
            let q = ring.get(i % 4).unwrap();
            Point2::new(q[0], q[1])
        };
        let outer = (0..4).map(|i| Segment::line(p(i), p(i + 1))).collect();
        let region = scx_planar::Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        let body = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let near = |p: Point3, q: [f64; 3]| p.distance(Point3::from_array(q)) < 1e-9;
        let v = body
            .vertices()
            .find(|v| near(v.point(), [0.0; 3]))
            .unwrap()
            .id();
        let to = |q: [f64; 3]| {
            let mut at = body.vertex(v).unwrap().edges();
            at.find(|e| [e.start(), e.end()].iter().any(|v| near(v.point(), q)))
                .unwrap()
                .id()
        };
        let edges = [to([0.0, 0.0, 10.0]), to([40.0, 0.0, 0.0])];
        let ask = |i: usize| BlendAsk {
            edges: vec![edges[i]],
            size: Size::Radius(Length::from_mm(radii[i])),
            section: Section::Circle,
        };
        let picks = Picks {
            asks: &[ask(0), ask(1)],
            ask_of: &BTreeMap::from([(edges[0], 0), (edges[1], 1)]),
            at: &BTreeMap::from([(v, edges.to_vec())]),
            bend_of: &edges.map(|e| (e, Bend::Convex)).into(),
        };
        let top = body
            .faces()
            .map(scx_brep::Face::id)
            .find(|&f| crate::runout::outward(&body, f).is_some_and(|n| n.y > 0.9))
            .unwrap();
        assert_eq!(picks.turn(&body, v).map(|e| e.len()), Some(2));
        edges.map(|e| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let read = contact(&body, (e, top, v), &picks, (&mut budget, &stop));
            let short = contact(&body, (e, top, v), &picks, (&mut Budget::new(0), &stop));
            assert!(matches!(short, Err(TraceError::Exhausted(_))));
            read.unwrap().unwrap()
        })
    }

    /// t2's 1412C: rounds of 1/√3 and 1 where the material holds 60 and 90 degrees both reach 1 onto the
    /// top, and are no one ball. Nor is one radius beside a wall that leans.
    #[test]
    fn equal_setbacks_are_no_one_ball() {
        let turns = |degrees: f64, radii: [f64; 2]| {
            let [a, b] = contacts(degrees, radii);
            (ball_turns([&a, &b], 1e-6), (a.back - b.back).abs() < 1e-12)
        };
        let third = 1.0 / 3.0_f64.sqrt();
        assert_eq!(turns(60.0, [third, 1.0]), (false, true));
        assert_eq!(turns(60.0, [1.0, 1.0]), (false, false));
        assert_eq!(turns(90.0, [1.0, 1.0]), (true, true));
        assert_eq!(turns(90.0, [0.9, 1.0]), (false, false));
    }
}
