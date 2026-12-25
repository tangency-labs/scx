// Written for solidcorex. Apache-2.0.
//! Where a ball's own seam at a corner is no edge of it (rows `PF7447`, `PF7490`).
//!
//! The seam of a ball's face runs from the face's boundary to a pole, with the face on both its
//! sides. A round's rail crosses it as it crosses any edge, and it is left where it is, but in three
//! places, all read from the body before anything is drawn:
//!
//! - **The corner is itself on a pole** ([`at_pole`]). Every meridian ends there, so the seam has no
//!   direction of its own to be crossed in: the same corner has it along one of its edges, or
//!   between two, or out over the ball, as the chart was laid.
//! - **The pole it runs to is inside the band** one round takes off the ball, at a vertex where the
//!   ball's boundary runs on smoothly and both its edges there are that round's ([`in_band`]). The
//!   rail passes beyond the pole and never meets the seam. A closed edge's vertex has the same rule
//!   ([`crate::short_seam`], the pin's `seams_short_of_rails`).
//! - **The seam runs on along an asked arc**, both on one stored circle ([`along`]). The rail runs
//!   beside the two and does not cross them. A seam near that circle and not on it is crossed.
//!
//! There the corner reads its edges without the seam ([`parted`]). The blend is built so, and the
//! seam is laid again on the ball's own line at its longitude, from the pole to where it first
//! meets the face's new boundary ([`crate::insert`]'s `pole_seat`): nothing of the ball is turned,
//! and the seam is cut where it crosses the blend, whichever edge that is. Where the blend takes
//! the pole too, the seam goes with it.
//!
//! The seam at a corner on a pole may run to the other one. The two are read apart: the pole
//! at the corner stays on the face's boundary where an edge of the face runs on over it, or comes to
//! lie inside, or goes.
//!
//! A ball held as a net is read in the second place only, where the pole and the seam go and nothing
//! is laid again on the net; the net is proved a ball first ([`ball_of`], row `PF5973`).
//!
//! **Not these.** The vertex of a closed edge or of a closed chain is no corner: the seam there is
//! read by [`crate::short_seam`]. A seam cut short of its pole by another edge of the body, and
//! the seams of other surfaces, stay the corner's edges.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::{Accuracy, Length};
use scx_surface::{RecognizeKinds, Sphere, Surface, recognize_kinds};

use crate::plan::Reach;

/// A ball's own seam that ends at a corner, and what it is laid again from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct BallSeam {
    pub(crate) seam: EdgeId,
    /// The ball's face, on both its sides.
    pub(crate) face: FaceId,
    /// The vertex on the pole it runs to.
    pub(crate) pole: VertexId,
    /// The pole's collapsed edges, all on `face`.
    pub(crate) collapsed: Vec<EdgeId>,
    /// Where the corner itself is on the other pole: that pole's collapsed edges on `face`.
    pub(crate) here: Option<Vec<EdgeId>>,
}

/// `seam`, an edge at the end `v` of the asked `edge`, as a ball's own seam that is no edge of that
/// end: `v` on the ball's pole, or the seam along `edge` ([`along`]); `None` where it is not one.
pub(crate) fn at_end(body: &Brep, v: VertexId, seam: EdgeId, edge: EdgeId) -> Option<BallSeam> {
    own(body, v, seam).filter(|s| s.here.is_some() || along(body, v, s, edge))
}

/// Whether `seam` runs on from `edge` past its end `v`, both arcs of one circle: centre, radius and
/// plane equal as stored, the plane's normal either way.
#[allow(clippy::float_cmp)]
fn along(body: &Brep, v: VertexId, s: &BallSeam, edge: EdgeId) -> bool {
    let seam = s.seam;
    // a net's seam would have to be laid again beside the rail
    if !(body.face(s.face)).is_some_and(|f| matches!(f.surface(), Surface::Sphere(_))) {
        return false;
    }
    let circle = |e: EdgeId| match body.edge(e)?.shape() {
        EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(c),
            ..
        } => Some((c.frame().origin(), c.radius().mm(), c.frame().z().as_vec())),
        _ => None,
    };
    let (Some((o, r, z)), Some((p, q, w))) = (circle(seam), circle(edge)) else {
        return false;
    };
    o == p && r == q && (z == w || z == -w) && crate::plan::continues_at(body, edge, seam, v)
}

/// `seam`, an edge at `v`, as a ball's own seam from there to a pole; `None` where it is not one.
fn own(body: &Brep, v: VertexId, seam: EdgeId) -> Option<BallSeam> {
    let edge = body.edge(seam)?;
    let mut fins = edge.fins();
    let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
        return None;
    };
    let face = a.face;
    if b.face != face || !matches!(edge.shape(), EdgeShape::Curve { .. }) {
        return None;
    }
    let f = body.face(face)?;
    let zone = body.resolution().zone().mm();
    // a net's pole by its line, a collapsed edge of the face: which net is a ball, and so whether
    // its seam is a ball's, is asked last, by [`in_band`]
    let on_pole = |w: &scx_brep::Vertex<'_>| match f.surface() {
        Surface::Sphere(ball) => {
            let at = w.point();
            ball.poles().iter().any(|p| p.point.distance(at) <= zone)
        }
        Surface::Nurbs(_) => w
            .edges()
            .any(|e| matches!(e.shape(), EdgeShape::Collapsed) && e.fins().any(|x| x.face == face)),
        _ => false,
    };
    let (near, far) = match [edge.start(), edge.end()] {
        [s, e] if s.id() == v => (s, e),
        [s, e] if e.id() == v => (e, s),
        _ => return None,
    };
    if !on_pole(&far) {
        return None;
    }
    let mut collapsed = Vec::new();
    for e in far.edges().filter(|e| e.id() != seam) {
        let own = matches!(e.shape(), EdgeShape::Collapsed) && e.fins().all(|x| x.face == face);
        if !own {
            return None;
        }
        collapsed.push(e.id());
    }
    if collapsed.is_empty() {
        return None;
    }
    // no seam is laid to a pole inside a net: only a seam that goes with its pole is taken off one
    let net = matches!(f.surface(), Surface::Nurbs(_));
    if net && on_pole(&near) {
        return None;
    }
    let here = on_pole(&near).then(|| {
        let at = near
            .edges()
            .filter(|e| matches!(e.shape(), EdgeShape::Collapsed));
        at.filter(|e| e.fins().all(|x| x.face == face))
            .map(scx_brep::Edge::id)
            .collect()
    });
    Some(BallSeam {
        seam,
        face,
        pole: far.id(),
        collapsed,
        here,
    })
}

/// Whether the pole `s` runs to from `v` lies inside the band one round takes off the ball, the
/// ball's boundary running on smoothly through `v`. `rolls` is the round each edge at `v` is
/// covered by, asked or a wrap's.
///
/// The edges of the ball's face at `v` are then two, one the other's tangent, and both have to be
/// covered, by rounds of one constant radius: beside an edge that is not asked nothing is taken
/// off, and of two sizes neither says where the other's rail runs. The band beside one
/// is where the round's ball, touching the ball's face, reaches past the face across that edge
/// ([`crate::short_seam::ball_off`], the closed edge's rule: a plane or a cylinder, in closed form);
/// it is asked at the pole, strictly between the planes square to the edge at its ends. The rail,
/// where that ball just touches, then passes beyond the pole. The ball has to reach on both sides
/// of the ball's face, so whichever way the edge bends, and by more than the zone: at the band's
/// rim, and against any other surface, the seam stays an edge.
fn in_band(
    body: &Brep,
    v: VertexId,
    s: &BallSeam,
    rolls: impl Fn(EdgeId) -> Option<Reach>,
) -> bool {
    let Some(at) = body.vertex(v) else {
        return false;
    };
    let beside: Vec<_> = at
        .edges()
        .filter(|e| e.id() != s.seam && !matches!(e.shape(), EdgeShape::Collapsed))
        .filter(|e| e.fins().any(|f| f.face == s.face))
        .collect();
    let [a, b] = beside[..] else {
        return false;
    };
    // no ball, no band known: a chamfer's, a net's section
    let ball = |e: &scx_brep::Edge<'_>| rolls(e.id()).and_then(Reach::ball);
    let Some(size) = ball(&a).filter(|&r| ball(&b) == Some(r)) else {
        return false;
    };
    if !crate::plan::continues_at(body, a.id(), b.id(), v) {
        return false;
    }
    let Some(pole) = body.vertex(s.pole).map(scx_brep::Vertex::point) else {
        return false;
    };
    // the pole between the edge's ends, each seen along the edge from it
    let beside = |e: &scx_brep::Edge<'_>| {
        [e.start(), e.end()].into_iter().all(|w| {
            crate::runout::leaving(body, e.id(), w.id())
                .is_some_and(|d| (pole - w.point()).dot(d) > 0.0)
        })
    };
    if ![a, b].iter().any(beside) {
        return false;
    }
    let zone = body.resolution().zone().mm();
    let Some(ball) = ball_of(body, s.face, zone) else {
        return false;
    };
    let Some(out) = (pole - ball.frame().origin()).normalized() else {
        return false;
    };
    let reaches = |g: &Surface| {
        [*out, -*out].into_iter().all(|m| {
            crate::short_seam::ball_off(g, pole, m, size, zone).is_some_and(|d| d < size - zone)
        })
    };
    [a, b].iter().any(|e| {
        beside(e)
            && e.fins()
                .filter(|f| f.face != s.face)
                .any(|f| body.face(f.face).is_some_and(|g| reaches(g.surface())))
    })
}

/// The ball `face` lies on: its own, or the one its net is proved to be within `zone` over the whole
/// face, promotion on or off (the net stays the face's surface; it is asked only where its pole
/// goes). The side the net's normals take beside its pole, a line drawn to a point, may be left
/// unproved: [`in_band`] reads the ball's place and asks both sides. `None` for any other surface,
/// and where [`PIECES`] do not prove it.
// perf: one certificate, for a net's pole beside a smooth joint of one round's edges
fn ball_of(body: &Brep, face: FaceId, zone: f64) -> Option<Sphere> {
    let f = body.face(face)?;
    if let Surface::Sphere(ball) = f.surface() {
        return Some(*ball);
    }
    let (over, acc) = (
        crate::flat::cover(f)?,
        Accuracy::new(Length::from_mm(zone))?,
    );
    let mut budget = Budget::new(PIECES);
    match recognize_kinds(
        f.surface(),
        &over,
        acc,
        RecognizeKinds::UpToCylinder,
        &mut budget,
        &Stop::new(),
    ) {
        Ok(Some(r)) if r.deviation <= acc.length() => match r.surface {
            Surface::Sphere(ball) => Some(ball),
            _ => None,
        },
        _ => None,
    }
}

/// The most pieces of a net [`ball_of`] reads: a ball's own net is proved on its first few.
const PIECES: u64 = 1 << 10;

/// `seam` at `v` as a ball's own seam that is no edge there for the rounds `asked` there, each edge
/// with its own (module docs).
fn no_edge(body: &Brep, v: VertexId, seam: EdgeId, asked: &[(EdgeId, Reach)]) -> Option<BallSeam> {
    let rolls = |e| asked.iter().find(|a| a.0 == e).map(|a| a.1);
    own(body, v, seam).filter(|s| {
        s.here.is_some()
            || asked.iter().any(|&(e, _)| along(body, v, s, e))
            || in_band(body, v, s, rolls)
    })
}

/// `seam` at `v` as a ball's own seam that is no edge of an arc wrapped there: `v` on the ball's
/// pole, or the pole inside the band of the round that `rolls` over both edges beside it, the
/// wrap's own pieces among them.
fn no_edge_of_wrap(
    body: &Brep,
    v: VertexId,
    seam: EdgeId,
    rolls: impl Fn(EdgeId) -> Option<Reach>,
) -> Option<BallSeam> {
    own(body, v, seam).filter(|s| s.here.is_some() || in_band(body, v, s, rolls))
}

/// The corner `v`'s `others`, its edges besides the asked ones, parted into those that are and
/// the balls' own seams among them that are not, for the rounds `asked` ([`no_edge`]).
pub(crate) fn parted(
    body: &Brep,
    v: VertexId,
    others: Vec<EdgeId>,
    asked: &[(EdgeId, Reach)],
) -> (Vec<EdgeId>, Vec<BallSeam>) {
    let mut seams = Vec::new();
    let mut rest = Vec::with_capacity(others.len());
    for x in others {
        match no_edge(body, v, x, asked) {
            Some(s) => seams.push(s),
            None => rest.push(x),
        }
    }
    (rest, seams)
}

/// The edges a wrap of a round of `reach` about `edge` covers: those that are one with it but for the
/// balls' own seams that end between them, `edge` among them, in no order. At each vertex between
/// two, nothing else ends, and neither is `asked`: an asked edge has its own round.
pub(crate) fn run(
    body: &Brep,
    edge: EdgeId,
    reach: Reach,
    asked: impl Fn(EdgeId) -> bool,
) -> Vec<EdgeId> {
    let mut run = vec![edge];
    let mut i = 0;
    while let Some(&x) = run.get(i) {
        i += 1;
        for v in body.edge(x).map_or_default(|e| e.ends().to_vec()) {
            let Some(at_v) = body.vertex(v) else {
                continue;
            };
            let mut seams = false;
            let mut rest = Vec::new();
            for e in at_v.edges() {
                let e = (e.id(), matches!(e.shape(), EdgeShape::Collapsed));
                if e.0 == x || e.1 {
                    continue;
                }
                let rolls = |e| (!asked(e)).then_some(reach);
                if no_edge_of_wrap(body, v, e.0, rolls).is_some() {
                    seams = true;
                } else {
                    rest.push(e.0);
                }
            }
            if let ([next], true) = (&rest[..], seams)
                && !asked(*next)
                && !run.contains(next)
            {
                run.push(*next);
            }
        }
    }
    run
}
