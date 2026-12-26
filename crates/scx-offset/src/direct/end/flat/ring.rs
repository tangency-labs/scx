// Written for solidcorex. Apache-2.0.
//! A flat that leaves a ball or a ring torus, and the seam of the wall it
//! crossed. The seam is joined again where it stands.
use super::super::{Cx, OffsetError, scan};
use super::support::{Round, Side};
use super::{Brep, EPS, Event, FaceId, FaceSide, closed, outward_plane};
use scx_brep::op::{Removed, owing, spanning};
use scx_brep::{Draft, EdgeId, EdgeShape, UseGeom, VertexId};
use scx_curve::{AngleLine2, Circle, Curve, Curve2};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_surface::{Aim, GapError, Surface, curve_surface_gap};
use std::sync::Arc;

/// The flat gone from the wall of `round`, which its cut meets in one disk.
/// None unless nothing higher than the resolution is left past the plane
/// `to`, and the material cut away at `from` is known to be clear of every
/// other face, all of them planes. `patch` tells the wall's own faces.
///
/// A point behind neither of two planes reaches past their normals' sum
/// further than the wall does, so the reach in that direction parts them.
pub(super) fn leave(
    b: &Brep,
    id: FaceId,
    wall: scx_brep::Face<'_>,
    round: &Round,
    [from, to]: [Side; 2],
    patch: impl Fn(scx_brep::Face<'_>) -> bool,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
    let zone = b.resolution().zone().mm();
    let [left, _] = round.height(to);
    if !left.is_finite() || left.hi > zone {
        return None;
    }
    for f in b.faces() {
        tick()?;
        if f.id() == id || patch(f) {
            continue;
        }
        if f.loops().len() != 1 || !round.apart(from, outward_plane(f)?, zone) {
            return None;
        }
    }
    Some(Event::Leaves(wall.id(), removed(left, round.cap(left))?))
}

/// Silent only where the plane is known to touch the wall or miss it.
/// Anything else is material the result adds, or may add, and the edit is
/// declined where no bound of it is known.
#[allow(clippy::option_option)] // declined, or nothing to say
pub(in crate::direct::end) fn removed(
    left: Ivl,
    piece: Option<[f64; 2]>,
) -> Option<Option<Removed>> {
    if left.hi > 0. {
        Some(Some(closed(piece?)))
    } else {
        Some(None)
    }
}

/// Beyond the major radius, a plane parallel to the axis cuts a
/// single disk out of the outer flank. Its two halves interrupt the
/// same chart boundary. Leave all other seam layouts to replacement.
pub(super) fn restore(
    b: &Brep,
    id: FaceId,
    wall: scx_brep::Face<'_>,
    [from, to]: [Side; 2],
    d: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
    let Surface::Torus(t) = wall.surface() else {
        return None;
    };
    let (major, minor) = (t.major().mm(), t.minor().mm());
    let zone = b.resolution().zone().mm();
    let (p, n) = from;
    let outside = t.sense().sign() > 0.;
    if d <= 0.
        || major <= minor + zone
        || t.frame().z().as_vec().dot(n).abs() > EPS
        || (p - t.frame().origin()).dot(n) <= major + zone
        || wall.shell(FaceSide::Front).region().is_solid() == outside
        || wall.shell(FaceSide::Back).region().is_solid() != outside
    {
        return None;
    }
    let round = Round::ring(t.frame(), major, minor);
    let own = |f: scx_brep::Face<'_>| f.id() == wall.id();
    leave(b, id, wall, &round, [from, to], own, tick)
}

/// The two pieces of a wall's seam that a flat parts, and the rim between.
struct Parted {
    rim: Vec<EdgeId>,
    tips: Vec<VertexId>,
    pieces: [EdgeId; 2],
    circle: Circle,
    /// Where each piece runs on the circle, and the whole they make.
    runs: [Extent1d; 2],
    span: Extent1d,
}

/// The seam parted by the flat `id`, whose whole rim lies on `wall`, where the
/// rim meets it in two places or touches it in one. None where the rim meets
/// anything else.
fn parted(
    b: &Brep,
    id: FaceId,
    wall: scx_brep::Face<'_>,
    (p, n): Side,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Parted> {
    let mut rim: Vec<EdgeId> = Vec::new();
    let mut tips: Vec<VertexId> = Vec::new();
    for u in b.face(id)?.uses() {
        tick()?;
        let e = u.edge();
        if e.fins().len() != 2 || !e.fins().any(|f| f.face == wall.id()) {
            return None;
        }
        rim.push(e.id());
        for v in e.geometry().ends {
            if !tips.contains(&v) {
                tips.push(v);
            }
        }
    }
    let mut spokes = Vec::new();
    for &v in &tips {
        for e in b.vertex(v)?.edges() {
            tick()?;
            if rim.contains(&e.id()) {
                continue;
            }
            let EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            } = e.shape()
            else {
                return None;
            };
            if spokes.len() == 2 || e.fins().len() != 2 || e.fins().any(|f| f.face != wall.id()) {
                return None;
            }
            spokes.push((e, *c, *interval));
        }
    }
    let [a, z] = spokes.as_slice() else {
        return None;
    };
    let ((left, c, i), (right, k, j)) = if a.2.min() <= z.2.min() {
        (*a, *z)
    } else {
        (*z, *a)
    };
    let gap = j.min() - i.max();
    let span = Extent1d::new(i.min(), j.max())?;
    let ends = [left.end().id(), right.start().id()];
    // The piece put back lies past the flat. Where the rim only touches the
    // seam there is no piece, and the two meet in one vertex.
    let past = if ends[0] == ends[1] {
        gap * c.radius().mm() <= b.resolution().zone().mm()
    } else {
        gap < core::f64::consts::PI && (c.point(f64::midpoint(i.max(), j.min())) - p).dot(n) > 0.
    };
    if left.id() == right.id()
        || c != k
        || gap < 0.
        || !past
        || span.length() > core::f64::consts::TAU
        || !ends.iter().all(|v| tips.contains(v))
    {
        return None;
    }
    Some(Parted {
        pieces: [left.id(), right.id()],
        rim,
        tips,
        circle: c,
        runs: [i, j],
        span,
    })
}

/// How far the joined arc stands from `wall`, over the piece put back too.
/// None where it cannot be bounded. The work is the caller's, on every way out.
fn apart(
    seam: &Parted,
    wall: &Surface,
    zone: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Length>, OffsetError> {
    // A short reading ends before it looks at the stop.
    if cx.stop.is_set() {
        return Err(OffsetError::Stopped);
    }
    let before = budget.used();
    let gap = curve_surface_gap(
        &Curve::Circle(seam.circle),
        &seam.span,
        wall,
        Aim::Width(zone / 64.),
        budget,
        cx.stop,
    );
    cx.scratch.note_charged(budget.used() - before);
    let gap = match gap {
        Ok(gap) => gap,
        Err(e) if e.kind() == ErrorKind::Exhausted => return Err(OffsetError::Exhausted),
        Err(e) if e.kind() == ErrorKind::Cancelled => return Err(OffsetError::Stopped),
        // Its upper end holds; past the zone it would say nothing of the joint.
        Err(GapError::Undecided { reached, .. }) if reached.upper() <= zone => reached,
        Err(_) => return Ok(None),
    };
    Ok(gap
        .upper()
        .is_finite()
        .then(|| Length::from_mm(gap.upper())))
}

/// `b` without its flat `id`, which leaves the wall: the two pieces of the
/// seam it parts run on over the disk as one edge, on both sides of the chart.
/// None where there are no two such pieces.
pub(in super::super) fn rejoin(
    b: &Brep,
    id: FaceId,
    wall: FaceId,
    from: Side,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Draft>, OffsetError> {
    let Some(wall) = b.face(wall) else {
        return Ok(None);
    };
    let Some(seam) = scan(cx, budget, |tick| parted(b, id, wall, from, tick))? else {
        return Ok(None);
    };
    // Each piece's record speaks of that piece alone. Read the whole of the
    // joined arc against the wall, the part put back over the disk too.
    let [l, r] = seam
        .pieces
        .map(|e| b.edge(e).and_then(|e| e.geometry().accuracy.clone()));
    let mut accuracy = None;
    if l.is_some() || r.is_some() {
        let zone = b.resolution().zone().mm();
        let Some(off) = apart(&seam, wall.surface(), zone, cx, budget)? else {
            return Ok(None);
        };
        accuracy = spanning(l.as_ref(), r.as_ref(), off);
        if accuracy.is_none() {
            return Ok(None);
        }
    }
    scan(cx, budget, |tick| join(b, id, wall, seam, accuracy, tick))
}

fn join(
    b: &Brep,
    id: FaceId,
    wall: scx_brep::Face<'_>,
    seam: Parted,
    accuracy: Option<Arc<Recorded>>,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Draft> {
    let Parted {
        rim,
        tips,
        pieces: [left, right],
        circle: c,
        runs,
        span,
    } = seam;
    let last = b.edge(right)?.end().id();
    // An earlier edit writes each piece's map from its own end, so the two may
    // start a stored coordinate's roundoff apart.
    let r = c.radius().mm();
    let slack = EPS * (1. + c.frame().origin().to_vec().length() / r);
    let mut draft = b.edit();
    let doc = scx_brep::Document::with_resolution(b.resolution());
    let mut kept = draft.kept_uses(wall.id(), &doc)?;
    kept.forget(left);
    draft.remove_face(id)?;
    let g = draft.edge_mut(left)?;
    g.ends[1] = last;
    g.accuracy = accuracy;
    let EdgeShape::Curve { interval, .. } = &mut g.shape else {
        return None;
    };
    *interval = span;
    let owed = draft.edit_face(wall.id(), |rec| {
        extend(rec, &rim, [left, right], runs, slack, tick)
    })??;
    for &e in &rim {
        draft.remove_edge(e)?;
    }
    draft.merge_edge(right, left)?;
    for v in tips {
        draft.remove_vertex(v)?;
    }
    // Its two uses are resolved again on the joined interval. Every other
    // use of the wall keeps what it has, and a debt of either piece goes on
    // with the joined one.
    draft.write_pcurves_kept(wall.id(), &doc, &mut kept).ok()?;
    if !owed.is_empty() {
        draft.edit_face(wall.id(), |rec| {
            for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                for (_, basis) in owed.iter().filter(|o| (left, o.0) == (u.edge, u.sense)) {
                    u.bound = Some(owing(*basis, u.bound.as_deref()));
                }
            }
        })?;
    }
    Some(draft)
}

/// Whether two angle maps are one, their angles read to within `slack`.
fn same_map(a: &AngleLine2, b: &AngleLine2, slack: f64) -> bool {
    let near = |x: f64, y: f64| (x - y).abs() <= slack;
    (a.arcs(), a.axis(), a.sense(), a.rate()) == (b.arcs(), b.axis(), b.sense(), b.rate())
        && a.offset() == b.offset()
        && a.other() == b.other()
        && near(a.start(), b.start())
}

fn extend(
    rec: &mut scx_brep::FaceRecord,
    rim: &[EdgeId],
    [left, right]: [EdgeId; 2],
    [i, j]: [Extent1d; 2],
    slack: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Vec<(Sense, Basis)>> {
    // Each side of the seam stands at a constant of the other parameter.
    // Require matching angle maps before asking the writer to join them, and
    // return what their records owe.
    let mut owed = Vec::new();
    for l in &mut rec.loops {
        let uses = &mut l.uses;
        for u in uses.iter() {
            tick()?;
            if u.edge != left {
                continue;
            }
            let other = uses
                .iter()
                .find(|v| v.edge == right && v.sense == u.sense)?;
            let UseGeom::Pcurve {
                curve: Curve2::AngleLine(a),
                interval: s,
            } = &u.geom
            else {
                return None;
            };
            let UseGeom::Pcurve {
                curve: Curve2::AngleLine(b),
                interval: t,
            } = &other.geom
            else {
                return None;
            };
            if !same_map(a, b, slack) || a.rate() != 0. || *s != i || *t != j {
                return None;
            }
            for r in [&u.bound, &other.bound].into_iter().flatten() {
                if r.basis.owes().is_some() {
                    owed.push((u.sense, r.basis));
                }
            }
        }
        uses.retain(|u| u.edge != right && !rim.contains(&u.edge));
    }
    // A rim that only touches the seam can bound the wall by itself.
    rec.loops.retain(|l| !l.uses.is_empty());
    Some(owed)
}

/// The reading of a joined seam pays from the caller's allowance on every way out, and ends
/// where the caller stops it.
#[test]
fn a_seam_s_reading_is_the_caller_s_work() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{budget::Stop, frame::Frame};
    let wall = scx_surface::Sphere::new(Frame::WORLD, Length::from_mm(44.), Sense::Forward);
    let wall = Surface::Sphere(wall.unwrap());
    let run = |a, b| Extent1d::new(a, b).unwrap();
    let seam = Parted {
        rim: Vec::new(),
        tips: Vec::new(),
        pieces: [EdgeId::from_raw(0); 2],
        circle: Circle::new(Frame::WORLD, Length::from_mm(44.), Sense::Forward).unwrap(),
        runs: [run(0., 1.), run(2., 3.)],
        span: run(0., 3.),
    };
    let doc = Document::default();
    let read = |budget: &mut Budget, stop: &Stop| {
        let mut pc = PlainCx::new();
        let out = apart(&seam, &wall, 1e-5, &mut pc.cx_stopping(&doc, stop), budget);
        assert_eq!(pc.charged(), budget.used());
        out
    };
    let mut all = Budget::unlimited();
    let off = read(&mut all, &Stop::new()).unwrap().unwrap();
    assert!(off.mm() < 1e-6 && all.used() > 0);
    for limit in 0..all.used() {
        let mut small = Budget::new(limit);
        assert!(matches!(
            read(&mut small, &Stop::new()),
            Err(OffsetError::Exhausted)
        ));
        assert!(small.used() > 0);
    }
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        read(&mut Budget::unlimited(), &stop),
        Err(OffsetError::Stopped)
    ));
}
