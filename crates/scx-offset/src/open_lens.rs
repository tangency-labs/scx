// Written for solidcorex. Apache-2.0.
//! An inset shell's step along a round tangent to an open face, carried on past an edge whose
//! offsets part (the pin's `offset_executive/open_lens.rs`, #24625).
//!
//! **The event.** An open plane face `O`, a round `N1` (a cylinder) tangent to it along a
//! straight edge (the shell steps down from `O` to `N1`'s offset along it), and a column `N2`
//! (any surface: a boss or hole, drafted, leaning or not) that crosses that tangent edge and
//! meets `N1` along an edge `E` whose two ends `A`, `B` are where `O`, `N1` and `N2` meet, and
//! only they. The step's wall is the plane through the tangent line along `O`'s normal. Moved
//! in, `N2` can miss the round's offset and that wall: `E` has no offset, the step runs on
//! past `E` along the tangent line, and `O`'s edges with `N2` close on themselves, a loop of
//! their own (`O`'s offset has a loop more than `O` has). This is the "loops touch or cross"
//! event of an offset at an opening.
//!
//! **How it is decided.** The pin finds `E` from the topology (`open_lens`) and decides it
//! from its mating (its offsets were not mated, or both trim ends were drops). Here it is
//! decided up front, before anything is offset, by the same question asked of the moved
//! surfaces: does `N2`'s offset meet `N1`'s, or the step's wall? A cylinder or cone along
//! `O`'s normal is answered in closed form: the moved column's radius `r'` against the
//! distance `d` of its axis from the wall plane; `E` parts where `|d| > r'` by more than the
//! resolution over the wall's height, from the open plane down to the round's offset (a
//! cone's `r'` is linear in the height, so its two ends decide). Any other column is asked of
//! the intersector (`misses_step`): its offset over the column face's box against the round's
//! offset over the round face's box (the pin's mating of `E`) and against the wall's strip.
//! A NURBS or procedural column's offset is procedural, which the intersector has no
//! enclosure for: it is read as its certified net, the net's bound its accuracy (the pin
//! mates the sampled offsets it made).
//! A column that still reaches the wall keeps the step's ends on it (`scx_local`'s step, the
//! pin's #17892), and one that just touches it is left to that step, which refuses it as
//! before.
//!
//! **What is built.** The pin rebuilds `O`'s, `N1`'s and `N2`'s offsets from their loops'
//! curves with the tangent line carried across `E` (`rebuild_around_open_lens`). Here the
//! cavity's source is rewired the same way before the offset ([`rewired`]), so the
//! replacement and its step see the offset's topology: `E` goes, the two tangent edges become
//! one line from end to end (the step's edge, `O`'s and `N1`'s), and `O`'s edges with `N2`
//! become a closed loop of `O` (`B` merged into `A`, the last edge run on round its closed
//! curve to it, as the pin's `whole_of` takes the whole curve). The rewired body is the
//! cavity's source only; the shell is still cut from the body.
//!
//! A use the rewired faces have no exact pcurve for (a column edge on a NURBS column) is
//! fitted, the others keeping theirs, and taken only where the fit is proved within D10's sum.
//!
//! **Not built** (left to the face-by-face offset, which refuses them as before): a round
//! other than a cylinder along a straight tangent edge (the pin's step refuses a curved
//! tangent edge carried past parting offsets, `gap_between`); a column the intersector cannot
//! answer, or answers only through its own fallback, or whose offset has no certified net
//! within the zone; `O`'s edges with `N2` neither on one circle or ellipse nor intervals of
//! one closed NURBS curve (the pin's `whole_of` takes an offset edge's whole closed curve,
//! and refuses edges on no one closed curve); an outward shell. A closed NURBS curve is
//! begun again where the last arc starts (`round_from`), so its run round to `A` stays
//! inside its knots.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, LoopRecord, PcurveWriteError, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Accuracy;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::Intersection;
use scx_ssi::{Answer, SsiError};
use scx_surface::{Cylinder, Plane, Surface};

use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported};
use crate::faces::offsets_by;
use crate::net::certified_offset_net;
use crate::spline_rim::is_spline;
use crate::surface::{SurfaceOffset, offset_over};
use crate::thin::outward_plane;

/// One open lens (module docs).
#[derive(Debug, Clone, Copy)]
struct Lens {
    /// The edge `E`.
    edge: EdgeId,
    /// The open face `O`.
    open: FaceId,
    /// The round `N1`.
    round: FaceId,
    /// The column `N2`.
    column: FaceId,
    /// `E`'s ends `A`, `B`.
    ends: [VertexId; 2],
}

/// The faces of `body` at `v`, sorted, each once.
fn faces_at(body: &Brep, v: VertexId) -> Vec<FaceId> {
    let mut faces: Vec<FaceId> = body.vertex(v).map_or_else(Vec::new, |vx| {
        vx.edges()
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect()
    });
    faces.sort_unstable();
    faces.dedup();
    faces
}

/// Whether edge `e` lies between faces `a` and `b` (one fin each).
fn between(body: &Brep, e: EdgeId, a: FaceId, b: FaceId) -> bool {
    let fs = body.edge_faces(e);
    fs.len() == 2 && fs.contains(&a) && fs.contains(&b) && a != b
}

/// Edge `e` of `body` as an open lens's `E` by the topology (the pin's `open_lens`): two
/// faces, neither open, two distinct ends each where those two faces and one open face meet,
/// and only they, the same open face at both. The open face's role is fixed later.
fn by_topology(body: &Brep, e: EdgeId, open: &BTreeSet<FaceId>) -> Option<(FaceId, [FaceId; 2])> {
    let edge = body.edge(e)?;
    let [n1, n2] = body.edge_faces(e)[..] else {
        return None;
    };
    if n1 == n2 || open.contains(&n1) || open.contains(&n2) {
        return None;
    }
    let [a, b] = edge.geometry().ends;
    if a == b {
        return None;
    }
    let mut o = None;
    for v in [a, b] {
        let at = faces_at(body, v);
        let others: Vec<FaceId> = at.iter().copied().filter(|&f| f != n1 && f != n2).collect();
        let ([one], 3) = (others.as_slice(), at.len()) else {
            return None;
        };
        if !open.contains(one) || o.is_some_and(|o| o != *one) {
            return None;
        }
        o = Some(*one);
    }
    Some((o?, [n1, n2]))
}

/// The moved surfaces of `faces` of `body`, each by `thickness` away from its material, in
/// that order, with their maps from the source's uv; `None` where an offset is refused.
///
/// # Errors
///
/// As [`answered`].
fn moved(
    body: &Brep,
    faces: [FaceId; 2],
    thickness: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[SurfaceOffset; 2]>, OffsetError> {
    let asks = faces.map(|f| (f, thickness));
    let aim = body.resolution().zone().mm();
    // Detection only: a moved surface that is refused (a collapse) is no lens here, and the
    // offset itself names that refusal.
    let made = offsets_by(body, &asks, stop, |face, along| {
        // A NURBS or procedural column's offset is made over its face's box (the pin's
        // offset of `N2`), and read through its certified net ([`Column::of`]); every
        // other kind's offset is O(1) and reads no box (a cone's would read its `v` range,
        // so it is given none, as the face-by-face offset decides its apex).
        // perf: the column's offset (fold check and fit) is made here and again by the
        // offset itself, for each candidate `E` only (by_topology and a tangent round).
        let spline = is_spline(face.surface());
        offset_over(
            face.surface(),
            along,
            || if spline { face.uv_box() } else { None },
            aim,
            budget,
            stop,
        )
    });
    let Some(made) = answered(made, budget, stop)? else {
        return Ok(None);
    };
    let at = |i: usize| made.get(i).map(|m| m.3.clone());
    Ok(at(0).zip(at(1)).map(|(round, column)| [round, column]))
}

/// What a step of a look at a body made, `None` where it refused: of the look for a lens, no lens
/// here. The caller's stop and its spent budget are no refusal. They are asked of `stop` and `budget`
/// themselves, as a step says `Exhausted` of a limit of its own too, and of a net not proved within
/// the zone.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn answered<T, E>(
    made: Result<T, E>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<T>, OffsetError> {
    if let Ok(made) = made {
        return Ok(Some(made));
    }
    stop.check().map_err(|_| OffsetError::Stopped)?;
    budget.charge(0).map_err(|_| OffsetError::Exhausted)?;
    Ok(None)
}

/// The radius of column `s` (a cylinder or a cone whose axis is along `out`) at the heights
/// `hs` along `out` above the plane through `on`, and its axis's distance from the plane
/// through `at` normal to `w`; `None` for any other surface, an axis not along `out`, or a
/// cone whose apex lies at or within the heights (no radius there).
fn column_radii<const N: usize>(
    s: &Surface,
    (on, out): (Point3, Vec3),
    hs: [f64; N],
    (at, w): (Point3, Vec3),
    tol: f64,
) -> Option<([f64; N], f64)> {
    let (frame, r, slope) = match s {
        Surface::Cylinder(c) => (*c.frame(), c.radius().mm(), 0.0),
        Surface::Cone(c) => (
            *c.frame(),
            c.radius().mm(),
            scx_num::fmath::tan(c.half_angle()),
        ),
        _ => return None,
    };
    let z = frame.z().as_vec();
    let along = z.dot(out);
    if z.cross(out).length() > tol / (1.0 + r) || along == 0.0 {
        return None;
    }
    // The axial parameter at height h: (origin + z v - on) . out = h.
    let h0 = (frame.origin() - on).dot(out);
    let mut radii = [0.0; N];
    for (ri, h) in radii.iter_mut().zip(hs) {
        let rad = r + slope * (h - h0) / along;
        // NaN is no radius either.
        if rad.is_nan() || rad <= 0.0 {
            return None;
        }
        *ri = rad;
    }
    Some((radii, (frame.origin() - at).dot(w)))
}

/// The straight edges between `open` and `round` at `ends` (one at each), as `(edge, line
/// origin, unit direction)`; `None` unless each end has exactly one such line and both lie on
/// one line.
fn tangent_edges(
    body: &Brep,
    open: FaceId,
    round: FaceId,
    ends: [VertexId; 2],
    tol: f64,
) -> Option<([EdgeId; 2], Point3, Vec3)> {
    let mut found = Vec::with_capacity(2);
    for v in ends {
        let at: Vec<EdgeId> = body
            .vertex(v)?
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&x| between(body, x, open, round))
            .collect();
        let [x] = at[..] else { return None };
        let EdgeShape::Curve {
            curve: Curve::Line(l),
            ..
        } = &body.edge(x)?.geometry().shape
        else {
            return None;
        };
        found.push((x, *l));
    }
    let [(ea, la), (eb, lb)] = found[..] else {
        return None;
    };
    if ea == eb {
        return None;
    }
    let dir = *la.direction().normalized()?;
    // The second edge's line is the first's: its origin on it and its direction along it.
    let off = lb.origin() - la.origin();
    let db = *lb.direction().normalized()?;
    if (off - dir * off.dot(dir)).length() > tol
        || dir.cross(db).length() * (1.0 + off.length()) > tol
    {
        return None;
    }
    Some(([ea, eb], la.origin(), dir))
}

/// `E` of `body` as an open lens by its faces and edges alone, before anything is moved, and the
/// step's wall there: the plane through the tangent line along the open face's normal, from the open
/// plane down to the round's offset, `|thickness|` below it.
fn candidate(
    body: &Brep,
    e: EdgeId,
    open: &BTreeSet<FaceId>,
    thickness: Length,
) -> Option<(Lens, Wall)> {
    let (o, [n1, n2]) = by_topology(body, e, open)?;
    let tol = body.resolution().zone().mm();
    let (on, out) = outward_plane(body.face(o)?)?;
    let ends = body.edge(e)?.geometry().ends;
    // The round is the one tangent to the open plane along straight edges at both ends.
    let (round, column) = [(n1, n2), (n2, n1)].into_iter().find(|&(r, _)| {
        tangent_edges(body, o, r, ends, tol).is_some()
            && matches!(body.face(r).map(scx_brep::Face::surface), Some(Surface::Cylinder(c))
                if tangent_to(c, on, out, tol))
    })?;
    let (edges, at, dir) = tangent_edges(body, o, round, ends, tol)?;
    let lens = Lens {
        edge: e,
        open: o,
        round,
        column,
        ends,
    };
    let wall = Wall {
        on,
        at,
        dir,
        normal: *out.cross(dir).normalized()?,
        out,
        depth: thickness.mm().abs(),
        edges,
    };
    Some((lens, wall))
}

/// `E` of `body` as an open lens whose offsets part (module docs).
///
/// # Errors
///
/// As [`answered`].
fn parting(
    body: &Brep,
    e: EdgeId,
    open: &BTreeSet<FaceId>,
    thickness: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Lens>, OffsetError> {
    let Some((lens, wall)) = candidate(body, e, open, thickness) else {
        return Ok(None);
    };
    let faces = [lens.round, lens.column];
    let Some([moved_round, moved_col]) = moved(body, faces, thickness, budget, stop)? else {
        return Ok(None);
    };
    let tol = body.resolution().zone().mm();
    let (top, side) = ((wall.on, wall.out), (wall.at, wall.normal));
    let heights = [0.0, -wall.depth];
    // A cylinder or cone along the open face's normal is decided in closed form: the moved
    // column misses the wall where its radius at both heights stays short of the axis's
    // distance from the wall (a cone's radius runs linearly between them; a cylinder's is
    // one). Any other column is decided as the pin decides every one, by whether its offset
    // meets the round's ([`misses_step`]).
    let parts = if let Some((radii, d)) = column_radii(&moved_col.surface, top, heights, side, tol)
    {
        radii.iter().all(|r| d.abs() > r + tol)
    } else {
        let moved = [&moved_round, &moved_col];
        misses_step(body, faces, moved, &wall, budget, stop)?.unwrap_or(false)
    };
    Ok(parts.then_some(lens))
}

/// The step's wall of a lens: the plane through the tangent line (through `at` along unit
/// `dir`) normal to `normal`, from the open plane (through `on`, outward normal `out`) down
/// `depth`, along the two tangent edges `edges`.
struct Wall {
    on: Point3,
    at: Point3,
    dir: Vec3,
    normal: Vec3,
    out: Vec3,
    depth: f64,
    edges: [EdgeId; 2],
}

impl Wall {
    /// The wall as a plane and the piece of it the step covers: `u` along the tangent line
    /// over the two tangent edges' ends, `v` from the open plane down `depth`.
    fn strip(&self, body: &Brep) -> Option<(Surface, Extent2d)> {
        let frame = Frame::new(self.at, self.normal, self.dir)?;
        let down = frame.y().as_vec().dot(self.out);
        if down == 0.0 {
            return None;
        }
        let mut us = Vec::with_capacity(4);
        for e in self.edges {
            for v in body.edge(e)?.geometry().ends {
                us.push((body.vertex(v)?.point() - self.at).dot(self.dir));
            }
        }
        let (lo, hi) = us
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &u| {
                (lo.min(u), hi.max(u))
            });
        // `v` at the depth: the frame's `y` runs against the outward normal.
        let v = -self.depth / down;
        let ext = Extent2d::from_bounds(lo, v.min(0.0), hi, v.max(0.0))?;
        Some((Surface::Plane(Plane::new(frame)), ext))
    }
}

/// The box of face `f` of `body` in its moved surface's uv: its own box under `moved`'s map.
fn moved_box(body: &Brep, f: FaceId, moved: &SurfaceOffset) -> Option<Extent2d> {
    let b = body.face(f)?.uv_box()?;
    let (lo, hi) = (b.min(), b.max());
    Extent2d::hull(
        [
            Point2::new(lo.x, lo.y),
            Point2::new(hi.x, lo.y),
            Point2::new(lo.x, hi.y),
            Point2::new(hi.x, hi.y),
        ]
        .map(|p| moved.map.apply(p)),
    )
}

/// Whether the moved column of a lens misses its step (the pin's `note_open_lenses` for a
/// column no closed form decides here): its offset over the column face's box meets neither
/// the round's offset over the round face's box (E's offsets are not mated) nor the step's
/// wall (the step runs on uncut along the tangent line). A touch is a meeting: it is left to
/// the step, which refuses it as before. `None` (no lens: the face-by-face offset refuses as
/// before) where a box cannot be read, or where the intersector cannot answer a pair or
/// answers it only through its own fallback (`Traced::owed`): the lens is decided from a
/// direct answer or not at all.
///
/// # Errors
///
/// As [`answered`].
fn misses_step(
    body: &Brep,
    [round, column]: [FaceId; 2],
    [moved_round, moved_col]: [&SurfaceOffset; 2],
    wall: &Wall,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, OffsetError> {
    let (Some(col_box), Some(round_box), Some((plane, strip))) = (
        moved_box(body, column, moved_col),
        moved_box(body, round, moved_round),
        wall.strip(body),
    ) else {
        return Ok(None);
    };
    let res = body.resolution();
    let read = Column::of(&moved_col.surface, res.zone().mm(), budget, stop)?;
    let Some((col, col_acc)) = read else {
        return Ok(None);
    };
    for (s, e) in [(&moved_round.surface, round_box), (&plane, strip)] {
        // Detection only, no second try: a pair the intersector refuses is no lens, and the
        // face-by-face offset names its own refusal as before.
        let answer = scx_ssi::intersect(
            col.surface(&moved_col.surface),
            &col_box,
            s,
            &e,
            [col_acc, Accuracy::ZERO],
            res,
            res.zone(),
            budget,
            stop,
        );
        // the intersector can take what is left whole and no more, which the next charge alone
        // would tell
        if matches!(answer, Err(SsiError::Budget(_))) && budget.remaining() == 0 {
            return Err(OffsetError::Exhausted);
        }
        let Some(answer) = answered(answer, budget, stop)? else {
            return Ok(None);
        };
        let meets = match answer {
            Answer::Closed(Intersection::Empty) => false,
            Answer::Closed(_) => true,
            Answer::Traced(t) if t.debts().next().is_none() => {
                !(t.branches.is_empty() && t.touches.is_empty() && t.coincident.is_empty())
            }
            Answer::Traced(_) => return Ok(None),
        };
        if meets {
            return Ok(Some(false));
        }
    }
    Ok(Some(true))
}

/// How a moved column is read by the intersector: as it is, or, for a procedural offset (a
/// NURBS or procedural column's, which the intersector has no enclosure for), as its
/// certified net, with the net's bound as its accuracy (the pin mates the offsets it made,
/// sampled; here the net's gap from the exact offset is proved and counted).
enum Column {
    Itself,
    Net(Surface),
}

impl Column {
    /// `moved`'s reading within `aim`, with its accuracy; `None` (no lens) where a
    /// procedural offset has no certified net within `aim`.
    ///
    /// # Errors
    ///
    /// As [`answered`].
    fn of(
        moved: &Surface,
        aim: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Self, Accuracy)>, OffsetError> {
        let net = certified_offset_net(moved, aim, budget, stop);
        Ok(match answered(net, budget, stop)? {
            Some(Some(net)) => {
                Accuracy::new(Length::from_mm(net.bound)).map(|bound| (Self::Net(net.net), bound))
            }
            Some(None) => Some((Self::Itself, Accuracy::ZERO)),
            None => None,
        })
    }

    fn surface<'a>(&'a self, moved: &'a Surface) -> &'a Surface {
        match self {
            Self::Itself => moved,
            Self::Net(n) => n,
        }
    }
}

/// Whether cylinder `c` touches the plane through `on` normal to `n` along a line: its axis
/// parallel to the plane at its radius from it.
fn tangent_to(c: &Cylinder, on: Point3, n: Vec3, tol: f64) -> bool {
    let z = c.frame().z().as_vec();
    let r = c.radius().mm();
    z.dot(n).abs() * (1.0 + r) <= tol && ((c.frame().origin() - on).dot(n).abs() - r).abs() <= tol
}

/// The open lenses of an inward shell of `body` open at `open` with walls `thickness`.
///
/// # Errors
///
/// As [`answered`].
fn lenses(
    body: &Brep,
    open: &BTreeSet<FaceId>,
    thickness: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Lens>, OffsetError> {
    let mut found: Vec<Lens> = Vec::new();
    for edge in body.edges() {
        if let Some(l) = parting(body, edge.id(), open, thickness, budget, stop)? {
            // A face in two lenses is not built: each rewiring reads the other's edges.
            let shares = found.iter().any(|f| {
                [f.open, f.round, f.column]
                    .iter()
                    .any(|x| [l.round, l.column].contains(x))
            });
            if shares {
                return Ok(Vec::new());
            }
            found.push(l);
        }
    }
    Ok(found)
}

/// The closed NURBS curve `n` begun at `from` and run once round by the same parameter, its
/// knots before `from` moved on past the old end by the domain's length; and the shift an arc
/// over `ivl` takes there (the length where it lies before `from`, else zero). Exact: a knot
/// inserted at `from` and the two pieces joined end to start, its ends within `tol`. `from`
/// at a domain end leaves `n` as it is.
fn round_from(
    n: &scx_nurbs::NurbsCurve<3>,
    from: f64,
    ivl: Extent1d,
    tol: f64,
) -> Option<(scx_nurbs::NurbsCurve<3>, f64)> {
    let over = n.domain();
    if from <= over.min() || from >= over.max() {
        return Some((n.clone(), 0.0));
    }
    let (head, tail) = n.split(from).ok()?;
    let joined = tail.joined(&head, tol).ok()?;
    let shift = if ivl.max() <= from {
        over.length()
    } else {
        0.0
    };
    Some((joined, shift))
}

/// `t` moved by whole periods `turn` into `[from, from + turn)`.
fn turn_from(t: f64, from: f64, turn: f64) -> f64 {
    let k = ((t - from) / turn).floor();
    t - k * turn
}

/// The cavity's source for an inward shell of `body` open at `open` (module docs): `body`
/// rewired round each open lens whose offsets part; `None` where there is none. Chosen up
/// front from the topology and the closed forms, before anything is offset.
///
/// # Errors
///
/// [`OffsetUnsupported::TopologyChanges`] naming a parting lens's three faces where its
/// shape is not one this rewires (the face-by-face offset refuses it so too);
/// [`OffsetDefect::Pcurve`] or [`OffsetDefect::Finish`] where the rewired faces' pcurves or
/// the body cannot be written; [`OffsetError::Exhausted`] and [`OffsetError::Stopped`] in the
/// look for a lens, the merge of its ends or the fit of a pcurve, all charged to `budget`, the
/// caller's own.
pub(crate) fn rewired(
    body: &Brep,
    open: &BTreeSet<FaceId>,
    thickness: Length,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    if thickness.mm() >= 0.0 || open.is_empty() {
        return Ok(None);
    }
    let found = lenses(body, open, thickness, budget, cx.stop)?;
    if found.is_empty() {
        return Ok(None);
    }
    let tol = body.resolution().zone().mm();
    let mut draft = body.edit();
    let mut changed: BTreeSet<EdgeId> = BTreeSet::new();
    for lens in &found {
        let mut halt = Ok(());
        let made = rewire(&mut draft, body, lens, tol, &mut || {
            halt = look(budget, cx.stop);
            halt.is_ok().then_some(())
        });
        halt?;
        changed.extend(made.ok_or_else(|| {
            OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                faces: vec![lens.open, lens.round, lens.column],
                cause: None,
            })
        })?);
    }
    for lens in &found {
        for f in [lens.open, lens.round, lens.column] {
            write_rewired(&mut draft, f, &changed, cx, budget).ok_or_else(|| {
                OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                    faces: vec![lens.open, lens.round, lens.column],
                    cause: None,
                })
            })??;
        }
    }
    let (made, _) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    Ok(Some(made))
}

/// One unit, after a look at the stop.
fn look(budget: &mut Budget, stop: &Stop) -> Result<(), OffsetError> {
    stop.check().map_err(|_| OffsetError::Stopped)?;
    budget.charge(1).map_err(|_| OffsetError::Exhausted)
}

/// Writes the pcurves of rewired face `f`: exact where every use has one. A use with none
/// (a column edge on a NURBS column) is fitted, the uses of edges the rewiring left as they
/// were keeping the pcurves they had (on a NURBS image of a closed surface, the seam's two
/// uses stand at the two ends of its domain, which a fit of the seam alone cannot tell
/// apart), and taken only where the fit is proved within D10's sum, so no edge's accuracy
/// is raised. `None` where a fit is not so held (the lens is then not built, as a shape this
/// does not rewire); the outer error where the pcurves cannot be written.
fn write_rewired(
    draft: &mut scx_brep::Draft,
    f: FaceId,
    changed: &BTreeSet<EdgeId>,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Option<Result<(), OffsetError>> {
    let pcurve = |e| OffsetError::Defect(OffsetDefect::Pcurve(e));
    match draft.write_pcurves(f, cx.doc) {
        Err(PcurveWriteError::NeedsFit { .. }) => {}
        done => return Some(done.map_err(pcurve)),
    }
    let view = draft.face(f)?;
    let surface = view.surface().clone();
    let loops: Vec<Vec<(EdgeId, Sense)>> = view
        .record()
        .loops
        .iter()
        .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
        .collect();
    let given = view.record().given_where(|e| !changed.contains(&e));
    let (records, fitted) = match draft.fitted_loops(
        &surface,
        &loops,
        &given,
        cx.doc,
        cx.settings.proofs,
        budget,
        cx.stop,
    ) {
        Ok(done) => done,
        Err(e) => {
            return Some(Err(
                OffsetError::of_spent(e.kind()).unwrap_or_else(|| pcurve(e))
            ));
        }
    };
    if fitted.iter().any(|u| !u.proved || u.raise.is_some()) {
        return None;
    }
    draft.edit_face(f, |rec| rec.loops = records)?;
    Some(Ok(()))
}

/// The open face's loop through a lens: its two tangent edges `la`, `lb`, and the arcs with
/// the column between them, all on one closed curve.
struct Chain {
    /// `la` and `lb`, at `A` and `B`.
    tangent: [EdgeId; 2],
    /// The loop's place among the open face's loops.
    at: usize,
    /// The loop.
    record: LoopRecord,
    /// The arcs' places in the loop.
    places: Vec<usize>,
    /// The arcs' uses, in the loop's order.
    uses: Vec<scx_brep::EdgeUse>,
}

impl Chain {
    /// The chain of `lens` in `body` (module docs); `None` where its arcs are not on one
    /// circle or ellipse, the shape [`rewire`] builds. Read in closed form, before any
    /// offset is made.
    fn of(body: &Brep, lens: &Lens, tol: f64) -> Option<Self> {
        let ([la, lb], _, _) = tangent_edges(body, lens.open, lens.round, lens.ends, tol)?;
        let o_face = body.face(lens.open)?;
        let (li, l) = o_face
            .record()
            .loops
            .iter()
            .enumerate()
            .find(|(_, l)| l.uses.iter().any(|u| u.edge == la))?;
        let n = l.uses.len();
        let at = |e: EdgeId| l.uses.iter().position(|u| u.edge == e);
        let (i, j) = (at(la)?, at(lb)?);
        // The chain runs from one tangent edge to the other through arcs with the column
        // alone.
        let arc = |k: usize| {
            l.uses
                .get(k)
                .is_some_and(|u| between(body, u.edge, lens.open, lens.column))
        };
        let walk = |from: usize, to: usize| -> Option<Vec<usize>> {
            let mut out = Vec::new();
            let mut k = (from + 1) % n;
            while k != to {
                if !arc(k) {
                    return None;
                }
                out.push(k);
                k = (k + 1) % n;
            }
            (!out.is_empty()).then_some(out)
        };
        let chain = walk(i, j).or_else(|| walk(j, i))?;
        // Every edge on one closed curve: its ends and middle on the first edge's curve, a
        // circle or an ellipse (the plane's section of a cylinder or cone about any axis).
        let curve_of = |e: EdgeId| match &body.edge(e)?.geometry().shape {
            EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval)),
            EdgeShape::Collapsed => None,
        };
        let uses: Vec<scx_brep::EdgeUse> = chain
            .iter()
            .filter_map(|&k| l.uses.get(k).cloned())
            .collect();
        let (first, _) = curve_of(uses.first()?.edge)?;
        // A NURBS curve closed on itself, every arc an interval of that one curve: the pin's
        // `whole_of` takes an offset edge's whole curve where it is closed.
        if let Curve::Nurbs(n) = &first {
            let over = n.domain();
            let ends = [over.min(), over.max()].map(|t| first.point(t));
            let closed = (ends[0] - ends[1]).length() <= tol;
            let one = uses
                .iter()
                .all(|u| curve_of(u.edge).is_some_and(|(c, _)| c == first));
            return (closed && one).then_some(Self {
                tangent: [la, lb],
                at: li,
                record: l.clone(),
                places: chain,
                uses,
            });
        }
        if !matches!(first, Curve::Circle(_) | Curve::Ellipse(_)) {
            return None;
        }
        // A circle's or ellipse's inversion is a closed form and never refuses.
        for u in &uses {
            let (c, ivl) = curve_of(u.edge)?;
            for t in [ivl.min(), ivl.mid(), ivl.max()] {
                if first.invert(c.point(t), None).ok()?.foot().distance > tol {
                    return None;
                }
            }
        }
        Some(Self {
            tangent: [la, lb],
            at: li,
            record: l.clone(),
            places: chain,
            uses,
        })
    }
}

/// One lens rewired in `draft` (module docs), with the two edges whose curves it changed (the
/// line run on, the column's last edge run round); `None` where its shape is not one this
/// builds. `look` is asked before the vertex merged and before each run of a crossing read there.
fn rewire(
    draft: &mut scx_brep::Draft,
    body: &Brep,
    lens: &Lens,
    tol: f64,
    look: &mut impl FnMut() -> Option<()>,
) -> Option<[EdgeId; 2]> {
    let [a, b] = lens.ends;
    let Chain {
        tangent: [la, lb],
        at: li,
        record: l,
        places: chain,
        uses: chain_uses,
    } = Chain::of(body, lens, tol)?;
    let curve_of = |e: EdgeId| match &body.edge(e)?.geometry().shape {
        EdgeShape::Curve { curve, interval } => Some((curve.clone(), *interval)),
        EdgeShape::Collapsed => None,
    };

    // The line: la runs on to lb's far end.
    let la_geom = body.edge(la)?.geometry().clone();
    let lb_geom = body.edge(lb)?.geometry().clone();
    let far = if lb_geom.ends[0] == b {
        lb_geom.ends[1]
    } else {
        lb_geom.ends[0]
    };
    let far_point = body.vertex(far)?.point();
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        interval,
    } = la_geom.shape.clone()
    else {
        return None;
    };
    let dir = line.direction();
    let t_far = (far_point - line.origin()).dot(dir) / dir.dot(dir);
    let (ends, ivl) = if la_geom.ends[1] == a {
        (
            [la_geom.ends[0], far],
            Extent1d::new(interval.min(), t_far)?,
        )
    } else if la_geom.ends[0] == a {
        (
            [far, la_geom.ends[1]],
            Extent1d::new(t_far, interval.max())?,
        )
    } else {
        return None;
    };
    {
        let g = draft.edge_mut(la)?;
        g.ends = ends;
        g.shape = EdgeShape::Curve {
            curve: Curve::Line(line),
            interval: ivl,
        };
    }

    // The arc reaching B runs on round its closed curve to A, and B goes.
    let a_point = body.vertex(a)?.point();
    let last = chain_uses.iter().map(|u| u.edge).find(|&e| {
        body.edge(e)
            .is_some_and(|ed| ed.geometry().ends.contains(&b))
    })?;
    let (c, ivl) = curve_of(last)?;
    let ends_last = body.edge(last)?.geometry().ends;
    let (c, ivl, turn, ta) = if let Curve::Nurbs(n) = &c {
        // A closed NURBS curve is begun again at the last arc's far end from B, its run
        // round to A then inside its knots ([`round_from`]); A is the end of the arc at A.
        let at_a = chain_uses.iter().find_map(|u| {
            let g = body.edge(u.edge)?.geometry();
            let EdgeShape::Curve { interval, .. } = g.shape else {
                return None;
            };
            if g.ends[0] == a {
                Some(interval.min())
            } else if g.ends[1] == a {
                Some(interval.max())
            } else {
                None
            }
        })?;
        let from = if ends_last[1] == b {
            ivl.min()
        } else {
            ivl.max()
        };
        let turn = n.domain().length();
        let (n, shift) = round_from(n, from, ivl, tol)?;
        let ivl = Extent1d::new(ivl.min() + shift, ivl.max() + shift)?;
        (Curve::Nurbs(std::sync::Arc::new(n)), ivl, turn, at_a)
    } else {
        let turn = c.domain().period()?;
        let ta = c.invert(a_point, None).ok()?.foot().at;
        (c, ivl, turn, ta)
    };
    let (new_ends, new_ivl) = if ends_last[1] == b {
        let to = turn_from(ta, ivl.max(), turn);
        ([ends_last[0], a], Extent1d::new(ivl.min(), to)?)
    } else {
        // Run backwards from the start: the last whole turn below it.
        let to = turn_from(ta, ivl.min(), turn) - turn;
        ([a, ends_last[1]], Extent1d::new(to, ivl.max())?)
    };
    {
        let g = draft.edge_mut(last)?;
        g.ends = new_ends;
        g.shape = EdgeShape::Curve {
            curve: c,
            interval: new_ivl,
        };
    }

    // The open face: the chain a loop of its own, lb gone.
    let chain_set: BTreeSet<usize> = chain.iter().copied().collect();
    let hole = LoopRecord::new(chain_uses);
    let outer = LoopRecord::new(
        l.uses
            .iter()
            .enumerate()
            .filter(|(k, u)| !chain_set.contains(k) && u.edge != lb)
            .map(|(_, u)| u.clone())
            .collect(),
    );
    draft.edit_face(lens.open, |rec| {
        if let Some(at) = rec.loops.get_mut(li) {
            *at = outer;
        }
        rec.loops.push(hole);
    })?;
    // The round: E and lb gone from its loop.
    let e = lens.edge;
    draft.edit_face(lens.round, |rec| {
        for l in &mut rec.loops {
            l.uses.retain(|u| u.edge != e && u.edge != lb);
        }
    })?;
    // The column: E gone.
    draft.edit_face(lens.column, |rec| {
        for l in &mut rec.loops {
            l.uses.retain(|u| u.edge != e);
        }
    })?;
    draft.remove_edge(e)?;
    draft.merge_edge(lb, la)?;
    (draft.merge_vertices(&[b], a, &mut || look().ok_or(())).ok())??;
    Some([la, last])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::net::OffsetNetError;
    use scx_surface::Cone;

    /// A cone column's radius runs linearly with the height along the open face's normal,
    /// either way its axis points; a cone whose apex lies within the heights has no radius
    /// there and decides nothing, nor does a column leaning off the normal.
    #[test]
    fn a_cone_columns_radius_is_read_at_each_height_and_its_apex_decides_nothing() {
        let tol = 1e-9;
        let wall = (Point3::new(0.0, 5.0, 0.0), Vec3::Y);
        let open = (Point3::new(0.0, 0.0, 11.0), Vec3::Z);
        let k = 0.1_f64;
        for z in [Vec3::Z, -Vec3::Z] {
            // radius 4 at z = 10, narrowing upward by 0.1 a mm
            let f = Frame::new(Point3::new(0.0, 0.0, 10.0), z, Vec3::X).unwrap();
            let half = scx_num::fmath::atan(-k * z.z);
            let c =
                Surface::Cone(Cone::new(f, Length::from_mm(4.0), half, Sense::Forward).unwrap());
            let (r, d) = column_radii(&c, open, [0.0, -1.0], wall, tol).unwrap();
            assert!(
                (r[0] - 3.9).abs() < 1e-12 && (r[1] - 4.0).abs() < 1e-12,
                "{r:?}"
            );
            assert!((d + 5.0).abs() < 1e-12);
        }
        // the apex at z = 11.5, between the heights 0 and 1 above the open plane
        let f = Frame::new(Point3::new(0.0, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap();
        let c = Surface::Cone(
            Cone::new(
                f,
                Length::from_mm(1.5),
                scx_num::fmath::atan(-1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        assert!(column_radii(&c, open, [1.0, 0.0], wall, tol).is_none());
        // a column leaning off the normal
        let lean = Frame::new(
            Point3::new(0.0, 0.0, 10.0),
            Vec3::new(0.1, 0.0, 1.0),
            Vec3::Y,
        );
        let c = Surface::Cone(
            Cone::new(lean.unwrap(), Length::from_mm(4.0), 0.1, Sense::Forward).unwrap(),
        );
        assert!(column_radii(&c, open, [0.0, -1.0], wall, tol).is_none());
    }

    /// A box, its top edge at y = 7.15 rounded 3.3, and `boss` across the round's edge on the top; and
    /// the top, the face to open.
    fn with_boss(boss: &Brep, cx: &mut Cx<'_>) -> (Brep, BTreeSet<FaceId>) {
        let mm = Length::from_mm;
        let at = Frame::new(Point3::new(11.2, -7.15, 0.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&at, [23.9, 14.3, 11.0].map(mm), cx).unwrap();
        let on = |p: Point3| (p.z - 11.0).abs() < 1e-9 && (p.y - 7.15).abs() < 1e-9;
        let rim = |e: &scx_brep::Edge<'_>| on(e.start().point()) && on(e.end().point());
        let ask = scx_blend::BlendAsk {
            edges: vec![block.body.edges().find(rim).unwrap().id()],
            size: scx_blend::Size::Radius(mm(3.3)),
            section: scx_surface::blend::Section::Circle,
        };
        let round = scx_blend::blend(&block.body, &[ask], cx).unwrap();
        let op = scx_boolean::BooleanOp::Union;
        let body = (scx_boolean::boolean(&round.done.body, boss, op, cx).unwrap()).body;
        let flat = |f: &scx_brep::Face<'_>| {
            matches!(f.surface(), Surface::Plane(p) if p.frame().z().z.abs() > 0.5
                && (p.frame().origin().z - 11.0).abs() < 1e-9)
        };
        let open = BTreeSet::from([body.faces().find(flat).unwrap().id()]);
        (body, open)
    }

    /// The merge of a lens's ends is on the caller's balance: a unit, and one for each run of another
    /// point brought, left there where it ends well, a unit short, or at a stop.
    #[test]
    fn a_lens_is_paid_from_the_callers_balance() {
        use scx_brep::op::PlainCx;
        const SPENT: u64 = 700;
        let doc = scx_brep::Document::default();
        let mut own = PlainCx::new();
        let mut cx = own.cx(&doc);
        let mm = Length::from_mm;
        let at = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let boss = scx_make::cylinder(&at(16.5, 0.0, 10.5), mm(4.3), mm(9.3), &mut cx).unwrap();
        let (body, open) = with_boss(&boss.body, &mut cx);
        let wall = mm(-1.1);
        let [lens] = lenses(&body, &open, wall, &mut Budget::unlimited(), cx.stop).unwrap()[..]
        else {
            unreachable!("one lens")
        };

        let run = |i: u32| {
            let wall = |x: f64, r: f64| Cylinder::new(at(x, 0.0, 0.0), mm(r), Sense::Forward);
            let walls = [wall(0.0, 5.0).unwrap(), wall(f64::from(i), 4.0).unwrap()];
            scx_brep::CrossingRun::new(Point3::new(1.0, 2.0, 3.0), walls, mm(1e-4)).unwrap()
        };
        for runs in [0, 1000] {
            let mut d = body.edit();
            for v in lens.ends {
                let runs = (1..=runs).map(run).collect();
                d.vertex_mut(v).unwrap().set_crossing_runs(runs);
            }
            let body = d.finish(&doc).unwrap().0;
            let units = 1 + u64::from(runs);
            let mut made = |grant: u64, stop: &Stop| {
                let mut left = Budget::new(grant);
                left.record(SPENT);
                let cx = own.cx_stopping(&doc, stop);
                let got = rewired(&body, &open, wall, &mut left, &cx);
                (got.map(|b| b.is_some()), left.used() - SPENT)
            };
            let (free, set) = (Stop::new(), Stop::new());
            set.set();
            assert_eq!(made(SPENT + units, &free), (Ok(true), units));
            let short = made(SPENT + units - 1, &free);
            assert_eq!(short, (Err(OffsetError::Exhausted), units));
            let (ended, took) = made(u64::MAX, &set);
            assert!(!matches!(ended, Ok(true)) && took == 0, "{ended:?}");
        }
    }

    /// A column that no closed form decides is asked of the intersector, and a net of its certified
    /// offset first: that is on the caller's balance too. Whatever grant is short ends it as a spent
    /// budget and a set stop as a stop, never as a body with no lens.
    #[test]
    fn the_look_at_a_column_is_paid_from_the_callers_balance() {
        use scx_brep::op::{PlainCx, Proofs};
        let doc = scx_brep::Document::default();
        let mut own = PlainCx::new();
        let mut cx = own.cx(&doc);
        let mm = Length::from_mm;
        // a rod leaning 5 degrees, its foot in the box
        let lean = 5.0_f64.to_radians();
        let way = Vec3::new(scx_num::fmath::sin(lean), 0.0, scx_num::fmath::cos(lean));
        let foot = Point3::new(16.5, 0.0, 10.5);
        let leaned = Frame::new(foot - way * 3.0, way, -Vec3::Y).unwrap();
        let rod = scx_make::cylinder(&leaned, mm(4.3), mm(15.0), &mut cx).unwrap();
        let (leaning, top) = with_boss(&rod.body, &mut cx);
        // an upright one, its wall the cylinder's net
        let upright = Frame::new(foot, Vec3::Z, Vec3::new(0.8, 0.6, 0.0)).unwrap();
        let rod = scx_make::cylinder(&upright, mm(4.3), mm(9.3), &mut cx).unwrap();
        let (round, top_round) = with_boss(&rod.body, &mut cx);
        let wall = (round.faces())
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() > 4.0))
            .unwrap();
        let id = wall.id();
        let net = wall.surface().to_nurbs(&wall.uv_box().unwrap()).unwrap();
        let net = std::sync::Arc::new(net).with_smooth_periods();
        let mut d = round.edit();
        d.face_mut(id).unwrap().surface = Surface::Nurbs(net);
        let (free, set) = (Stop::new(), Stop::new());
        let all = &mut Budget::unlimited();
        d.write_pcurves_fitting(id, &doc, Proofs::Prove, all, &free)
            .unwrap();
        let as_net = d.finish(&doc).unwrap().0;
        set.set();
        for (what, body, open) in [("leaning", &leaning, top), ("a net", &as_net, top_round)] {
            let mut made = |grant: u64, stop: &Stop| {
                let mut left = Budget::new(grant);
                let cx = own.cx_stopping(&doc, stop);
                let got = rewired(body, &open, mm(-1.1), &mut left, &cx);
                (got.map(|b| b.is_some()), left.used())
            };
            let (got, cost) = made(u64::MAX, &free);
            assert_eq!(got, Ok(true), "{what}");
            assert_eq!(made(cost, &free).0, Ok(true), "{what}");
            let tenths = (0..10).map(|k| cost * k / 10);
            for grant in tenths.chain([1, 2, cost - 1]) {
                let short = made(grant, &free).0;
                assert_eq!(
                    short,
                    Err(OffsetError::Exhausted),
                    "{what}: {grant} of {cost}"
                );
            }
            assert_eq!(made(u64::MAX, &set).0, Err(OffsetError::Stopped), "{what}");
        }
    }

    /// A rod bent as a ring is asked of the intersector, which takes what is left of a small grant
    /// whole and no more: that is a spent budget too, never a body with no lens.
    #[test]
    fn a_grant_the_intersector_takes_whole_is_spent() {
        use scx_brep::op::PlainCx;
        let doc = scx_brep::Document::default();
        let mut own = PlainCx::new();
        let mut cx = own.cx(&doc);
        let mm = Length::from_mm;
        // the ring's axis along the round's: it stands upright where it leaves the box, its seams
        // away from the round
        let middle = Point3::new(16.5, 30.0, 11.0);
        let ring = Frame::new(middle, Vec3::X, Vec3::Y).unwrap();
        let ring = scx_make::torus(&ring, mm(30.0), mm(4.3), &mut cx).unwrap();
        let (body, open) = with_boss(&ring.body, &mut cx);
        let free = Stop::new();
        let made = |grant: u64| {
            let mut left = Budget::new(grant);
            let got = lenses(&body, &open, mm(-1.1), &mut left, &free);
            (got.map(|l| l.len()), left.used())
        };
        let (got, cost) = made(u64::MAX);
        assert_eq!(got, Ok(1));
        assert_eq!(made(cost), (Ok(1), cost));
        let tenths = (0..10).map(|k| cost * k / 10);
        for grant in tenths.chain([1, 2, cost - 1]) {
            let short = made(grant).0;
            assert_eq!(short, Err(OffsetError::Exhausted), "{grant} of {cost}");
        }
    }

    /// A step that gives up within its own limits says `Exhausted` too: that is a refusal, no lens, as
    /// long as the caller's budget is not at its end and its stop not set.
    #[test]
    fn a_steps_own_limit_is_no_end_of_the_callers() {
        let fell_short = || {
            let e = OffsetNetError::NotCertified {
                proof: scx_surface::OffsetProof::Certified,
                bound: 1.0,
            };
            assert_eq!(e.kind(), scx_base::error::ErrorKind::Exhausted);
            Err::<(), _>(e)
        };
        let (free, set) = (Stop::new(), Stop::new());
        set.set();
        let mut left = Budget::new(5);
        left.charge(5).unwrap();
        assert_eq!(answered(fell_short(), &mut left, &free), Ok(None));
        let stopped = answered(fell_short(), &mut left, &set);
        assert_eq!(stopped, Err(OffsetError::Stopped));
        assert!(left.charge(1).is_err());
        let spent = answered(fell_short(), &mut left, &free);
        assert_eq!(spent, Err(OffsetError::Exhausted));
    }
}
