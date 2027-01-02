// Written for solidcorex. Apache-2.0.
//! [`imprint_curves`]: curves lying on one face are imprinted and the regions they bound
//! returned (research 75 §13, `BO13b`; the pin's `split_face_by_curves`).
//!
//! The curves are read in the plane of the face as lines and circular arcs (a curve with no
//! exact pcurve there waits for the fitter). Each curve is crossed with the face's boundary
//! and with every other curve by `scx_planar::crossings`, so every meet is certified and
//! moved onto both curves by the closed form; the meets within coincidence of each other are
//! one point. Between its consecutive points a curve is kept where its middle lies inside the
//! face, and each kept piece is a [`Section`] of stage 5 over merged points naming the face's
//! vertices and edges, so the imprint is the one [`imprint`](crate::imprint) writes: the
//! face's edges cut, each piece a new edge with its exact pcurve, the face traced into its
//! regions. Nothing is classified; the body's volume and outward sense are unchanged. Each new
//! edge and vertex names the curves it comes from ([`Imprinted::edges`], [`Imprinted::vertices`]).

use core::f64::consts::TAU;
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Outcome};
use scx_brep::{Brep, Changes, Draft, EdgeId, FaceId, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Atom, Bbox, CrossError, Place, Region, Segment, Which, crossings, point_on};
use scx_surface::{OnSurface, Surface, curve_on_surface};

use crate::boolean::{Interference, NoItems};
use crate::contact::On;
use crate::error::{BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::faceface::{FaceFace, Section};
use crate::geom::{Operands, Side, edge_foot, face_foot, recorded};
use crate::imprint::{Dangling, imprint as stage5};
use crate::imprint_op::finish_target;
use crate::planar::{Reads, dist, face_region_reading, local};
use crate::points::Point;

mod joins;
pub(crate) mod uv;

/// A curve to imprint on a face, with the part of it that counts.
#[derive(Debug, Clone, PartialEq)]
pub struct Cut {
    curve: Curve,
    interval: Option<Extent1d>,
}

impl Cut {
    /// The curve over all of it: a line is cut where the face ends, a circle is a whole
    /// circle.
    #[must_use]
    pub const fn whole(curve: Curve) -> Self {
        Self {
            curve,
            interval: None,
        }
    }

    /// The curve over `interval` of its parameter (a curve of a projection, say): each end
    /// of it inside the face must meet the face's boundary or another curve.
    #[must_use]
    pub const fn over(curve: Curve, interval: Extent1d) -> Self {
        Self {
            curve,
            interval: Some(interval),
        }
    }

    /// The curve.
    #[must_use]
    pub const fn curve(&self) -> &Curve {
        &self.curve
    }

    /// The part of the curve that counts, `None` for all of it.
    #[must_use]
    pub const fn interval(&self) -> Option<Extent1d> {
        self.interval
    }
}

/// A region the curves bound: a face of the imprinted body, and a point inside it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CutRegion {
    /// The face in the result.
    pub face: FaceId,
    /// A point of the face, more than the resolution from its boundary, for a caller to pick
    /// the region by (the nearest region to a point it holds).
    pub inside: Point3,
}

/// What a vertex the curves made lies on. A curve is named by its place in the list given to
/// [`imprint_curves`], as [`CutRefusal`] names it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CutVertex {
    /// The curves that end or are cut there, never none: two where two curves cross, and the
    /// one curve at the start of a closed one. A curve that comes to a side from off the face, over
    /// a hole, and ends there is one of them, though no new edge of its own ends there.
    pub curves: BTreeSet<usize>,
    /// The edges of the body given, the face's sides, that the vertex cuts. None inside the face.
    pub sides: BTreeSet<EdgeId>,
}

/// The imprinted body and the regions the curves bound.
#[derive(Debug, Clone)]
pub struct Imprinted {
    /// The body (the face cut), what changed and the work done.
    pub done: Done<NoItems>,
    /// The regions the face became, ascending by face; one for a face the curves only slit.
    pub regions: Vec<CutRegion>,
    /// The curves each edge they made lies along, each named by its place in the list given to
    /// [`imprint_curves`], from 0. The edge's own curve is the curve given, over a stretch of that
    /// curve's own parameter. An end of the curve that lies on a side is read at the side, so the
    /// stretch may end a hair past the end given; on a closed circle or ellipse it may run past the
    /// end of the turn given, into the next. The pieces of a side that a curve cuts come from that
    /// side alone ([`Changes`]) and aren't here.
    pub edges: BTreeMap<EdgeId, BTreeSet<usize>>,
    /// What each vertex the curves made lies on, each curve named by its place in the list given
    /// to [`imprint_curves`], from 0. A vertex of the body given that a curve ends at isn't new and
    /// isn't here.
    pub vertices: BTreeMap<VertexId, CutVertex>,
}

impl Outcome for Imprinted {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn warnings(&self) -> Cow<'_, [scx_brep::op::Warning]> {
        Cow::Borrowed(&self.done.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// Why curves were refused for a face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CutRefusal {
    /// No curve was given.
    NoCurves,
    /// The face is not the body's.
    NoFace(FaceId),
    /// The curve (by index) does not lie on the face's surface.
    OffFace(usize),
    /// The curve (by index) lies on the surface but cuts nothing of the face: it is outside
    /// it or along its boundary.
    Misses(usize),
    /// Two curves (by index) share a stretch.
    Overlap([usize; 2]),
    /// The curve (by index) has an end inside the face that meets neither the boundary nor
    /// another curve.
    Dangles(usize),
}

/// Why a curve is not imprinted yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CutUnsupported {
    /// The face's surface is procedural: it has no pcurve fitter.
    Surface(FaceId),
    /// The curve (by index) is not read here: on a plane it is not a line or a circle; on a
    /// curved face it is a whole line, parabola or hyperbola with no interval.
    Curve(usize),
    /// The curve (by index) has no pcurve in one piece on the face's surface: it crosses
    /// the surface's seam or a pole, or the fit did not reach the zone.
    Pcurve(usize),
    /// Where the curve (by index) meets the face's boundary or another curve, or which side
    /// of the boundary a stretch of it lies on, is not decided: a touch, or a shared
    /// stretch. Or whether it lies on the face at all, its distance not told from the zone.
    Undecided(usize),
}

/// One cut curve read in the face's plane.
struct Read {
    curve: Curve,
    /// The parameters the cut covers.
    span: Extent1d,
    /// A whole circle: no ends, every point of it the same as the next turn's.
    closed: bool,
    atoms: Vec<Atom>,
}

/// Curves `curves` imprinted on `face` of `body`, built in `body.edit()`.
///
/// The face's edges are cut where a curve meets them (and so the neighbouring faces' uses
/// of them), each stretch of a curve inside the face is a new edge with its exact pcurve,
/// and the face is split into the regions the curves bound: the pieces of `face` in
/// [`Done::changes`], and as [`Imprinted::regions`] each with a point inside it. A
/// curve is read over its [`Cut`]: a line of no interval is cut where the face ends, a
/// circle is whole. Where two curves cross, or two circles touch, both are cut there; a stretch along the face's
/// boundary cuts nothing. On a face that is not a plane (a quadric, a NURBS or another
/// parametric surface) each curve gets its pcurve from the fitter and meets the boundary in
/// uv (the `uv` route, `PF105`); its pieces' pcurves are the fitted ones.
///
/// # Errors
///
/// - [`BooleanRefusal::Cut`]: no curve, a face that is not the body's, a curve off the
///   surface, outside the face or along its boundary only, two curves sharing a stretch, or
///   a curve with an end inside the face that meets nothing;
/// - [`BooleanUnsupported::Cut`]: a procedural face, on a plane a curve that is not a line
///   or a circle, on another surface a whole line of no interval, a curve with no pcurve in
///   one piece ([`CutUnsupported::Pcurve`]), a meet not decided
///   ([`CutUnsupported::Undecided`]), and as [`planar`](crate::planar) crossings the
///   certified arithmetic cannot settle;
/// - [`BooleanRefusal::OtherDocument`], exhaustion and stop as the other entries.
///
/// The work of a call that fails is noted in the scratch
/// ([`Scratch::unreported`](scx_brep::op::Scratch::unreported)): a caller that drops the curve a
/// refusal names and asks again charges it to its own budget.
pub fn imprint_curves(
    body: &Brep,
    face: FaceId,
    curves: &[Cut],
    cx: &mut Cx<'_>,
) -> Result<Imprinted, BooleanError> {
    cx.own_budget(|budget, cx| imprinted_on(body, face, curves, budget, cx))
}

/// [`imprint_curves`] on `budget`.
fn imprinted_on(
    body: &Brep,
    face: FaceId,
    curves: &[Cut],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Imprinted, BooleanError> {
    let res = cx.doc.resolution();
    if body.resolution() != res {
        return Err(BooleanError::Refused(BooleanRefusal::OtherDocument {
            operand: Side::A.operand(),
        }));
    }
    let refuse = |c| BooleanError::Refused(BooleanRefusal::Cut(c));
    if curves.is_empty() {
        return Err(refuse(CutRefusal::NoCurves));
    }
    let view = body
        .face(face)
        .ok_or_else(|| refuse(CutRefusal::NoFace(face)))?;
    let Surface::Plane(plane) = view.surface() else {
        return uv::imprint_uv(body, view, curves, budget, cx);
    };
    // A spline lying on the plane has no line or arc atoms to cross here: the curves go to
    // the uv route, as the pin's `merge_curves_on_surface` reads every face in its uv (a
    // round's rail on a planar wall, row PF101).
    if curves.iter().any(|c| matches!(c.curve(), Curve::Nurbs(_))) {
        let clipped = clipped_lines(view, curves);
        return uv::imprint_uv(body, view, &clipped, budget, cx);
    }
    let frame = *plane.frame();
    let stop = cx.stop;
    // The boundary read once, cubics too: a plane face with a free-form stretch goes to the
    // uv route, as the pin's `merge_curves_on_surface` classifies every face in its uv (the
    // plane's meets below have no cubic atoms, PF1181), and so does one with an edge the region
    // has no segment for at all (a spline of several spans: a round's rail beside an oval foot,
    // PF10769).
    // `WithCubics` reads no edge span by span: nothing is owed
    // A face whose boundary passes a vertex twice, a round's ring that touches the side's edge there
    // (row PF11409), is no region of the plane's kind, which has every loop clear of itself: the uv
    // route reads its edges one by one.
    let region = match face_region_reading(view, Side::A, &frame, res, Reads::WithCubics) {
        Ok(region) => Some(region),
        Err(BooleanError::Unsupported(BooleanUnsupported::PlanarEdge { .. })) => None,
        Err(e @ BooleanError::Refused(BooleanRefusal::BadProfile { .. })) => {
            if !pinched(view, budget, stop)? {
                return Err(e);
            }
            None
        }
        Err(e) => return Err(e),
    };
    let Some(region) = region.filter(|r| {
        !core::iter::once(r.outer())
            .chain(r.holes())
            .any(|lp| lp.segments().iter().any(Segment::is_general))
    }) else {
        let clipped = clipped_lines(view, curves);
        return uv::imprint_uv(body, view, &clipped, budget, cx);
    };
    let mut boundary: Vec<Atom> = Vec::new();
    for lp in core::iter::once(region.outer()).chain(region.holes()) {
        for s in lp.segments() {
            boundary.extend(Atom::split(*s, Which::A, 0));
        }
    }
    let reach = reach_of(&boundary);
    let cuts = read(body, view, curves, &frame, reach, res, budget, stop)?;
    let coin = coincidence(body, res);
    let mut pts: Vec<Point2> = Vec::new();
    let mut marks: Vec<Vec<(usize, Point2)>> = vec![Vec::new(); cuts.len()];
    // Two circles touching meet at their touch, a closed form: each is parted there, as the
    // pin's merge parts a circle where the next one reaches it, and stage 5 orders the two
    // tangent pairs at that vertex by their curvatures. The crossings would find the touch
    // singular, so they are not asked of such a pair.
    let touching = touching_cuts(&cuts, &frame, reach, res.zone().mm());
    for &([i, j], p) in &touching {
        let (at, _) = local(&frame, p);
        note(&mut marks, &mut pts, i, at, coin);
        note(&mut marks, &mut pts, j, at, coin);
    }
    // Where one goes on as another, which no crossing tells.
    let joins = joins::joined(&cuts, &frame, res.zone().mm(), &mut || {
        stop.check().map_err(|_| BooleanError::Cancelled)?;
        budget.charge(1).map_err(BooleanError::of_budget)
    })?;
    // Each cut against the boundary, then the later cuts.
    for (i, c) in cuts.iter().enumerate() {
        for p in &c.atoms {
            for q in &boundary {
                for at in meets(p, q, res, budget, stop, &mut 0.0)? {
                    note(&mut marks, &mut pts, i, at, coin);
                }
            }
        }
        // An end at a corner may be a rounding short of both the edges that meet there, and so
        // between the ends of neither: no meet tells it.
        for t in [c.span.min(), c.span.max()] {
            let end = c.curve.point(t);
            let at = local(&frame, end).0;
            // one outside the face's box is at none: a whole line's ends are far off
            let [lo, hi] = reach;
            let near = (lo.x - at.x).max(at.x - hi.x) <= 2.0 * coin
                && (lo.y - at.y).max(at.y - hi.y) <= 2.0 * coin;
            if c.closed || !near {
                continue;
            }
            let on = marks.get(i).map_or(&[][..], Vec::as_slice);
            if !told(on, at, coin, &mut || one_more(budget, stop))?
                && at_corner(view, end, coin, budget, stop)?
            {
                note(&mut marks, &mut pts, i, at, coin);
            }
        }
        for (j, d) in cuts.iter().enumerate().skip(i + 1) {
            if touching.iter().any(|&(pair, _)| pair == [i, j]) {
                continue;
            }
            let join = joins.binary_search_by_key(&[i, j], |x| x.pair).ok();
            let join = join.and_then(|k| joins.get(k));
            for &at in join.iter().flat_map(|x| &x.at) {
                note(&mut marks, &mut pts, i, at, coin);
                note(&mut marks, &mut pts, j, at, coin);
            }
            // What the two run along together, as seen from above, is told over all their atoms: a stretch over an
            // atom's end is in parts.
            let told = join.is_some_and(|x| x.told);
            let least = joins::seen(c, &frame).min(joins::seen(d, &frame));
            let mut along = 0.0;
            for p in &c.atoms {
                for q in &d.atoms {
                    for at in meets(p, q, res, budget, stop, &mut along)? {
                        note(&mut marks, &mut pts, i, at, coin);
                        note(&mut marks, &mut pts, j, at, coin);
                    }
                    if !told && along > res.zone().mm() * least {
                        return Err(refuse(CutRefusal::Overlap([i, j])));
                    }
                }
            }
        }
    }
    // The pieces each cut keeps, between its consecutive points.
    let mut kept: Vec<Piece> = Vec::new();
    for (i, c) in cuts.iter().enumerate() {
        let before = kept.len();
        let ms = marks.get(i).map_or(&[][..], Vec::as_slice);
        let at = pieces(i, c, ms, &pts, &region, &frame, coin)?;
        kept.extend(at);
        if kept.len() == before {
            return Err(refuse(CutRefusal::Misses(i)));
        }
    }
    // Merged points for stage 5: each with what of the face passes through it.
    let (points, feet) = merged(body, view, &pts, &frame, budget, stop)?;
    let met: Vec<Vec<usize>> = (marks.iter())
        .map(|m| m.iter().map(|(k, _)| *k).collect())
        .collect();
    imprint_kept(body, face, (points, feet), (&kept, &met), cx, budget)
}

/// The entries of a list read for one unit of budget and one look at the stop.
const BLOCK: usize = 64;

/// One unit of `budget`, after a look at `stop`.
///
/// # Errors
///
/// A spent budget and a stop.
fn one_more(budget: &mut Budget, stop: &Stop) -> Result<(), BooleanError> {
    stop.check()?;
    budget.charge(1).map_err(BooleanError::of_budget)
}

/// Whether one of a cut's `marks` is within `coin` of `at`. `pay` is asked before each [`BLOCK`].
///
/// # Errors
///
/// `pay`'s.
fn told(
    marks: &[(usize, Point2)],
    at: Point2,
    coin: f64,
    pay: &mut impl FnMut() -> Result<(), BooleanError>,
) -> Result<bool, BooleanError> {
    for block in marks.chunks(BLOCK) {
        pay()?;
        if block.iter().any(|(_, q)| dist(*q, at) <= coin) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `end` is within `coin` of a vertex of the boundary of `view`: a unit of `budget` and a
/// look at `stop` for each use read.
///
/// # Errors
///
/// A spent budget and a stop.
fn at_corner(
    view: scx_brep::Face<'_>,
    end: Point3,
    coin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for u in view.uses() {
        one_more(budget, stop)?;
        if u.start().point().distance(end) <= coin {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the boundary of `view` passes one of its vertices more than once.
///
/// # Errors
///
/// A spent budget and a stop.
fn pinched(
    view: scx_brep::Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let mut seen = BTreeSet::new();
    for u in view.uses() {
        stop.check()?;
        budget.charge(1).map_err(BooleanError::of_budget)?;
        if !seen.insert(u.start().id()) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// `curves` with each whole line bounded to the plane face's uv box (widened by its own
/// size), which the uv route needs: a whole line has no ends of its own, and the stretches
/// outside the face are dropped there as the plane route drops them.
fn clipped_lines(view: scx_brep::Face<'_>, curves: &[Cut]) -> Vec<Cut> {
    let corners: Vec<Point3> = view.uv_box().map_or_else(Vec::new, |b| {
        let (u, v) = (b.x_interval(), b.y_interval());
        let (du, dv) = (u.length(), v.length());
        [
            (u.min() - du, v.min() - dv),
            (u.max() + du, v.min() - dv),
            (u.min() - du, v.max() + dv),
            (u.max() + du, v.max() + dv),
        ]
        .map(|(x, y)| view.surface().point(Point2::new(x, y)))
        .to_vec()
    });
    curves
        .iter()
        .map(|c| match (&c.curve, c.interval) {
            (Curve::Line(l), None) => {
                let d = l.direction();
                let at = |p: Point3| (p - l.origin()).dot(d) / d.dot(d);
                let (lo, hi) = corners
                    .iter()
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &p| {
                        (lo.min(at(p)), hi.max(at(p)))
                    });
                Extent1d::new(lo, hi).map_or_else(|| c.clone(), |t| Cut::over(c.curve.clone(), t))
            }
            _ => c.clone(),
        })
        .collect()
}

/// The kept pieces imprinted on `face` of `body` over the merged `points` they end at, and
/// the regions the face became: what both routes, the plane's and the uv's, end with.
///
/// A piece's end inside the face that no other piece reaches is a hanging curve,
/// [`CutRefusal::Dangles`]. `feet` are the curved NURBS edges of the face a point was placed
/// on through its foot: what the build makes from them owes
/// [`Owed::NurbsEdgeFoot`](scx_num::cert::Owed::NurbsEdgeFoot), recorded on the result as the
/// Boolean records it (80 `BO23k` as built). `met` are the points each curve given was met at, by
/// the curve's place: a curve that only comes to a side over a hole keeps no piece there, and its
/// point cuts the side all the same.
pub(crate) fn imprint_kept(
    body: &Brep,
    face: FaceId,
    (points, feet): (Vec<Point>, BTreeSet<(Side, EdgeId)>),
    (kept, met): (&[Piece], &[Vec<usize>]),
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Imprinted, BooleanError> {
    let refuse = |c| BooleanError::Refused(BooleanRefusal::Cut(c));
    let mut degree: BTreeMap<usize, usize> = BTreeMap::new();
    for k in kept {
        if let Some([p, q]) = k.ends {
            *degree.entry(p).or_default() += 1;
            *degree.entry(q).or_default() += 1;
        }
    }
    for k in kept {
        let Some(ends) = k.ends else { continue };
        for p in ends {
            let on_face_only = points
                .get(p)
                .is_some_and(|x| x.on[0].iter().all(|o| matches!(o, On::Face { .. })));
            if on_face_only && degree.get(&p).copied().unwrap_or(0) < 2 {
                return Err(refuse(CutRefusal::Dangles(k.cut)));
            }
        }
    }
    let empty = Draft::new()
        .finish(cx.doc)
        .map_err(|_| BooleanError::Defect(crate::error::BooleanDefect::Draft))?
        .0;
    let ops = Operands { a: body, b: &empty };
    let found = Interference {
        cuts: Vec::new(),
        pairs: Vec::new(),
        points,
        spans: Vec::new(),
        apart: Vec::new(),
        touched: crate::contact::Touched::default(),
        feet: BTreeSet::new(),
        ranged: BTreeSet::new(),
        readings: crate::reading::Readings::default(),
        tangent: Vec::new(),
        pinch: None,
        links: None,
        touches: Vec::new(),
        shortened: Vec::new(),
        shut: Vec::new(),
    };
    let ff = FaceFace {
        sections: kept
            .iter()
            .map(|k| Section {
                faces: [face, face],
                curve: k.curve.clone(),
                t: k.t,
                contact: scx_ssi::analytic::Contact::Transversal,
                ends: k.ends,
                pcurves: [k.pcurve.clone(), None],
                sampled: None,
                stated: None,
                gaps: [None, None],
                near: Length::ZERO,
                near_faces: false,
            })
            .collect(),
        feet,
        ..FaceFace::default()
    };
    let m = stage5(
        ops,
        &found,
        &ff,
        *cx.doc,
        cx.settings.proofs,
        Dangling::Dropped,
        budget,
        cx.stop,
    )?;
    let ids = m.pieces.get(&(Side::A, face)).cloned().unwrap_or_default();
    // Each kept piece's edge and each point's vertex, in the order they were handed in.
    let (sections, at) = (m.sections.clone(), m.points.clone());
    let mut done = finish_target(m, cx, budget)?;
    let (edges, vertices) = names(
        [body, &done.body],
        (kept, &sections),
        met,
        (&found.points, &at),
        &mut || one_more(budget, cx.stop),
    )?;
    // `finish_target` closed the report before the names were read
    done.report.work = budget.used();
    let mut regions = Vec::with_capacity(ids.len());
    for id in ids {
        let f = done
            .body
            .face(id)
            .ok_or(BooleanError::Defect(crate::error::BooleanDefect::Draft))?;
        let uv = f.record().inner_uv().ok_or(BooleanError::Defect(
            crate::error::BooleanDefect::Trace {
                operand: Side::A.operand(),
                face: id,
            },
        ))?;
        regions.push(CutRegion {
            face: id,
            inside: f.surface().point(uv),
        });
    }
    regions.sort_by_key(|r| r.face);
    Ok(Imprinted {
        done,
        regions,
        edges,
        vertices,
    })
}

/// The curves each new edge of `out` lies along, and what each new vertex lies on
/// ([`Imprinted::edges`], [`Imprinted::vertices`]): read off the build, `sections` the edge of each
/// piece of `kept`, `met` the points each curve was met at, and `at` the vertex of each of `points`.
/// A piece or a point the build left out has none. `pay` is asked before each [`BLOCK`].
///
/// # Errors
///
/// `pay`'s.
#[expect(clippy::type_complexity, reason = "the two fields of `Imprinted`")]
fn names(
    [body, out]: [&Brep; 2],
    (kept, sections): (&[Piece], &[EdgeId]),
    met: &[Vec<usize>],
    (points, at): (&[Point], &[VertexId]),
    pay: &mut impl FnMut() -> Result<(), BooleanError>,
) -> Result<
    (
        BTreeMap<EdgeId, BTreeSet<usize>>,
        BTreeMap<VertexId, CutVertex>,
    ),
    BooleanError,
> {
    let mut edges: BTreeMap<EdgeId, BTreeSet<usize>> = BTreeMap::new();
    let mut vertices: BTreeMap<VertexId, CutVertex> = BTreeMap::new();
    let new = |v: VertexId| body.vertex(v).is_none() && out.vertex(v).is_some();
    // the ends of the pieces: the start of a closed curve is no meet
    for (kept, sections) in kept.chunks(BLOCK).zip(sections.chunks(BLOCK)) {
        pay()?;
        for (k, e) in kept.iter().zip(sections) {
            let Some(edge) = out.edge(*e) else { continue };
            edges.entry(*e).or_default().insert(k.cut);
            for v in edge.ends().into_iter().filter(|&v| new(v)) {
                vertices.entry(v).or_default().curves.insert(k.cut);
            }
        }
    }
    // and the meets: one that no piece ends at cuts a side too
    for (i, met) in met.iter().enumerate() {
        for met in met.chunks(BLOCK) {
            pay()?;
            for &v in met.iter().filter_map(|&k| at.get(k)) {
                if new(v) {
                    vertices.entry(v).or_default().curves.insert(i);
                }
            }
        }
    }
    for (points, at) in points.chunks(BLOCK).zip(at.chunks(BLOCK)) {
        pay()?;
        for (p, v) in points.iter().zip(at) {
            if let Some(named) = vertices.get_mut(v) {
                named.sides.extend(p.on[0].iter().filter_map(|o| match o {
                    On::Edge { edge, .. } => Some(*edge),
                    _ => None,
                }));
            }
        }
    }
    Ok((edges, vertices))
}

/// Each two circles (by index, ascending) that touch inside the face's box, and the touch,
/// on both their spans.
fn touching_cuts(
    cuts: &[Read],
    frame: &Frame,
    reach: [Point2; 2],
    zone: f64,
) -> Vec<([usize; 2], Point3)> {
    let mut out = Vec::new();
    let [lo, hi] = reach;
    let on_span = |r: &Read, p: Point3| {
        r.closed
            || r.curve.invert(p, None).is_ok_and(|inv| {
                let t = r.span.min() + (inv.foot().at - r.span.min()).rem_euclid(TAU);
                t <= r.span.max()
            })
    };
    for (i, a) in cuts.iter().enumerate() {
        for (j, b) in cuts.iter().enumerate().skip(i + 1) {
            let (Curve::Circle(ca), Curve::Circle(cb)) = (&a.curve, &b.curve) else {
                continue;
            };
            let Some(p) = touch(ca, cb, zone) else {
                continue;
            };
            let (uv, _) = local(frame, p);
            let inside = uv.x >= lo.x - zone
                && uv.x <= hi.x + zone
                && uv.y >= lo.y - zone
                && uv.y <= hi.y + zone;
            if inside && on_span(a, p) && on_span(b, p) {
                out.push(([i, j], p));
            }
        }
    }
    out
}

/// Where two coplanar circles touch, outside or inside, when their centres are a sum or a
/// difference of their radii apart to within `zone`; `None` for concentric circles (equal
/// ones share their stretch, which the crossings refuse) and for circles that cross or miss.
pub(crate) fn touch(a: &scx_curve::Circle, b: &scx_curve::Circle, zone: f64) -> Option<Point3> {
    let (oa, ob) = (a.frame().origin(), b.frame().origin());
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    let d = oa.distance(ob);
    if d <= zone {
        return None;
    }
    let toward = (ob - oa) * (1.0 / d);
    if (d - (ra + rb)).abs() <= zone {
        return Some(oa + toward * ra);
    }
    if (d - (ra - rb).abs()).abs() <= zone {
        // The touch lies on the larger circle, away from its centre through the smaller's.
        return Some(if ra >= rb {
            oa + toward * ra
        } else {
            ob - toward * rb
        });
    }
    None
}

/// The coincidence distance of the document.
fn coincidence(body: &Brep, res: Resolution) -> f64 {
    let ops = Operands { a: body, b: body };
    let _ = res;
    ops.coincidence(None, None)
}

/// The size of the face's boundary: a box over every atom, for a line's chord.
fn reach_of(boundary: &[Atom]) -> [Point2; 2] {
    let boxes: Vec<_> = boundary.iter().map(Atom::bbox).collect();
    let fold = |f: fn(f64, f64) -> f64, get: fn(&Bbox) -> f64| {
        boxes.iter().map(get).reduce(f).unwrap_or(0.0)
    };
    [
        Point2::new(fold(f64::min, |b| b.lo.x), fold(f64::min, |b| b.lo.y)),
        Point2::new(fold(f64::max, |b| b.hi.x), fold(f64::max, |b| b.hi.y)),
    ]
}

/// The point of `p` in the plane `frame`, in space.
pub(crate) fn place(frame: &Frame, p: Point2) -> Point3 {
    frame.origin() + *frame.x() * p.x + *frame.y() * p.y
}

/// Reads each curve: proved on the face's surface, in the plane as atoms.
#[expect(clippy::too_many_arguments, reason = "the call's read-only context")]
fn read(
    body: &Brep,
    view: scx_brep::Face<'_>,
    curves: &[Cut],
    frame: &Frame,
    reach: [Point2; 2],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Read>, BooleanError> {
    let _ = body;
    let refuse = |c| BooleanError::Refused(BooleanRefusal::Cut(c));
    let unsupported =
        |i| BooleanError::Unsupported(BooleanUnsupported::Cut(CutUnsupported::Curve(i)));
    let uv_box = view.uv_box().ok_or_else(|| {
        BooleanError::Defect(crate::error::BooleanDefect::NoUvBox {
            operand: Side::A.operand(),
            face: view.id(),
        })
    })?;
    // The corners of the face's box in space: a line's chord is cut long enough to leave it.
    let [lo, hi] = reach;
    let corners = [
        place(frame, lo),
        place(frame, Point2::new(hi.x, lo.y)),
        place(frame, hi),
        place(frame, Point2::new(lo.x, hi.y)),
    ];
    let mut out = Vec::with_capacity(curves.len());
    for (i, c) in curves.iter().enumerate() {
        let (span, closed) = match (&c.curve, c.interval) {
            (Curve::Line(l), given) => {
                let d = l.direction();
                let dd = d.dot(d);
                let along = |p: Point3| (p - l.origin()).dot(d) / dd;
                let (a, b) = corners
                    .iter()
                    .map(|p| along(*p))
                    .fold((f64::MAX, f64::MIN), |(a, b), t| (a.min(t), b.max(t)));
                let wide = (b - a).abs().max(1.0);
                let span = given.or_else(|| Extent1d::new(a - wide, b + wide));
                (span, false)
            }
            (Curve::Circle(_), Some(t)) if t.length() < TAU - 1e-9 => (Some(t), false),
            (Curve::Circle(_), Some(t)) => (Extent1d::new(t.min(), t.min() + TAU), true),
            (Curve::Circle(_), None) => (Extent1d::new(0.0, TAU), true),
            _ => return Err(unsupported(i)),
        };
        let span = span.ok_or_else(|| unsupported(i))?;
        let on = curve_on_surface(&c.curve, &span, view.surface(), &uv_box, res, budget, stop)
            .map_err(|e| {
                BooleanError::of_surface(
                    e,
                    Side::A.operand(),
                    view.id(),
                    crate::error::NurbsSite::CurveOnSurface,
                )
            })?;
        match on {
            OnSurface::Leaves(_) => return Err(refuse(CutRefusal::OffFace(i))),
            OnSurface::Proved(p) | OnSurface::Isolated(p) if p.is_empty() => {
                return Err(refuse(CutRefusal::Misses(i)));
            }
            _ => {}
        }
        let seg = segment(&c.curve, &span, closed, frame);
        let mut atoms = Vec::new();
        atoms.extend(Atom::split(seg, Which::A, i));
        out.push(Read {
            curve: c.curve.clone(),
            span,
            closed,
            atoms,
        });
    }
    Ok(out)
}

/// The curve over `span` as a plane segment, running with the parameter.
pub(crate) fn segment(curve: &Curve, span: &Extent1d, closed: bool, frame: &Frame) -> Segment {
    let at = |t: f64| local(frame, curve.point(t)).0;
    match curve {
        Curve::Circle(c) => {
            let f = c.frame();
            let flips = [c.sense() == Sense::Reversed, f.z().dot(*frame.z()) < 0.0];
            let ccw = flips.into_iter().filter(|&b| b).count() % 2 == 0;
            let sense = if ccw { Sense::Forward } else { Sense::Reversed };
            let centre = local(frame, f.origin()).0;
            if closed {
                Segment::circle(centre, c.radius().mm(), sense)
            } else {
                Segment::arc(centre, at(span.min()), at(span.max()), sense)
            }
        }
        _ => Segment::line(at(span.min()), at(span.max())),
    }
}

/// The places atoms `p` and `q` meet, on both: a meet moved onto both curves (or to an end
/// of either within the resolution), a shared stretch's two ends, and an end of either
/// within the resolution of the other. The length they share is added to `along`, no less than it
/// is.
fn meets(
    p: &Atom,
    q: &Atom,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    along: &mut f64,
) -> Result<Vec<Point2>, BooleanError> {
    if p.bbox().apart(&q.bbox(), res.zone().mm()) {
        return Ok(Vec::new());
    }
    let found = crossings(p.conic(), q.conic(), res, budget, stop).map_err(|e| match e {
        CrossError::Exhausted(x) => BooleanError::of_budget(x),
        CrossError::Stopped(_) => BooleanError::Cancelled,
        _ => BooleanError::Unsupported(BooleanUnsupported::PlanarUndecided),
    })?;
    let zone = res.zone().mm();
    // By its middle: a stretch near a whole turn ends where it starts. An atom is a quarter at
    // most, so an arc is no longer than its two chords by `(pi / 8) / sin(pi / 8)`.
    let bent = if matches!(p.conic(), scx_planar::Curve2::Line { .. }) {
        1.0
    } else {
        1.027
    };
    *along += found
        .overlaps
        .iter()
        .map(|o| {
            let [s, t] = o.a;
            let [a, m, b] = [s, 0.5 * (s + t), t].map(|t| point_on(p.conic(), t));
            bent * (dist(a, m) + dist(m, b))
        })
        .sum::<f64>();
    let ends = found
        .overlaps
        .iter()
        .flat_map(|o| o.a.map(|t| point_on(p.conic(), t)));
    // As the planar Boolean places them (81 §11): a meet a rounding before an end is that
    // end, and an end on the other curve a rounding short of it cuts it there.
    Ok(found
        .meets
        .iter()
        .map(|m| p.settle(q, m.at, zone))
        .chain(ends)
        .chain(p.ends_on(q, zone))
        .collect())
}

/// Records `at` as a point (the one within `coin` of it, else a new one) of cut `i`.
fn note(
    marks: &mut [Vec<(usize, Point2)>],
    pts: &mut Vec<Point2>,
    i: usize,
    at: Point2,
    coin: f64,
) {
    let k = pts
        .iter()
        .position(|q| dist(*q, at) <= coin)
        .unwrap_or_else(|| {
            pts.push(at);
            pts.len() - 1
        });
    if let Some(m) = marks.get_mut(i)
        && !m.iter().any(|(j, _)| *j == k)
    {
        m.push((k, at));
    }
}

/// A kept piece of a cut: a section for stage 5.
pub(crate) struct Piece {
    /// The curve it is of, by index.
    pub(crate) cut: usize,
    pub(crate) curve: Curve,
    pub(crate) t: Extent1d,
    /// The points at its start and end; `None` for a whole circle no point lies on.
    pub(crate) ends: Option<[usize; 2]>,
    /// Its pcurve on the face's surface at the curve's own parameter, where it was fitted
    /// (the uv route): stage 5 writes it in place of a second fit.
    pub(crate) pcurve: Option<Curve2>,
}

/// The parameter of the curve at `p`; on a circle in the turn that starts where `span` does, or for an
/// arc the turn about its middle, so that an arc over the angle 0 keeps the order of its points.
fn param(c: &Read, p: Point2, frame: &Frame) -> f64 {
    let inv = c.curve.invert(place(frame, p), None);
    let at = inv.map_or_else(|_| c.span.min(), |i| i.foot().at);
    if matches!(c.curve, Curve::Circle(_)) && c.span.length() >= TAU - 1e-9 {
        c.span.min() + (at - c.span.min()).rem_euclid(TAU)
    } else if matches!(c.curve, Curve::Circle(_)) {
        at + TAU * ((c.span.mid() - at) / TAU).round()
    } else {
        at
    }
}

/// The pieces of cut `c` between its points `marks` that lie inside the face.
fn pieces(
    i: usize,
    c: &Read,
    marks: &[(usize, Point2)],
    pts: &[Point2],
    region: &Region,
    frame: &Frame,
    coin: f64,
) -> Result<Vec<Piece>, BooleanError> {
    let mut ms: Vec<(f64, usize)> = marks
        .iter()
        .map(|(k, p)| (param(c, *p, frame), *k))
        .collect();
    ms.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let inside = |t: f64| {
        let p = local(frame, c.curve.point(t)).0;
        region.classify(p).is_ok_and(|pl| pl == Place::Inside)
    };
    let mut out = Vec::new();
    let mut push = |a: f64, b: f64, ends: Option<[usize; 2]>| {
        if let Some(t) = Extent1d::new(a, b)
            && inside(t.mid())
        {
            out.push(Piece {
                cut: i,
                curve: c.curve.clone(),
                t,
                ends,
                pcurve: None,
            });
        }
    };
    let (Some(first), Some(last)) = (ms.first().copied(), ms.last().copied()) else {
        // No meet at all: a whole circle inside the face stands alone, anything else is
        // wholly inside (hanging) or outside.
        if c.closed {
            push(c.span.min(), c.span.max(), None);
        } else if inside(c.span.mid()) {
            return Err(BooleanError::Refused(BooleanRefusal::Cut(
                CutRefusal::Dangles(i),
            )));
        }
        return Ok(out);
    };
    for w in ms.windows(2) {
        if let [(ta, pa), (tb, pb)] = *w {
            push(ta, tb, Some([pa, pb]));
        }
    }
    if c.closed {
        push(last.0, first.0 + TAU, Some([last.1, first.1]));
    } else {
        // The stretches beyond the first and the last point: inside the face, an end hangs.
        let far = |t: f64, k: usize| {
            pts.get(k)
                .is_some_and(|q| dist(*q, local(frame, c.curve.point(t)).0) > coin)
        };
        let hang = |a: f64, b: f64, at: f64, k: usize| {
            Extent1d::new(a.min(b), a.max(b)).is_some_and(|t| far(at, k) && inside(t.mid()))
        };
        if hang(c.span.min(), first.0, c.span.min(), first.1)
            || hang(last.0, c.span.max(), c.span.max(), last.1)
        {
            return Err(BooleanError::Refused(BooleanRefusal::Cut(
                CutRefusal::Dangles(i),
            )));
        }
    }
    Ok(out)
}

/// The nearest to `at` of the vertices `verts` of `ops.a` that `at` is within coincidence of, and
/// its place: two may be, where an edge is under twice that long. The first of equally near ones.
/// All of them are read, and `pay` is asked before each [`BLOCK`].
///
/// # Errors
///
/// `pay`'s.
fn nearest_vertex(
    ops: Operands<'_>,
    verts: &[VertexId],
    at: Point3,
    pay: &mut impl FnMut() -> Result<(), BooleanError>,
) -> Result<Option<(VertexId, Point3)>, BooleanError> {
    let mut near: Option<(f64, VertexId, Point3)> = None;
    for block in verts.chunks(BLOCK) {
        pay()?;
        for &v in block {
            let Some(vv) = ops.a.vertex(v) else { continue };
            let c = ops.coincidence(recorded(vv.record().accuracy.as_deref()), None);
            let d = vv.point().distance(at);
            if d <= c && near.is_none_or(|n| d < n.0) {
                near = Some((d, v, vv.point()));
            }
        }
    }
    Ok(near.map(|(_, v, p)| (v, p)))
}

/// The merged points of stage 5: each of `pts` moved onto the nearest of the face's vertices it is
/// within coincidence of, else on the edges of the face through it, else inside the face; and the
/// curved NURBS edges a point was placed on through its foot (owing
/// [`Owed::NurbsEdgeFoot`](scx_num::cert::Owed::NurbsEdgeFoot), as the Boolean's feet do: the
/// pin drops the point on the curve and builds on it, 80 `BO23k` as built; row `PF2351`).
#[allow(clippy::type_complexity)]
fn merged(
    body: &Brep,
    view: scx_brep::Face<'_>,
    pts: &[Point2],
    frame: &Frame,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Point>, BTreeSet<(Side, EdgeId)>), BooleanError> {
    let mut edges: Vec<scx_brep::Edge<'_>> = Vec::new();
    for lp in view.loops() {
        for u in lp.uses() {
            let e = u.edge();
            if !edges.iter().any(|x| x.id() == e.id()) {
                edges.push(e);
            }
        }
    }
    edges.sort_by_key(|e| e.id());
    let mut verts: Vec<VertexId> = edges.iter().flat_map(|e| e.ends()).collect();
    verts.sort_unstable();
    verts.dedup();
    let ops = Operands { a: body, b: body };
    let mut out = Vec::with_capacity(pts.len());
    let mut feet = BTreeSet::new();
    for &p in pts {
        let at = place(frame, p);
        if let Some((v, vp)) = nearest_vertex(ops, &verts, at, &mut || one_more(budget, stop))? {
            out.push(Point {
                at: vp,
                anchor: Some((Side::A, v)),
                gap: 0.0,
                on: [vec![On::Vertex(v)], Vec::new()],
                tangent: false,
                banded: false,
                crossed: 0.0,
                inside: Vec::new(),
            });
            continue;
        }
        let mut on = Vec::new();
        for e in &edges {
            let reach = ops.coincidence(recorded(e.accuracy()), None);
            if let Some(f) = edge_foot(*e, Side::A, at, reach, budget, stop)?
                && f.distance <= reach
            {
                if f.owed.is_some() {
                    feet.insert((Side::A, e.id()));
                }
                on.push(On::Edge {
                    edge: e.id(),
                    t: f.t,
                });
            }
        }
        if on.is_empty() {
            let foot = face_foot(view, Side::A, at, budget, stop)?;
            on.push(On::Face {
                face: view.id(),
                uv: foot.uv,
            });
        }
        out.push(Point {
            at,
            anchor: None,
            gap: 0.0,
            on: [on, Vec::new()],
            tangent: false,
            banded: false,
            crossed: 0.0,
            inside: Vec::new(),
        });
    }
    Ok((out, feet))
}

impl scx_brep::Located for CutRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoFace(c0) => c0.loci(),
            Self::NoCurves
            | Self::OffFace(..)
            | Self::Misses(..)
            | Self::Overlap(..)
            | Self::Dangles(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for CutUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Surface(c0) => c0.loci(),
            Self::Curve(..) | Self::Pcurve(..) | Self::Undecided(..) => Vec::new(),
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    /// How many blocks `n` entries are read in.
    const SIZES: [(usize, usize); 6] = [(0, 0), (1, 1), (64, 1), (65, 2), (256, 4), (1024, 16)];

    /// A `pay` that stops the walk when it is asked for the `last`-th time, and counts.
    fn until(asked: &mut usize, last: usize) -> impl FnMut() -> Result<(), BooleanError> {
        move || {
            *asked += 1;
            if *asked == last {
                Err(BooleanError::Cancelled)
            } else {
                Ok(())
            }
        }
    }

    /// The nearest vertex is looked for in the whole list, a unit for each block of it, and a stop in
    /// the middle ends the walk there.
    #[test]
    fn a_long_list_of_corners_is_paid_for_and_can_be_stopped() {
        let size = [1.0; 3].map(Length::from_mm);
        let doc = scx_brep::Document::default();
        let made = scx_testkit::bodies::made::block(&Frame::WORLD, size, &doc).unwrap();
        let body = &made.body;
        let ids: Vec<VertexId> = body.edges().flat_map(scx_brep::Edge::ends).collect();
        let (first, other) = (ids[0], *ids.iter().find(|v| **v != ids[0]).unwrap());
        let at = body.vertex(first).unwrap().point();
        let ops = Operands { a: body, b: body };
        for (n, blocks) in SIZES {
            // the one that is near stands last
            let mut verts = vec![other; n];
            if let Some(v) = verts.last_mut() {
                *v = first;
            }
            let mut asked = 0;
            let found = nearest_vertex(ops, &verts, at, &mut until(&mut asked, usize::MAX));
            assert_eq!(found, Ok((n > 0).then_some((first, at))), "{n}");
            assert_eq!(asked, blocks, "{n}");
            for last in 1..=blocks {
                let mut asked = 0;
                let found = nearest_vertex(ops, &verts, at, &mut until(&mut asked, last));
                assert_eq!(found, Err(BooleanError::Cancelled), "{n}, {last}");
                assert_eq!(asked, last, "{n}");
            }
        }
    }

    /// The same for the points a cut has already, where the walk ends at the first one near.
    #[test]
    fn a_long_list_of_marks_is_paid_for_and_can_be_stopped() {
        let (at, far) = (Point2::new(0.0, 0.0), Point2::new(1.0, 0.0));
        for (n, blocks) in SIZES {
            let marks = vec![(0, far); n];
            let mut asked = 0;
            let found = told(&marks, at, 1e-5, &mut until(&mut asked, usize::MAX));
            assert_eq!((found, asked), (Ok(false), blocks), "{n}");
            for last in 1..=blocks {
                let mut asked = 0;
                let found = told(&marks, at, 1e-5, &mut until(&mut asked, last));
                assert_eq!((found, asked), (Err(BooleanError::Cancelled), last), "{n}");
            }
            let mut marks = marks;
            marks.insert(0, (1, at));
            let mut asked = 0;
            let found = told(&marks, at, 1e-5, &mut until(&mut asked, usize::MAX));
            assert_eq!((found, asked), (Ok(true), 1), "{n}");
        }
    }
}
