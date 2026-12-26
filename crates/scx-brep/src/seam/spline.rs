// Written for solidcorex. Apache-2.0.
//! A closed B-spline face's seam, placed in the widest gap its loops leave in `u` and moved
//! there (the pin's `blend::chain_seams::spline_seam_in_gap`, `widest_gap_middle` and
//! `pcurve_u`, with `surface::spline_seam::spline_seam_at`; SolidCraft #19691).
//!
//! No rotation is the identity on a B-spline's point set, so the seam is moved in the
//! parameter instead: the net is cut at the new place and joined the other way round on the
//! old seam ([`NurbsSurface::seam_moved`]), its `u` domain `[t, t + L]` for the period `L`.
//! The point set is the same, to the rounding of the knot insertion.
//!
//! **The gap.** Each use of the face's edges, but its seam and the rims the seam ends on, is
//! read by its pcurve's `u` range ([`Curve2::extent_over`]: each side the `u` of a point of
//! the pcurve, the search proving nothing lies more than a tolerance past it), widened by
//! that tolerance, as an arc of the [`Hull`] in turns of the period from the seam. The seam
//! goes where [`place`] puts it for any closed face: the coarsest dyadic turn in the middle
//! third of the widest gap. The pin takes the gap's middle and counts only the gaps inside
//! the domain; the hull's gap across the seam is the seam's own place ([`SeamRoom::Clear`]).
//!
//! **The move.** A face that does not wrap (no seam edge) gets the moved surface and its
//! pcurves moved by whole periods into `[t, t + L]`: ids and topology stay. A face that
//! wraps has one seam edge, each end on a closed rim of the face that runs along a `v` iso
//! line (a horizontal line in `uv`) and holds no other edge there. The seam becomes the moved
//! net's iso line at `t` between the rims' `v`, its vertices move with it, and each rim
//! becomes the moved net's iso line at its `v`, started at the new vertex; their pcurves on
//! the face are those iso lines, and every face that uses a rim has its pcurves written again
//! by the exact writer. Every other pcurve of the face moves by whole periods
//! ([`shifted`](crate::pcurve::shifted)) and keeps its recorded bound. Every id is kept.
//!
//! **A rim of two arcs** (a notch breaks it; [`Region::Features`], as PF610 for a cylinder).
//! Where the seam ends between two arcs of one `v` iso line, its end slides along them: each
//! arc becomes the moved net's iso line from its far end to the new place, one grown and the
//! other shrunk. The notch's edges are in the gap's hull; a new place off the two arcs is
//! [`SeamError::Crossing`]. [`Region::Loops`] refuses such a face, as for a cylinder.
//!
//! **An extrusion** of a closed B-spline generator (the pin's procedural arm): the gap and
//! the iso lines are read on its exact net (the generator's points at both ends of `v`,
//! degree 1 across, closed in `u` where [`NurbsSurface::with_period`] proves it), and the
//! face gets the extrusion made again on the moved generator
//! ([`Surface::seam_moved`](scx_surface::Surface::seam_moved)), a procedural surface still;
//! the net's moved iso lines are the extrusion's at the same `uv`. A line or conic
//! generator is not read here.
//!
//! **A seam end on a feature** (#24728, as the `lift` module for a cone): where one
//! end lies on such a rim and the other on a feature of the face (the floor of a notch cut
//! over the seam), [`Region::Features`] leaves the feature's edges in the gap's hull and
//! takes the iso lines of the seam's loop off that rim (but those at the end) as the arcs
//! it may land on. The move first splits the one arc whose `u` span holds the new place
//! there (at the pcurve's own parameter, the edge's), ends the seam at the new vertex and
//! takes the seam's side of the loop with it (`lift::carry_onto`); the face is then read
//! again and moved as above, the end sliding nothing. The edges at the vertex it left are
//! joined where the exact writer takes them. The turn back restores the records, carries
//! the end back to the vertex it left and joins the arc's two pieces again as one pcurve
//! running on (a fitted pcurve of the face has no exact form to write anew).
//!
//! **A seam end on a rim's corner** (row PF6562: a boss's seam ending on the front edge of the
//! block it stands over). The rim runs on through the seam's end, but an edge off the face ends
//! there too, so the vertex cannot slide: the end lifts off it as off a feature, and may land
//! on the rim's own two arcs beside it, as on a cylinder (the `lift` module).
//!
//! **A rim of any curve.** A rim's arc is read as one `v` iso line where its pcurve is a
//! horizontal line, or any pcurve whose proved `v` range is no wider than a billionth of
//! the net's `v` domain: a round's traced intersection with a coaxial land is one parallel
//! of the round, whatever form the trace has. Such an arc carried along is written as the
//! moved net's iso line, as a line arc is. The face is read with line rims first, and with
//! such arcs only where that reading refuses, so a seam on a notch's traced floor still
//! lifts onto the rim (#24728) rather than reading the floor as a rim.
//!
//! **A seam end dropped off its rim** (row `PF4597`, the pin's `screw_reach::rounded_seam`
//! turn: `turn_seam` and its `complete_merged_face_seam`). Where an end lies between two
//! arcs of a broken rim and the new place is on neither, the new seam's iso line runs from
//! the other rim past that rim's `v` and first meets the seam's loop on another edge (a
//! thread's flank edge running down the round); where the first edge it meets lies on the
//! broken rim's own parallel (another arc of that rim), the move is [`SeamError::Crossing`]
//! as before. Where it meets that edge once, proved (a
//! line's root, or a B-spline pcurve whose control polygon crosses the line once:
//! variation diminishing), the edge is split there, the seam's end carried to the new
//! vertex (`lift::carry_onto`), and the face moved with that end fixed. The two arcs the end
//! left are joined at the vertex it left where they run on (`chain::join_inner`, the pin's
//! `join_at`; arcs whose uses need fits are joined with proved fits,
//! [`Draft::join_curves_at_fitting`]). Such a turn is not carried back.
//!
//! **A seam end on a pole** (row PF6209: a sphere's NURBS twin, its seam a meridian from
//! the pole). An end that no other edge meets, where the net's `v` domain ends within the
//! `v` tolerance of the seam's pcurve there and that row's `u` iso line is proved within
//! the seam's reach of one point ([`NurbsSurface::collapsed`], on the control points), is a
//! pole: it stays under any move in `u`, its vertex fixed and no rim moved there (the pin's
//! `turn_seam` keeps a pole's vertex, `seam_turn::at_a_pole`).
//!
//! **Through a vertex** ([`through`], row PF6209, as row PF6154 for the analytic sphere,
//! `super::through`). A seam from a pole to a vertex on a feature (a box's foot on the
//! sphere) is moved to the `u` iso line through a vertex `to` of the seam's loop: the new
//! place is the mean `u` of the face's pcurves at `to`, the feature's end carried there
//! (`lift::move_end`), and the face moved with both ends fixed. Each edge ending at `to` is
//! proved to meet the new place only there: a halving of its stretch next to `to` on which
//! `u` is strictly monotone, the rest's proved `u` range clear of the new place
//! ([`clear_but_at`], as `super::through` proves it about an axis); every other use fits
//! between the new seam's sides as for any move. The two pieces of the feature the old end
//! split are joined there where the caller asks. Not carried back.
//!
//! **Refused** ([`SeamError::SeamShape`]): a face with more than one seam edge, a seam
//! that ends on anything but such rims, features and poles, both ends on features, and
//! a net closed in `v` too. A new place on no arc, or on two, is [`SeamError::Crossing`]. A pcurve the new seam would cross is [`SeamError::Crossing`].
//!
//! **Back.** [`turn_back`](super::turn_back) restores each record the move wrote, bit for
//! bit, where the face's uses are as the move left them.

use std::sync::Arc;

use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Proofs, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Definition, Extrusion, Generator, Surface};

use super::{FaceRead, Hull, Kept, Region, SeamError, SeamRoom, Turned, Wedge, lift, place};
use crate::brep::Brep;
use crate::document::Document;
use crate::draft::{Draft, EdgeJoin};
use crate::id::{EdgeId, FaceId, VertexId};
use crate::op::{afresh, of_pcurve_gap};
use crate::pcurve::shifted;
use crate::record::{EdgeShape, FaceRecord, UseGeom};

/// The relative tolerance of a pcurve's `u` range, of the period.
const SPAN_TOL: f64 = 1e-9;

/// The work allowed for the proved fits of the uses of two traced arcs a dropped seam end
/// joins ([`dropped`]): one face's loops, bounded as the pin's `join_at` is by its edits.
const JOIN_FIT_WORK: u64 = 1_000_000;

/// A face's closed B-spline: the surface, its net (the surface's own, or an extrusion's exact
/// net, [`extrusion_net`]), where its `u` domain starts, and its period there.
pub(super) struct Closed {
    surface: Surface,
    net: Arc<NurbsSurface<3>>,
    start: f64,
    period: f64,
}

impl Closed {
    /// The net read.
    pub(super) fn net(&self) -> Arc<NurbsSurface<3>> {
        Arc::clone(&self.net)
    }

    /// The tolerance of a pcurve's `v`: [`SPAN_TOL`] of the net's `v` domain.
    fn v_tol(&self) -> f64 {
        let d = self.net.domain();
        SPAN_TOL * (d.y_max() - d.y_min())
    }

    /// One period of `u` from the domain's start.
    pub(super) fn period_range(&self) -> Option<Extent1d> {
        Extent1d::new(self.start, self.start + self.period)
    }
}

/// The closed B-spline under `surface`: a net with a period in `u` and none in `v`, or the
/// linear extrusion of a closed B-spline generator (the pin's `spline_seam_at`, its extrusion
/// arm), read by its exact net.
pub(super) fn closed(surface: &Surface) -> Option<Closed> {
    let n = match surface {
        // a net closed in `u` whose period is not recorded (a sphere's NURBS twin over its
        // face's box, row PF6209) is read by the period it is proved to close with, smooth
        // across its cut (the pin's `spline_seam_at` reads closure from the net, G1 across
        // the seam: a crease is not moved)
        Surface::Nurbs(n) => Arc::clone(n).with_smooth_periods(),
        Surface::Procedural(p) => match p.definition() {
            Definition::Extrusion(e) => Arc::new(extrusion_net(e)?),
            _ => return None,
        },
        _ => return None,
    };
    let period = n.period(ParamAxis::U)?;
    if n.period(ParamAxis::V).is_some() {
        return None;
    }
    Some(Closed {
        surface: surface.clone(),
        start: n.domain().x_min(),
        period,
        net: n,
    })
}

/// The extrusion `S(u, v) = G(u) + v along` of a B-spline generator `G` as a net, exactly:
/// the generator's points at `v0` and at `v1`, degree 1 across over `[v0, v1]`, so its `u`
/// and `v` are the extrusion's, with the period in `u` [`NurbsSurface::with_period`] proves
/// where the generator closes (the extrusion's own domain carries none). `None` for a line
/// or conic generator, or one over a piece of its generator.
fn extrusion_net(e: &Extrusion) -> Option<NurbsSurface<3>> {
    let Generator::Nurbs(g) = e.generator() else {
        return None;
    };
    // A piece of the generator is not closed, whatever the whole is.
    if e.range() != g.domain() {
        return None;
    }
    let v = e.v_range();
    let (v0, v1) = (v.min(), v.max());
    let along = e.along();
    let rows = g.points().len();
    let mut pts = Vec::with_capacity(2 * rows);
    for p in g.points() {
        let p = Point3::from_array(*p);
        pts.extend([(p + along * v0).to_array(), (p + along * v1).to_array()]);
    }
    let w = match g.weights() {
        Some(w) => Some(Net::new(rows, 2, w.iter().flat_map(|&x| [x, x]).collect()).ok()?),
        None => None,
    };
    let across = KnotVector::new(1, vec![v0, v0, v1, v1]).ok()?;
    NurbsSurface::new(
        g.knot_vector().clone(),
        across,
        Net::new(rows, 2, pts).ok()?,
        w,
    )
    .ok()
    .map(NurbsSurface::with_periods)
}

/// One use of the face, by loop and place in it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct At {
    lp: usize,
    k: usize,
}

/// A rim the seam ends on: the `v` of its iso line and its pieces at the seam's end; or,
/// `fixed`, a vertex on a feature that the seam was dropped onto at the new place (module
/// docs), at that `v`, with no pieces: its edges move as the face's other edges do; or,
/// `fixed`, a pole (its vertex stays; a collapsed edge there keeps its shape, its use moved).
struct Rim {
    v: f64,
    pieces: Vec<Piece>,
    fixed: bool,
}

/// A piece of a rim: its edge and use, whether the edge runs with `u`, and which side of the
/// seam it lies on.
struct Piece {
    edge: EdgeId,
    at: At,
    with_u: bool,
    side: Side,
}

/// Where a rim's piece lies about the seam, in `u` read from the old seam at the domain's
/// start.
#[derive(Clone, Copy)]
enum Side {
    /// A closed rim, round the whole period.
    Whole,
    /// An arc from its far end, at this `u` below the seam, up to the seam.
    Below(f64),
    /// An arc from the seam up to its far end, at this `u` above it.
    Above(f64),
}

/// A face's edges sorted for the move.
struct Wrap {
    /// The seam edge, its two uses and its ends' rims; `None` for a face that does not wrap,
    /// or one whose seam end is lifted.
    seam: Option<(EdgeId, [At; 2], [Rim; 2])>,
    /// A seam with one end on a feature, to lift onto an arc first (module docs).
    lift: Option<Lifting>,
    /// Every other use, with its edge.
    rest: Vec<(EdgeId, At)>,
    /// The edges of `rest` that end where the moved seam ends on a feature ([`through`]):
    /// each proved to reach the new place only there ([`clear_but_at`]), so its `u` span is
    /// read by its far part.
    ending: Vec<(EdgeId, f64)>,
}

/// A seam end on a feature of the face (module docs): the seam, which of its ends, the
/// vertex that end leaves, the loop that holds the seam, and the arcs it may land on.
struct Lifting {
    seam: EdgeId,
    end: usize,
    left: VertexId,
    lp: usize,
    arcs: Vec<(EdgeId, At)>,
}

fn geom(rec: &FaceRecord, at: At) -> Option<&UseGeom> {
    rec.loops
        .get(at.lp)
        .and_then(|l| l.uses.get(at.k))
        .map(|u| &u.geom)
}

/// A pcurve along one `v` iso line: that `v`, and its `u` at its interval's start and end.
/// A horizontal line, or a degree-1 NURBS pcurve of two points (as a read file records a
/// rim's, [`Curve2::as_line`]), at its own `v`. A pcurve of any other form (a traced
/// intersection of the face with a coaxial surface: one parallel of a surface of
/// revolution) where its proved `v` range ([`Curve2::extent_over`]) is no wider than `tol`,
/// at the middle of that range. `None` for one whose `u` does not move.
fn iso(g: &UseGeom, tol: Option<f64>) -> Option<Iso> {
    let UseGeom::Pcurve { curve, interval } = g else {
        return None;
    };
    let (lo, hi) = (interval.min(), interval.max());
    let u = [curve.point(lo).x, curve.point(hi).x];
    if u[0] == u[1] {
        return None;
    }
    if let Some(l) = curve.as_line() {
        return (l.direction().y == 0.0).then_some(Iso { v: l.origin().y, u });
    }
    let tol = tol?;
    let e = curve.extent_over(lo, hi, tol)?.y_interval();
    (e.max() - e.min() <= tol).then_some(Iso {
        v: 0.5 * (e.min() + e.max()),
        u,
    })
}

/// A pcurve along one `v` iso line ([`iso`]).
#[derive(Debug, Clone, Copy)]
struct Iso {
    v: f64,
    u: [f64; 2],
}

/// Where a use's pcurve meets the `u` iso line at `to` (whole periods off).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Meets {
    /// Nowhere strictly inside its interval.
    No,
    /// Once, proved, at this parameter of the pcurve, strictly inside.
    Once(f64),
    /// Possibly more than once, or not proved.
    Unsure,
}

/// [`Meets`] of the pcurve `curve` over `ivl` with `u = to` and the lines a whole `period`
/// off it. A line: its one root. A NURBS pcurve whose proved `u` range holds one of those
/// lines, strictly: the span trimmed to `ivl` has positive weights and its control points'
/// `u` change sides of the line once, so the curve crosses it once (a rational B-spline
/// with positive weights crosses a line no more often than its control polygon does), and
/// its ends lie on either side; the root is then found by bisection to the last bit. Any
/// other form (a circle's angle map onto a net, row PF6562): where [`rises_once`] proves it,
/// else [`Meets::Unsure`].
fn meets(curve: &Curve2, ivl: Extent1d, to: f64, period: f64, tol: f64) -> Meets {
    let (lo, hi) = (ivl.min(), ivl.max());
    let Some(e) = curve.extent_over(lo, hi, tol).map(|e| e.x_interval()) else {
        return Meets::Unsure;
    };
    let k0 = ((e.min() - to) / period).ceil();
    let c = to + k0 * period;
    if !(c <= e.max()) {
        return Meets::No;
    }
    if c + period <= e.max() {
        return Meets::Unsure;
    }
    let f = |t: f64| curve.point(t).x - c;
    let (f0, f1) = (f(lo), f(hi));
    if !(f0 * f1 < 0.0) {
        return if f0 == 0.0 || f1 == 0.0 {
            Meets::No
        } else {
            Meets::Unsure
        };
    }
    let once = match curve {
        Curve2::Line(_) => true,
        Curve2::Nurbs(n) => {
            let piece = if ivl == n.domain() {
                Some((**n).clone())
            } else {
                n.trimmed(ivl).ok()
            };
            piece.is_some_and(|p| {
                p.weights().is_none_or(|w| w.iter().all(|&x| x > 0.0)) && {
                    let signs: Vec<bool> = p
                        .points()
                        .iter()
                        .filter(|q| q[0] != c)
                        .map(|q| q[0] > c)
                        .collect();
                    signs
                        .iter()
                        .zip(signs.iter().skip(1))
                        .filter(|(a, b)| a != b)
                        .count()
                        == 1
                }
            })
        }
        _ => rises_once(curve, (lo, hi), c, tol),
    };
    if !once {
        return Meets::Unsure;
    }
    let (mut a, mut b) = (lo, hi);
    loop {
        let m = 0.5 * (a + b);
        if !(m > a && m < b) {
            break;
        }
        if (f(m) < 0.0) == (f0 < 0.0) {
            a = m;
        } else {
            b = m;
        }
    }
    let s = if f(a).abs() <= f(b).abs() { a } else { b };
    if s > lo && s < hi {
        Meets::Once(s)
    } else {
        Meets::No
    }
}

/// Whether `curve` over `over`, whose ends lie on either side of `u = c`, is proved to meet
/// that line once: `over` is halved until each piece's proved `u` range is clear of `c`, or `u`
/// is strictly monotone on it (the enclosure of `u'` keeps one sign), with one sense on all of
/// these. Two meetings would need `u` to come back over `c` between them, on a piece of the
/// other sense or one said to be clear. Not proved where a piece is still neither after
/// [`HALVINGS`].
fn rises_once(curve: &Curve2, over: (f64, f64), c: f64, tol: f64) -> bool {
    let mut sense: Option<bool> = None;
    let mut pieces = vec![(over.0, over.1, HALVINGS)];
    while let Some((a, b, left)) = pieces.pop() {
        if let Some(x) = curve.extent_over(a, b, tol).map(|e| e.x_interval())
            && (x.min() - tol > c || x.max() + tol < c)
        {
            continue;
        }
        let [d] = curve.enclose_jet_over(a, b).d;
        if d.x.is_finite() && d.x.mig() > 0.0 {
            let up = d.x.lo > 0.0;
            if *sense.get_or_insert(up) != up {
                return false;
            }
            continue;
        }
        let m = 0.5 * (a + b);
        if left == 0 || !(m > a && m < b) {
            return false;
        }
        pieces.extend([(a, m, left - 1), (m, b, left - 1)]);
    }
    true
}

/// Which rims the move may carry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Rims {
    /// Closed rims only ([`Region::Loops`]).
    Closed,
    /// Those, and a rim broken at the seam's end into two arcs ([`Region::Features`]).
    Broken,
}

/// The face's layout ([`Wrap`]), refusing what the move cannot carry (module docs). `edges`
/// are the body's edges with their ends; a broken rim's arcs are read about the seam at
/// `from` (the domain's start, or where a lifted end landed).
fn wrap(
    read: &FaceRead,
    rec: &FaceRecord,
    c: &Closed,
    face: FaceId,
    rims: Rims,
    edges: impl Iterator<Item = (EdgeId, [VertexId; 2])>,
    from: f64,
    fixed: Option<(VertexId, f64)>,
) -> Result<Wrap, SeamError> {
    let all: Vec<(EdgeId, [VertexId; 2])> = edges.collect();
    let lines = wrap_reading(read, rec, c, face, rims, &all, from, fixed, false);
    match lines {
        Ok(w) => Ok(w),
        Err(e) => wrap_reading(read, rec, c, face, rims, &all, from, fixed, true).map_err(|_| e),
    }
}

/// [`wrap`] reading rims as lines only, or, `general`, as any pcurve on one parallel
/// ([`iso`]).
#[expect(clippy::too_many_arguments, reason = "wrap's layout and the reading")]
fn wrap_reading(
    read: &FaceRead,
    rec: &FaceRecord,
    c: &Closed,
    face: FaceId,
    rims: Rims,
    all: &[(EdgeId, [VertexId; 2])],
    from: f64,
    fixed: Option<(VertexId, f64)>,
    general: bool,
) -> Result<Wrap, SeamError> {
    let tol = c.v_tol();
    let reading = general.then_some(tol);
    let mut uses: Vec<(EdgeId, At)> = Vec::new();
    for (lp, l) in rec.loops.iter().enumerate() {
        for (k, u) in l.uses.iter().enumerate() {
            uses.push((u.edge, At { lp, k }));
        }
    }
    let seams: Vec<_> = read.edges.iter().filter(|e| e.uses >= 2).collect();
    let Some(seam) = seams.first() else {
        return Ok(Wrap {
            seam: None,
            lift: None,
            rest: uses,
            ending: Vec::new(),
        });
    };
    let shape = |edge| SeamError::SeamShape { face, edge };
    if let Some(e) = seams.get(1) {
        return Err(shape(e.id));
    }
    let seam_uses: Vec<At> = uses
        .iter()
        .filter(|(e, _)| *e == seam.id)
        .map(|&(_, at)| at)
        .collect();
    let [s0, s1] = seam_uses[..] else {
        return Err(shape(seam.id));
    };
    if seam.ends[0] == seam.ends[1] {
        return Err(shape(seam.id));
    }
    let one_use = |id: EdgeId| {
        let mut on_face = uses.iter().filter(|(e, _)| *e == id);
        match (on_face.next(), on_face.next()) {
            (Some(&(_, at)), None) => Ok(at),
            _ => Err(shape(id)),
        }
    };
    let rim_at = |v: VertexId, end: usize| -> Result<Rim, SeamError> {
        if let Some((_, at)) = fixed.filter(|&(f, _)| f == v) {
            return Ok(Rim {
                v: at,
                pieces: Vec::new(),
                fixed: true,
            });
        }
        let at_v: Vec<_> = all
            .iter()
            .filter(|(id, ends)| *id != seam.id && ends.contains(&v))
            .collect();
        match at_v[..] {
            [&(id, ends)] if ends == [v, v] => {
                let at = one_use(id)?;
                let l = geom(rec, at)
                    .and_then(|g| iso(g, reading))
                    .ok_or_else(|| shape(id))?;
                // a pole's collapsed edge (a sphere's NURBS twin closes its pole row so):
                // the pole stays, its vertex fixed, only its use moved with the net
                let pole = read
                    .edges
                    .iter()
                    .any(|e| e.id == id && e.shape == EdgeShape::Collapsed);
                Ok(Rim {
                    v: l.v,
                    pieces: vec![Piece {
                        edge: id,
                        at,
                        with_u: l.u[1] > l.u[0],
                        side: Side::Whole,
                    }],
                    fixed: pole,
                })
            }
            [&(a, ea), &(b, eb)] if rims == Rims::Broken && ea[0] != ea[1] && eb[0] != eb[1] => {
                let mut v_rim = None;
                let mut pieces = Vec::new();
                for (id, ends) in [(a, ea), (b, eb)] {
                    let at = one_use(id)?;
                    let l = geom(rec, at)
                        .and_then(|g| iso(g, reading))
                        .ok_or_else(|| shape(id))?;
                    if v_rim.is_some_and(|w: f64| (w - l.v).abs() > tol) {
                        return Err(shape(id));
                    }
                    v_rim.get_or_insert(l.v);
                    let (un, uf) = if ends[1] == v {
                        (l.u[1], l.u[0])
                    } else {
                        (l.u[0], l.u[1])
                    };
                    // Read from the old seam: whole periods off.
                    let off = ((from - un) / c.period).round() * c.period;
                    let uf = uf + off;
                    let side = if uf < from {
                        Side::Below(uf)
                    } else {
                        Side::Above(uf)
                    };
                    pieces.push(Piece {
                        edge: id,
                        at,
                        with_u: l.u[1] > l.u[0],
                        side,
                    });
                }
                let below = pieces.iter().filter(|p| matches!(p.side, Side::Below(_)));
                if below.count() != 1 {
                    return Err(shape(a));
                }
                Ok(Rim {
                    v: v_rim.ok_or_else(|| shape(a))?,
                    pieces,
                    fixed: false,
                })
            }
            [&(id, _), ..] => Err(shape(id)),
            // no other edge: the seam's end is a pole of the net, or the seam is refused
            [] => geom(rec, s0)
                .and_then(|g| pole(c, g, end, seam.reach))
                .map(|v| Rim {
                    v,
                    pieces: Vec::new(),
                    fixed: true,
                })
                .ok_or_else(|| shape(seam.id)),
        }
    };
    let broken = rims == Rims::Broken;
    let [e0, e1] = seam.ends;
    let lift = |end: (usize, VertexId), rim: &Rim, e: SeamError| {
        lifting(
            rec,
            &uses,
            (seam.id, [s0, s1]),
            end,
            rim,
            all,
            (tol, reading),
        )
        .ok_or(e)
    };
    let rims = match (rim_at(e0, 0), rim_at(e1, 1)) {
        (Ok(a), Ok(b)) => [a, b],
        (Ok(rim), Err(e)) if broken => return lift((1, e1), &rim, e),
        (Err(e), Ok(rim)) if broken => return lift((0, e0), &rim, e),
        (Err(e), _) | (_, Err(e)) => return Err(e),
    };
    if rims[0].v == rims[1].v {
        return Err(shape(seam.id));
    }
    let ours: Vec<EdgeId> = rims
        .iter()
        .flat_map(|r| r.pieces.iter().map(|p| p.edge))
        .collect();
    let rest = uses
        .iter()
        .filter(|(e, _)| *e != seam.id && !ours.contains(e))
        .copied()
        .collect();
    Ok(Wrap {
        seam: Some((seam.id, [s0, s1], rims)),
        lift: None,
        rest,
        ending: Vec::new(),
    })
}

/// The `v` of the pole a seam's end `end` (0: its start, 1: its end, as the edge runs) lies
/// on, read from the seam's use `g`: the net's `v` domain end within [`Closed::v_tol`] of
/// the pcurve's `v` there, whose `u` iso line is proved within `reach` of one point
/// ([`NurbsSurface::collapsed`], on the control points). The pole stays where it is under any
/// move in `u`: no vertex moves there and no rim runs along it. `None` for any other end.
fn pole(c: &Closed, g: &UseGeom, end: usize, reach: f64) -> Option<f64> {
    let UseGeom::Pcurve { curve, interval } = g else {
        return None;
    };
    let s = if end == 0 {
        interval.min()
    } else {
        interval.max()
    };
    let at = curve.point(s).y;
    let d = c.net.domain();
    let v = [d.y_min(), d.y_max()]
        .into_iter()
        .find(|&v| (v - at).abs() <= c.v_tol())?;
    // not proved one point (or the proof refused): no pole, the seam refused as before
    matches!(
        c.net.collapsed(ParamAxis::U, [c.start, v], reach, None),
        Ok(true)
    )
    .then_some(v)
}

/// The layout of a seam whose end `end` (at `left`) lies on a feature and whose other end
/// lies on `rim` (module docs): the arcs it may land on are the iso lines of the seam's loop
/// off the rim's `v` that do not end at `left`, or, where the face's two edges at `left` run on
/// through it on one parallel, those two as well. `None` where the seam's uses are in two
/// loops or no such arc is there.
fn lifting(
    rec: &FaceRecord,
    uses: &[(EdgeId, At)],
    (seam, [s0, s1]): (EdgeId, [At; 2]),
    (end, left): (usize, VertexId),
    rim: &Rim,
    edges: &[(EdgeId, [VertexId; 2])],
    (tol, reading): (f64, Option<f64>),
) -> Option<Wrap> {
    if s0.lp != s1.lp {
        return None;
    }
    let ours: Vec<EdgeId> = rim.pieces.iter().map(|p| p.edge).collect();
    let ends_at_left = |edge: EdgeId| {
        edges
            .iter()
            .any(|(id, ends)| *id == edge && ends.contains(&left))
    };
    let iso_v = |at: At| geom(rec, at).and_then(|g| iso(g, reading)).map(|l| l.v);
    let beside: Vec<Option<f64>> = uses
        .iter()
        .filter(|&&(edge, _)| edge != seam && ends_at_left(edge))
        .map(|&(_, at)| iso_v(at))
        .collect();
    // a rim that runs on through `left`, where an edge off the face ends too (row PF6562)
    let through = matches!(beside[..], [Some(a), Some(b)] if (a - b).abs() <= tol);
    let mut arcs = Vec::new();
    let mut rest = Vec::new();
    for &(edge, at) in uses {
        if edge == seam || ours.contains(&edge) {
            continue;
        }
        let arc = at.lp == s0.lp
            && (through || !ends_at_left(edge))
            && iso_v(at).is_some_and(|v| (v - rim.v).abs() > tol);
        if arc {
            arcs.push((edge, at));
        } else {
            rest.push((edge, at));
        }
    }
    if arcs.is_empty() {
        return None;
    }
    Some(Wrap {
        seam: None,
        lift: Some(Lifting {
            seam,
            end,
            left,
            lp: s0.lp,
            arcs,
        }),
        rest,
        ending: Vec::new(),
    })
}

/// The `u` range of a use's image, each side widened by `tol` past the proved range.
fn span(g: &UseGeom, tol: f64) -> Option<(f64, f64)> {
    match g {
        UseGeom::Pcurve { curve, interval } => {
            let e = curve.extent_over(interval.min(), interval.max(), tol)?;
            Some((e.x_min() - tol, e.x_max() + tol))
        }
        UseGeom::Point(p) => Some((p.x - tol, p.x + tol)),
    }
}

/// [`super::seam_room`] for a closed B-spline face (module docs): [`Region::Loops`] and
/// [`Region::Features`] are the face's uses but its seam and rims, clear as well of
/// `band` ([`super::period_band`]); a footprint or [`Region::Band`], which the pin reads only on
/// a surface with an axis, is [`SeamError::ClosedBSpline`].
pub(super) fn room(
    read: &FaceRead,
    rec: &FaceRecord,
    c: &Closed,
    face: FaceId,
    region: &Region,
    band: &Hull,
    edges: impl Iterator<Item = (EdgeId, [VertexId; 2])>,
) -> Result<SeamRoom, SeamError> {
    if !matches!(region, Region::Loops | Region::Features) {
        return Err(SeamError::ClosedBSpline { face });
    }
    let rims = if *region == Region::Features {
        Rims::Broken
    } else {
        Rims::Closed
    };
    let w = wrap(read, rec, c, face, rims, edges, c.start, None)?;
    let tol = SPAN_TOL * c.period;
    let mut hull = Hull::new();
    for &(_, at) in &w.rest {
        let Some((lo, hi)) = geom(rec, at).and_then(|g| span(g, tol)) else {
            return Err(SeamError::NoGap { face });
        };
        let start = ((lo - c.start) / c.period).rem_euclid(1.0);
        let width = (hi - lo) / c.period;
        hull.push((
            Wedge::Arc {
                start,
                width,
                widen: SPAN_TOL,
            },
            None,
        ));
    }
    hull.join(band);
    place(&hull, face)
}

/// [`super::period_band`] of the face `rec` on the closed B-spline `c`. An edge's `u` range is
/// proved ([`span`]); the reach beside it is probed ([`part`]) at one `v` of the edge, its start's.
pub(super) fn band(
    body: &Brep,
    rec: &FaceRecord,
    c: &Closed,
    on: &[(EdgeId, f64)],
    ends: &[(VertexId, f64)],
) -> Option<Hull> {
    let tol = SPAN_TOL * c.period;
    let mut hull = Hull::new();
    let mut add = |lo: Point2, hi: Point2, reach: f64| match (
        part(c, lo, -1.0, reach),
        part(c, hi, 1.0, reach),
    ) {
        (Some(a), Some(b)) => {
            let width = (hi.x - lo.x) / c.period + a + b;
            hull.push((
                Wedge::Arc {
                    start: ((lo.x - c.start) / c.period - a).rem_euclid(1.0),
                    width,
                    widen: SPAN_TOL,
                },
                None,
            ));
        }
        _ => hull.whole = true,
    };
    for u in rec.loops.iter().flat_map(|l| &l.uses) {
        for &(_, reach) in on.iter().filter(|(e, _)| *e == u.edge) {
            let (lo, hi) = span(&u.geom, tol)?;
            let v = match &u.geom {
                UseGeom::Pcurve { curve, interval } => curve.point(interval.min()).y,
                UseGeom::Point(p) => p.y,
            };
            add(Point2::new(lo, v), Point2::new(hi, v), reach);
        }
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            continue;
        };
        let [s, t] = body.edge(u.edge)?.ends();
        for (v, at) in [(s, interval.min()), (t, interval.max())] {
            for &(_, reach) in ends.iter().filter(|(w, _)| *w == v) {
                let p = curve.point(at);
                add(p, p, reach);
            }
        }
    }
    Some(hull)
}

/// The first of the parts `2^-20, 2^-19, .., 1/2` of a turn whose point, that part along `u`
/// from the point of `c` at `uv` (`way` its sign), is `reach` or more from it; `None` where none
/// is. Points of the surface are sampled, one for each part, to choose a place for a seam and
/// for nothing else: they bound neither the distance of the points between them nor that of
/// the rest of an edge from the seam placed, and no caller may read a clearance off them. The
/// blend is proved on the body the seam is turned on.
fn part(c: &Closed, uv: Point2, way: f64, reach: f64) -> Option<f64> {
    let wrapped = |u: f64| c.start + (u - c.start).rem_euclid(c.period);
    let from = c.surface.point(Point2::new(wrapped(uv.x), uv.y));
    let doubled = |d: &f64| (*d < 0.5).then_some(2.0 * d);
    core::iter::successors(Some(0.5 / f64::from(1 << 19)), doubled).find(|d| {
        let to = Point2::new(wrapped(uv.x + way * d * c.period), uv.y);
        (c.surface.point(to) - from).length() >= reach
    })
}

/// What [`turn_back`](super::turn_back) restores of a moved B-spline face: each use the
/// move wrote, by place, with its image and bound before and its image after.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Back {
    uses: Vec<Undo>,
}

/// One use the move wrote: its loop and place, its image and bound before, its image after.
type Undo = (usize, usize, UseGeom, Option<Arc<Recorded>>, UseGeom);

fn line(origin: Point2, dir: Vec2, face: FaceId, edge: EdgeId) -> Result<Curve2, SeamError> {
    Line2::new(origin, dir)
        .map(Curve2::Line)
        .map_err(|_| SeamError::SeamShape { face, edge })
}

/// [`super::turn_seam`] for a closed B-spline face, moved by `by` turns of its period
/// (module docs). All or nothing.
pub(super) fn turn(
    draft: &mut Draft,
    face: FaceId,
    read: FaceRead,
    c: &Closed,
    by: f64,
    doc: Document,
) -> Result<Turned, SeamError> {
    let record = |draft: &Draft| {
        draft
            .face(face)
            .map(|f| f.record().clone())
            .ok_or_else(|| SeamError::Absent {
                entity: face.into(),
            })
    };
    let rec = record(draft)?;
    let mut w = wrap(
        &read,
        &rec,
        c,
        face,
        Rims::Broken,
        draft.edges().map(|e| (e.id(), e.ends())),
        c.start,
        None,
    )?;
    let to = c.start + by * c.period;
    if let Some(drop) = dropping(draft, &rec, &w, c, to, face)? {
        return dropped(draft, face, c, by, doc, &drop);
    }
    let Some(l) = w.lift.take() else {
        return laid(draft, face, (read, rec, w), c, by, doc);
    };
    // The seam's end leaves the feature for the one arc at the new place first; the move
    // then slides nothing there.
    let onto = landing(&rec, &l, to, c.period, face)?;
    let input = draft
        .edge(l.seam)
        .and_then(|e| e.shape().cloned())
        .ok_or(SeamError::Pending { edge: l.seam })?;
    let start = draft.clone();
    let shape = || SeamError::SeamShape { face, edge: l.seam };
    let lifted = |draft: &mut Draft| {
        let ends = lift::Ends {
            seam: l.seam,
            end: l.end,
            left: l.left,
            at: l.lp,
        };
        let carried = lift::carry_onto(draft, face, ends, onto).ok_or_else(shape)?;
        let rec = record(draft)?;
        let read = super::read_draft(draft, face, doc.resolution().zone().mm())?;
        let edges = draft.edges().map(|e| (e.id(), e.ends()));
        let w = wrap(&read, &rec, c, face, Rims::Broken, edges, to, None)?;
        if w.seam.is_none() || w.lift.is_some() {
            return Err(shape());
        }
        let mut t = laid(draft, face, (read, rec, w), c, by, doc)?;
        t.joins = super::chain::join_left(draft, l.left, doc);
        t.slid = true;
        t.lifted = Some((carried, input));
        Ok(t)
    };
    let out = lifted(draft);
    if out.is_err() {
        *draft = start;
    }
    out
}

/// Where the lifted end of `l` lands for the seam at `to`: the one arc whose `u` span holds
/// `to` (whole periods off), and its parameter there (a use's pcurve runs over its edge's
/// interval). [`SeamError::Crossing`] where none or more than one holds it.
fn landing(
    rec: &FaceRecord,
    l: &Lifting,
    to: f64,
    period: f64,
    face: FaceId,
) -> Result<lift::Onto, SeamError> {
    let mut found = None;
    for &(edge, at) in &l.arcs {
        let Some(UseGeom::Pcurve { curve, interval }) = geom(rec, at) else {
            continue;
        };
        let s = match meets(curve, *interval, to, period, SPAN_TOL * period) {
            Meets::No => continue,
            Meets::Once(s) => s,
            Meets::Unsure => return Err(SeamError::Crossing { face, edge }),
        };
        if found.is_some() {
            return Err(SeamError::Crossing { face, edge });
        }
        found = Some(lift::Onto { arc: edge, t: s });
    }
    found.ok_or(SeamError::Crossing { face, edge: l.seam })
}

/// A seam end dropped off a broken rim (module docs): the seam's end, the vertex it
/// leaves, the seam's loop, the edge it lands on with the parameter there, and the `v`
/// it lands at.
struct Drop {
    ends: lift::Ends,
    onto: lift::Onto,
    v: f64,
}

/// Where the seam of `w` drops for the new place `to` (module docs, the pin's
/// `turn_seam`, its `complete_merged_face_seam`): `None` where no end lies on a broken rim
/// whose arcs leave `to` out. The seam's iso line at `to` runs from the other rim towards
/// that end, past its `v`, and meets the face's loop first on an edge of the seam's loop that
/// does not end at the seam's end, once (proved, [`meets`]): the end drops there.
/// [`SeamError::Crossing`] where no edge or more than one is met that way, or a meeting
/// is not proved single.
fn dropping(
    draft: &Draft,
    rec: &FaceRecord,
    w: &Wrap,
    c: &Closed,
    to: f64,
    face: FaceId,
) -> Result<Option<Drop>, SeamError> {
    let Some((seam, [s0, s1], rims)) = &w.seam else {
        return Ok(None);
    };
    let off = |r: &Rim| {
        let (mut below, mut above) = (None, None);
        for p in &r.pieces {
            match p.side {
                Side::Below(u) => below = Some(u),
                Side::Above(u) => above = Some(u),
                Side::Whole => return false,
            }
        }
        let (Some(below), Some(above)) = (below, above) else {
            return false;
        };
        // read from the old seam at the domain's start, as the arcs are
        let d = (to - c.start).rem_euclid(c.period);
        d >= above - c.start && d <= below - c.start + c.period
    };
    let Some(end) = rims.iter().position(off) else {
        return Ok(None);
    };
    let [r0, r1] = rims;
    let [near, far] = if end == 0 { [r0, r1] } else { [r1, r0] };
    let crossing = SeamError::Crossing { face, edge: *seam };
    if s0.lp != s1.lp {
        return Err(crossing);
    }
    let left = draft
        .edge(*seam)
        .and_then(|e| e.ends().get(end).copied())
        .ok_or(SeamError::Pending { edge: *seam })?;
    // the seam's iso line runs from the other rim past the broken one's `v`
    let other = far.v;
    let down = near.v < other;
    let tol = SPAN_TOL * c.period;
    let mut found: Option<Drop> = None;
    for &(edge, at) in &w.rest {
        if at.lp != s0.lp || draft.edge(edge).is_none_or(|e| e.ends().contains(&left)) {
            continue;
        }
        let Some(UseGeom::Pcurve { curve, interval }) = geom(rec, at) else {
            continue;
        };
        let t = match meets(curve, *interval, to, c.period, tol) {
            Meets::No => continue,
            Meets::Once(t) => t,
            Meets::Unsure => return Err(SeamError::Crossing { face, edge }),
        };
        let v = curve.point(t).y;
        if !(if down { v < other } else { v > other }) {
            continue;
        }
        // the first met from the other rim: nearest it in `v`
        if found
            .as_ref()
            .is_some_and(|f| (f.v - other).abs() <= (v - other).abs())
        {
            continue;
        }
        found = Some(Drop {
            ends: lift::Ends {
                seam: *seam,
                end,
                left,
                at: s0.lp,
            },
            onto: lift::Onto { arc: edge, t },
            v,
        });
    }
    // a new place on another arc of the broken rim's own parallel is a slide past its arcs
    match found {
        Some(f) if (f.v - other).abs() > (near.v - other).abs() + c.v_tol() => Ok(Some(f)),
        _ => Err(crossing),
    }
}

/// [`turn`] of a face whose seam end drops off a broken rim ([`dropping`]): the edge met is
/// split there and the seam's end carried to the new vertex with the seam's side of the
/// loop ([`lift::carry_onto`]), the face laid out again with that end fixed and moved
/// ([`laid`]), and the two arcs joined at the vertex the end left where they run on
/// ([`super::chain::join_inner`], the pin's `join_at`). The turn is not carried back: the
/// vertex left is gone. All or nothing.
fn dropped(
    draft: &mut Draft,
    face: FaceId,
    c: &Closed,
    by: f64,
    doc: Document,
    drop: &Drop,
) -> Result<Turned, SeamError> {
    let start = draft.clone();
    let seam = drop.ends.seam;
    let shape = || SeamError::SeamShape { face, edge: seam };
    let out = (|| {
        lift::carry_onto(draft, face, drop.ends, drop.onto).ok_or_else(shape)?;
        let landed = draft
            .edge(seam)
            .and_then(|e| e.ends().get(drop.ends.end).copied())
            .ok_or_else(shape)?;
        let rec = draft
            .face(face)
            .map(|f| f.record().clone())
            .ok_or_else(|| SeamError::Absent {
                entity: face.into(),
            })?;
        let read = super::read_draft(draft, face, doc.resolution().zone().mm())?;
        let edges = draft.edges().map(|e| (e.id(), e.ends()));
        let to = c.start + by * c.period;
        let w = wrap(
            &read,
            &rec,
            c,
            face,
            Rims::Broken,
            edges,
            to,
            Some((landed, drop.v)),
        )?;
        if w.seam.is_none() || w.lift.is_some() {
            return Err(shape());
        }
        let mut t = laid(draft, face, (read, rec, w), c, by, doc)?;
        let left = drop.ends.left;
        t.joins = joined_at(draft, left, doc);
        t.slid = true;
        Ok(t)
    })();
    if out.is_err() {
        *draft = start;
    }
    out
}

/// The most halvings of an edge's stretch next to the new seam's feature end before its
/// clearance is given up (as [`super::through`]'s).
const HALVINGS: u32 = 16;

/// [`super::turn_seam_through`] for a closed B-spline face (module docs, "Through a vertex";
/// row PF6209, as row PF6154's analytic sphere): its one seam runs from a pole of the net to
/// a vertex `left` on a feature, and is moved to the `u` iso line through vertex `to` of the
/// seam's loop: the end at `left` carried to `to` ([`lift::move_end`]), the face then moved
/// by [`laid`] with both ends fixed (the pole stays, `to` is already there). Each edge ending
/// at `to` is proved to meet the new place only there ([`clear_but_at`]); every other use
/// fits between the new seam's two sides, as [`laid`] proves. Where `join` is set, the two
/// pieces of the feature that `left` split are joined there ([`super::chain::join_inner`]).
/// Not carried back (as the analytic turn through a vertex). All or nothing.
pub(super) fn through(
    draft: &mut Draft,
    face: FaceId,
    read: &FaceRead,
    c: &Closed,
    to: VertexId,
    join: bool,
    doc: Document,
) -> Result<Turned, SeamError> {
    let off = || SeamError::OffRuling { face, vertex: to };
    let record = |draft: &Draft| {
        draft
            .face(face)
            .map(|f| f.record().clone())
            .ok_or_else(|| SeamError::Absent {
                entity: face.into(),
            })
    };
    let rec = record(draft)?;
    let seam = match read
        .edges
        .iter()
        .filter(|e| e.uses >= 2)
        .collect::<Vec<_>>()[..]
    {
        [] => return Err(SeamError::NotClosed { face }),
        [s] => s.clone(),
        [s, ..] => return Err(SeamError::SeamShape { face, edge: s.id }),
    };
    let shape = || SeamError::SeamShape {
        face,
        edge: seam.id,
    };
    if seam.ends.contains(&to) {
        return Ok(Turned {
            face,
            by: 0.0,
            was: read.surface.clone(),
            from: read.surface.clone(),
            now: read.surface.clone(),
            edges: Vec::new(),
            vertices: Vec::new(),
            neighbours: Vec::new(),
            joins: Vec::new(),
            carried_whole: false,
            lifted: None,
            spline: None,
            slid: false,
        });
    }
    let mut uses: Vec<(EdgeId, At)> = Vec::new();
    for (lp, l) in rec.loops.iter().enumerate() {
        for (k, u) in l.uses.iter().enumerate() {
            uses.push((u.edge, At { lp, k }));
        }
    }
    let seam_lp = match uses
        .iter()
        .filter(|(e, _)| *e == seam.id)
        .collect::<Vec<_>>()[..]
    {
        [&(_, a), &(_, b)] if a.lp == b.lp => a.lp,
        _ => return Err(shape()),
    };
    // the feature's end: the one end open edges meet (the other must be a pole or a closed
    // rim, which [`wrap`] proves after the carry: a sphere's NURBS twin closes its pole row
    // with an edge closed on the pole's vertex)
    let others_at = |v: VertexId| {
        draft.edges().any(|e| {
            let ends = e.ends();
            e.id() != seam.id && ends.contains(&v) && ends[0] != ends[1]
        })
    };
    let [a, b] = seam.ends;
    let (end, left) = match [others_at(a), others_at(b)] {
        [true, false] => (0, a),
        [false, true] => (1, b),
        _ => return Err(shape()),
    };
    // `to` on the face: each use of an edge ending there, with the end it reaches it at
    let mut at_to: Vec<(EdgeId, bool, Point2)> = Vec::new();
    for &(edge, at) in &uses {
        let Some(ends) = draft.edge(edge).map(crate::view::Edge::ends) else {
            continue;
        };
        if edge == seam.id || !ends.contains(&to) {
            continue;
        }
        if ends[0] == ends[1] {
            return Err(SeamError::Crossing { face, edge });
        }
        let Some(UseGeom::Pcurve { curve, interval }) = geom(&rec, at) else {
            return Err(off());
        };
        let at_hi = ends[1] == to;
        let s = if at_hi {
            interval.max()
        } else {
            interval.min()
        };
        at_to.push((edge, at_hi, curve.point(s)));
    }
    let Some(&(_, _, first)) = at_to.first() else {
        return Err(off());
    };
    // the new place: the mean of the uses' `u` there (whole periods off the first's)
    let n = at_to.len() as f64;
    let (mut u_to, mut v_to) = (0.0, 0.0);
    for (_, _, p) in &at_to {
        u_to += p.x - ((p.x - first.x) / c.period).round() * c.period;
        v_to += p.y;
    }
    let (u_to, v_to) = (u_to / n, v_to / n);
    let by = ((u_to - c.start) / c.period).rem_euclid(1.0);
    let t = c.start + by * c.period;
    let target = draft
        .vertex(to)
        .ok_or_else(|| SeamError::Absent { entity: to.into() })?
        .record()
        .point;
    let reach = read
        .edges
        .iter()
        .filter(|e| e.ends.contains(&to))
        .map(|e| e.reach)
        .fold(seam.reach, f64::max);
    if (c.surface.point(Point2::new(t, v_to)) - target).length() > reach {
        return Err(off());
    }
    let mut ending = Vec::new();
    for &(edge, at_hi, _) in &at_to {
        let Some(at) = uses.iter().find(|(e, _)| *e == edge).map(|&(_, at)| at) else {
            continue;
        };
        let Some(UseGeom::Pcurve { curve, interval }) = geom(&rec, at) else {
            return Err(off());
        };
        let far = clear_but_at(curve, *interval, at_hi, t, c.period)
            .ok_or(SeamError::Crossing { face, edge })?;
        ending.push((edge, far));
    }
    let backup = draft.clone();
    let ends = lift::Ends {
        seam: seam.id,
        end,
        left,
        at: seam_lp,
    };
    lift::move_end(draft, face, ends, to).ok_or_else(off)?;
    let zone = doc.resolution().zone().mm();
    let out = (|| {
        let rec = record(draft)?;
        let read = super::read_draft(draft, face, zone)?;
        let edges = draft.edges().map(|e| (e.id(), e.ends()));
        let mut w = wrap(
            &read,
            &rec,
            c,
            face,
            Rims::Closed,
            edges,
            c.start,
            Some((to, v_to)),
        )?;
        if w.seam.is_none() || w.lift.is_some() {
            return Err(shape());
        }
        w.ending = ending;
        let mut turned = laid(draft, face, (read, rec, w), c, by, doc)?;
        if join {
            turned.joins = joined_at(draft, left, doc);
        }
        turned.slid = true;
        // not carried back, as the analytic turn through a vertex is not
        turned.spline = None;
        Ok(turned)
    })();
    if out.is_err() {
        *draft = backup;
    }
    out
}

/// The two pieces of a feature a seam end left at vertex `left` joined where they run on
/// ([`super::chain::join_inner`], the pin's `join_at`); two traced curves on a spline face,
/// whose uses the exact writer cannot write, are joined with proved fits
/// ([`Draft::join_curves_at_fitting`], under [`JOIN_FIT_WORK`]). None where they stay apart.
fn joined_at(draft: &mut Draft, left: VertexId, doc: Document) -> Vec<EdgeJoin> {
    let joins = super::chain::join_inner(draft, &[left], doc);
    // two traced curves on a spline face: their uses written by proved fits
    if !joins.is_empty() || draft.vertex(left).is_none() {
        return joins;
    }
    let (mut budget, stop) = (Budget::new(JOIN_FIT_WORK), Stop::new());
    if super::chain::runs_on_smoothly(draft, left, doc)
        && let Ok(j) = draft.join_curves_at_fitting(left, &doc, Proofs::Prove, &mut budget, &stop)
    {
        return vec![j];
    }
    Vec::new()
}

/// Whether the pcurve `curve` over `interval`, ending at its `interval`'s top (`at_hi`) or
/// bottom on the new seam's place `t`, meets `t` (whole periods `period` off) only there,
/// as [`super::through`]'s `clear_but_at` proves it about an axis: for some halving of the
/// stretch next to that end, the rest's proved `u` range ([`Curve2::extent_over`], widened by
/// [`SPAN_TOL`] of the period) holds no `t + k period` and is under a period wide, and on the
/// stretch `u` is strictly monotone (the enclosure of `u'` keeps one sign). The `u` of a
/// point of the rest, by which [`laid`] shifts the use by whole periods; `None` where no
/// halving proves it.
fn clear_but_at(
    curve: &Curve2,
    interval: Extent1d,
    at_hi: bool,
    t: f64,
    period: f64,
) -> Option<f64> {
    let (lo, hi) = (interval.min(), interval.max());
    let tol = SPAN_TOL * period;
    let mut step = 0.5 * (hi - lo);
    for _ in 0..HALVINGS {
        let (near, far) = if at_hi {
            ((hi - step, hi), (lo, hi - step))
        } else {
            ((lo, lo + step), (lo + step, hi))
        };
        if let Some(e) = curve.extent_over(far.0, far.1, tol) {
            let x = e.x_interval();
            let (a, b) = (x.min() - tol, x.max() + tol);
            let clear = b - a < period && t + ((a - t) / period).ceil() * period > b;
            let [d] = curve.enclose_jet_over(near.0, near.1).d;
            if clear && d.x.is_finite() && d.x.mig() > 0.0 {
                return Some(curve.point(0.5 * (far.0 + far.1)).x);
            }
        }
        step *= 0.5;
    }
    None
}

/// [`turn`] of a face laid out by [`wrap`] with no end to lift.
fn laid(
    draft: &mut Draft,
    face: FaceId,
    (read, rec, w): (FaceRead, FaceRecord, Wrap),
    c: &Closed,
    by: f64,
    doc: Document,
) -> Result<Turned, SeamError> {
    let net_err = |cause| SeamError::Spline { face, cause };
    let to = c.start + by * c.period;
    // the net moved; an extrusion's generator moved with it, the extrusion made again over
    // the shifted range, whose exact net is the moved net
    let moved = c.net.seam_moved(ParamAxis::U, to).map_err(net_err)?;
    let now = match &c.surface {
        Surface::Procedural(_) => c
            .surface
            .seam_moved(to)
            .map_err(|cause| SeamError::Surface { face, cause })?,
        _ => Surface::Nurbs(Arc::new(moved.clone())),
    };
    let period = c.period;
    let t = moved.domain().x_min();
    let mut writes: Vec<(At, UseGeom)> = Vec::new();
    let mut edges: Vec<(EdgeId, EdgeShape, EdgeShape)> = Vec::new();
    let mut vertices: Vec<(VertexId, Point3, Point3)> = Vec::new();
    let mut neighbours: Vec<FaceId> = Vec::new();
    for &(edge, at) in &w.rest {
        let Some(g) = geom(&rec, at) else { continue };
        // An edge a dropped seam end split ends on the new seam, to the rounding of the
        // split: it may reach past it by the span's tolerance.
        let tol = SPAN_TOL * period;
        let m = if let Some(&(_, far)) = w.ending.iter().find(|(e, _)| *e == edge) {
            // proved to meet the new place only at its end there: the whole periods that
            // bring a point of its far part into `(t, t + L)`
            ((t - far) / period).ceil()
        } else {
            let (lo, hi) = span(g, 0.0).ok_or(SeamError::Crossing { face, edge })?;
            let m = ((t - tol - lo) / period).ceil();
            if !(lo + m * period >= t - tol && hi + m * period <= t + period + tol) {
                return Err(SeamError::Crossing { face, edge });
            }
            m
        };
        if m == 0.0 {
            continue;
        }
        let now = match g {
            UseGeom::Pcurve { curve, interval } => UseGeom::Pcurve {
                curve: shifted(curve, [m, 0.0], [Some(period), None])
                    .ok_or(SeamError::SeamShape { face, edge })?,
                interval: *interval,
            },
            UseGeom::Point(p) => UseGeom::Point(Point2::new(p.x + m * period, p.y)),
        };
        writes.push((at, now));
    }
    if let Some((seam, seam_uses, rims)) = &w.seam {
        let iso = moved.iso(ParamAxis::U, t).map_err(net_err)?;
        let shape_err = || SeamError::SeamShape { face, edge: *seam };
        let (v0, v1) = (rims[0].v, rims[1].v);
        let dom = iso.domain();
        if !(dom.contains_value(v0, 0.0) && dom.contains_value(v1, 0.0)) {
            return Err(shape_err());
        }
        let up = v0 < v1;
        let (curve, interval, dir) = if up {
            (iso, Extent1d::new(v0, v1), 1.0)
        } else {
            (iso.reversed(), Extent1d::new(-v0, -v1), -1.0)
        };
        let interval = interval.ok_or_else(shape_err)?;
        let curve = Curve::Nurbs(Arc::new(curve));
        let ends = [curve.point(interval.min()), curve.point(interval.max())];
        let before = draft
            .edge(*seam)
            .and_then(|e| e.shape().cloned())
            .ok_or(SeamError::Pending { edge: *seam })?;
        let seam_ends = draft
            .edge(*seam)
            .map(crate::view::Edge::ends)
            .ok_or_else(shape_err)?;
        for ((v, p), rim) in seam_ends.into_iter().zip(ends).zip(rims) {
            // a dropped end stays on the edge it split
            if rim.fixed {
                continue;
            }
            let was = draft
                .vertex(v)
                .map(|x| x.record().point)
                .ok_or_else(|| SeamError::Absent { entity: v.into() })?;
            vertices.push((v, was, p));
        }
        edges.push((*seam, before, EdgeShape::Curve { curve, interval }));
        // The use nearer the old domain's start goes to the new start.
        for &at in seam_uses {
            let u = match geom(&rec, at) {
                Some(UseGeom::Pcurve { curve, interval }) => {
                    curve.point(0.5 * (interval.min() + interval.max())).x
                }
                _ => return Err(shape_err()),
            };
            let at_u = if u - c.start < c.start + period - u {
                t
            } else {
                t + period
            };
            let pc = line(Point2::new(at_u, 0.0), Vec2::new(0.0, dir), face, *seam)?;
            writes.push((
                at,
                UseGeom::Pcurve {
                    curve: pc,
                    interval,
                },
            ));
        }
        for rim in rims {
            let iso = moved.iso(ParamAxis::V, rim.v).map_err(net_err)?;
            for piece in &rim.pieces {
                let err = |edge| SeamError::Crossing { face, edge };
                // The piece's new `u` span in `[t, t + L]`.
                let into = |u: f64| u + ((t - u) / period).ceil() * period;
                let (lo, hi) = match piece.side {
                    Side::Whole => (t, t + period),
                    Side::Below(far) => {
                        let lo = into(far);
                        let above = rim.pieces.iter().find_map(|p| match p.side {
                            Side::Above(u) => Some(u),
                            _ => None,
                        });
                        // The new seam must lie on the two arcs: past this one's far end,
                        // short of the other's, read the same way round from it.
                        if !above.is_some_and(|u| lo > t && u - far > t + period - lo) {
                            return Err(err(piece.edge));
                        }
                        (lo, t + period)
                    }
                    Side::Above(far) => {
                        let hi = into(far);
                        if !(hi > t && hi < t + period) {
                            return Err(err(piece.edge));
                        }
                        (t, hi)
                    }
                };
                let shape_err = || SeamError::SeamShape {
                    face,
                    edge: piece.edge,
                };
                let (curve, interval, dir) = if piece.with_u {
                    (iso.clone(), Extent1d::new(lo, hi), 1.0)
                } else {
                    (iso.reversed(), Extent1d::new(-hi, -lo), -1.0)
                };
                let interval = interval.ok_or_else(shape_err)?;
                let before = draft
                    .edge(piece.edge)
                    .and_then(|e| e.shape().cloned())
                    .ok_or(SeamError::Pending { edge: piece.edge })?;
                // a pole's collapsed edge keeps its shape: only its use moves
                if before != EdgeShape::Collapsed {
                    if let Some(e) = draft.edge(piece.edge) {
                        for f in e.fins().map(|f| f.face) {
                            if f != face && !neighbours.contains(&f) {
                                neighbours.push(f);
                            }
                        }
                    }
                    edges.push((
                        piece.edge,
                        before,
                        EdgeShape::Curve {
                            curve: Curve::Nurbs(Arc::new(curve)),
                            interval,
                        },
                    ));
                }
                let pc = line(
                    Point2::new(0.0, rim.v),
                    Vec2::new(dir, 0.0),
                    face,
                    piece.edge,
                )?;
                writes.push((
                    piece.at,
                    UseGeom::Pcurve {
                        curve: pc,
                        interval,
                    },
                ));
            }
        }
    }
    let mut back = Back { uses: Vec::new() };
    for (at, after) in &writes {
        let Some(u) = rec.loops.get(at.lp).and_then(|l| l.uses.get(at.k)) else {
            continue;
        };
        back.uses
            .push((at.lp, at.k, u.geom.clone(), u.bound.clone(), after.clone()));
    }
    let backup = draft.clone();
    let shapes: Vec<_> = edges.iter().map(|(id, _, s)| (*id, s.clone())).collect();
    let points: Vec<_> = vertices.iter().map(|&(id, _, p)| (id, p)).collect();
    let wrapped_edges: Vec<EdgeId> = edges.iter().map(|(id, _, _)| *id).collect();
    write(
        draft,
        face,
        now.clone(),
        &shapes,
        &points,
        writes
            .iter()
            .map(|(at, g)| {
                // The seam's and rims' new images are exact iso lines: no bound.
                let exact = rec
                    .loops
                    .get(at.lp)
                    .and_then(|l| l.uses.get(at.k))
                    .is_some_and(|u| wrapped_edges.contains(&u.edge));
                (at.lp, at.k, g.clone(), exact.then_some(None))
            })
            .collect(),
    );
    for &f in &neighbours {
        if let Err(cause) = draft.write_pcurves(f, &doc) {
            *draft = backup;
            return Err(SeamError::Pcurves { face: f, cause });
        }
    }
    Ok(Turned {
        face,
        by,
        from: read.surface.clone(),
        was: read.surface,
        now,
        edges,
        vertices,
        neighbours,
        joins: Vec::new(),
        carried_whole: false,
        slid: false,
        lifted: None,
        spline: Some(back),
    })
}

/// A use's new image, and its new bound where it changes (`Some(None)`: none).
type UseWrite = (usize, usize, UseGeom, Option<Option<Arc<Recorded>>>);

/// Writes the face's surface and uses, the edges' shapes and the vertices' points.
fn write(
    draft: &mut Draft,
    face: FaceId,
    surface: Surface,
    shapes: &[(EdgeId, EdgeShape)],
    points: &[(VertexId, Point3)],
    uses: Vec<UseWrite>,
) {
    for (id, s) in shapes {
        if let Some(g) = draft.edge_mut(*id) {
            g.shape = s.clone();
        }
    }
    for &(id, p) in points {
        if let Some(v) = draft.vertex_mut(id) {
            v.point = p;
        }
    }
    draft.edit_face(face, |r| {
        r.surface = surface;
        for (lp, k, g, bound) in uses {
            if let Some(u) = r.loops.get_mut(lp).and_then(|l| l.uses.get_mut(k)) {
                u.geom = g;
                if let Some(b) = bound {
                    u.bound = afresh(u.bound.as_deref(), b, of_pcurve_gap);
                }
            }
        }
    });
}

/// Whether a moved face can go back: every use the move wrote is as it left it.
pub(super) fn plan_back(draft: &Draft, face: FaceId, back: &Back) -> Result<(), Kept> {
    let Some(f) = draft.face(face) else {
        return Err(Kept::Replaced);
    };
    let rec = f.record();
    let same = back.uses.iter().all(|(lp, k, _, _, after)| {
        rec.loops
            .get(*lp)
            .and_then(|l| l.uses.get(*k))
            .is_some_and(|u| u.geom == *after)
    });
    if same { Ok(()) } else { Err(Kept::Moved) }
}

/// Moves `t`'s face back ([`plan_back`] held): every record as it was before the move, and
/// the rims' other faces' pcurves written again. All or nothing.
pub(super) fn write_back(
    draft: &mut Draft,
    t: &Turned,
    back: &Back,
    doc: Document,
) -> Result<(), SeamError> {
    let backup = draft.clone();
    let shapes: Vec<_> = t.edges.iter().map(|(id, s, _)| (*id, s.clone())).collect();
    let points: Vec<_> = t.vertices.iter().map(|&(id, p, _)| (id, p)).collect();
    write(
        draft,
        t.face,
        t.was.clone(),
        &shapes,
        &points,
        back.uses
            .iter()
            .map(|(lp, k, g, b, _)| (*lp, *k, g.clone(), Some(b.clone())))
            .collect(),
    );
    for &f in &t.neighbours {
        if let Err(cause) = draft.write_pcurves(f, &doc) {
            *draft = backup;
            return Err(SeamError::Pcurves { face: f, cause });
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use scx_nurbs::NurbsCurve;

    use super::*;

    fn spline(points: Vec<[f64; 2]>) -> Curve2 {
        let n = points.len();
        let mut knots = vec![0.0; 3];
        knots.extend((1..n - 2).map(|i| i as f64 / (n - 2) as f64));
        knots.extend([1.0; 3]);
        let k = KnotVector::new(2, knots).unwrap();
        Curve2::Nurbs(Arc::new(NurbsCurve::new(k, points, None).unwrap()))
    }

    /// A B-spline pcurve whose control polygon crosses `u = to` once meets it once, at the
    /// root; one whose polygon crosses it three times is unsure even where the curve might
    /// cross once; one that stays on one side, or reaches the line only at an end, misses it.
    #[test]
    fn a_pcurve_meets_an_iso_line_once_only_where_its_control_polygon_proves_it() {
        let all = Extent1d::new(0.0, 1.0).unwrap();
        let up = spline(vec![[0.1, 0.0], [0.3, 0.2], [0.6, 0.5], [0.9, 0.7]]);
        let Meets::Once(t) = meets(&up, all, 0.45, 1.0, 1e-12) else {
            panic!("one crossing");
        };
        assert!((up.point(t).x - 0.45).abs() < 1e-12);
        // whole periods off
        assert!(matches!(meets(&up, all, 1.45, 1.0, 1e-12), Meets::Once(_)));
        let wavy = spline(vec![
            [0.1, 0.0],
            [0.6, 0.2],
            [0.3, 0.4],
            [0.6, 0.6],
            [0.9, 0.8],
        ]);
        assert_eq!(meets(&wavy, all, 0.45, 1.0, 1e-12), Meets::Unsure);
        assert_eq!(meets(&up, all, 0.95, 1.0, 1e-12), Meets::No);
        assert_eq!(meets(&up, all, 0.1, 1.0, 1e-12), Meets::No);
    }

    /// A circle's angle map onto a closed net's `u`, whole or half a turn of it, meets each iso
    /// line once, a joint of its four arcs too; a pcurve that comes back over the line and
    /// crosses it again is not said to meet it once.
    #[test]
    fn an_angle_map_meets_an_iso_line_once() {
        use core::f64::consts::{PI, TAU};
        use scx_curve::arcs::Arcs;
        use scx_curve::{AngleAxis, AngleLine2};
        use scx_num::frame::Sense;
        let period = 21.0 * PI;
        let map = |sense| {
            let arcs = Arcs::turn(period);
            Curve2::AngleLine(AngleLine2::new(arcs, AngleAxis::U, 0.0, sense, 0.0, 0.0).unwrap())
        };
        for (lo, hi) in [(PI, TAU), (0.25, TAU - 0.25)] {
            let over = Extent1d::new(lo, hi).unwrap();
            for part in [0.625, 0.7, 0.75, 0.875] {
                for (sense, to) in [(Sense::Forward, part), (Sense::Reversed, -part)] {
                    let c = map(sense);
                    let to = to * period;
                    let Meets::Once(t) = meets(&c, over, to, period, 1e-9 * period) else {
                        panic!("{lo} {part} {sense:?}");
                    };
                    assert!((c.point(t).x - to).abs() < 1e-12 * period, "{lo} {part}");
                }
            }
        }
        let back = spline(vec![[0.1, 0.0], [0.9, 0.3], [0.1, 0.6], [0.9, 0.9]]);
        assert!(!rises_once(&back, (0.0, 1.0), 0.5, 1e-12));
        assert!(rises_once(&back, (0.0, 1.0), 0.15, 1e-12));
    }

    /// A rim's arc reads as one `v` iso line where it is a horizontal line, or, read
    /// generally, a pcurve whose `v` does not move; a line reading refuses the latter.
    #[test]
    fn a_traced_arc_on_one_parallel_reads_as_an_iso_line_only_when_read_generally() {
        let ivl = Extent1d::new(0.0, 1.0).unwrap();
        let traced = UseGeom::Pcurve {
            curve: spline(vec![[0.1, 0.5], [0.3, 0.5], [0.6, 0.5], [0.9, 0.5]]),
            interval: ivl,
        };
        assert!(iso(&traced, None).is_none());
        let read = iso(&traced, Some(1e-9)).unwrap();
        assert!((read.v - 0.5).abs() < 1e-12 && read.u == [0.1, 0.9]);
        let sloped = UseGeom::Pcurve {
            curve: spline(vec![[0.1, 0.5], [0.3, 0.6], [0.6, 0.5], [0.9, 0.5]]),
            interval: ivl,
        };
        assert!(iso(&sloped, Some(1e-9)).is_none());
    }
}
