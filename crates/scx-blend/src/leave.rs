// Written for solidcorex. Apache-2.0.
//! Where a traced rail leaves its face (row `BL7a`): the boundary edge it crosses, the face
//! across it, and the crossing certified on both the rail and the boundary.
//!
//! A rail that ends at [`TraceEnd::Boundary`] has a bracket from the trace: its foot is on
//! the face at one end (or near it) and proved off it at the other. The crossing is a root
//! of `g(t) = f_N(x_j(t))`, `f_N` the implicit form of the surface across a boundary edge
//! ([`scx_ssi::general::Implicit`]) and `x_j(t)` the rail's exact foot:
//!
//! 1. **Candidates.** Each edge of the face's loops other than the traced edge, with a
//!    face across it other than the face itself (a seam is not a boundary). A face across
//!    that is NURBS has no implicit form: its crossing is the root of a system in the rail
//!    and the surface's own parameters, steps 2 to 4 of [`patch`] (row `BL7n`). Where that
//!    system cannot prove the crossing of a smooth seam (a double root), the edge's
//!    [`fence`] is read in its place as an analytic face across, and the leave is
//!    [`Leave::smooth`] (row `BL47`). A procedural face across (an earlier round's net, a
//!    drafted wall) is crossed as a NURBS one is, by the same system, its patch enclosing its
//!    definition (row `PF2016`: an L-step's rail crossing onto a drafted cubic wall). Its
//!    edge where no crossing is proved is passed over only where the rail is proved clear of
//!    it over the window ([`Leaver::clear`]), and is [`TraceError::Procedural`] where it is
//!    not; a smooth seam's double root there is read as a NURBS face's is, across a fence or
//!    as the support's iso line (row `PF5601`: a rail on one piece's draft wall reaching the
//!    next piece's wall). A procedural support is traced as any other, its patches enclosed from its
//!    definition (row `PF1739`).
//! 2. **Window.** The bracket, widened back towards the face by its own width and then
//!    doubled (at most [`WIDEN`] times) until some candidate's `g` has a proved sign at
//!    both ends that differs: the inside end of the trace's bracket may be only near the
//!    face, so the crossing can lie just before it. The outside end is widened outwards
//!    too while a sign there is unproved: a face across square to the spine's end is met
//!    at the spine's end itself, where the trace's outside foot is off the face only
//!    within its bound. Where the rail meets a surface across at a shallow angle, the
//!    first widening reaches back as far as the rail's foot, within the trace's tolerance
//!    and the edge's accuracy of that surface, is from it over the rail's approach
//!    ([`Leaver::shallow`]): the trace read the boundary by the edge's curve on the face,
//!    which stands within that accuracy of the surface, so the exact crossing can lie far
//!    back along a rail that runs nearly along the edge (#2358).
//! 3. **Root.** Over the window `T`, [`scx_surface::blend::Blend::rail_sweep`] encloses
//!    the foot's parameters and their derivatives, so the derivative
//!    `g'(T) = grad f_N(S(U, V)) . (S_u u' + S_v v')` is enclosed. With `0` not in `g'(T)` the root is unique, and the interval
//!    Newton step `N(T) = m - g(m) / g'(T)` (each `g(m)` from a certified station at `m`,
//!    widened by the form's [`Implicit::shift`] so the exact surface's root is held too)
//!    narrows `T` to it. Where `0` is in `g'(T)` the window is halved by the sign at its
//!    middle until it is not, or the rail grazes ([`TraceError::Grazing`]).
//! 4. **Boundary.** The rail's point at the root is inverted on the edge's curve inside its
//!    interval; the crossing lies on both surfaces, so it is on the edge to the edge's
//!    accuracy. A foot farther than the rail point's bound plus that accuracy is a crossing
//!    of the neighbour's surface off this edge, and the candidate is passed over.
//! 5. **First.** Of the certified candidates (both kinds), the first along the march; an
//!    edge end within the bound is the vertex the rail leaves through.
//!
//! A NURBS support needs nothing more: the rail's foot is enclosed through its patch
//! ([`Patch`]) as an analytic one's is, and the stations and sweeps keep their boxes inside
//! its home knot span.

// `!(x < bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::convert::Infallible;

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_curve::Inversion;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Licence};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_ssi::general::Implicit;
use scx_surface::Surface;
use scx_surface::blend::{Blend, RailError, RailKnot, RailSpan, RailSweep, Station};
use scx_surface::patch::Patch;

use crate::chain::{accuracy, curve_of};
use crate::far_edge::Wedge;
use crate::link_edge::LinkEdge;
use crate::{Run, TraceEnd, TraceError};

mod fence;
pub(crate) mod iso;
mod patch;
mod sampled;
mod seam;

/// The most times the window is widened back towards the face.
const WIDEN: u32 = 6;

/// The most halvings of a window whose derivative is not proved away from zero.
const HALVINGS: u32 = 24;

/// The most interval Newton steps; each at least halves a window that is still wider than
/// a few ulps, so this is far past what any root takes.
const NEWTON: u32 = 40;

/// Where one rail of a run leaves its face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Leave {
    pub(crate) rail: usize,
    pub(crate) end: usize,
    pub(crate) t: [f64; 2],
    pub(crate) point: Point3,
    pub(crate) bound: f64,
    pub(crate) edge: EdgeId,
    pub(crate) at: f64,
    pub(crate) on_edge: Point3,
    pub(crate) gap: f64,
    pub(crate) onto: FaceId,
    pub(crate) vertex: Option<VertexId>,
    pub(crate) smooth: bool,
    /// Whether the crossing is a slight crease (row `PF2075`): the square system could not
    /// prove it (a near double root) and it was read on the support's iso line across an edge
    /// whose faces meet at a kink, not smooth.
    pub(crate) slight: bool,
    /// The proof owed where the crossing is found at samples, not certified (row `PF1144`'s
    /// meeting with a side edge, [`scx_num::cert::Owed::RailEnd`]), or on a chamfer held along
    /// its sections, the rail's rate read by differences (row `PF6732`,
    /// [`scx_num::cert::Owed::ChamferAlong`]); `None` where nothing sampled was used, a certified
    /// crossing or a [`Leave::contact`].
    pub(crate) owed: Option<scx_num::cert::Owed>,
    /// How far outside the surface across the rail passes at its nearest, where the two are not
    /// proved to meet (row `PF6353`, [`Leave::contact`]).
    pub(crate) contact: Option<[f64; 2]>,
    /// Where the rail's run ends, outside [`Leave::t`]: the spine's end or a turn of the rail
    /// that a sampled crossing stands beside by its feet's rounding (row `PF6966`,
    /// [`Leaver::beside`]). `None` where the run ends in the window.
    pub(crate) beside: Option<f64>,
}

impl Leave {
    /// The proof the crossing owes where it was found at samples, not certified: the side
    /// edge's meeting ([`scx_num::cert::Owed::RailEnd`]), or the decision site `LeaveCross`'s
    /// Sample arm ([`scx_num::cert::Owed::LeaveCross`], row PF3955). `None` where no sampled method
    /// was used. That alone does not make the leave a certified crossing: a contact within the
    /// stored rounding owes nothing either, and is no crossing. The crossing is certified where both
    /// this and [`Leave::contact`] are `None`.
    #[must_use]
    pub const fn owed(&self) -> Option<scx_num::cert::Owed> {
        self.owed
    }

    /// [`Leave::owed`] where it is a held chamfer's rate along its sections
    /// ([`scx_num::cert::Owed::ChamferAlong`], row `PF6732`).
    pub(crate) fn owed_along(&self) -> Option<scx_num::cert::Owed> {
        self.owed
            .filter(|o| *o == scx_num::cert::Owed::ChamferAlong)
    }

    /// `None` for a crossing, certified where [`Leave::owed`] is `None` too. Else the leave is a contact within the rounding of the stored
    /// coordinates (row `PF6353`): the rail of a round as wide as its face runs along a line that
    /// touches the surface across, and as stored the two are not proved to meet. Holds how far
    /// outside that surface the rail passes at its nearest, low and high: a low above zero
    /// proves that they miss, by that much at least; a low not above zero leaves it unsettled.
    /// The leave is then a choice, the round read as wide as the face, not a proof that the
    /// stored rail crosses: [`Leave::t`], [`Leave::point`] and [`Leave::bound`] hold the rail's
    /// nearest pass, and the crossing too if there is one.
    #[must_use]
    pub const fn contact(&self) -> Option<[f64; 2]> {
        self.contact
    }

    /// Whether the rail crosses a smooth (G1) seam here, certified across the edge's fence
    /// (row `BL47`): the face across runs on tangent to the rail's face, so the ball rolls
    /// on onto it unless the blend ends at the crossing itself.
    #[must_use]
    pub const fn smooth(&self) -> bool {
        self.smooth
    }

    /// The rail (the support's index in the run's faces).
    #[must_use]
    pub const fn rail(&self) -> usize {
        self.rail
    }

    /// The end of the rail's run, 0 its start and 1 its end.
    #[must_use]
    pub const fn end(&self) -> usize {
        self.end
    }

    /// The spine parameters holding the crossing, low and high: the exact rail meets the
    /// exact surface across the edge at one `t` between, and only there in the window (for
    /// a NURBS face across, only there with the surface's parameters in the box Krawczyk's
    /// test proved uniqueness on, about the edge). With a [`Leave::contact`], the rail's
    /// nearest pass instead.
    #[must_use]
    pub const fn t(&self) -> [f64; 2] {
        self.t
    }

    /// The rail's point: the certified station's foot at the middle of [`Leave::t`].
    #[must_use]
    pub const fn point(&self) -> Point3 {
        self.point
    }

    /// A certified upper bound on the distance from [`Leave::point`] to the exact crossing,
    /// or with a [`Leave::contact`] to the rail's nearest pass.
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }

    /// The boundary edge crossed.
    #[must_use]
    pub const fn edge(&self) -> EdgeId {
        self.edge
    }

    /// The edge curve's parameter of the crossing: its nearest point to [`Leave::point`].
    #[must_use]
    pub const fn at(&self) -> f64 {
        self.at
    }

    /// The edge curve's point at [`Leave::at`].
    #[must_use]
    pub const fn on_edge(&self) -> Point3 {
        self.on_edge
    }

    /// The distance from [`Leave::point`] to [`Leave::on_edge`], rounded up: within
    /// [`Leave::bound`] plus the edge's accuracy. Where the rail's run ends beside a sampled
    /// crossing (row `PF6966`), with the distance from there to [`Leave::point`] added.
    #[must_use]
    pub const fn gap(&self) -> f64 {
        self.gap
    }

    /// The face across the edge: the one the section meets at the rail's end, and the one
    /// an overflow rolls onto.
    #[must_use]
    pub const fn onto(&self) -> FaceId {
        self.onto
    }

    /// The edge's end vertex the rail leaves through, where the crossing is within the
    /// bound (plus the edge's accuracy) of it.
    #[must_use]
    pub const fn vertex(&self) -> Option<VertexId> {
        self.vertex
    }
}

/// Where each rail of `run` (traced on `body`) that ends on its face's boundary leaves the
/// face (the module docs), in rail order and then start before end. A rail that joins the
/// next edge or runs out has none. Each work unit is one station, one knot, one sweep (two)
/// or one inversion.
///
/// # Errors
///
/// [`TraceError::Procedural`] for a procedural support or face across,
/// [`TraceError::NoCrossing`] where no boundary edge is certified, [`TraceError::Grazing`]
/// where the crossing with an analytic face is tangent, [`TraceError::Undecided`] where one
/// with a NURBS face is found near its edge but not certified, a station or knot not
/// certified, the budget's and the stop's.
pub fn leaves(
    body: &Brep,
    run: &Run,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Leave>, TraceError> {
    leaves_in(body, run, false, [false; 2], budget, stop)
}

/// [`leaves`], with the crossings across a smooth seam that row `BL16u` reads (an analytic
/// face's double root, a cylinder support's ruling) read only where `seams` is set
/// ([`crate::plan_across_seams`] and its chained roll-ons), and none read at an end where
/// `bridged` is set (row `PF102`: the bridge's planes cut the round there, its wall rail
/// grazing the corner cylinder).
pub(crate) fn leaves_in(
    body: &Brep,
    run: &Run,
    seams: bool,
    bridged: [bool; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Leave>, TraceError> {
    let got = leaves_read(body, run, seams, bridged, budget, stop)?;
    got.unsettled.map_or(Ok(got.read), Err)
}

/// What [`leaves_read`] reads of a run.
pub(crate) struct Leaves {
    /// The leaves with a crossing.
    pub(crate) read: Vec<Leave>,
    /// The first cause a rail has no crossing for ([`TraceError::NoCrossing`],
    /// [`TraceError::Grazing`]).
    pub(crate) unsettled: Option<TraceError>,
    /// The run's ends where a rail has none.
    pub(crate) open: [bool; 2],
}

/// [`leaves_in`], with the rails' ends no crossing is read at beside the other ends' leaves:
/// an end at a tangent corner has no crossing, and the run's other ends are where they cross.
pub(crate) fn leaves_read(
    body: &Brep,
    run: &Run,
    seams: bool,
    bridged: [bool; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Leaves, TraceError> {
    let mut out = Leaves {
        read: Vec::new(),
        unsettled: None,
        open: [false; 2],
    };
    if let Some(closed) = run.closed() {
        // a closed-form run made its leaves with its rails (`crate::closed`)
        out.read.clone_from(&closed.leaves);
        return Ok(out);
    }
    // row PF2076: where rail `j` ends at a seam ball: its march ran out there, or (its exits
    // read by samples under `Proofs::Sample`, [`crate::trace`]'s ExitSamples site) it is read
    // leaving its face across a boundary at the ball's own station, the seam the ball's foot
    // lies on, as the pin classifies a rail's end point on the edge it lies on
    let at_ball = |j: usize, end: usize| {
        let c = run.seam_cross(end).filter(|c| c.rail == j)?;
        let t = *run.rails().get(j).and_then(|r| r.get(end))?;
        let at = match run.ends().get(j).and_then(|e| e.get(end))? {
            TraceEnd::RunsOut { .. } => true,
            TraceEnd::Boundary { bracket: [a, b] } => a.min(*b) <= t && t <= a.max(*b),
            _ => false,
        };
        at.then_some((c, t))
    };
    for (j, ends) in run.ends().iter().enumerate() {
        for (end, e) in ends.iter().enumerate() {
            if bridged.get(end).copied().unwrap_or(false) {
                continue;
            }
            if let TraceEnd::Boundary { bracket } = e {
                // the boundary read at a seam ball is the ball's crossing, below
                if at_ball(j, end).is_some() {
                    continue;
                }
                stop.check()?;
                // a rail along its face's far edge leaves the face where that edge ends
                if let Some(l) = at_far_end(body, run, j, end, *bracket, budget, stop)? {
                    out.read.push(l);
                    continue;
                }
                match leave(body, run, j, end, *bracket, seams, budget, stop) {
                    Ok(l) => out.read.push(l),
                    Err(cause @ (TraceError::NoCrossing { .. } | TraceError::Grazing { .. })) => {
                        out.unsettled.get_or_insert(cause);
                        if let Some(o) = out.open.get_mut(end) {
                            *o = true;
                        }
                    }
                    Err(cause) => return Err(cause),
                }
            }
        }
    }
    // row PF2076: a run that ends at a seam ball has its rail's crossing of the seam there,
    // proved with the ball (the rail's foot on the seam, tangent to the face across)
    for end in 0..2 {
        let Some((c, t)) = run.seam_cross(end).and_then(|c| at_ball(c.rail, end)) else {
            continue;
        };
        if bridged.get(end).copied().unwrap_or(false)
            || out.read.iter().any(|l| l.rail == c.rail && l.end == end)
        {
            continue;
        }
        out.read.push(Leave {
            rail: c.rail,
            end,
            t: [t, t],
            point: c.foot,
            bound: c.bound,
            edge: c.seam,
            at: c.at,
            on_edge: c.foot,
            gap: 0.0,
            onto: c.onto,
            vertex: None,
            smooth: true,
            slight: false,
            owed: None,
            contact: None,
            beside: None,
        });
    }
    Ok(out)
}

/// Row `PF6353`: the leave of rail `j` at end `end` where the rail runs beside an edge `x` of its
/// plane face, a line, all the way to `x`'s end `w`: the round is as wide as the face there
/// ([`crate::trace`]'s `rests`), and the rail leaves the face at `w` or just beside it, across
/// the face's next edge there. No sign settles this crossing: along `x` the rail is on two faces
/// at once, and where the next face is tangent to the one across `x` (a column's side face run
/// down onto a round of the front) the rail meets it twice, either side of `w`, the two one
/// double root where the round is exactly as wide as the face.
///
/// Read only where the rail is proved a line ([`Wedge::of`]: a round of one radius, or a chamfer
/// of constant offsets (row `PF7133`), between two planes along a line), on the
/// face at `w` as the trace read it ([`crate::far_edge::Left::on_face`]), and the surface across
/// a plane or a cylinder. The crossing is then closed form ([`Wedge::crossing`]) and
/// [`Leave::t`] and [`Leave::bound`] enclose it, or where the stored rail is not proved to meet
/// the surface, its nearest pass, said so ([`Leave::contact`]); which vertex it is at is read from it as for
/// any crossing ([`Leaver::offer`]). `None` where any of this fails, or the crossing lies
/// outside the trace's bracket by more than the bracket's own width and the zone.
#[allow(clippy::too_many_arguments)]
fn at_far_end(
    body: &Brep,
    run: &Run,
    j: usize,
    end: usize,
    [a, b]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Leave>, TraceError> {
    let (Some(&face), Some(s), Some(&[p0, p1])) = (
        run.faces().get(j),
        run.blend().supports().get(j),
        run.rails().get(j),
    ) else {
        return Ok(None);
    };
    let (Surface::Plane(_), Some(scx_curve::Curve::Line(line))) =
        (s.surface(), run.blend().spine().single())
    else {
        return Ok(None);
    };
    let inner = if end == 0 { p1 } else { p0 };
    let p = s.surface().point(s.rail().point(inner));
    let over = p - line.point(inner);
    let (Some(d), Some(u)) = (
        (line.direction() * (b - inner)).normalized(),
        over.normalized(),
    ) else {
        return Ok(None);
    };
    let zone = body.resolution().zone().mm();
    let candidates = candidates_beside(body, &run.along(body)?, face)?;
    // the edge beside the rail, both ends of it, and its end the rail runs on to
    let far_end = candidates.iter().find_map(|c| {
        c.curve
            .line_within(Extent1d::new(c.interval[0], c.interval[1])?, zone)?;
        let [v, w] = c.ends;
        let beside = |q: Point3| (q - p).dot(*u).abs() <= zone;
        let on = (w.1 - v.1).dot(*d);
        (beside(v.1) && beside(w.1) && on.abs() > zone)
            .then_some((c.edge, if on > 0.0 { w } else { v }))
    });
    let Some((x, (w, at_w))) = far_end else {
        return Ok(None);
    };
    let Some((k, c)) = candidates
        .iter()
        .enumerate()
        .find(|(_, c)| c.edge != x && c.ends.iter().any(|(v, _)| *v == w))
    else {
        return Ok(None);
    };
    let Across::Analytic(across) = c.across else {
        return Ok(None);
    };
    let Some(wedge) = Wedge::of(run.blend(), j, over) else {
        return Ok(None);
    };
    budget.charge(1)?;
    let left = wedge.left(at_w);
    if !left.on_face() {
        return Ok(None);
    }
    // a little way along the next edge from `w`
    let [lo, hi] = c.interval;
    let step = if c.ends[0].0 == w { 0.125 } else { 0.875 };
    let next = c.curve.point(lo + (hi - lo) * step);
    let Some(found) = wedge.crossing(across, at_w, left, next) else {
        return Ok(None);
    };
    // the bracket is told by the face's region, to the tolerance the trace reads it by
    let width = (b - a).abs() + zone / line.direction().length();
    if found.t.hi < a.min(b) - width || found.t.lo > a.max(b) + width {
        return Ok(None);
    }
    // the vertex and the edges made here record the zone at least ([`scx_brep::need::reach`]), and
    // the rail's miss has to lie within that
    if found.contact.is_some_and(|c| !(c.hi <= zone)) {
        return Err(TraceError::Undecided {
            edge: run.lead(),
            boundary: c.edge,
        });
    }
    let lv = Leaver {
        body,
        end_vertex: (run.pieces().ends(body)).and_then(|x| x.get(end).copied()),
        run,
        blend: run.blend(),
        j,
        face,
        surface: s.surface(),
        licence: None,
        inward: if end == 0 {
            Approach::Above
        } else {
            Approach::Below
        },
    };
    let root = Root::at(found.t, found.point, found.bound);
    let mut best = None;
    lv.offer(&mut best, k, c, root, end, budget, stop)?;
    Ok(best.map(|best| Leave {
        rail: j,
        end,
        t: [root.t.lo, root.t.hi],
        point: root.point,
        bound: root.bound,
        edge: c.edge,
        at: best.at,
        on_edge: best.on_edge,
        gap: best.gap,
        onto: c.onto,
        vertex: best.vertex,
        smooth: false,
        slight: false,
        owed: None,
        contact: found.contact.map(|c| [c.lo, c.hi]),
        beside: None,
    }))
}

/// The surface across a boundary edge, as its crossing is certified.
pub(crate) enum Across<'a> {
    /// An analytic kind: its implicit form ([`Implicit::of`], made where the rail's crossing
    /// is read by its sign, not for every candidate listed), whose sign along the rail is
    /// read.
    Analytic(&'a Surface),
    /// A NURBS surface: crossed where the rail's point is the surface's ([`patch`]).
    Nurbs(&'a Surface),
    /// A blend's face, exactly its net ([`Surface::exact`]): crossed as that NURBS surface is
    /// (row `PF2002`; the pin's blend faces are NURBS surfaces), with its fences where the
    /// system cannot prove a crossing.
    Net(Surface),
    /// A procedural surface: crossed as a NURBS one is ([`patch`], row `PF2016`); where no
    /// crossing with it is proved, only that there is none ([`Leaver::clear`]).
    Procedural(&'a Surface),
    /// The rail's own face across one of its sharp seams ([`seam`], row `PF1930`): crossed
    /// where the rail's foot crosses one of the seam's iso lines.
    Seam,
}

impl Across<'_> {
    /// Whether it is an analytic kind, which the closed form's rails are cut with
    /// ([`crate::closed`]).
    pub(crate) const fn is_analytic(&self) -> bool {
        matches!(self, Self::Analytic(_))
    }
}

/// A boundary edge of the rail's face and the surface across it.
pub(crate) struct Candidate<'a> {
    pub(crate) edge: EdgeId,
    pub(crate) onto: FaceId,
    pub(crate) across: Across<'a>,
    pub(crate) curve: &'a scx_curve::Curve,
    pub(crate) interval: [f64; 2],
    pub(crate) accuracy: f64,
    pub(crate) ends: [(VertexId, Point3); 2],
}

/// What a crossing's sign is read from along the rail: `g` at the rail's foot.
#[derive(Clone, Copy)]
enum Gauge<'f> {
    /// An analytic face's implicit form, or a fence's ([`fence`]).
    Form(&'f Implicit),
    /// The support's own parameter `axis` (`0` for `u`, `1` for `v`) less `at`: the foot
    /// crossing an iso line of a NURBS support that is the boundary edge's pcurve
    /// ([`iso::iso`], row `PF1230`).
    Iso {
        /// The parameter, `0` or `1`.
        axis: usize,
        /// Its value along the line: one value, or the band a nearly iso pcurve's control
        /// points hold it to ([`iso::iso_band`], row `PF5771`), where the sign is decided
        /// outside the band only.
        at: Ivl,
    },
    /// The foot's parameter held by a nearly iso pcurve less the pcurve's own value of it at
    /// the foot's other parameter: the pcurve read as a graph over that one ([`iso::Band`],
    /// row `PF5771`, t2 1218zzGM), its crossing the first one along the rail from the inside
    /// end, isolated ([`first_root`]).
    Graph(&'f iso::Band),
}

/// What [`Leaver::undecided`] made of a crossing the square system left undecided.
enum Unsettled {
    /// Read across a fence or an iso line: offered as a crossing where it is one.
    Read,
    /// Not read in this pass (a curved support's smooth seam where `seams` is off).
    Passed,
    /// No reading holds it: the crossing stays undecided.
    Refused,
    /// Read below on the edge's pcurve as a graph ([`iso::Band`], rows `PF5771`, `PF6367`),
    /// and undecided unless a crossing is read there.
    Graph,
}

/// One candidate's certified crossing: its window, and the rail's point there with a bound
/// on its distance to the exact foot at every `t` of the window ([`Leaver::reach`]).
#[derive(Clone, Copy)]
struct Root {
    t: Ivl,
    point: Point3,
    bound: f64,
    /// Where the rail's run ends beside the crossing and how far the rail's point there stands
    /// from `point`, at a sampled crossing with the spine's end or a turn of the rail just beside
    /// its window ([`Leaver::beside`]). No part of the crossing: which edge and vertex it is on,
    /// and which crossing comes first, are read from the window, the point and the bound.
    beside: Option<(f64, f64)>,
}

impl Root {
    /// A crossing with nothing read beside it.
    const fn at(t: Ivl, point: Point3, bound: f64) -> Self {
        Self {
            t,
            point,
            bound,
            beside: None,
        }
    }
}

/// The first certified crossing so far: its candidate, root, point and bound, and its
/// foot on the edge.
#[derive(Clone, Copy)]
struct Best {
    k: usize,
    onto: FaceId,
    vertex: Option<VertexId>,
    root: Root,
    point: Point3,
    bound: f64,
    at: f64,
    on_edge: Point3,
    gap: f64,
}

#[derive(Clone, Copy)]
struct Leaver<'a, 'l> {
    body: &'a Brep,
    /// The run's end vertex at the end read, as [`through_vertex`] reads it.
    end_vertex: Option<VertexId>,
    run: &'a Run,
    /// The blend the rail is read on: the run's, or one piece of it past a NURBS support's
    /// knot line ([`Leaver::across_line`]).
    blend: &'a Blend,
    j: usize,
    face: FaceId,
    /// The rail's support's surface (of the piece read).
    surface: &'a Surface,
    /// The side of a station at the end read that the run lies on.
    inward: Approach,
    /// The licence of the decision site `LeaveCross`'s Sample arm, where the crossings are
    /// narrowed as it narrows them ([`sampled`]): at the rail's feet in `f64`, no proof.
    licence: Option<&'a Licence<'l>>,
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn leave(
    body: &Brep,
    run: &Run,
    j: usize,
    end: usize,
    bracket: [f64; 2],
    seams: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Leave, TraceError> {
    leave_fenced(body, run, j, end, bracket, (seams, false), budget, stop)
}

/// [`leave`] of a rail whose trace stopped partway along its run at an end face with no leave
/// read (row `PF1143`): with a plane support's line or circle read across its fence too, the
/// smooth seam onto a round whose double root no sign test proves, where the trace stopped
/// short of its end vertex ([`mid_run`]) and the face beyond turns toward the ball
/// ([`turns_in`]): past the seam the ball would cut into that face, and must roll over onto
/// it. `Ok(None)` where it stopped at or past the vertex, or where the face beyond turns away
/// from the ball (a bore's wall past its flat, row `PF901`'s ledge): that face cuts the round
/// there, as the end face does.
#[allow(clippy::too_many_arguments)]
pub(crate) fn leave_partway(
    body: &Brep,
    run: &Run,
    j: usize,
    end: usize,
    bracket: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Leave>, TraceError> {
    if !mid_run(body, run, end, bracket)? {
        return Ok(None);
    }
    let l = leave_fenced(body, run, j, end, bracket, (false, true), budget, stop)?;
    Ok(turns_in(body, run, &l, budget, stop)?.then_some(l))
}

/// Whether the face across leave `l`'s seam turns toward the ball beyond it: a point of the
/// rail's plane past the crossing, half the ball's radius on along the rail's way there from
/// the run's middle, has its foot on the face across's surface on the ball's side of the plane.
/// A foot not found turns nowhere.
///
/// Sampled, owed `Owed140` (`TurnsInFoot`): the foot is one surface inversion and its side
/// one sign, not certified. The proof owed is the face beyond's turn sign certified, e.g. a
/// certified normal or curvature enclosure at the foot. It decides only between the end face's
/// cut and the pin's own refusal (`refuse_rollover_past_its_fit`); no `Basis` is recorded yet,
/// as nothing built carries it.
fn turns_in(
    body: &Brep,
    run: &Run,
    l: &Leave,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let [a, b] = l.t();
    let t = 0.5 * (a + b);
    budget.charge(1)?;
    let at = run
        .blend()
        .station_from(t, seed(run.spans(), t))
        .map_err(|cause| TraceError::Station {
            edge: run.lead(),
            cause,
        })?;
    let (Some(&foot), Some(s)) = (
        at.feet().get(l.rail()),
        run.blend().supports().get(l.rail()),
    ) else {
        return Ok(false);
    };
    let ball = at.centre() - foot;
    let [lo, hi] = run.rails().get(l.rail()).copied().unwrap_or([t, t]);
    let back = s.surface().point(s.rail().point(0.5 * (lo + hi)));
    let Some(way) = (l.on_edge() - back).normalized() else {
        return Ok(false);
    };
    let past = l.on_edge() + way.as_vec() * (0.5 * at.radius().abs());
    let Some(across) = body.face(l.onto()).map(scx_brep::Face::surface) else {
        return Ok(false);
    };
    let q = match across.invert(past, None, None, budget, stop) {
        Ok(i) => i.into_foot().point,
        Err(scx_surface::SurfaceError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
        Err(scx_surface::SurfaceError::Stopped) => return Err(TraceError::Stopped),
        Err(_) => return Ok(false),
    };
    Ok((q - past).dot(ball) > 0.0)
}

/// Row `PF5771` (t2 1218zzGM, 1218zzIL): the candidates the certified system left undecided
/// that the seams pass reads on their pcurve's graph ([`Unsettled::Graph`]), and those of them
/// whose crossing the graph read and kept. The graph decides only the crossing the system
/// left undecided: one graphed and not read (none found, or found and withdrawn) leaves the
/// leave undecided, whichever candidate won, and is never passed as no crossing.
#[derive(Default)]
struct GraphReads {
    graphed: Vec<usize>,
    read: Vec<usize>,
}

impl GraphReads {
    /// Candidate `k` is read on its graph.
    fn graph(&mut self, k: usize) {
        self.graphed.push(k);
    }

    /// `k`'s crossing was read on its graph.
    fn read(&mut self, k: usize) {
        self.read.push(k);
    }

    /// `k`'s crossing read on its graph was withdrawn (not a crossing of the finite edge, or
    /// the crease resolved there).
    fn withdraw(&mut self, k: usize) {
        self.read.retain(|&f| f != k);
    }

    /// The first candidate graphed whose crossing is not read: the leave is undecided there.
    fn outstanding(&self) -> Option<usize> {
        self.graphed
            .iter()
            .copied()
            .find(|k| !self.read.contains(k))
    }
}

/// [`leave`], with `plane` set reading a plane support's fences where nothing crossed
/// ([`leave_partway`]).
///
/// The decision site `LeaveCross` (row PF3955, Owed 214): under the run's `Proofs::Sample`
/// each crossing is narrowed as the pin's rail classification narrows it
/// (`curve_on_classify_cached`, through `classify_rail`), at the rail's feet in `f64`
/// ([`sampled`]): regula falsi inside the proved bracket for an analytic face, a fence or an
/// iso line, and Newton from those feet for a NURBS face; the leave is recorded owing the
/// site ([`Leave::owed`]). Which boundaries the rail crosses is decided as the certified arm
/// decides it (the bracket's proved signs, Krawczyk's test about Newton's root), except a
/// nearly iso pcurve read as its graph and an iso line inside its band (row PF5771): the
/// Sample arm finds those crossings itself, by the first change of sign at the rail's `f64`
/// feet over even steps ([`sampled::first_change`]: opposite sides about a zero, a touch
/// passed), and records them sampled. Under Prove and Defer every crossing is certified as
/// before. The candidates, fences, seams and the first along the march are the same code in
/// both arms.
#[allow(clippy::too_many_arguments)]
fn leave_fenced(
    body: &Brep,
    run: &Run,
    j: usize,
    end: usize,
    bracket: [f64; 2],
    flags: (bool, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Leave, TraceError> {
    run.proofs()
        .fork_decision(
            DecisionSite::LeaveCross,
            &mut *budget,
            (),
            |budget, ()| {
                Ok(leave_read(
                    body, run, j, end, bracket, flags, None, budget, stop,
                ))
            },
            |budget, lic, ()| sampled::leave(lic, body, run, j, end, bracket, flags, budget, stop),
        )
        .unwrap_or_else(|never: Infallible| match never {})
        .settle_with(|_| ())
}

/// [`leave_fenced`]'s read, its crossings narrowed by the Sample arm where its `licence` is
/// given.
#[allow(clippy::too_many_arguments)]
fn leave_read(
    body: &Brep,
    run: &Run,
    j: usize,
    end: usize,
    bracket: [f64; 2],
    (seams, plane): (bool, bool),
    licence: Option<&Licence<'_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Leave, TraceError> {
    let e = run.lead();
    let face_id = run
        .faces()
        .get(j)
        .copied()
        .ok_or(TraceError::NotTwoFaces { edge: e })?;
    let support = run
        .blend()
        .supports()
        .get(j)
        .ok_or(TraceError::NotTwoFaces { edge: e })?;
    let mut candidates = candidates_beside(body, &run.along(body)?, face_id)?;
    // #2401: the foot of a constant section never crosses an upright of the
    // extruded wall, even arbitrarily close to it, where that is proved over the
    // wall's height ([`crate::prismatic::divisions`]). Testing the surface across
    // that smooth edge instead would ask for an isolated root of two tangent
    // surfaces. Keep the rims, including their common vertices with the upright.
    if candidates
        .iter()
        .any(|c| matches!(c.across, Across::Nurbs(_)))
        && let Some(walls) = crate::prismatic::sections(run.blend(), run.ruled())
        && let Ok(st) = {
            budget.charge(1)?;
            run.blend()
                .station_from(bracket[0], seed(run.spans(), bracket[0]))
        }
    {
        let divisions = crate::prismatic::divisions(body, face_id, &walls, j, &st, budget, stop)?;
        candidates.retain(|c| !divisions.iter().any(|x| x.edge == c.edge));
    }
    // the face's own sharp seams, listed after its edges onto other faces (row PF1930)
    let sharp: Vec<(usize, [(usize, f64); 2])> =
        seam::sharp(body, run.pieces(), face_id, support.surface())
            .into_iter()
            .map(|s| {
                candidates.push(s.candidate);
                (candidates.len() - 1, s.isos)
            })
            .collect();
    let end_vertex = run.pieces().ends(body).and_then(|x| x.get(end).copied());
    let lv = Leaver {
        body,
        end_vertex,
        run,
        blend: run.blend(),
        j,
        face: face_id,
        surface: support.surface(),
        inward: if end == 0 {
            Approach::Above
        } else {
            Approach::Below
        },
        licence,
    };
    let mut best: Option<Best> = None;
    // the candidates read across their fences
    let mut fenced: Vec<usize> = Vec::new();
    // the candidates read on the support's iso line across a slight kink (row PF2075)
    let mut kinked: Vec<usize> = Vec::new();

    // row PF1955: on the face's own NURBS surface ruled past its domain (the pin's G1R), the
    // face's old boundary is a knot line of the support, and the rail's crossing of an edge
    // there is read in the face's parameters, as the pin classifies its rail on the face in
    // `uv` (`curve_on_classify`), whatever the face across: where the edge's pcurve is an iso
    // line, by the foot's own parameter crossing it ([`iso`]), held to the edge's span as every
    // crossing is. The support's parameters are the face's; the square system's stations
    // straddling the knot line are not proved, and nor are an analytic face's form's signs
    // there: the support past the line is the ruled extension, not the face, so the rail turns
    // at the line, and a crossing read on the form beside it lands off the turn (row PF5592,
    // #33671's case 25836: the rail onto a cone across a round's rim was left unread and ended
    // mid-bracket, a hair past its turn). The edge's seam is smooth or a kink as `crate::sides`
    // reads it, as for any crossing read on an iso line below: a rail on a helix piece ruled
    // past its open end crosses the smooth seam to the next piece and rolls on across it (row
    // PF1955, pt-859a93d35e74df8c). An angle line at one height is that iso line too (row PF7124: the
    // seam between two bands of a wall revolved as a net)
    let mut ruled_iso: Vec<usize> = Vec::new();
    if lv.run.ruled().get(j).copied().unwrap_or(false) {
        for (k, c) in candidates.iter().enumerate() {
            let Some((axis, at)) = iso::pcurve_iso(body, face_id, c, iso::iso_or_still_of) else {
                continue;
            };
            stop.check()?;
            ruled_iso.push(k);
            let scale = lv.station(bracket[0], budget)?.offsets();
            let scale = scale[0].abs().max(scale[1].abs());
            match crate::sides(body, c.edge, scale, budget, stop) {
                Err(TraceError::Smooth { .. }) => fenced.push(k),
                Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                Ok(_) | Err(_) => kinked.push(k),
            }
            let gauge = [(
                k,
                Gauge::Iso {
                    axis,
                    at: Ivl::from(at),
                },
            )];
            match lv.by_forms(&candidates, &gauge, bracket, end, &mut best, budget, stop) {
                Ok(_) | Err(TraceError::Grazing { .. } | TraceError::NoCrossing { .. }) => {}
                Err(e) => return Err(e),
            }
        }
    }

    // the analytic faces across, by the sign of their forms along the rail; and a NURBS face
    // across proved flat from its net within the edge's accuracy (row PF4778: a plane's
    // twin), by its plane's form, as the plane it lies on is ([`fence::flat`]). One reading
    // for every consumer below (t2 1218y): a flat face skips its net's system, and the
    // swept and ordinary fences below take it as they take a plane. Only the crossing's
    // sign is read on the form: `offer` still holds the root to the edge's span and ends,
    // and every other read of the face (continuation, normals) is on its own surface
    let mut owned: Vec<(usize, Implicit)> = Vec::new();
    let mut flat: Vec<usize> = Vec::new();
    for (k, c) in candidates.iter().enumerate() {
        if ruled_iso.contains(&k) {
            continue;
        }
        match c.across {
            Across::Analytic(s) => {
                let form = Implicit::of(s).ok_or(TraceError::Procedural { face: c.onto })?;
                owned.push((k, form));
            }
            Across::Nurbs(s) => {
                if let Some(form) = fence::flat(s, c.accuracy) {
                    owned.push((k, form));
                    flat.push(k);
                }
            }
            _ => {}
        }
    }
    let forms: Vec<(usize, Gauge<'_>)> = owned.iter().map(|(k, f)| (*k, Gauge::Form(f))).collect();
    if !forms.is_empty() {
        lv.analytic(
            &candidates,
            (&forms, &flat),
            bracket,
            end,
            &mut best,
            budget,
            stop,
        )?;
    }

    // the NURBS faces across, each by its own certified system; those it finds no sign
    // change on (row PF5771)
    let mut unchanged: Vec<usize> = Vec::new();
    // those the system left undecided that are read on their pcurve's graph below, and those
    // of them whose crossing is read there: any other stays undecided ([`GraphReads`])
    let mut graphs = GraphReads::default();
    for (k, c) in candidates.iter().enumerate() {
        let across = match &c.across {
            Across::Nurbs(_) if flat.contains(&k) => continue,
            Across::Nurbs(s) => *s,
            Across::Net(s) => s,
            _ => continue,
        };
        {
            stop.check()?;
            if ruled_iso.contains(&k) {
                continue;
            }
            match patch::root(&lv, c, across, bracket, budget, stop) {
                // a root off the edge's span is of the surface elsewhere; at a smooth seam's
                // double root it may be the seam's own, held only to the square root of the
                // system's accuracy (row PF5771: 5e-6 of the rail's parameter short of the
                // bracket the march found, 2e-5 mm from the pin's vertex): read below as no
                // sign change is
                Ok(Some(root)) => {
                    let ok = lv.offer(&mut best, k, c, root, end, budget, stop)?;
                    if !ok {
                        unchanged.push(k);
                    }
                }
                // no sign change on the face across: a smooth seam's double root may still
                // be crossed, read below across the edge's fence or iso line (row PF5771)
                Ok(None) => unchanged.push(k),
                // a crossing the square system cannot prove (a smooth seam's double root):
                // read across the edge's fence instead, where it has one ([`fence`]), or as
                // the support's own iso line where the edge's pcurve is one ([`iso`])
                Err(undecided @ TraceError::Undecided { .. }) => {
                    let lists = (&mut fenced, &mut kinked);
                    let at = (seams, bracket, end);
                    match lv.undecided(&candidates, (k, c), at, &mut best, lists, budget, stop)? {
                        Unsettled::Read | Unsettled::Passed => {}
                        Unsettled::Refused => return Err(undecided),
                        Unsettled::Graph => {
                            unchanged.push(k);
                            graphs.graph(k);
                        }
                    }
                }
                Err(e) => return Err(e),
            }
        }
    }

    // the face's own sharp seams (row PF1930, #2349's closed Turn): the foot crosses one where
    // its parameter crosses the iso line of either fin, the one at the domain's end it runs to
    for &(k, [a, b]) in &sharp {
        stop.check()?;
        let gauges = [a, b].map(|(axis, at)| {
            (
                k,
                Gauge::Iso {
                    axis,
                    at: Ivl::from(at),
                },
            )
        });
        match lv.by_forms(&candidates, &gauges, bracket, end, &mut best, budget, stop) {
            Ok(_) | Err(TraceError::Grazing { .. } | TraceError::NoCrossing { .. }) => {}
            Err(e) => return Err(e),
        }
    }

    // row PF2639: PF2631's swept fence the other way round, a rail on a curved support
    // reaching a smooth seam onto a plane across along a spline in that plane (SolidCraft's
    // sliver rim: the lens face 19 tangent to the top plane along edge 37). The plane's form
    // has a double root along the seam and no sign change, so where nothing crossed, the
    // spline swept along the plane's normal ([`fence::swept`]) is crossed by the NURBS
    // system, as for a plane support's spline above; the support meets that fence in the
    // spline (both hold it, the fence square to the support's tangent plane along it). Read
    // only across a smooth seam ([`crate::sides`]) and, as the analytic face's double root
    // below, only where `seams` reads such crossings (a pass without them leaves the rail
    // on, as before); and only where the chain runs on at this end, the other rail joining
    // the next link there ([`crate::TraceEnd::Join`]) or, both rails leaving their faces
    // before it, the run asked to join it there (row PF5581, [`Run::chain_on`]: hex_nut's
    // corner seam between two r 1 rounds on its centre curve, both rails rolling on before
    // the join, one onto the plane across a smooth seam): the rail crossing onto the plane meets
    // that link's supports (the floor's edge beyond the lens's tip, row PF1029's join at the
    // crossing). Where the chain ends instead, the cap cuts the round as the pin's does and
    // the rail is left as before (`run_out`'s round beside a cubic wall, whose rail reaches
    // the top plane 0.07 mm short of the End where the arc runs on, unasked, into the top
    // front line). Where the system proves no crossing the rail stays unread, as before
    let joins = run
        .ends()
        .get(usize::from(j == 0))
        .and_then(|other| other.get(end))
        .is_some_and(|x| matches!(x, TraceEnd::Join { .. }))
        || run.chain_on(end);
    if best.is_none() && seams && joins {
        for (k, c) in candidates.iter().enumerate() {
            // a flat NURBS face across as its plane is, read on its own surface
            let across = match c.across {
                Across::Analytic(s) => s,
                Across::Nurbs(s) if flat.contains(&k) => s,
                _ => continue,
            };
            let Some(swept) = fence::swept(across, c) else {
                continue;
            };
            stop.check()?;
            let scale = lv.station(bracket[0], budget)?.offsets();
            let scale = scale[0].abs().max(scale[1].abs());
            match crate::sides(body, c.edge, scale, budget, stop) {
                Err(TraceError::Smooth { .. }) => {}
                Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                _ => continue,
            }
            match patch::root(&lv, c, &swept, bracket, budget, stop) {
                Ok(Some(root)) => {
                    if lv.offer(&mut best, k, c, root, end, budget, stop)? {
                        fenced.push(k);
                    }
                }
                Ok(None) | Err(TraceError::Undecided { .. }) => {}
                Err(e) => return Err(e),
            }
        }
    }

    // an analytic face across a smooth seam, or a cusp where the faces fold back onto each
    // other tangentially, meets the rail in a double root, no sign change of its form: where
    // nothing else crossed, it is read across the edge's fence (rows BL16u, BL63b), as a NURBS
    // face's undecided crossing is above, where `seams` reads such crossings; and a plane
    // support's line or circle (the fences the NURBS path reads always) where `plane` asks
    // ([`leave_partway`], row PF1143: a rail leaving a plane partway along across its smooth
    // seam onto a round). Each fence is the side of the rail's foot from the edge on the
    // support, a line or circle there, so its sign change is the foot crossing the edge
    if best.is_none() && (seams || plane) {
        for (k, c) in candidates.iter().enumerate() {
            // a flat NURBS face across as its plane is (row PF4778, t2 1218y); and a NURBS
            // face across whose system found no sign change (row PF5771: the twisted notch's
            // bottom round, the cap round's rail on the wall reaching its G1 seam onto the
            // round, where the pin's rail rolls over onto it, `ProcessRollOver`): tangent to
            // the support along the edge, it meets the rail in a double root as an analytic
            // face does
            if !(matches!(c.across, Across::Analytic(_))
                || flat.contains(&k)
                || unchanged.contains(&k))
            {
                continue;
            }
            // a NURBS extrusion support's ruling has its fence too (row PF1602: the noisy raked
            // wedge's r 1.2 round, read back as a rational net, its rail leaving across the
            // smooth seam onto the top plane), as for a NURBS face across above
            let ruling = fence::ruling_normal(support.surface(), c, budget, stop)?;
            let form = fence::fence(support.surface(), c, seams, ruling);
            // a NURBS support (an earlier round's exact net) has no fence: where the edge's
            // pcurve on the face is the support's own iso line, the foot crosses the edge where
            // its parameter crosses the line's value ([`iso`], as for a NURBS face across above;
            // row PF4403: SolidCraft's df345a96e22f, the bottom round's rail on the dovetail's
            // round reaching its G1 seam onto the cone short of the joint, the pin's rail
            // crossing of the side edge, `SM_FV_RAIL_X_EDGEUSE`); read only where the chain
            // runs on at this end, as the swept fence above: where it ends the cap cuts the
            // round as the pin's does (`run_out`'s round beside a cubic wall, its rail on the
            // round's net reaching the top plane short of the End)
            // the gauge is a still angle line, not an exact iso line ([`iso::iso_or_still`])
            let mut still = false;
            // an iso line to its fit's rounding (row PF5771) or a seam slanted across a
            // cylinder (row PF6367), read as the graph it is; the crossing is checked below
            let mut band = None;
            if form.is_none()
                && seams
                && joins
                && iso::iso_or_still(body, face_id, lv.on(), c).is_none()
            {
                match iso::iso_band(body, face_id, support.surface(), c, lv.continued()) {
                    Some(b) => band = Some(b),
                    None => continue,
                }
            }
            let gauge = match (&form, seams && joins) {
                (Some(form), _) => Gauge::Form(form),
                (None, true) => match iso::iso_or_still(body, face_id, lv.on(), c) {
                    Some((axis, at)) => {
                        still = iso::iso(body, face_id, lv.on(), c).is_none();
                        Gauge::Iso {
                            axis,
                            at: Ivl::from(at),
                        }
                    }
                    None => match &band {
                        Some(b) => Gauge::Graph(b),
                        None => continue,
                    },
                },
                (None, false) => continue,
            };
            stop.check()?;
            let scale = lv.station(bracket[0], budget)?.offsets();
            let scale = scale[0].abs().max(scale[1].abs());
            // a crease the round does not resolve reads as a seam too (row PF2725): the ball
            // at the crossing stands its offset off the crease, so the reach is twice the
            // larger offset (the centre turned about the crease, and the contact with the
            // normal): read first at the edge's middle with the offsets at the bracket's start
            // (a gate only), then where the rail crosses it with the larger of those and the
            // offsets there
            let reach = 2.0 * scale * (1.0 + gamma(2));
            let unseen = match crate::chain::tangent(body, c.edge, scale, budget, stop) {
                Ok(true) => false,
                Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                _ => {
                    let Ok((_, [lo, hi])) = curve_of(body, c.edge) else {
                        continue;
                    };
                    let middle = [0.5 * (lo + hi)];
                    match crate::chain::unseen_at(body, c.edge, &middle, reach, 1.0, budget, stop) {
                        Ok(true) => true,
                        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => {
                            return Err(e);
                        }
                        _ => continue,
                    }
                }
            };
            let prior = best;
            fenced.push(k);
            match lv.by_forms(
                &candidates,
                &[(k, gauge)],
                bracket,
                end,
                &mut best,
                budget,
                stop,
            ) {
                Ok(n) if band.is_some() && n > 0 => graphs.read(k),
                Ok(_) | Err(TraceError::Grazing { .. } | TraceError::NoCrossing { .. }) => {}
                Err(e) => return Err(e),
            }
            // a still line's crossing at the run's own end is the rail's end on that edge, not
            // a crossing that cuts the rail short: the pin trims a rail to the intervals its
            // curve classification against the face finds inside (`split_fillet_geom_in`),
            // and a boundary point at the rail's own end only classifies that end on the
            // edge (`SetUpRailPoint`, `SM_FV_RAIL_X_EDGEUSE`), the chain's Join meeting the
            // next link there (pt-302f65e06b019e6a: the R1 round's rail on the R5.9 corner's
            // net ends on the net's seam with the straight round's cylinder, the joint plane
            // x = 12)
            if still
                && let Some(found) = best.filter(|b| b.k == k)
                && lv.at_run_end(end, &found, budget)?
            {
                best = prior;
                fenced.retain(|&f| f != k);
                continue;
            }
            // row PF5771: a band's sign change is a crossing of the edge only where the rail's
            // foot there takes an other parameter the finite pcurve takes (so the pcurve has a
            // point within the band's width of it), and the seam is smooth where it is crossed,
            // not only at its middle (t2 1218zzFY)
            if let Some(b) = &band
                && let Some(found) = best.filter(|f| f.k == k)
                && !lv.band_crossed(body, c, b, &found, budget, stop)?
            {
                best = prior;
                fenced.retain(|&f| f != k);
                graphs.withdraw(k);
                continue;
            }
            if unseen && let Some(found) = best.filter(|b| b.k == k) {
                // the reach where the rail crosses, which a law's growing size can take past
                // the bracket's start
                let there = lv.station(found.root.t.mid(), budget)?.offsets();
                let there = there[0].abs().max(there[1].abs());
                let reach = 2.0 * scale.max(there) * (1.0 + gamma(2));
                let read = if lv.at_joint(c.edge, end, &found, budget)? {
                    // crossed at the run's own joint: how the two rounds meet across the side
                    // edge there is the plan's (its link or Join), so the crease is read there
                    // as before (a plane wall into a cylinder of radius 1e6 kinked within the
                    // bound: read as a seam, the rail's roll-on piece past the joint was empty)
                    Ok(false)
                } else {
                    // the bound split with the other creases of its faces near the crossing
                    match crate::chain::share(body, c.edge, found.point, reach, budget, stop)? {
                        Some(ways) => crate::chain::unseen_at(
                            body,
                            c.edge,
                            &[found.at],
                            reach,
                            ways,
                            budget,
                            stop,
                        ),
                        None => Ok(false),
                    }
                };
                match read {
                    Ok(true) => {}
                    Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
                    // the crease is resolved where the rail crosses it: not a seam there
                    _ => {
                        best = prior;
                        fenced.retain(|&f| f != k);
                        graphs.withdraw(k);
                    }
                }
            }
        }
    }
    if let Some(k) = graphs.outstanding()
        && let Some(c) = candidates.get(k)
    {
        return Err(TraceError::Undecided {
            edge: lv.run.lead(),
            boundary: c.edge,
        });
    }

    // the first crossing is the one found, or there is none, only where no procedural face's
    // edge is met before it: each procedural face's edge the rail is proved clear of over the
    // window to the first crossing found (or the bracket) takes no system, as before row
    // PF2016; any other is crossed by the NURBS faces' system, its patch enclosing the
    // definition ([`patch`]), and is [`TraceError::Procedural`] where no crossing is proved.
    // A crossing found here moves the window, so the faces passed over are then proved clear
    // of the new one
    let [a, b] = [bracket[0].min(bracket[1]), bracket[0].max(bracket[1])];
    let met_of = |best: &Option<Best>| {
        best.as_ref()
            .map_or_else(|| Ivl::new(a, b), |found| found.root.t.hull(Ivl::new(a, b)))
    };
    let mut crossed: Vec<usize> = Vec::new();
    let mut passed: Vec<usize> = Vec::new();
    for (k, c) in candidates.iter().enumerate() {
        let Across::Procedural(across) = c.across else {
            continue;
        };
        if lv.clear(c, met_of(&best), budget)? {
            continue;
        }
        stop.check()?;
        let procedural = TraceError::Procedural { face: c.onto };
        match patch::root(&lv, c, across, bracket, budget, stop) {
            Ok(Some(root)) => {
                // a crossing off this edge is of the surface elsewhere: the edge is still met
                if !lv.offer(&mut best, k, c, root, end, budget, stop)? {
                    return Err(procedural);
                }
                crossed.push(k);
            }
            Ok(None) => return Err(procedural),
            // row PF5601: a smooth seam's double root (a rail on a draft wall reaching the
            // next piece's wall), read as a NURBS face's is
            Err(TraceError::Undecided { .. }) => {
                let lists = (&mut fenced, &mut kinked);
                let at = (seams, bracket, end);
                match lv.undecided(&candidates, (k, c), at, &mut best, lists, budget, stop)? {
                    Unsettled::Read => crossed.push(k),
                    // a smooth seam this pass does not read, as a NURBS face's is passed
                    Unsettled::Passed => passed.push(k),
                    // the graph is read with the NURBS faces, before these
                    Unsettled::Refused | Unsettled::Graph => return Err(procedural),
                }
            }
            Err(e) => return Err(e),
        }
    }
    if !crossed.is_empty() {
        let met = met_of(&best);
        for (k, c) in candidates.iter().enumerate() {
            if matches!(c.across, Across::Procedural(_))
                && !crossed.contains(&k)
                && !passed.contains(&k)
                && !lv.clear(c, met, budget)?
            {
                return Err(TraceError::Procedural { face: c.onto });
            }
        }
    }
    let Some(Best {
        k,
        onto: _,
        vertex: _,
        root,
        point,
        bound,
        at,
        on_edge,
        gap,
    }) = best
    else {
        return Err(TraceError::NoCrossing {
            edge: e,
            face: face_id,
        });
    };
    let c = candidates.get(k).ok_or(TraceError::NoCrossing {
        edge: e,
        face: face_id,
    })?;
    let vertex = near_vertex(c, point, bound + c.accuracy);
    Ok(Leave {
        rail: j,
        end,
        t: [root.t.lo, root.t.hi],
        point,
        bound,
        edge: c.edge,
        at,
        on_edge,
        // the rail's end beside the crossing is as much farther from the edge's point
        gap: root.beside.map_or(gap, |(_, moved)| up(gap + moved)),
        onto: c.onto,
        vertex,
        smooth: fenced.contains(&k),
        slight: kinked.contains(&k),
        owed: run
            .blend()
            .held_along()
            .then_some(scx_num::cert::Owed::ChamferAlong),
        contact: None,
        beside: root.beside.map(|(t, _)| t),
    })
}

/// Whether a rail's trace that stopped in `bracket` toward end `end` of `run` stopped partway
/// along it: the bracket wholly on the run's side of the edge's end parameter there, its outer
/// spine point farther from the spine's at that end than the trace's bound and four of the
/// edge's accuracies (row `PF1143`). A rail that leaves at or past its end vertex did not.
fn mid_run(body: &Brep, run: &Run, end: usize, [a, b]: [f64; 2]) -> Result<bool, TraceError> {
    let e = run.along(body)?;
    let (_, [t0, t1]) = e.curve(body)?;
    let missing = || TraceError::NoEdge { edge: e.named() };
    let reach = run.bound() + 4.0 * e.accuracy(body).ok_or_else(missing)?;
    let (own, short) = if end == 0 {
        (t0, a.min(b) > t0)
    } else {
        (t1, a.max(b) < t1)
    };
    let spine = run.blend().spine();
    Ok(short && spine.point(b).distance(spine.point(own)) > reach)
}

/// The boundary edges of face `face` other than the link's `own`, both of a pair, with the
/// surface across each.
pub(crate) fn candidates_beside<'a>(
    body: &'a Brep,
    own: &LinkEdge<'_>,
    face: FaceId,
) -> Result<Vec<Candidate<'a>>, TraceError> {
    listed(body, |e| own.covers(e), face, || Ok(()))
}

/// [`candidates_beside`], every boundary edge where `own` is `None`: the list a face's links share,
/// each passing over its own edge in it.
pub(crate) fn candidates_of(
    body: &Brep,
    own: Option<EdgeId>,
    face: FaceId,
) -> Result<Vec<Candidate<'_>>, TraceError> {
    listed(body, |e| Some(e) == own, face, || Ok(()))
}

/// [`candidates_of`] for a unit of `budget` a use of the face's, `stop` polled at each.
///
/// # Errors
///
/// [`candidates_of`]'s, the budget's and the stop's.
pub(crate) fn candidates_within<'a>(
    body: &'a Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Candidate<'a>>, TraceError> {
    listed(
        body,
        |_| false,
        face,
        || {
            stop.check().map_err(|_| TraceError::Stopped)?;
            Ok(budget.charge(1)?)
        },
    )
}

/// The boundary edges of `face` but those `own` names, `each` asked before every use of it.
fn listed(
    body: &Brep,
    own: impl Fn(EdgeId) -> bool,
    face: FaceId,
    mut each: impl FnMut() -> Result<(), TraceError>,
) -> Result<Vec<Candidate<'_>>, TraceError> {
    let f = body.face(face).ok_or(TraceError::RegionUnproved { face })?;
    let mut out: Vec<Candidate<'_>> = Vec::new();
    for lp in f.loops() {
        for u in lp.uses() {
            each()?;
            let edge = u.edge();
            let id = edge.id();
            // an edge used twice by the face's loops has two fins on it: only then can it
            // be listed already
            let twice = edge.fins().filter(|fin| fin.face == face).nth(1).is_some();
            if own(id) || (twice && out.iter().any(|c| c.edge == id)) {
                continue;
            }
            let Some(onto) = edge.fins().map(|fin| fin.face).find(|g| *g != face) else {
                // a seam (both fins on the face) or a laminar edge: not a crossing
                continue;
            };
            let Ok((curve, interval)) = curve_of(body, id) else {
                // a collapsed edge (a pole) bounds no side of the face
                continue;
            };
            let across = body
                .face(onto)
                .ok_or(TraceError::RegionUnproved { face: onto })?;
            let across = match across.surface() {
                s @ Surface::Nurbs(_) => Across::Nurbs(s),
                s @ Surface::Procedural(_) => {
                    if let std::borrow::Cow::Owned(net) = s.exact() {
                        Across::Net(net)
                    } else {
                        Across::Procedural(s)
                    }
                }
                s => Across::Analytic(s),
            };
            out.push(Candidate {
                edge: id,
                onto,
                across,
                curve,
                interval,
                accuracy: accuracy(body, edge),
                ends: [
                    (edge.start().id(), edge.start().point()),
                    (edge.end().id(), edge.end().point()),
                ],
            });
        }
    }
    Ok(out)
}

/// The order of two crossings of one rail at end `end` of its run, onto faces `a` and `b`
/// (candidates `ka` and `kb` of the face's list), whose windows overlap, both at one vertex of
/// the rail's face (row `PF1007`): the rail passes through that vertex, and the bounds do not
/// decide which edge it crosses first. Read by parameter, rounding decided it, so the answer
/// depended on where the part was placed. The crossing onto a face that does not hold the
/// run's end vertex `v` comes first: there the section reaches past the end face's corner,
/// which the plan takes as an overflow. One onto a face that holds `v` would read as the end
/// face's own end, its rail's end on the end face's corner. Where both or neither hold `v`,
/// the candidate listed first, by the face's own order. `Less` where `a` comes first.
pub(crate) fn through_vertex(
    body: &Brep,
    v: Option<VertexId>,
    (a, ka): (FaceId, usize),
    (b, kb): (FaceId, usize),
) -> std::cmp::Ordering {
    let holds = |f: FaceId| {
        v.is_some_and(|v| {
            body.face(f)
                .is_some_and(|f| f.uses().any(|u| u.start().id() == v))
        })
    };
    holds(a).cmp(&holds(b)).then(ka.cmp(&kb))
}

/// The vertex of candidate `c` within `reach` of `point`, the first listed.
pub(crate) fn near_vertex(c: &Candidate<'_>, point: Point3, reach: f64) -> Option<VertexId> {
    c.ends
        .iter()
        .find(|(_, p)| up((*p - point).length()) <= reach)
        .map(|(v, _)| *v)
}

impl<'l> Leaver<'_, 'l> {
    /// The crossings with the analytic faces across, and with the nets `flat`, by their `forms`;
    /// where every one was read and none crosses, by the edges' fences ([`Leaver::at_touch`]). A
    /// reading that stops partway at a form the rail only grazes is no answer, whatever it had
    /// found or was found before: a crossing not yet read may come first.
    fn analytic(
        &self,
        candidates: &[Candidate<'_>],
        (forms, flat): (&[(usize, Gauge<'_>)], &[usize]),
        bracket: [f64; 2],
        end: usize,
        best: &mut Option<Best>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), TraceError> {
        self.by_forms(candidates, forms, bracket, end, best, budget, stop)?;
        if best.is_none() {
            self.at_touch(candidates, flat, bracket, end, best, budget, stop)?;
        }
        Ok(())
    }

    /// Row `PF9482`: the crossing of an edge where an analytic face across only grazes the
    /// curved support, as a bore that touches the box's bottom opens along two rulings a hair
    /// apart: the edge is within its accuracy of both surfaces, but the rail meets the face
    /// across in a near double root or passes just clear of it, so its form says nothing. The
    /// face ends at the edge all the same: the rail leaves it where its foot crosses the edge's
    /// fence ([`fence::fence`]), which holds whatever the angle there. A flat net across and an
    /// extrusion's net as support are read as the plane and the cylinder are. As a NURBS face's
    /// undecided crossing is read ([`Leaver::undecided`]), and like it not taken as smooth. Only an
    /// edge whose faces fold back onto each other is read ([`crate::chain::folds_back`]): where they
    /// run on into each other, a smooth seam or a slight crease, the ball rolls on past the edge, and
    /// it is left to the passes that read such edges. A fence the rail only grazes leaves the
    /// others' order open, so nothing is kept then and the leave stays as the forms left it.
    // perf: PF9482: only where no analytic face across is crossed: per edge of the face with a
    // fence, the faces' sides at its middle and the fence's sign at the bracket's ends
    fn at_touch(
        &self,
        candidates: &[Candidate<'_>],
        flat: &[usize],
        bracket: [f64; 2],
        end: usize,
        best: &mut Option<Best>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), TraceError> {
        if matches!(self.surface, Surface::Plane(_)) {
            return Ok(());
        }
        let mut found = None;
        for (k, c) in candidates.iter().enumerate() {
            if !(matches!(c.across, Across::Analytic(_)) || flat.contains(&k)) {
                continue;
            }
            // a plane's twin as a support is a plane
            if fence::flat(self.surface, c.accuracy).is_some() {
                continue;
            }
            stop.check()?;
            let ruling = fence::ruling_normal(self.surface, c, budget, stop)?;
            let Some(form) = fence::fence(self.surface, c, true, ruling) else {
                continue;
            };
            let scale = self.station(bracket[0], budget)?.offsets();
            let scale = scale[0].abs().max(scale[1].abs());
            // where the faces run on into each other the ball rolls on over the edge: the rail's end
            // is no touch there, and a round ended at it is cut short
            if !crate::chain::folds_back(self.body, c.edge, scale, budget, stop)? {
                continue;
            }
            let gauge = [(k, Gauge::Form(&form))];
            match self.by_forms(candidates, &gauge, bracket, end, &mut found, budget, stop) {
                Ok(_) => {}
                Err(TraceError::Grazing { .. } | TraceError::NoCrossing { .. }) => return Ok(()),
                Err(e) => return Err(e),
            }
        }
        *best = found;
        Ok(())
    }

    /// Candidate `k`'s crossing (`c`) where the square system cannot prove it
    /// ([`TraceError::Undecided`]: a smooth seam's double root, or a kink too slight for it):
    /// read across the edge's fence ([`fence`]), as the support's own iso line where the
    /// edge's pcurve is one ([`iso`]), or across a plane support's spline fence swept along
    /// its normal. One reading for a NURBS face across and a procedural one (row PF5601: a
    /// rail on a draft wall crossing the smooth seam onto the next piece's wall, read by its
    /// foot's parameter crossing the seam's iso line, as the pin classifies its rail on the
    /// face in `uv`, `curve_on_classify`).
    #[allow(clippy::too_many_arguments)]
    fn undecided(
        &self,
        candidates: &[Candidate<'_>],
        (k, c): (usize, &Candidate<'_>),
        at: (bool, [f64; 2], usize),
        best: &mut Option<Best>,
        (fenced, kinked): (&mut Vec<usize>, &mut Vec<usize>),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Unsettled, TraceError> {
        let lists = (&mut *fenced, &mut *kinked);
        let read = self.across_fence(candidates, (k, c), at, best, lists, budget, stop)?;
        match (read, self.licence) {
            // no line or surface holds the edge, or none shows a crossing: the Sample arm reads
            // which side of the edge itself the rail's feet lie on
            (Unsettled::Refused, Some(licence)) => {
                fenced.retain(|&f| f != k);
                kinked.retain(|&f| f != k);
                self.beyond_edge(licence, (k, c), at, best, (fenced, kinked), budget, stop)
            }
            (read, _) => Ok(read),
        }
    }

    /// [`Self::undecided`]'s read across the edge's fence, the support's iso line or the pcurve's
    /// graph.
    #[allow(clippy::too_many_arguments)]
    fn across_fence(
        &self,
        candidates: &[Candidate<'_>],
        (k, c): (usize, &Candidate<'_>),
        (seams, bracket, end): (bool, [f64; 2], usize),
        best: &mut Option<Best>,
        (fenced, kinked): (&mut Vec<usize>, &mut Vec<usize>),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Unsettled, TraceError> {
        let ruling = fence::ruling_normal(self.surface, c, budget, stop)?;
        let form = fence::fence(self.surface, c, seams, ruling);
        let iso = match form {
            Some(_) => None,
            None => iso::iso_or_still(self.body, self.face, self.on(), c),
        };
        // a plane support's spline edge: its fence swept along the plane's normal,
        // crossed by the NURBS system (row PF2631)
        let swept = match (&form, iso) {
            (None, None) => {
                let Some(s) = fence::swept(self.surface, c) else {
                    // a pcurve read below as its graph (rows PF5771, PF6367): the system's
                    // double root at a smooth seam, read only in the pass that reads seams and
                    // passed in the other, as an iso line's is. So is a curved support's fence,
                    // which only that pass is given (row PF7124: the star's round between two
                    // bands of a net wall, its rail on the cylinder's side reaching their seam)
                    let fenced = !seams && fence::fence(self.surface, c, true, ruling).is_some();
                    if !fenced
                        && iso::iso_band(self.body, self.face, self.surface, c, self.continued())
                            .is_none()
                    {
                        return Ok(Unsettled::Refused);
                    }
                    if seams {
                        return Ok(Unsettled::Graph);
                    }
                    let scale = self.station(bracket[0], budget)?.offsets();
                    let scale = scale[0].abs().max(scale[1].abs());
                    return match crate::sides(self.body, c.edge, scale, budget, stop) {
                        Err(TraceError::Smooth { .. }) => Ok(Unsettled::Passed),
                        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
                        _ => Ok(Unsettled::Refused),
                    };
                };
                Some(s)
            }
            _ => None,
        };
        // across a smooth seam, the double root the system cannot prove; or across
        // a seam whose faces meet at a kink too slight for the system to prove
        // its near-double root (a drafted wall's fit, only G0 across its knots, row
        // PF1602): read across the edge's fence or the support's iso line, which
        // hold whatever the angle there, wherever the trace runs, and not taken as
        // smooth
        let scale = self.station(bracket[0], budget)?.offsets();
        let scale = scale[0].abs().max(scale[1].abs());
        let smooth = match crate::sides(self.body, c.edge, scale, budget, stop) {
            Err(TraceError::Smooth { .. }) => true,
            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
            Ok(_) => false,
            Err(_) => return Ok(Unsettled::Refused),
        };
        let gauge = match (&form, iso) {
            (Some(form), _) => Gauge::Form(form),
            (None, Some((axis, at))) if seams || !smooth => Gauge::Iso {
                axis,
                at: Ivl::from(at),
            },
            // a curved support's smooth seam is read only where `seams` reads
            // them, as a cylinder's ruling and a torus's parallel are: this pass
            // finds no crossing there, as with an analytic face's double root
            (None, Some(_)) => return Ok(Unsettled::Passed),
            (None, None) => {
                let Some(swept) = &swept else {
                    return Ok(Unsettled::Refused);
                };
                if smooth {
                    fenced.push(k);
                }
                let root = match patch::root(self, c, swept, bracket, budget, stop) {
                    Ok(Some(root)) => root,
                    Ok(None) | Err(TraceError::Undecided { .. }) => {
                        return Ok(Unsettled::Refused);
                    }
                    Err(e) => return Err(e),
                };
                if !self.offer(best, k, c, root, end, budget, stop)? {
                    return Ok(Unsettled::Refused);
                }
                return Ok(Unsettled::Read);
            }
        };
        if smooth {
            fenced.push(k);
        } else if matches!(gauge, Gauge::Iso { .. }) {
            kinked.push(k);
        }
        match self.by_forms(candidates, &[(k, gauge)], bracket, end, best, budget, stop) {
            Ok(0) | Err(TraceError::Grazing { .. } | TraceError::NoCrossing { .. }) => {
                Ok(Unsettled::Refused)
            }
            Ok(_) => Ok(Unsettled::Read),
            Err(e) => Err(e),
        }
    }

    fn blend(&self) -> &Blend {
        self.blend
    }

    /// Whether the rail's support is its face's sweep carried past the face's domain by its
    /// definition ([`Run::continued`]), or its net ruled past it ([`Run::ruled`]): the face's
    /// parameters over a wider domain. Only on the
    /// run's own blend, not a piece past a knot line.
    fn continued(&self) -> bool {
        let of = |past: [bool; 2]| past.get(self.j).copied().unwrap_or(false);
        (of(self.run.continued()) || of(self.run.ruled()))
            && self
                .run
                .blend()
                .supports()
                .get(self.j)
                .is_some_and(|s| core::ptr::eq(s.surface(), self.surface))
    }

    /// The support, as the iso reader takes it.
    fn on(&self) -> iso::On<'_> {
        iso::On {
            surface: self.surface,
            continued: self.continued(),
            round: self.round(),
        }
    }

    /// The axis (0 for u, 1 for v) along which the support is the face's own closed net unrolled, as
    /// the trace that unrolled it recorded ([`Run::unrolled`]): no point of either net is read. `None`
    /// for a piece on another net past a knot line, and where the net unrolled is not the face's
    /// surface but one in an offset's place ([`Run::swapped`]).
    fn round(&self) -> Option<usize> {
        let (axis, _) = self.run.unrolled().get(self.j).copied().flatten()?;
        let whole = self.run.blend().supports().get(self.j)?.surface();
        let (Surface::Nurbs(net), Surface::Nurbs(whole)) = (self.surface, whole) else {
            return None;
        };
        let own = self.body.face(self.face)?.surface();
        (std::sync::Arc::ptr_eq(net, whole) && matches!(own, Surface::Nurbs(_)))
            .then_some(usize::from(axis == ParamAxis::V))
    }

    /// Row `PF5771`: whether the crossing `found` of the graph `b` ([`iso::Band`]) is one of candidate `c`'s edge: the rail's foot there takes an other parameter inside
    /// the band's [`iso::Band::span`] (the proved box's, at the root window's middle), and the
    /// faces continue each other at the edge's point there, a smooth seam with no crease or
    /// cusp ([`crate::chain::smooth_at`]).
    fn band_crossed(
        &self,
        body: &Brep,
        c: &Candidate<'_>,
        b: &iso::Band,
        found: &Best,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        let s = self.station(found.root.t.mid(), budget)?;
        let Some((u, v)) = self.proved(&s) else {
            return Ok(false);
        };
        if !b.spans(if b.axis == 0 { v } else { u }) {
            return Ok(false);
        }
        match crate::chain::smooth_at(body, c.edge, found.at, budget, stop) {
            Ok(smooth) => Ok(smooth),
            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
            Err(_) => Ok(false),
        }
    }

    /// Row `PF5771`: the spine parameter `t`, held to the rail's own span widened at either
    /// end by the largest accuracy of the edges gauged (`forms`' candidates: the fit of the
    /// face's boundary) over the speed there of the blend's own spine (the joined or centre
    /// spine the stations are read on). A search limit only, a spine-scale estimate of how far
    /// past the march's bracket the rail may leave the face by a fitted edge: a crossing found
    /// there is still offered on its own edge's span and accuracy ([`Self::offer`]). `None`
    /// where there is no rail, no edge gauged, or the spine's speed there is not finite.
    fn past_span(
        &self,
        t: f64,
        candidates: &[Candidate<'_>],
        forms: &[(usize, Gauge<'_>)],
    ) -> Option<f64> {
        let &[a, b] = self.run.rails().get(self.j)?;
        let [a, b] = [a.min(b), a.max(b)];
        let acc = forms
            .iter()
            .filter_map(|&(k, _)| candidates.get(k))
            .map(|c| c.accuracy)
            .reduce(f64::max)?;
        let spine = self.blend().spine();
        let reach = |at: f64, side: Approach| {
            let dt = acc / spine.jet::<1>(at, side).d[0].length();
            dt.is_finite().then_some(dt)
        };
        Some(t.clamp(
            a - reach(a, Approach::Above)?,
            b + reach(b, Approach::Below)?,
        ))
    }

    /// This leaver on the piece `piece` of the run's blend (a
    /// [`scx_surface::blend::RailJoint`]'s near or far).
    fn on_piece<'b>(&'b self, piece: &'b Blend) -> Option<Leaver<'b, 'l>> {
        let surface = piece.supports().get(self.j)?.surface();
        Some(Leaver {
            blend: piece,
            surface,
            ..*self
        })
    }

    /// The crossings of the rail with the analytic `forms` (candidate index and form), by
    /// their signs along the rail (module docs steps 2 and 3), each offered to `best`
    /// (steps 4 and 5); how many lie on their edges.
    #[allow(clippy::too_many_arguments)]
    fn by_forms(
        &self,
        candidates: &[Candidate<'_>],
        forms: &[(usize, Gauge<'_>)],
        bracket: [f64; 2],
        end: usize,
        best: &mut Option<Best>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<usize, TraceError> {
        let mut on = 0;
        // the window: from the inside end back towards the face, out to the outside end
        let [t_in, t_out] = bracket;
        let back = if t_out >= t_in { -1.0 } else { 1.0 };
        let width = (t_out - t_in).abs().max(f64::EPSILON * (1.0 + t_in.abs()));
        // row PF5047: widened back no further than the rail's middle. The march reads each
        // end from the middle out, so a crossing past it is the other end's: a wall meeting
        // the next across a kink far below the bound stands within the tolerance of that
        // wall's surface all along, and the shallow window (#2358) read from an inside end
        // a hair inside the cap reached the far end's join and took it as this end's leave.
        // Where the inside end lies on the far side of the middle (a rail stopped partway),
        // the window widens as before
        let room = self
            .run
            .rails()
            .get(self.j)
            .map_or(f64::INFINITY, |[a, b]| back * (0.5 * (a + b) - t_in));
        let room = if room > width { room } else { f64::INFINITY };
        let mut s_out = self.station(t_out, budget)?;
        let mut g_out = self.signs(forms, &s_out, budget)?;
        let mut reach = width;
        let mut s_in = self.station(t_in, budget)?;
        let mut crossing: Vec<usize> = Vec::new();
        // whether the outside end was widened past the march's bracket with every sign decided
        let mut past = false;
        for round in 0..=WIDEN {
            let g_in = self.signs(forms, &s_in, budget)?;
            crossing = (0..forms.len())
                .filter(|&k| matches!((g_in.get(k), g_out.get(k)), (Some(Some(a)), Some(Some(b))) if a != b))
                .collect();
            if !crossing.is_empty() || round == WIDEN {
                break;
            }
            if round == 0 {
                reach = reach.max(self.shallow(candidates, forms, &s_in, &s_out, budget)?);
                for (s, g) in [(&s_in, &g_in), (&s_out, &g_out)] {
                    reach = reach.max(self.unresolved(forms, s, g, budget)?);
                }
            }
            s_in = self.station(t_in + back * reach.min(room), budget)?;
            // the outside end too: where a sign there is unproved (the rail meets the surface
            // across at the spine's own end, an end face square to the edge), the trace's
            // outside parameter holds the crossing within its bound; and where every sign is
            // decided and none changed (row PF5771): the march's bracket reads the face's
            // edge, an intersection fitted within its accuracy, so the rail may leave the face
            // by that edge a hair before it crosses the surface across (the twisted notch's
            // wall round, its rail 1.5e-6 mm inside the sphere at the outside end); a crossing
            // found there is still held to the edge's span and accuracy ([`Self::offer`])
            // (a search limit only: a crossing found is still offered on its own edge). Once
            // widened so, the outside end stays within the limit where a sign there turns
            // undecided after (t2 1218zzFY)
            let undecided = g_out.iter().any(Option::is_none);
            let next = outside_next(undecided, past, t_out - back * reach, |t| {
                self.past_span(t, candidates, forms)
            });
            if let Some(t) = next
                && t != s_out.t()
            {
                past |= !undecided;
                s_out = self.station(t, budget)?;
                g_out = self.signs(forms, &s_out, budget)?;
            }
            reach *= 2.0;
        }
        let (sa, sb) = if s_in.t() <= s_out.t() {
            (s_in, s_out)
        } else {
            (s_out, s_in)
        };
        // row PF4311: the Sample arm reads an iso line's crossing the proved boxes leave
        // undecided over the widest window at the rail's `f64` feet over the trace's own
        // bracket, as the pin's rail classification reads it ([`sampled`])
        let mut window = [sa.t(), sb.t()];
        let ends = [s_in.t(), s_out.t()];
        if crossing.is_empty()
            && let Some(lic) = self.licence
        {
            let [lo, hi] = [t_in.min(t_out), t_in.max(t_out)];
            for (i, &(_, form)) in forms.iter().enumerate() {
                if matches!(form, Gauge::Iso { .. })
                    && self.crosses_sampled(lic, form, [lo, hi], budget)?
                {
                    crossing.push(i);
                    window = [lo, hi];
                }
            }
        }
        // a graph (row PF5771, t2 1218zzGM): its first crossing from the inside end, in the
        // Sample arm the first change of sign at the rail's `f64` feet over the window or the
        // trace's bracket, in the Prove arm isolated over the window where its ends' signs
        // differ ([`Self::root_first`])
        for (i, &(k, form)) in forms.iter().enumerate() {
            let Gauge::Graph(_) = form else { continue };
            let Some(c) = candidates.get(k) else { continue };
            let proved = crossing.contains(&i);
            crossing.retain(|&x| x != i);
            let root = if let Some(lic) = self.licence {
                let Some(w) = self
                    .first_change_sampled(lic, form, ends, budget)?
                    .map_or_else(
                        || self.first_change_sampled(lic, form, [t_in, t_out], budget),
                        |w| Ok(Some(w)),
                    )?
                else {
                    continue;
                };
                self.root_sampled(lic, c, form, w, budget, stop)?
            } else if proved {
                self.root_first(c, form, ends, budget)?
            } else {
                continue;
            };
            if self.offer(best, k, c, root, end, budget, stop)? {
                on += 1;
            }
        }
        for i in crossing {
            let Some(&(k, form)) = forms.get(i) else {
                continue;
            };
            let Some(c) = candidates.get(k) else { continue };
            // the Sample arm narrows the proved bracket at the rail's `f64` feet ([`sampled`])
            let root = if let Some(lic) = self.licence {
                self.root_sampled(lic, c, form, window, budget, stop)?
            } else {
                self.root(c, form, sa, sb, budget)?
            };
            if self.offer(best, k, c, root, end, budget, stop)? {
                on += 1;
            }
        }
        Ok(on)
    }

    /// How far back from the inside end `s_in` of a bracket the crossing with a surface across
    /// may lie where the rail meets it at a shallow angle (#2358): the trace reads its face's
    /// boundary by the edges' curves on the face, which stand within the edge's accuracy of
    /// the surface across, so where the rail's foot at `s_in` is within the trace's tolerance
    /// and that accuracy of the surface, on the same side as at `s_out`, the exact crossing can
    /// lie back along the rail by that distance over the rail's approach to the surface. The
    /// rate of approach is read between the bracket's two stations, and the window is the
    /// distance at `s_in` over it, for the forms whose value grows from `s_in` out to `s_out`
    /// (the rail running towards the surface backwards). `0` where no form is so near.
    fn shallow(
        &self,
        candidates: &[Candidate<'_>],
        forms: &[(usize, Gauge<'_>)],
        s_in: &Station,
        s_out: &Station,
        budget: &mut Budget,
    ) -> Result<f64, TraceError> {
        let dt = (s_out.t() - s_in.t()).abs();
        let mut reach: f64 = 0.0;
        for &(k, gauge) in forms {
            let Gauge::Form(form) = gauge else { continue };
            let Some(c) = candidates.get(k) else { continue };
            let (Some(g_in), Some(g_out)) = (
                self.value(gauge, s_in, budget)?,
                self.value(gauge, s_out, budget)?,
            ) else {
                continue;
            };
            // a proved sign, one side at both ends, the rail nearer the surface inside
            let same = (g_in.lo > 0.0 && g_out.lo > 0.0) || (g_in.hi < 0.0 && g_out.hi < 0.0);
            let [near, far] = [g_in.mag(), g_out.mag()];
            if !same || !(near < far) || !(dt > 0.0) {
                continue;
            }
            let Some((u, v)) = self.proved(s_in) else {
                continue;
            };
            let Some(x) = self.foot_over(u, v, budget)? else {
                continue;
            };
            let grad = form.grad(x).norm().lo;
            if !(grad > 0.0) || !(near / grad <= self.run.tolerance() + c.accuracy) {
                continue;
            }
            let rate = (g_out.mig() - g_in.mig()) / dt;
            let back = g_in.mig() / rate;
            if rate > 0.0 && back.is_finite() {
                reach = reach.max(back);
            }
        }
        Ok(reach)
    }

    /// How far along the spine from `s` the forms whose sign there is undecided (`None` in
    /// `signs`) are told from zero by the station's own proof (row `PF6158`): the width of
    /// the value's enclosure over the least rate it changes at along the rail there, both
    /// proved at the station. The window's own width says nothing of that: a run traced again up to a
    /// crossing it ended at has a bracket two roundings wide (2.7e-16) inside the 7e-13 the
    /// station encloses its foot to, and doubled from there the window never left it.
    ///
    /// No farther than the trace's tolerance along the spine: a rail so nearly along the
    /// surface across that its station does not place the crossing within that has none to
    /// read here, and the window stays as it was (`0`, as where every sign is decided or the
    /// rate is not proved away from zero).
    ///
    /// The rate is the one at `s`, so the reach only proposes where to look; the window may
    /// still be doubled from it. What is found there is decided by the checks after it: the
    /// signs at the window's ends, the root enclosed between them, and that no crossing comes
    /// before it.
    ///
    /// On a knot line of the support (row `PF6126`: the sampled march ends a step on a crease,
    /// so a rail leaving its face by the face's old rim ends its bracket on the rim itself,
    /// `[1, 1]`) there is a rate on each side and none proved at the line: both are read by
    /// differences on their own side, and the longer reach is taken. They too only propose.
    ///
    /// perf: one knot and one rate per undecided sign at a window's ends, before it is widened;
    /// two of each, by stations, on a knot line.
    fn unresolved(
        &self,
        forms: &[(usize, Gauge<'_>)],
        s: &Station,
        signs: &[Option<bool>],
        budget: &mut Budget,
    ) -> Result<f64, TraceError> {
        let mut reach: f64 = 0.0;
        for (&(_, gauge), sign) in forms.iter().zip(signs) {
            if sign.is_some() {
                continue;
            }
            let Some(g) = self.value(gauge, s, budget)? else {
                continue;
            };
            let Some((u, v)) = self.proved(s) else {
                continue;
            };
            let ends = match self.knot(s, Approach::Above, budget) {
                Ok(knot) => vec![knot],
                // on a knot line the rail has a rate on each side of it
                Err(TraceError::Rail {
                    cause: RailError::KnotLine { .. },
                    ..
                }) => {
                    budget.charge(4)?;
                    [Approach::Below, Approach::Above]
                        .into_iter()
                        .filter_map(|side| self.blend().rail_knot_sampled(s, side).ok())
                        .collect()
                }
                // no one rate at the station (a rail standing still)
                Err(TraceError::Rail { .. }) => continue,
                Err(e) => return Err(e),
            };
            let mut far: f64 = 0.0;
            for knot in ends {
                let d = knot.velocity_enclosure();
                let (Some(&du), Some(&dv)) = (d.get(2 * self.j), d.get(2 * self.j + 1)) else {
                    continue;
                };
                if let Some(rate) = self.rate_over(gauge, [u, v], [du, dv], budget)? {
                    far = far.max((g.hi - g.lo) / rate.mig());
                }
            }
            let speed = self.blend().spine().jet::<1>(s.t(), Approach::Above).d[0].length();
            if far * speed <= self.run.tolerance() {
                reach = reach.max(far);
            }
        }
        Ok(reach)
    }

    /// Takes the certified `root` of candidate `k` as the best so far where its point lies
    /// on the candidate's edge (module docs step 4) and it comes first along the march at
    /// rail end `end` (step 5); whether it lies on the edge.
    #[allow(clippy::too_many_arguments)]
    fn offer(
        &self,
        best: &mut Option<Best>,
        k: usize,
        c: &Candidate<'_>,
        root: Root,
        end: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, TraceError> {
        let Root { point, bound, .. } = root;
        budget.charge(1)?;
        let domain = Extent1d::new(c.interval[0], c.interval[1]);
        let inv = c
            .curve
            .invert_within(point, domain.as_ref(), budget, stop)
            .map_err(|err| self.no_foot(err, c))?;
        let foot = *inv.foot();
        let gap = up(foot.distance);
        let near_end = c
            .ends
            .iter()
            .any(|(_, p)| up((*p - point).length()) <= bound + c.accuracy);
        let on = match inv {
            Inversion::Inside(_) => gap <= bound + c.accuracy,
            Inversion::Outside(_) => near_end,
        };
        if !on {
            return Ok(false);
        }
        let vertex = near_vertex(c, point, bound + c.accuracy);
        let first = best.as_ref().is_none_or(|b| {
            let overlap = root.t.lo <= b.root.t.hi && b.root.t.lo <= root.t.hi;
            if overlap && vertex.is_some() && vertex == b.vertex {
                // through a vertex: which edge comes first is not decided by the bounds
                through_vertex(self.body, self.end_vertex, (c.onto, k), (b.onto, b.k)).is_lt()
            } else if end == 1 {
                root.t.lo < b.root.t.lo
            } else {
                root.t.hi > b.root.t.hi
            }
        });
        if first {
            *best = Some(Best {
                k,
                onto: c.onto,
                vertex,
                root,
                point,
                bound,
                at: foot.at,
                on_edge: foot.point,
                gap,
            });
        }
        Ok(true)
    }

    /// The cause where an edge curve's inversion fails: the budget's and the stop's, else
    /// the crossing with that edge is not decided.
    fn no_foot(&self, err: scx_curve::CurveError, c: &Candidate<'_>) -> TraceError {
        match err {
            scx_curve::CurveError::Exhausted(x) => TraceError::Exhausted(x),
            scx_curve::CurveError::Stopped => TraceError::Stopped,
            _ => TraceError::Undecided {
                edge: self.run.lead(),
                boundary: c.edge,
            },
        }
    }

    fn unproved(&self) -> TraceError {
        TraceError::NoCrossing {
            edge: self.run.lead(),
            face: self.face,
        }
    }

    /// Row `PF2725`: whether the crossing `found` of side edge `side` is at the run's own
    /// joint at its end `end`: `side` ends at the run's end vertex there, and the rail's
    /// point at the crossing stands within the zone of the rail's foot at the edge's end,
    /// one place, the bounds of both counted. `false` where that station is not read.
    ///
    /// # Errors
    ///
    /// A spent budget.
    fn at_joint(
        &self,
        side: EdgeId,
        end: usize,
        found: &Best,
        budget: &mut Budget,
    ) -> Result<bool, TraceError> {
        let Some(v) = self.end_vertex else {
            return Ok(false);
        };
        let touches = self
            .body
            .edge(side)
            .is_some_and(|x| x.start().id() == v || x.end().id() == v);
        if !touches {
            return Ok(false);
        }
        self.at_run_end(end, found, budget)
    }

    /// Whether the crossing `found` is at the run's own end `end`: the rail's point at the
    /// crossing stands within the zone of the rail's foot at the run edge's end, one place,
    /// the bounds of both counted. `false` where that station is not read.
    ///
    /// # Errors
    ///
    /// A spent budget.
    fn at_run_end(
        &self,
        end: usize,
        found: &Best,
        budget: &mut Budget,
    ) -> Result<bool, TraceError> {
        let link = self.run.along(self.body);
        let Ok((_, ends)) = link.and_then(|e| e.curve(self.body)) else {
            return Ok(false);
        };
        let Some(&te) = ends.get(end) else {
            return Ok(false);
        };
        let at = match self.station(te, budget) {
            Ok(at) => at,
            Err(e @ TraceError::Exhausted(_)) => return Err(e),
            Err(_) => return Ok(false),
        };
        let Some(&foot) = at.feet().get(self.j) else {
            return Ok(false);
        };
        let zone = self.body.resolution().zone().mm();
        let near = (found.point - foot).length() * (1.0 + gamma(3)) + found.bound + at.bound();
        Ok(near <= zone)
    }

    /// The certified station at `t`, seeded from the run's spans.
    fn station(&self, t: f64, budget: &mut Budget) -> Result<Station, TraceError> {
        budget.charge(1)?;
        self.blend()
            .station_from(t, seed(self.run.spans(), t))
            .map_err(|cause| TraceError::Station {
                edge: self.run.lead(),
                cause,
            })
    }

    /// The rail's knot at `s`, an end of a window read on `side` of it. A held chamfer's sampled
    /// rate is read from the run's side of `s`, but at a knot of the spine: a rail that leaves
    /// where its foot rolled over the seam has no station past it (row `PF1992`).
    fn knot(
        &self,
        s: &Station,
        side: Approach,
        budget: &mut Budget,
    ) -> Result<RailKnot, TraceError> {
        budget.charge(1)?;
        let blend = self.blend();
        let knot = if blend.held_along() && !blend.at_spine_knot(s.t()) {
            blend.rail_knot_sampled_at_end(s, self.inward)
        } else {
            blend.rail_knot(s, side)
        };
        knot.map_err(|cause| TraceError::Rail {
            edge: self.run.lead(),
            cause,
        })
    }

    /// The rail's foot over the parameters `u x v`, enclosed: the hull over every piece of the
    /// support the box meets, charged to `budget` ([`Patch::jet1_over_pieces`], row `PF5536`,
    /// t2 1218zf: one piece's formula chosen at the box's middle, which may round onto a knot,
    /// enclosed only that piece, missing the foot where the box straddles the knot line).
    fn foot_over(
        &self,
        u: Ivl,
        v: Ivl,
        budget: &mut Budget,
    ) -> Result<Option<Vec3<Ivl>>, TraceError> {
        Ok(Patch::jet1_over_pieces(self.surface, u, v, budget)?.map(|j| j.p))
    }

    /// The rail's parameters in the station's proved box.
    fn proved(&self, s: &Station) -> Option<(Ivl, Ivl)> {
        let p = s.proved();
        Some((p.get(2 * self.j).copied()?, p.get(2 * self.j + 1).copied()?))
    }

    /// `g = f_N` at the station's exact foot, enclosed and widened by `|grad f_N|` times the
    /// form's shift over the foot's box: the exact surface's side is decided where this
    /// interval's sign is.
    fn value(
        &self,
        gauge: Gauge<'_>,
        s: &Station,
        budget: &mut Budget,
    ) -> Result<Option<Ivl>, TraceError> {
        let Some((u, v)) = self.proved(s) else {
            return Ok(None);
        };
        let form = match gauge {
            Gauge::Form(form) => form,
            // the proved box holds the exact foot's parameters
            Gauge::Iso { axis, at } => {
                let w = if axis == 0 { u } else { v } - at;
                return Ok(w.is_finite().then_some(w));
            }
            Gauge::Graph(b) => return Ok(b.value_over(u, v, budget)?),
        };
        let Some(x) = self.foot_over(u, v, budget)? else {
            return Ok(None);
        };
        let g = form.value(x);
        let Some(b) = Extent3d::from_corners(
            Point3::new(x.x.lo, x.y.lo, x.z.lo),
            Point3::new(x.x.hi, x.y.hi, x.z.hi),
        ) else {
            return Ok(None);
        };
        let d = up(form.grad(x).norm().hi * form.shift(form.reach(&b)));
        let w = g + Ivl::new(-d, d);
        Ok(w.is_finite().then_some(w))
    }

    fn sign(
        &self,
        form: Gauge<'_>,
        s: &Station,
        budget: &mut Budget,
    ) -> Result<Option<bool>, TraceError> {
        Ok(match self.value(form, s, budget)? {
            Some(g) if g.lo > 0.0 => Some(true),
            Some(g) if g.hi < 0.0 => Some(false),
            _ => None,
        })
    }

    /// The proved sign of each analytic candidate's `g` at the station; `None` where
    /// undecided.
    fn signs(
        &self,
        forms: &[(usize, Gauge<'_>)],
        s: &Station,
        budget: &mut Budget,
    ) -> Result<Vec<Option<bool>>, TraceError> {
        forms
            .iter()
            .map(|(_, f)| self.sign(*f, s, budget))
            .collect()
    }

    /// The rail's sweep between the knots ([`Blend::rail_sweep`]): sampled for a chamfer held
    /// along its sections, whose leave owes its lengths' enclosure ([`Leave::owed`], row
    /// `PF6732`).
    fn swept(&self, ka: &RailKnot, kb: &RailKnot, sub: [f64; 2]) -> Option<RailSweep> {
        let blend = self.blend();
        let both = if blend.held_along() {
            blend.rail_sweep_sampled(ka, kb, sub)
        } else {
            blend.rail_sweep(ka, kb, sub)
        };
        both.and_then(|s| s.get(self.j).copied())
    }

    /// `g'` over `sub` (inside the knots' span), enclosed, with the rail's sweep there;
    /// `None` where the sweep is not proved.
    fn slope(
        &self,
        form: Gauge<'_>,
        ka: &RailKnot,
        kb: &RailKnot,
        sub: [f64; 2],
        budget: &mut Budget,
    ) -> Result<Option<(Ivl, RailSweep)>, TraceError> {
        budget.charge(2)?;
        let Some(r) = self.swept(ka, kb, sub) else {
            return Ok(None);
        };
        Ok(self
            .rate_over(form, r.uv(), r.slope(), budget)?
            .map(|d| (d, r)))
    }

    /// `g'` along the rail, enclosed, where its foot's parameters are in `[u, v]` and move at
    /// `[du, dv]`; `None` where it is not finite.
    fn rate_over(
        &self,
        form: Gauge<'_>,
        [u, v]: [Ivl; 2],
        [du, dv]: [Ivl; 2],
        budget: &mut Budget,
    ) -> Result<Option<Ivl>, TraceError> {
        let form = match form {
            Gauge::Form(form) => form,
            // the foot's own parameter's rate along the rail
            Gauge::Iso { axis, .. } => {
                let d = if axis == 0 { du } else { dv };
                return Ok(d.is_finite().then_some(d));
            }
            Gauge::Graph(b) => return Ok(b.slope_over([u, v], [du, dv], budget)?),
        };
        // every piece of the support the box meets (t2 1218y)
        let Some(jet) = Patch::jet1_over_pieces(self.surface, u, v, budget)? else {
            return Ok(None);
        };
        let dp = Vec3::new(
            jet.su.x * du + jet.sv.x * dv,
            jet.su.y * du + jet.sv.y * dv,
            jet.su.z * du + jet.sv.z * dv,
        );
        let g = form.grad(jet.p);
        let d = g.x * dp.x + g.y * dp.y + g.z * dp.z;
        Ok(d.is_finite().then_some(d))
    }

    /// Whether the rail is proved clear of `c`'s edge over `met`, widened by its own width on
    /// either side: the box of the rail's foot there, by its sweep, is off the edge's by more
    /// than the trace's tolerance and the edge's accuracy, so the rail as stored is clear of
    /// the edge as stored. The edge is read whole, then where its box meets the rail's in
    /// halves of its interval (a long helical edge's box holds much it never comes near, row
    /// PF1739), until each piece is apart or a piece no wider than the rail's own box still
    /// meets it. `false` too where the sweep is not proved.
    fn clear(&self, c: &Candidate<'_>, met: Ivl, budget: &mut Budget) -> Result<bool, TraceError> {
        let width = met.hi - met.lo;
        let over = Ivl::new(met.lo - width, met.hi + width);
        let Some(sweep) = patch::sweep(self, over, budget)? else {
            return Ok(false);
        };
        let [u, v] = sweep.uv();
        let Some(rail) = self.foot_over(u, v, budget)? else {
            return Ok(false);
        };
        let off = self.run.tolerance() + c.accuracy;
        let apart = |p: Ivl, q: Ivl| p.lo - q.hi > off || q.lo - p.hi > off;
        let wide = |[x, y, z]: [Ivl; 3]| (x.hi - x.lo).max(y.hi - y.lo).max(z.hi - z.lo);
        let rail_wide = wide([rail.x, rail.y, rail.z]);
        let mut pieces = vec![(c.interval[0], c.interval[1])];
        while let Some((a, b)) = pieces.pop() {
            let edge = c.curve.enclose_over(a, b);
            if apart(rail.x, edge.x) || apart(rail.y, edge.y) || apart(rail.z, edge.z) {
                continue;
            }
            let m = 0.5 * (a + b);
            if !(wide([edge.x, edge.y, edge.z]) > rail_wide && a < m && m < b) {
                return Ok(false);
            }
            budget.charge(1)?;
            pieces.push((a, m));
            pieces.push((m, b));
        }
        Ok(true)
    }

    /// The candidate's crossing in `[a, b]`, where its `g` has proved opposite signs at the
    /// ends: halved by the middle's sign until `g'` is proved away from zero (the root is
    /// then unique), then narrowed by interval Newton.
    fn root(
        &self,
        c: &Candidate<'_>,
        form: Gauge<'_>,
        a: Station,
        b: Station,
        budget: &mut Budget,
    ) -> Result<Root, TraceError> {
        let grazing = TraceError::Grazing {
            edge: self.run.lead(),
            boundary: c.edge,
        };
        let (mut lo, mut hi) = (a, b);
        let lo_sign = self.sign(form, &lo, budget)?.ok_or(grazing)?;
        let mut halvings = 0;
        let (slope, sweep) = loop {
            match self.window_slope(form, &lo, &hi, budget) {
                Ok(Some((d, r))) if d.lo > 0.0 || d.hi < 0.0 => break (d, r),
                // no strict slope yet, or an end station on a NURBS support's knot line,
                // its box reaching across it: the window is read across the line below
                Ok(_)
                | Err(TraceError::Rail {
                    cause: RailError::KnotLine { .. },
                    ..
                }) => {}
                Err(e) => return Err(e),
            }
            // a window across a knot line: read piece by piece, as the trace's joint is
            if let Some(root) = self.across_line(form, &lo, &hi, lo_sign, budget)? {
                return Ok(root);
            }
            if halvings == HALVINGS {
                return Err(grazing);
            }
            halvings += 1;
            let sm = self.station(0.5 * (lo.t() + hi.t()), budget)?;
            match self.sign(form, &sm, budget)? {
                Some(s) if s == lo_sign => lo = sm,
                Some(_) => hi = sm,
                None => return Err(grazing),
            }
        };
        let t = self.newton(form, Ivl::new(lo.t(), hi.t()), slope, budget)?;
        let station = self.station(t.mid(), budget)?;
        let (point, bound) = self.reach(t, &station, &sweep, budget)?;
        Ok(Root::at(t, point, bound))
    }

    /// Row `PF5771` (t2 1218zzGM): the candidate's first crossing of the graph `form` from
    /// `from` towards `to` along the rail, isolated ([`first_root`]): every stretch before it
    /// proved clear of the graph, and the crossing unique in its window by a strict `g'`;
    /// then narrowed by interval Newton. [`TraceError::Grazing`] where it is not isolated.
    fn root_first(
        &self,
        c: &Candidate<'_>,
        form: Gauge<'_>,
        [from, to]: [f64; 2],
        budget: &mut Budget,
    ) -> Result<Root, TraceError> {
        let grazing = TraceError::Grazing {
            edge: self.run.lead(),
            boundary: c.edge,
        };
        let Gauge::Graph(b) = form else {
            return Err(grazing);
        };
        let at = |t: f64, b2: &mut Budget| -> Result<Option<bool>, TraceError> {
            let s = self.station(t, b2)?;
            self.sign(form, &s, b2)
        };
        let over =
            |[lo, hi]: [f64; 2], b2: &mut Budget| -> Result<Option<(Ivl, Ivl)>, TraceError> {
                let (sl, sh) = (self.station(lo, b2)?, self.station(hi, b2)?);
                let (d, r) = match self.window_slope(form, &sl, &sh, b2) {
                    Ok(Some(x)) => x,
                    Ok(None)
                    | Err(TraceError::Rail {
                        cause: RailError::KnotLine { .. },
                        ..
                    }) => return Ok(None),
                    Err(e) => return Err(e),
                };
                let [u, v] = r.uv();
                Ok(b.value_over(u, v, b2)?.map(|g| (g, d)))
            };
        let found = first_root([from, to], FIRST_PIECES, budget, at, over)?;
        let Some(([lo, hi], slope)) = found else {
            return Err(grazing);
        };
        let (sl, sh) = (self.station(lo, budget)?, self.station(hi, budget)?);
        let Some((_, sweep)) = self.window_slope(form, &sl, &sh, budget)? else {
            return Err(grazing);
        };
        let t = self.newton(form, Ivl::new(lo, hi), slope, budget)?;
        let station = self.station(t.mid(), budget)?;
        let (point, bound) = self.reach(t, &station, &sweep, budget)?;
        Ok(Root::at(t, point, bound))
    }

    /// `g'` over the window `lo..hi` on this leaver's blend, with the rail's sweep there
    /// ([`Leaver::slope`]), from the knots at its ends.
    fn window_slope(
        &self,
        form: Gauge<'_>,
        lo: &Station,
        hi: &Station,
        budget: &mut Budget,
    ) -> Result<Option<(Ivl, RailSweep)>, TraceError> {
        let ka = self.knot(lo, Approach::Above, budget)?;
        let kb = self.knot(hi, Approach::Below, budget)?;
        self.slope(form, &ka, &kb, [lo.t(), hi.t()], budget)
    }

    /// The crossing in the window `lo..hi` where the rail's feet cross one interior knot
    /// line of a NURBS support between its ends (row `PF1065`): no one series of the rail
    /// holds across the line, and an end station within rounding of it has a proof box
    /// reaching over it. The window is split at the rails' crossing of the line
    /// ([`Blend::rail_joint`], the trace's joint), each part read on its own piece, whose
    /// polynomial is its surface up to the line and continues past it. With `g'` proved of
    /// one strict sign on both parts the root is unique in the window (`g` is continuous
    /// across the line: the rail is); `g`'s sign at the joint picks the part holding it,
    /// and where that is undecided (the face's edge lies on the line, as where a blend's
    /// surface is continued past its face) each part is narrowed and the crossing is their
    /// hull. `None` where the window holds no single line or a part is not proved: the
    /// caller halves on.
    fn across_line(
        &self,
        form: Gauge<'_>,
        lo: &Station,
        hi: &Station,
        lo_sign: bool,
        budget: &mut Budget,
    ) -> Result<Option<Root>, TraceError> {
        let Some(line) = self.blend().crossed_line(lo.uv(), hi.uv()) else {
            return Ok(None);
        };
        budget.charge(6)?;
        let Ok(joint) = self.blend().rail_joint(line, lo.t(), lo.uv(), 1.0) else {
            return Ok(None);
        };
        let tj = joint.t;
        if !(lo.t() < tj && tj < hi.t()) {
            return Ok(None);
        }
        let (Some(near), Some(far)) = (self.on_piece(&joint.near), self.on_piece(&joint.far))
        else {
            return Ok(None);
        };
        // a joint's knots are proved stations (`Blend::rail_joint_sampled`)
        let (Some(&sn), Some(&sf)) = (joint.near_knot.station(), joint.far_knot.station()) else {
            return Ok(None);
        };
        let parts = (
            near.window_slope(form, lo, &sn, budget),
            far.window_slope(form, &sf, hi, budget),
        );
        let (Ok(Some((dn, rn))), Ok(Some((df, rf)))) = parts else {
            return Ok(None);
        };
        let up_both = dn.lo > 0.0 && df.lo > 0.0;
        if !(up_both || (dn.hi < 0.0 && df.hi < 0.0)) {
            return Ok(None);
        }
        let read = |lv: &Leaver<'_, '_>, t: Ivl, d: Ivl, r: &RailSweep, budget: &mut Budget| {
            let t = lv.newton(form, t, d, budget)?;
            let station = lv.station(t.mid(), budget)?;
            let (point, bound) = lv.reach(t, &station, r, budget)?;
            Ok::<_, TraceError>(Root::at(t, point, bound))
        };
        let near_part = Ivl::new(lo.t(), tj);
        let far_part = Ivl::new(tj, hi.t());
        match near.sign(form, &sn, budget)? {
            Some(s) if s == lo_sign => read(&far, far_part, df, &rf, budget).map(Some),
            Some(_) => read(&near, near_part, dn, &rn, budget).map(Some),
            None => {
                let a = read(&near, near_part, dn, &rn, budget)?;
                let b = read(&far, far_part, df, &rf, budget)?;
                // one point for both parts: the near part's, its bound reaching the far's
                let apart = up((b.point - a.point).length());
                Ok(Some(Root::at(
                    a.t.hull(b.t),
                    a.point,
                    a.bound.max(up(apart + b.bound)),
                )))
            }
        }
    }

    /// The window `t` narrowed onto the root of `g` by interval Newton, `g'` enclosed once
    /// over it as `slope` (it holds on every part of it).
    fn newton(
        &self,
        form: Gauge<'_>,
        t: Ivl,
        slope: Ivl,
        budget: &mut Budget,
    ) -> Result<Ivl, TraceError> {
        let mut t = t;
        for _ in 0..NEWTON {
            let m = t.mid();
            if !(t.lo < m && m < t.hi) {
                break;
            }
            let sm = self.station(m, budget)?;
            let Some(g) = self.value(form, &sm, budget)? else {
                break;
            };
            let n = Ivl::from(m) - g / slope;
            let next = Ivl::new(n.lo.max(t.lo), n.hi.min(t.hi));
            if !(next.lo <= next.hi) {
                // the step leaves the window: the signs at its ends prove a root in it, so
                // only rounding disagrees; keep the window
                break;
            }
            let shrunk = next.hi - next.lo < 0.5 * (t.hi - t.lo);
            t = next;
            if !shrunk {
                break;
            }
        }
        Ok(t)
    }

    /// The rail's point at the root window `t` (the foot of its station `s`) and a
    /// certified bound on its distance to the exact foot at every `t` of the window: there
    /// the foot's parameters lie in the station's proved box widened by the sweep's slope
    /// times the window's reach from the station, met with the sweep's box.
    fn reach(
        &self,
        t: Ivl,
        s: &Station,
        sweep: &RailSweep,
        budget: &mut Budget,
    ) -> Result<(Point3, f64), TraceError> {
        let point = s
            .feet()
            .get(self.j)
            .copied()
            .ok_or_else(|| self.unproved())?;
        let (u, v) = self.proved(s).ok_or_else(|| self.unproved())?;
        let dt = t - Ivl::from(s.t());
        let [su, sv] = sweep.uv();
        let [du, dv] = sweep.slope();
        let meet = |p: Ivl, q: Ivl| Ivl::new(p.lo.max(q.lo), p.hi.min(q.hi));
        let (uu, vv) = (meet(u + du * dt, su), meet(v + dv * dt, sv));
        if !(uu.lo <= uu.hi && vv.lo <= vv.hi) {
            return Err(self.unproved());
        }
        let x = self
            .foot_over(uu, vv, budget)?
            .ok_or_else(|| self.unproved())?;
        let d = Vec3::new(
            x.x - Ivl::from(point.x),
            x.y - Ivl::from(point.y),
            x.z - Ivl::from(point.z),
        );
        let b = d.norm().hi;
        if !b.is_finite() {
            return Err(self.unproved());
        }
        Ok((point, up(b)))
    }
}

/// Both feet's parameters at `t` from the run's spans: the span holding `t` (or the nearest
/// one) read there ([`seed_on`]), the seed of a station's Newton.
pub(crate) fn seed(spans: &[RailSpan], t: f64) -> [Point2; 2] {
    let span = spans
        .iter()
        .find(|s| s.t()[0] <= t && t <= s.t()[1])
        .or_else(|| {
            spans.iter().min_by(|p, q| {
                let d = |s: &RailSpan| (s.t()[0] - t).abs().min((s.t()[1] - t).abs());
                d(p).total_cmp(&d(q))
            })
        });
    let Some(span) = span else {
        return [Point2::ORIGIN; 2];
    };
    seed_on(span.t(), span.controls(), t)
}

/// The rails' points at `t` of the span over `[a, b]` with Bezier `controls`: on the span its
/// cubics; past an end the line on along the cubics' tangent there, the prediction the march
/// seeds a station with ([`RailKnot::ahead`]).
///
/// The cubics themselves are not read past the span (row `PF6158`): the last span of a march
/// that closes on a face's edge can be a few last places long (2.1e-15), and its cubic 1.6e-6
/// past it is its controls' last bits times `(8e8)^3`, a start 5e11 off the rail.
fn seed_on([a, b]: [f64; 2], controls: [[Point2; 4]; 2], t: f64) -> [Point2; 2] {
    let at = t.clamp(a.min(b), a.max(b));
    let s = if b > a { (at - a) / (b - a) } else { 0.0 };
    let r = 1.0 - s;
    controls.map(|[p0, p1, p2, p3]| {
        let w = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
        let on = Point2::new(
            w[0] * p0.x + w[1] * p1.x + w[2] * p2.x + w[3] * p3.x,
            w[0] * p0.y + w[1] * p1.y + w[2] * p2.y + w[3] * p3.y,
        );
        if at == t || b <= a {
            return on;
        }
        let leg = if t < a { p1 - p0 } else { p3 - p2 };
        on + leg * (3.0 * (t - at) / (b - a))
    })
}

/// How many pieces [`first_root`] reads before it leaves a crossing undecided.
const FIRST_PIECES: usize = 256;

/// Row `PF5771` (t2 1218zzGM): the first window from `from` towards `to` holding a root of
/// `g`, low to high, with `g'` over it: pieces read nearest `from` first, each cleared where
/// `over` encloses `g` away from zero over it, or `g'` of one strict sign and `at` reads the
/// same proved side at both ends (no root), and taken where `g'` is of one strict sign and
/// `at` reads opposite sides (one root, and none before it); halved otherwise. `None` where
/// that takes more than `pieces` pieces, or none holds a root.
///
/// # Errors
///
/// `at`'s and `over`'s.
fn first_root<C: ?Sized, E>(
    [from, to]: [f64; 2],
    pieces: usize,
    cx: &mut C,
    mut at: impl FnMut(f64, &mut C) -> Result<Option<bool>, E>,
    mut over: impl FnMut([f64; 2], &mut C) -> Result<Option<(Ivl, Ivl)>, E>,
) -> Result<Option<([f64; 2], Ivl)>, E> {
    // each piece from its end nearer `from`
    let mut stack = vec![(from, to)];
    let mut read = 0;
    while let Some((a, b)) = stack.pop() {
        read += 1;
        if read > pieces {
            return Ok(None);
        }
        let w = [a.min(b), a.max(b)];
        match over(w, cx)? {
            Some((g, _)) if g.lo > 0.0 || g.hi < 0.0 => continue,
            Some((_, d)) if d.lo > 0.0 || d.hi < 0.0 => match (at(a, cx)?, at(b, cx)?) {
                (Some(x), Some(y)) if x == y => continue,
                (Some(_), Some(_)) => return Ok(Some((w, d))),
                _ => {}
            },
            _ => {}
        }
        let m = 0.5 * (a + b);
        if !(w[0] < m && m < w[1]) {
            return Ok(None);
        }
        stack.push((m, b));
        stack.push((a, m));
    }
    Ok(None)
}

/// The window's next outside end, widened to `t` ([`Leaver::by_forms`]): as far as asked
/// where a sign there is undecided and the end was never widened past the march's bracket with
/// every sign decided (`past`); else held by `limit` ([`Leaver::past_span`], row `PF5771`),
/// also once a sign turns undecided after such a widening (t2 1218zzFY: decided, then
/// undecided, never farther than the limit). `None`: the end stays.
fn outside_next(
    undecided: bool,
    past: bool,
    t: f64,
    limit: impl FnOnce(f64) -> Option<f64>,
) -> Option<f64> {
    if undecided && !past {
        Some(t)
    } else {
        limit(t)
    }
}

fn up(x: f64) -> f64 {
    scx_num::interval::round_up(x)
}

impl scx_brep::Located for Leave {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        [
            self.point.loci(),
            self.edge.loci(),
            self.on_edge.loci(),
            self.onto.loci(),
            self.vertex.loci(),
        ]
        .concat()
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use super::{first_root, iso, outside_next, seed_on};
    use core::f64::consts::FRAC_PI_2;
    use scx_curve::Curve2;
    use scx_num::budget::Budget;
    use scx_num::fmath;
    use scx_num::interval::Ivl;
    use scx_num::vector2d::Point2;

    /// Row `PF6158`: a rail `(cos t, sin t)` whose last span is 1e-11 long, seeded 1e-2 past
    /// either end: the tangent's point, within the arc's sagitta `h^2 / 2` and the slope's
    /// rounding `3 * 2^-53 h / 1e-11` of the rail's. The span's cubic read there is its
    /// controls' last bits times 1e27.
    #[test]
    fn a_seed_past_a_tiny_span_stays_by_the_rail() {
        let (h, dt) = (1e-2_f64, 1e-11_f64);
        let on = |t: f64| Point2::new(fmath::cos(t), fmath::sin(t));
        let (a, b) = (0.43, 0.43 + dt);
        let to = |t: f64, by: f64| on(t) + (on(t + FRAC_PI_2) - Point2::ORIGIN) * by;
        let third = (b - a) / 3.0;
        let rail = [on(a), to(a, third), to(b, -third), on(b)];
        for t in [a - h, b + h] {
            for p in seed_on([a, b], [rail; 2], t) {
                assert!((p - on(t)).length() < 0.5 * h * h + 1e-6, "{t}: {p:?}");
            }
        }
        // on a span, its cubic
        let mid = seed_on([0.0, 1.0], [rail; 2], 0.5)[0];
        assert!((mid - on(0.5 * (a + b))).length() < 1e-15, "{mid:?}");
    }

    /// Row `PF6158`: a block's edge along `x` rounded `2 + deep`, its top notched by a cylinder
    /// of radius 5 whose lowest line is at `x` 7, 2 from the edge: the rail on top crosses the
    /// notch at `7 -+ sqrt(10 deep - deep^2)` at a rate that falls with `deep`. Its leave read from a
    /// bracket two roundings wide on the first crossing, as a run traced again up to its own
    /// end gives it: the answer, and the first crossing's `x`.
    fn notched(deep: f64) -> (Result<super::Leave, crate::TraceError>, f64) {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_testkit::bodies::made::{self, Region, Segment, Span};
        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let p = |x: f64, y: f64| Point2::new(x, y);
        let segs = vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 3.0)),
            Segment::arc(p(7.0, 7.0), p(10.0, 3.0), p(4.0, 3.0), Sense::Reversed),
            Segment::line(p(4.0, 3.0), p(4.0, 8.0)),
            Segment::line(p(4.0, 8.0), p(0.0, 8.0)),
            Segment::line(p(0.0, 8.0), p(0.0, 0.0)),
        ];
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let body = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(8.0)), &doc)
            .unwrap()
            .body;
        let edge = body
            .edges()
            .find(|e| {
                e.ends().iter().all(|&v| {
                    let at = body.vertex(v).unwrap().point();
                    at.y.abs() < 1e-9 && (at.z - 8.0).abs() < 1e-9
                })
            })
            .unwrap()
            .id();
        let radius = 2.0 + deep;
        let deep = radius - 2.0;
        let mut budget = Budget::new(10_000_000);
        let stop = scx_num::budget::Stop::new();
        let traced = crate::trace(
            &body,
            &crate::Chain::new(&body, &[edge]).unwrap(),
            &crate::Size::Radius(mm(radius)),
            scx_surface::blend::Section::Circle,
            mm(1e-4),
            &mut budget,
            &stop,
        )
        .unwrap();
        let run = &traced.runs()[0];
        let top = |f| match body.face(f).unwrap().surface() {
            scx_surface::Surface::Plane(p) => p.frame().z().as_vec().z.abs() > 0.5,
            _ => false,
        };
        let j = usize::from(!top(run.faces()[0]));
        let x = 7.0 - (10.0 * deep - deep * deep).sqrt();
        // the edge's line: its parameter at `x`, and the way the rail runs out there
        let spine = run.blend().spine();
        let (x0, x1) = (spine.point(0.0).x, spine.point(1.0).x);
        let t = (x - x0) / (x1 - x0);
        let out = if x1 > x0 { f64::EPSILON } else { -f64::EPSILON } * t.abs().max(1.0);
        let end = usize::from(x1 > x0);
        let got = super::leave(
            &body,
            run,
            j,
            end,
            [t - out, t + out],
            false,
            &mut budget,
            &stop,
        );
        (got, x)
    }

    /// The window opens by the station's own bound over the rail's rate: from two roundings
    /// it finds the crossing, at rates of 0.02 and 6e-4 (doubled from the bracket's own width
    /// it stayed inside the station's enclosure).
    #[test]
    fn a_bracket_two_roundings_wide_is_opened_to_its_crossing() {
        for deep in [1e-3, 1e-6] {
            let (got, x) = notched(deep);
            let l = got.unwrap_or_else(|e| panic!("{deep}: {e:?}"));
            assert!(
                (l.point().x - x).abs() < 1e-6 * deep.sqrt(),
                "{deep}: {l:?} not {x}"
            );
        }
    }

    /// Two crossings 6e-5 down to 6e-7 apart, the last nearer than the window may open, and
    /// a rail that only touches the notch: the first crossing or a refusal, never the second.
    #[test]
    fn an_opened_window_never_reads_the_farther_of_two_crossings() {
        for deep in [1e-10, 1e-12, 1e-13, 1e-14] {
            let (got, x) = notched(deep);
            if let Ok(l) = got {
                let apart = 2.0 * (7.0 - x);
                assert!(
                    (l.point().x - x).abs() < 0.25 * apart,
                    "{deep}: {l:?} not {x}"
                );
            }
        }
        let (touches, _) = notched(0.0);
        assert!(touches.is_err(), "{touches:?}");
    }

    /// Row `PF10570`: a circle of radius 0.02 by a ball's pole, stored 9e-6 too high, has a fence
    /// within an accuracy of 1e-5, but the fence's own cut has the radius 0.0148. A crossing there
    /// stands 5e-3 off the edge: the candidate is dropped. One on the edge is taken.
    #[test]
    fn a_crossing_off_a_small_circle_s_edge_is_dropped() {
        use super::{Across, Approach, Candidate, Leaver, Root};
        use scx_curve::{Circle, Curve};
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        use scx_num::vector3d::{Point3, Vec3};
        use scx_surface::{Sphere, Surface};
        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let body =
            scx_testkit::bodies::made::block(&Frame::WORLD, [mm(10.0), mm(8.0), mm(8.0)], &doc)
                .unwrap()
                .body;
        let edge = body.edges().next().unwrap().id();
        let (mut budget, stop) = (Budget::new(10_000_000), scx_num::budget::Stop::new());
        let traced = crate::trace(
            &body,
            &crate::Chain::new(&body, &[edge]).unwrap(),
            &crate::Size::Radius(mm(2.0)),
            scx_surface::blend::Section::Circle,
            mm(1e-4),
            &mut budget,
            &stop,
        )
        .unwrap();
        let run = &traced.runs()[0];
        let lv = Leaver {
            body: &body,
            end_vertex: None,
            run,
            blend: run.blend(),
            j: 0,
            face: run.faces()[0],
            surface: run.blend().supports()[0].surface(),
            inward: Approach::Above,
            licence: None,
        };
        let high = (100.0_f64 - 0.02 * 0.02).sqrt() + 9e-6;
        let z = Vec3::new(0.0, 0.0, 1.0);
        let at = Frame::new(Point3::new(0.0, 0.0, high), z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let circle = Curve::Circle(Circle::new(at, mm(0.02), Sense::Forward).unwrap());
        let ball = Surface::Sphere(Sphere::new(Frame::WORLD, mm(10.0), Sense::Forward).unwrap());
        let end = body.edge(edge).unwrap().ends()[0];
        let c = Candidate {
            edge,
            onto: run.faces()[1],
            across: Across::Seam,
            curve: &circle,
            interval: [0.0, core::f64::consts::TAU],
            accuracy: 1e-5,
            ends: [(end, circle.point(0.0)); 2],
        };
        assert!(super::fence::fence(&ball, &c, true, None).is_some());
        let own = (100.0 - high * high).sqrt();
        for (radius, taken) in [(own, false), (0.02, true)] {
            let point = Point3::new(radius * fmath::cos(1.0), radius * fmath::sin(1.0), high);
            let mut best = None;
            let root = Root::at(Ivl::from(0.5), point, 1e-9);
            let on = lv.offer(&mut best, 0, &c, root, 0, &mut budget, &stop);
            assert_eq!(on.unwrap(), taken, "{radius}");
            assert_eq!(best.is_some(), taken, "{radius}");
        }
    }

    /// Row `PF12844`: the exits of a rail on a large wall that closes to rounding, unrolled, are read
    /// off the axis its trace recorded: however many edges are asked, no walk of the net is made
    /// for one, and a grant far below one walk an edge is enough. The trace, which unrolls it, needs more.
    #[test]
    fn exits_on_a_large_unrolled_wall_read_no_net() {
        use super::{Across, Approach, Candidate, Leaver, ParamAxis, Surface, iso};
        use scx_num::frame::Frame;
        use scx_num::math::Affine;
        use scx_num::units::Length;
        use scx_num::vector3d::{Point3, Vec3};
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        const HIGH: usize = 4096;
        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let mut draft = scx_testkit::bodies::made::cylinder(&Frame::WORLD, mm(5.0), mm(20.0), &doc)
            .unwrap()
            .body
            .into_draft();
        let v = Vec3::new;
        let axes = [v(0.8, 0.0, 0.0), v(0.0, 1.2, 0.0), v(0.0, 0.0, 1.0)];
        let stretch = Affine::from_axes(axes[0], axes[1], axes[2], Point3::ORIGIN);
        draft.transform(&stretch, &doc).unwrap();
        let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let wall = (body.faces())
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .unwrap();
        let Surface::Nurbs(n) = wall.surface() else {
            unreachable!()
        };
        // the same wall on 4,096 heights: its rows are straight from its foot to its rim
        assert_eq!(n.points().ncols(), 2);
        let d = n.knot_vector(ParamAxis::V).domain();
        #[allow(clippy::cast_precision_loss)]
        let part = |j: usize| j as f64 / (HIGH - 1) as f64;
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for i in 0..n.points().nrows() {
            let (row, w) = (n.points().row(i).unwrap(), n.weights().unwrap());
            for j in 0..HIGH {
                let of = |k: usize| {
                    if j + 1 == HIGH {
                        row[1][k]
                    } else {
                        row[0][k] + (row[1][k] - row[0][k]) * part(j)
                    }
                };
                points.push([of(0), of(1), of(2)]);
                weights.push(w.row(i).unwrap()[0]);
            }
        }
        let heights = (1..HIGH - 1).map(|j| d.min() + d.length() * part(j));
        let ends = [[d.min(); 2], [d.max(); 2]];
        let v = (ends[0].into_iter())
            .chain(heights)
            .chain(ends[1])
            .collect();
        let rows = n.points().nrows();
        let large = NurbsSurface::new(
            n.knot_vector(ParamAxis::U).clone(),
            KnotVector::new(1, v).unwrap(),
            Net::new(rows, HIGH, points).unwrap(),
            Some(Net::new(rows, HIGH, weights).unwrap()),
        )
        .unwrap();
        let wall = wall.id();
        let mut draft = body.clone().into_draft();
        draft.face_mut(wall).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(large));
        let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let rim = (body.edges())
            .find(|e| e.fins().count() == 2 && e.fins().any(|f| f.face != wall))
            .unwrap()
            .id();
        // one walk of the net's points
        let walk = (rows * HIGH / 16) as u64;
        let stop = scx_num::budget::Stop::new();
        let trace = |grant: u64| {
            crate::trace(
                &body,
                &crate::Chain::new(&body, &[rim]).unwrap(),
                &crate::Size::Radius(mm(0.5)),
                scx_surface::blend::Section::Circle,
                mm(1e-4),
                &mut Budget::new(grant),
                &stop,
            )
        };
        assert!(matches!(trace(walk), Err(crate::TraceError::Exhausted(_))));
        let traced = trace(u64::MAX).unwrap();
        let run = &traced.runs()[0];
        let j = run.faces().iter().position(|&f| f == wall).unwrap();
        let lv = Leaver {
            body: &body,
            end_vertex: None,
            run,
            blend: run.blend(),
            j,
            face: wall,
            surface: run.blend().supports()[j].surface(),
            inward: Approach::Above,
            licence: None,
        };
        assert_eq!(lv.round(), Some(0));
        // on the other support, or on another net, there is no such axis
        let (other, own) = (1 - j, body.face(wall).unwrap().surface());
        let off = Leaver {
            j: other,
            face: run.faces()[other],
            ..lv
        };
        assert_eq!(off.round(), None);
        assert_eq!(Leaver { surface: own, ..lv }.round(), None);
        let across = body.face(run.faces()[other]).unwrap().surface();
        let (curve, interval) = crate::chain::curve_of(&body, rim).unwrap();
        let v = body.edge(rim).unwrap().ends()[0];
        let c = Candidate {
            edge: rim,
            onto: run.faces()[other],
            across: Across::Analytic(across),
            curve,
            interval,
            accuracy: 1e-5,
            ends: [(v, curve.point(interval[0])); 2],
        };
        let line = iso::iso_or_still(&body, wall, lv.on(), &c);
        assert_eq!(line.map(|l| l.0), Some(1));
        let [lo, hi] = run.rails()[j];
        // 64 edges for less than two walks, what the rail's own stations cost
        let mut budget = Budget::new(2 * walk);
        for k in 0..64 {
            let (mut best, mut fenced, mut kinked) = (None, Vec::new(), Vec::new());
            let got = lv.across_fence(
                &[],
                (k, &c),
                (false, [0.5 * (lo + hi), hi], 1),
                &mut best,
                (&mut fenced, &mut kinked),
                &mut budget,
                &stop,
            );
            assert!(
                !matches!(got, Err(crate::TraceError::Exhausted(_))),
                "{k}: {}",
                budget.used()
            );
        }
    }

    /// Row `PF9482`: a rail along `x`, read over `x` from 3 to 7, with crossings at 4 and at 6
    /// and a cylinder whose first line is at 5, the window's middle, and whose second is past 7:
    /// signs that differ and no slope, so its reading stops there. Whatever the order of the
    /// edges, and with a crossing at 6 already found, that is no answer: before, the crossing at
    /// 6 was taken where the one at 4 stood behind the cylinder in the list. Without the cylinder
    /// the first crossing is taken in every order.
    #[test]
    fn a_reading_stopped_at_a_grazed_face_is_no_answer_in_any_order() {
        use super::{Across, Approach, Best, Candidate, Gauge, Leaver, Root, TraceError};
        use scx_curve::{Curve, Line};
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector3d::{Point3, Vec3};
        use scx_ssi::general::Implicit;
        use scx_surface::{Cylinder, Plane, Surface};
        let mm = Length::from_mm;
        let doc = scx_brep::Document::default();
        let body =
            scx_testkit::bodies::made::block(&Frame::WORLD, [mm(10.0), mm(8.0), mm(8.0)], &doc)
                .unwrap()
                .body;
        let edge = body
            .edges()
            .find(|e| {
                e.ends().iter().all(|&v| {
                    let at = body.vertex(v).unwrap().point();
                    at.y.abs() < 1e-9 && (at.z - 8.0).abs() < 1e-9
                })
            })
            .unwrap()
            .id();
        let (mut budget, stop) = (Budget::new(10_000_000), scx_num::budget::Stop::new());
        let traced = crate::trace(
            &body,
            &crate::Chain::new(&body, &[edge]).unwrap(),
            &crate::Size::Radius(mm(2.0)),
            scx_surface::blend::Section::Circle,
            mm(1e-4),
            &mut budget,
            &stop,
        )
        .unwrap();
        let run = &traced.runs()[0];
        let top = |f| match body.face(f).unwrap().surface() {
            Surface::Plane(p) => p.frame().z().as_vec().z.abs() > 0.5,
            _ => false,
        };
        let j = usize::from(!top(run.faces()[0]));
        let spine = run.blend().spine();
        let (x0, x1) = (spine.point(0.0).x, spine.point(1.0).x);
        let t = |x: f64| (x - x0) / (x1 - x0);
        // out along `x` towards 7
        let end = usize::from(x1 > x0);
        let lv = Leaver {
            body: &body,
            end_vertex: None,
            run,
            blend: run.blend(),
            j,
            face: run.faces()[j],
            surface: run.blend().supports()[j].surface(),
            inward: if end == 0 {
                Approach::Above
            } else {
                Approach::Below
            },
            licence: None,
        };
        let z = Vec3::new(0.0, 0.0, 1.0);
        let x_axis = Vec3::new(1.0, 0.0, 0.0);
        let plane = |x: f64| {
            let f = Frame::new(Point3::new(x, 0.0, 0.0), x_axis, z).unwrap();
            Surface::Plane(Plane::new(f))
        };
        // through the rail's line `y = 2` at `x` 5 and 8
        let high = 2.0 + (25.0_f64 - 1.5 * 1.5).sqrt();
        let round = Frame::new(Point3::new(6.5, high, 0.0), z, x_axis).unwrap();
        let surfaces = [
            (4.0, plane(4.0)),
            (
                5.0,
                Surface::Cylinder(
                    Cylinder::new(round, mm(5.0), scx_num::frame::Sense::Forward).unwrap(),
                ),
            ),
            (6.0, plane(6.0)),
        ];
        let lines = surfaces.each_ref().map(|(x, _)| {
            Curve::Line(Line::new(Point3::new(*x, 0.0, 8.0), Vec3::new(0.0, 1.0, 0.0)).unwrap())
        });
        let forms = surfaces.each_ref().map(|(_, s)| Implicit::of(s).unwrap());
        let ends = body.edge(edge).unwrap().ends();
        let candidate = |i: usize| Candidate {
            edge,
            onto: run.faces()[j],
            across: Across::Analytic(&surfaces[i].1),
            curve: &lines[i],
            interval: [0.0, 8.0],
            accuracy: 1e-9,
            ends: [
                (ends[0], lines[i].point(0.0)),
                (ends[1], lines[i].point(8.0)),
            ],
        };
        let mut read = |order: &[usize], found: Option<f64>| {
            let candidates: Vec<Candidate<'_>> = order.iter().map(|&i| candidate(i)).collect();
            let gauges: Vec<(usize, Gauge<'_>)> = order
                .iter()
                .enumerate()
                .map(|(k, &i)| (k, Gauge::Form(&forms[i])))
                .collect();
            // a crossing found before the forms are read, as on an iso line
            let mut best = found.map(|x| {
                let point = Point3::new(x, 2.0, 8.0);
                Best {
                    k: 0,
                    onto: run.faces()[j],
                    vertex: None,
                    root: Root::at(Ivl::from(t(x)), point, 1e-9),
                    point,
                    bound: 1e-9,
                    at: 2.0,
                    on_edge: point,
                    gap: 0.0,
                }
            });
            lv.analytic(
                &candidates,
                (&gauges, &[]),
                [t(3.0), t(7.0)],
                end,
                &mut best,
                &mut budget,
                &stop,
            )
            .map(|()| best.map(|b| b.point.x))
        };
        for found in [None, Some(6.0)] {
            for order in [[2, 1, 0], [0, 1, 2], [2, 0, 1], [1, 0, 2]] {
                let got = read(&order, found);
                assert!(
                    matches!(got, Err(TraceError::Grazing { .. })),
                    "{order:?} after {found:?}: {got:?}"
                );
            }
            for order in [[0, 2], [2, 0]] {
                let got = read(&order, found).unwrap().unwrap();
                assert!((got - 4.0).abs() < 1e-6, "{order:?} after {found:?}: {got}");
            }
        }
    }

    /// A cubic pcurve `(u, v)` over `[0, 1]`, `v` its parameter, `u` from its controls.
    pub(super) fn pcurve(u: [f64; 4]) -> Curve2 {
        pcurve_through([
            [u[0], 0.0],
            [u[1], 1.0 / 3.0],
            [u[2], 2.0 / 3.0],
            [u[3], 1.0],
        ])
    }

    /// A cubic pcurve over `[0, 1]` with the control points `at`.
    pub(super) fn pcurve_through(at: [[f64; 2]; 4]) -> Curve2 {
        let knots =
            scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        Curve2::Nurbs(std::sync::Arc::new(
            scx_nurbs::NurbsCurve::new(knots, at.to_vec(), None).unwrap(),
        ))
    }

    /// Row `PF5771` (t2 1218zzIL): a graphed candidate is decided only by its own read
    /// crossing. Read and kept, nothing is outstanding; read and withdrawn, or never read, it
    /// is, while a competing edge's crossing is read and kept (that edge winning the leave does
    /// not settle the graphed one).
    #[test]
    fn a_graphed_candidate_is_outstanding_until_its_own_crossing_is_read() {
        let mut g = super::GraphReads::default();
        assert_eq!(g.outstanding(), None);
        g.graph(2);
        assert_eq!(g.outstanding(), Some(2));
        g.read(2);
        assert_eq!(g.outstanding(), None);
        // withdrawn: outstanding again
        g.withdraw(2);
        assert_eq!(g.outstanding(), Some(2));
        // a competing graphed edge read and kept does not settle edge 2
        g.graph(5);
        g.read(5);
        assert_eq!(g.outstanding(), Some(2));
        // withdrawing another edge leaves edge 5's read
        g.read(2);
        g.withdraw(7);
        assert_eq!(g.outstanding(), None);
        g.withdraw(5);
        assert_eq!(g.outstanding(), Some(5));
    }

    /// The quadratic pcurve with `u` controls `u` at `v` 0, 1/2 and 1, on [0, 1].
    pub(super) fn pcurve_quadratic(u: [f64; 3]) -> Curve2 {
        let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[u[0], 0.0], [u[1], 0.5], [u[2], 1.0]];
        Curve2::Nurbs(std::sync::Arc::new(
            scx_nurbs::NurbsCurve::new(knots, pts, None).unwrap(),
        ))
    }

    /// Row `PF5771` (t2 1218zzGM, Prove): the pcurve `u = w (3v^2 - 2v^3)` (controls `u` 0, 0,
    /// w, w) and the rail `(w (1.25 t - 0.125), t)`, `w` 1e-6: the rail's ends are on either
    /// side of the band and its `u` rises at a constant rate, yet it crosses the pcurve three
    /// times, at 0.1464, 0.5 and 0.8536. The band read its crossing at 0.5, unique by the
    /// rail's own slope; read on the graph, the first crossing from either end is isolated,
    /// and the middle one is never taken.
    #[test]
    fn a_rail_crossing_a_near_iso_pcurve_three_times_is_read_at_its_first_crossing() {
        let w = 1e-6;
        let band = iso::Band::of(&pcurve([0.0, 0.0, w, w]), [0.0, 1.0]).unwrap();
        assert_eq!(band.axis, 0);
        let mut budget = Budget::unlimited();
        let rail_u = |t: Ivl| Ivl::from(w) * (Ivl::from(1.25) * t - Ivl::from(0.125));
        let at = |t: f64, b2: &mut Budget| {
            let g = band
                .value_over(rail_u(Ivl::from(t)), Ivl::from(t), b2)
                .unwrap();
            Ok::<_, ()>(g.and_then(|g| {
                if g.lo > 0.0 {
                    Some(true)
                } else if g.hi < 0.0 {
                    Some(false)
                } else {
                    None
                }
            }))
        };
        let over = |[a, b]: [f64; 2], b2: &mut Budget| {
            let (u, v) = (rail_u(Ivl::new(a, b)), Ivl::new(a, b));
            let g = band.value_over(u, v, b2).unwrap();
            let d = band
                .slope_over([u, v], [Ivl::from(1.25 * w), Ivl::from(1.0)], b2)
                .unwrap();
            Ok::<_, ()>(g.zip(d))
        };
        let roots = [0.146_446_609_4, 0.5, 0.853_553_390_6];
        let holds = |w: [f64; 2], t: f64| w[0] <= t + 1e-9 && t - 1e-9 <= w[1];
        let (up, _) = first_root([0.01, 0.99], 256, &mut budget, at, over)
            .unwrap()
            .unwrap();
        assert!(holds(up, roots[0]) && !holds(up, roots[1]), "{up:?}");
        let (down, _) = first_root([0.99, 0.01], 256, &mut budget, at, over)
            .unwrap()
            .unwrap();
        assert!(holds(down, roots[2]) && !holds(down, roots[1]), "{down:?}");
        // the hull of the pcurve's `u` alone: both ends outside it, opposite sides, as the
        // old read took it
        let ends = [rail_u(Ivl::from(0.01)), rail_u(Ivl::from(0.99))];
        assert!(ends[0].hi < 0.0 && ends[1].lo > w);
    }

    /// t2 1245C point 1: a chamfer held 1 along a plate and a wall that bends with its edge, and
    /// the stored cubic between two of its knots, read inward at both ends as a window's are
    /// ([`super::Leaver::window_slope`]). At both ends the rails cross the plate at ten times the
    /// span's mean rate, so the cubic goes out, turns back and goes out again: a line half way is
    /// left, come back over and left. Walked either way by the sweep a leave reads, each crossing is
    /// found, nearest first.
    ///
    /// The last two spans are far shorter than the differences' step, the last a few last places
    /// of `t` long. The edge cannot turn back so soon, only the stored cubic does, by its
    /// differences' error: there the first crossing is found alone, and the farther ones, where the
    /// exact feet's box does not follow the cubic, may stay undecided (a leave refuses).
    #[test]
    fn a_stored_span_that_leaves_and_comes_back_is_read_at_each_crossing() {
        use scx_curve::{Curve, Line2};
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        use scx_num::vector2d::Vec2;
        use scx_nurbs::{Approach, KnotVector, NurbsCurve};
        use scx_nurbs_surface::{Net, NurbsSurface};
        use scx_surface::blend::{Blend, Section, Side, Size, Support};
        use scx_surface::{Plane, Surface};
        use std::sync::Arc;
        // the differences' step at the span, `2^-20 (1 + t)`
        let (t0, step) = (2_097_152.0, 2.000_000_953_674_316_4);
        // the span's length in steps, and the edge's `y = scale (p s + q s^3 + w s^5)` over `s`,
        // steps from the span's middle. In the first three the differences are the edge's own
        // rates at the span's ends (their error there is none), so the edge itself turns back
        let spans = [
            (1.0, 1e-4, [-17.0 / 40.0, 2.4, -1.2], true),
            (
                0.25,
                2e-6,
                [-787.0 / 2240.0, 1014.0 / 35.0, -192.0 / 35.0],
                true,
            ),
            (
                0.0625,
                1e-8,
                [-5209.0 / 14880.0, 214_336.0 / 465.0, -32_768.0 / 465.0],
                true,
            ),
            (fmath::powi(2.0, -12), 1e-3, [0.1, -0.45, 0.0], false),
            (fmath::powi(2.0, -29), 1e-3, [0.1, -0.45, 0.0], false),
        ];
        for (r, scale, [p, q, w], turns) in spans {
            let y = |s: f64| scale * s * (p + s * s * (q + s * s * w));
            let dy = |s: f64| scale * (p + s * s * (3.0 * q + s * s * 5.0 * w));
            // its Bezier points over `s` in -2..2
            let sums = [
                [-5.0, -10.0, -1.0],
                [-3.0, 2.0, 1.0],
                [-1.0, 2.0, -1.0],
                [1.0, -2.0, 1.0],
                [3.0, -2.0, -1.0],
                [5.0, 10.0, 1.0],
            ];
            let pts = sums.map(|[one, three, five]| {
                let y = 0.4 * p * one + 0.8 * q * three + 32.0 * w * five;
                [0.4 * one, scale * y]
            });
            let h = 2.0 * r;
            let mid = t0 + 0.5 * h;
            let knots = [[mid - 2.0 * step; 6], [mid + 2.0 * step; 6]].concat();
            let knots = KnotVector::new(5, knots).unwrap();
            let spine = pts.iter().map(|&[x, y]| [x, y, 0.0]).collect();
            let spine = NurbsCurve::new(knots.clone(), spine, None).unwrap();
            let net = pts.iter().flat_map(|&[x, y]| [0.0, 4.0].map(|z| [x, y, z]));
            let net = Net::new(6, 2, net.collect()).unwrap();
            let up = KnotVector::new(1, vec![0.0, 0.0, 4.0, 4.0]).unwrap();
            let wall = Surface::Nurbs(Arc::new(NurbsSurface::new(knots, up, net, None).unwrap()));
            let plate = Surface::Plane(Plane::new(Frame::WORLD));
            let rail = Curve2::Line(Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap());
            let blend = Blend::new(
                [plate, wall].map(|s| Support::new(Arc::new(s), Side::Front, rail.clone())),
                Curve::Nurbs(Arc::new(spine)),
                Size::Chords([Length::from_mm(1.0); 2]),
                Section::Chord,
            )
            .unwrap();
            assert!(blend.held_along());
            let knot = |t: f64, inward: Approach| {
                let s = (t - mid) / step;
                // the plate's foot stands off the edge, square to it, on the wall's front
                let off = 1.0 / fmath::hypot(1.0, dy(s));
                let foot = Point2::new(s + off * dy(s), y(s) - off);
                let s = blend.station_from(t, [foot, Point2::new(t, 1.0)]).unwrap();
                blend.rail_knot_sampled_at_end(&s, inward).unwrap()
            };
            let span = [t0, t0 + h];
            let (a, b) = (
                knot(span[0], Approach::Above),
                knot(span[1], Approach::Below),
            );
            let rail = [
                a.ahead(0.0)[0],
                a.ahead(h / 3.0)[0],
                b.ahead(-h / 3.0)[0],
                b.ahead(0.0)[0],
            ];
            let line = 0.5 * (rail[0].y + rail[3].y);
            let off = |t: f64| seed_on(span, [rail; 2], t)[0].y - line;
            // it is over the line and back
            let quarters = [0.0, 0.25, 0.75, 1.0].map(|k| off(t0 + k * h) > 0.0);
            assert_eq!(quarters, [false, true, false, true], "{r}");
            let sign = |t: f64, _: &mut Budget| {
                let g = off(t);
                Ok::<_, ()>((g != 0.0).then_some(g > 0.0))
            };
            let over = |sub: [f64; 2], _: &mut Budget| {
                let sweep = blend.rail_sweep_sampled(&a, &b, sub).map(|s| s[0]);
                Ok::<_, ()>(sweep.map(|s| (s.uv()[1] - Ivl::from(line), s.slope()[1])))
            };
            let mut budget = Budget::unlimited();
            for [from, to] in [span, [span[1], span[0]]] {
                let far = |w: [f64; 2]| if from < to { w[1] } else { w[0] };
                let (mut found, mut near) = (Vec::new(), from);
                while let Some((w, _)) =
                    first_root([near, to], 256, &mut budget, sign, over).unwrap()
                {
                    found.push(w);
                    near = far(w);
                }
                assert!(
                    found.len() == 3 || (!turns && !found.is_empty()),
                    "{r}: {found:?}"
                );
                // the first alone: its window ends short of the second, at the middle
                let first = far(found[0]);
                assert!(
                    (first - from).abs() <= 0.5 * h,
                    "{r}: {found:?} from {from}"
                );
            }
        }
    }

    /// Row `PF5771` (t2 1218zzFY): a window's outside end widened past the march's bracket
    /// with every sign decided, whose sign then turns undecided, stays within the limit:
    /// before, the next round took the unbounded arm and read a farther crossing.
    #[test]
    fn an_outside_end_widened_past_the_bracket_stays_within_its_limit_once_undecided() {
        let limit = |t: f64| Some(t.min(1.0));
        // never widened past the bracket: an undecided end widens as asked
        assert_eq!(outside_next(true, false, 5.0, limit), Some(5.0));
        // every sign decided: held by the limit
        assert_eq!(outside_next(false, false, 5.0, limit), Some(1.0));
        // then undecided: still held, the farther crossing at 5 not read
        assert_eq!(outside_next(true, true, 5.0, limit), Some(1.0));
        assert_eq!(outside_next(true, true, 5.0, |_| None), None);
    }
}
