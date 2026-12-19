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
use scx_ssi::general::Implicit;
use scx_surface::Surface;
use scx_surface::blend::{Blend, RailError, RailKnot, RailSpan, RailSweep, Station};
use scx_surface::patch::Patch;

use crate::chain::{accuracy, curve_of};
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
    /// meeting with a side edge, [`scx_num::cert::Owed::RailEnd`]); `None` for a certified crossing.
    pub(crate) owed: Option<scx_num::cert::Owed>,
}

impl Leave {
    /// The proof the crossing owes where it was found at samples, not certified: the side
    /// edge's meeting ([`scx_num::cert::Owed::RailEnd`]), or the decision site `LeaveCross`'s
    /// Sample arm ([`scx_num::cert::Owed::LeaveCross`], row PF3955); `None` for a certified
    /// crossing.
    #[must_use]
    pub const fn owed(&self) -> Option<scx_num::cert::Owed> {
        self.owed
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
    /// test proved uniqueness on, about the edge).
    #[must_use]
    pub const fn t(&self) -> [f64; 2] {
        self.t
    }

    /// The rail's point: the certified station's foot at the middle of [`Leave::t`].
    #[must_use]
    pub const fn point(&self) -> Point3 {
        self.point
    }

    /// A certified upper bound on the distance from [`Leave::point`] to the exact crossing.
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
    /// [`Leave::bound`] plus the edge's accuracy.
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
        });
    }
    Ok(out)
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
}

/// What [`Leaver::undecided`] made of a crossing the square system left undecided.
enum Unsettled {
    /// Read across a fence or an iso line: offered as a crossing where it is one.
    Read,
    /// Not read in this pass (a curved support's smooth seam where `seams` is off).
    Passed,
    /// No reading holds it: the crossing stays undecided.
    Refused,
}

/// One candidate's certified crossing: its window, and the rail's point there with a bound
/// on its distance to the exact foot at every `t` of the window ([`Leaver::reach`]).
#[derive(Clone, Copy)]
struct Root {
    t: Ivl,
    point: Point3,
    bound: f64,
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
            edge: run.edge(),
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

/// [`leave`], with `plane` set reading a plane support's fences where nothing crossed
/// ([`leave_partway`]).
///
/// The decision site `LeaveCross` (row PF3955, Owed 214): under the run's `Proofs::Sample`
/// each crossing is narrowed as the pin's rail classification narrows it
/// (`curve_on_classify_cached`, through `classify_rail`), at the rail's feet in `f64`
/// ([`sampled`]): regula falsi inside the proved bracket for an analytic face, a fence or an
/// iso line, and Newton from those feet for a NURBS face; the leave is recorded owing the
/// site ([`Leave::owed`]). Which boundaries the rail crosses is decided as the certified arm
/// decides it (the bracket's proved signs, Krawczyk's test about Newton's root). Under Prove
/// and Defer every crossing is certified as before. The candidates, fences, seams and the
/// first along the march are the same code in both arms.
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
    let e = run.edge();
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
    let mut candidates = candidates(body, e, face_id)?;
    // the face's own sharp seams, listed after its edges onto other faces (row PF1930)
    let sharp: Vec<(usize, [(usize, f64); 2])> = seam::sharp(body, e, face_id, support.surface())
        .into_iter()
        .map(|s| {
            candidates.push(s.candidate);
            (candidates.len() - 1, s.isos)
        })
        .collect();
    let end_vertex = body
        .edge(e)
        .and_then(|x| [x.start().id(), x.end().id()].get(end).copied());
    let lv = Leaver {
        body,
        end_vertex,
        run,
        blend: run.blend(),
        j,
        face: face_id,
        surface: support.surface(),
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
    // PF1955, pt-859a93d35e74df8c)
    let mut ruled_iso: Vec<usize> = Vec::new();
    if lv.run.ruled().get(j).copied().unwrap_or(false) {
        for (k, c) in candidates.iter().enumerate() {
            let Some((axis, at)) = iso::pcurve_iso(body, face_id, c, iso::iso_of) else {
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
        lv.by_forms(&candidates, &forms, bracket, end, &mut best, budget, stop)?;
    }

    // the NURBS faces across, each by its own certified system; those it finds no sign
    // change on (row PF5771)
    let mut unchanged: Vec<usize> = Vec::new();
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
            let gauge = match (&form, seams && joins) {
                (Some(form), _) => Gauge::Form(form),
                (None, true) => {
                    match iso::iso_or_still(body, face_id, support.surface(), c, lv.continued()) {
                        Some((axis, at)) => {
                            still = iso::iso(body, face_id, support.surface(), c, lv.continued())
                                .is_none();
                            Gauge::Iso {
                                axis,
                                at: Ivl::from(at),
                            }
                        }
                        // an iso line to its fit's rounding across a smooth seam, read by its
                        // band (row PF5771)
                        None => {
                            match iso::iso_band(body, face_id, support.surface(), c, lv.continued())
                            {
                                Some((axis, at))
                                    if smooth_seam(body, c, &lv, bracket, budget, stop)? =>
                                {
                                    Gauge::Iso { axis, at }
                                }
                                _ => continue,
                            }
                        }
                    }
                }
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
                    }
                }
            }
        }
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
                    Unsettled::Refused => return Err(procedural),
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
        gap,
        onto: c.onto,
        vertex,
        smooth: fenced.contains(&k),
        slight: kinked.contains(&k),
        owed: None,
    })
}

/// Whether a rail's trace that stopped in `bracket` toward end `end` of `run` stopped partway
/// along it: the bracket wholly on the run's side of the edge's end parameter there, its outer
/// spine point farther from the spine's at that end than the trace's bound and four of the
/// edge's accuracies (row `PF1143`). A rail that leaves at or past its end vertex did not.
fn mid_run(body: &Brep, run: &Run, end: usize, [a, b]: [f64; 2]) -> Result<bool, TraceError> {
    let e = run.edge();
    let (_, [t0, t1]) = curve_of(body, e)?;
    let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    let reach = run.bound() + 4.0 * accuracy(body, edge);
    let (own, short) = if end == 0 {
        (t0, a.min(b) > t0)
    } else {
        (t1, a.max(b) < t1)
    };
    let spine = run.blend().spine();
    Ok(short && spine.point(b).distance(spine.point(own)) > reach)
}

/// The boundary edges of face `face` other than `own`, with the surface across each.
pub(crate) fn candidates(
    body: &Brep,
    own: EdgeId,
    face: FaceId,
) -> Result<Vec<Candidate<'_>>, TraceError> {
    candidates_of(body, Some(own), face)
}

/// [`candidates`], every boundary edge where `own` is `None`: the list a face's links share,
/// each passing over its own edge in it.
pub(crate) fn candidates_of(
    body: &Brep,
    own: Option<EdgeId>,
    face: FaceId,
) -> Result<Vec<Candidate<'_>>, TraceError> {
    let f = body.face(face).ok_or(TraceError::RegionUnproved { face })?;
    let mut out: Vec<Candidate<'_>> = Vec::new();
    for lp in f.loops() {
        for u in lp.uses() {
            let edge = u.edge();
            let id = edge.id();
            // an edge used twice by the face's loops has two fins on it: only then can it
            // be listed already
            let twice = edge.fins().filter(|fin| fin.face == face).nth(1).is_some();
            if Some(id) == own || (twice && out.iter().any(|c| c.edge == id)) {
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

/// Row `PF5771`: whether candidate `c`'s edge is a smooth (G1) seam at the scale of the rail's
/// offsets at the bracket's start ([`crate::chain::tangent`]).
fn smooth_seam(
    body: &Brep,
    c: &Candidate<'_>,
    lv: &Leaver<'_, '_>,
    bracket: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let scale = lv.station(bracket[0], budget)?.offsets();
    let scale = scale[0].abs().max(scale[1].abs());
    match crate::chain::tangent(body, c.edge, scale, budget, stop) {
        Ok(t) => Ok(t),
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
        Err(_) => Ok(false),
    }
}

impl<'l> Leaver<'_, 'l> {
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
            None => iso::iso_or_still(self.body, self.face, self.surface, c, self.continued()),
        };
        // a plane support's spline edge: its fence swept along the plane's normal,
        // crossed by the NURBS system (row PF2631)
        let swept = match (&form, iso) {
            (None, None) => match fence::swept(self.surface, c) {
                Some(s) => Some(s),
                None => return Ok(Unsettled::Refused),
            },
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
    /// definition ([`Run::continued`]): the face's parameters over a wider domain. Only on the
    /// run's own blend, not a piece past a knot line.
    fn continued(&self) -> bool {
        self.run.continued().get(self.j).copied().unwrap_or(false)
            && self
                .run
                .blend()
                .supports()
                .get(self.j)
                .is_some_and(|s| core::ptr::eq(s.surface(), self.surface))
    }

    /// Row `PF5771`: the spine parameter `t`, held to the rail's own span widened at either
    /// end by the accuracy of the edges across (`candidates`, the fit of the face's boundary),
    /// read along the spine there: the outside end of a window whose signs are all decided
    /// reads the rail just past where the march saw it leave the face by a fitted edge, never
    /// farther (a crossing found there is of the surface across beyond its edge, or of the
    /// next link's). `None` where there is no rail, no edge across, or the spine's speed there
    /// is not finite.
    fn past_span(&self, t: f64, candidates: &[Candidate<'_>]) -> Option<f64> {
        let &[a, b] = self.run.rails().get(self.j)?;
        let [a, b] = [a.min(b), a.max(b)];
        let acc = candidates.iter().map(|c| c.accuracy).reduce(f64::max)?;
        let (curve, _) = curve_of(self.body, self.run.edge()).ok()?;
        let reach = |at: f64, side: Approach| {
            let dt = acc / curve.jet::<1>(at, side).d[0].length();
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
            if g_out.iter().any(Option::is_none) {
                s_out = self.station(t_out - back * reach, budget)?;
                g_out = self.signs(forms, &s_out, budget)?;
            } else if let Some(t) = self.past_span(t_out - back * reach, candidates)
                && t != s_out.t()
            {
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
        for i in crossing {
            let Some(&(k, form)) = forms.get(i) else {
                continue;
            };
            let Some(c) = candidates.get(k) else { continue };
            // the Sample arm narrows the proved bracket at the rail's `f64` feet ([`sampled`])
            let root = if let Some(lic) = self.licence {
                self.root_sampled(lic, c, form, window, budget)?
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
        let Root { t: _, point, bound } = root;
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
                edge: self.run.edge(),
                boundary: c.edge,
            },
        }
    }

    fn unproved(&self) -> TraceError {
        TraceError::NoCrossing {
            edge: self.run.edge(),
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
        let Ok((_, ends)) = curve_of(self.body, self.run.edge()) else {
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
                edge: self.run.edge(),
                cause,
            })
    }

    /// The rail's knot at `s`, an end of a window read on `side` of it.
    fn knot(
        &self,
        s: &Station,
        side: Approach,
        budget: &mut Budget,
    ) -> Result<RailKnot, TraceError> {
        budget.charge(1)?;
        self.blend()
            .rail_knot(s, side)
            .map_err(|cause| TraceError::Rail {
                edge: self.run.edge(),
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
        let Some(r) = self
            .blend()
            .rail_sweep(ka, kb, sub)
            .and_then(|s| s.get(self.j).copied())
        else {
            return Ok(None);
        };
        let ([u, v], [du, dv]) = (r.uv(), r.slope());
        let form = match form {
            Gauge::Form(form) => form,
            // the foot's own parameter's rate along the rail, enclosed by the sweep
            Gauge::Iso { axis, .. } => {
                let d = if axis == 0 { du } else { dv };
                return Ok(d.is_finite().then_some((d, r)));
            }
        };
        // every piece of the support the sweep's box meets (t2 1218y)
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
        Ok(d.is_finite().then_some((d, r)))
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
            edge: self.run.edge(),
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
        Ok(Root { t, point, bound })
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
            Ok::<_, TraceError>(Root { t, point, bound })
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
                Ok(Some(Root {
                    t: a.t.hull(b.t),
                    point: a.point,
                    bound: a.bound.max(up(apart + b.bound)),
                }))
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

/// Both feet's parameters at `t` from the run's spans: the cubic of the span holding `t`
/// (or of the nearest span), the seed of a station's Newton.
fn seed(spans: &[RailSpan], t: f64) -> [Point2; 2] {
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
    let [a, b] = span.t();
    let s = if b > a { (t - a) / (b - a) } else { 0.0 };
    let r = 1.0 - s;
    span.controls().map(|[p0, p1, p2, p3]| {
        let w = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
        Point2::new(
            w[0] * p0.x + w[1] * p1.x + w[2] * p2.x + w[3] * p3.x,
            w[0] * p0.y + w[1] * p1.y + w[2] * p2.y + w[3] * p3.y,
        )
    })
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
