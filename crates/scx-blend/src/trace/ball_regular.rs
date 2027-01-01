// Written for solidcorex. Apache-2.0.
//! The rolling ball's regularity along its edge, judged before the trace (row `PF1292`; the
//! pin's `ball_is_regular_scan`, `ball_regular.rs`, which `refuse_irregular_balls` asks of
//! every blend).
//!
//! The ball is judged at the middles of [`STEPS`] equal steps of the edge's parameter, each
//! station by the pin's `judge_ball_at`:
//!
//! 1. each face encloses the centre's offset off it, `1 - d k > -FOCAL` with `k` the face's
//!    largest curvature toward the centre ([`curvature_toward`]); else the station is
//!    [`Check::NotEnclosed`];
//! 2. for a ball (one constant radius), where both faces enclose it by more than the focal
//!    margin and its feet are apart, every point of its section is progressive
//!    ([`Blend::progress`]: over the feet, and over the arc for a circular section); else
//!    [`Check::Regressive`]: the balls' envelope folds back on itself.
//!
//! Where a station fails, the size that works is named: for unequal offsets (no ball) the
//! face's least radius of curvature there; for a ball its largest regular radius at that
//! station, halved from its own and then bisected [`BISECTIONS`] times (taking the face's
//! radius of curvature at the last regular radius where the face did not enclose it), least
//! over the failing stations, then minimized along the edge about the worst one: bracketed by
//! doubling steps either way while the limit stays under the ball's radius, then by golden
//! section ([`refine`]).
//!
//! Each station is judged at Newton's section there, unproved, as the pin judges its `f64`
//! section (row `PF2500`): whether a station is judged does not hang on Krawczyk's proof of
//! its root. A station whose section is not found is not judged (the pin's `Unjudged`), and
//! proves nothing. A varying law's balls are judged by [`Blend::balls_fold`] instead. Where the
//! trace's own first station is not found the scan adds nothing: the march refuses that
//! station as before (a ball wider than a face by its definition, else the station itself).
//!
//! Judged: one ball, a constant radius (the pin's `rolls_a_ball` reads the radii only): a
//! round, or a chamfer of equal offsets, whose chord section is judged over its feet alone;
//! and unequal offsets (a chamfer's: the pin's constant-radius solver of two radii, judged by
//! check 1 alone). The pin makes every chamfer that solver, its offsets fixed at the wedge it
//! measures once. Setbacks held at every station and a constant chord width roll a ball whose
//! radius follows the wedge along the edge, which no fixed offsets of the pin's are: they are
//! not judged here (the pin would judge a ball scx does not roll).
//!
//! Where every station is regular, each margin's least between the stations about its least
//! one is found by golden section and judged the same way. Where the section moves rigidly
//! along the edge ([`moves_rigidly`]) every section is the same, and the trace's first
//! station alone is judged (`// perf:` below).
//!
//! Sampled: both refusals are read in `f64` at stations, as the pin reads them
//! ([`TraceError::basis`]: `TooTight` owes [`Owed::BallNotEnclosed`], `BallFolds` owes
//! [`Owed::BallsFold`]). A ball found regular is not claimed regular here: the trace proves
//! its own run.
//!
//! Decided from the geometry before the trace; nothing here is retried. Two planes meet in a
//! straight edge, along which the ball's section moves rigidly and every station is the same
//! regular one: such a blend is not scanned (`// perf:` below).
//!
//! A ball is then judged where the wedge between its faces dips along the edge (the pin's
//! `dip_pass`, #3459, [`dip_pass`]): a cross hole's opening at its thin wall, where the ball
//! can fold over a stretch narrower than the stations' spacing, and past the radius where its
//! contacts' offsets touch no section is found there at all, so the stations see nothing. The
//! dips are found from the faces' normals on the edge alone, at the same 32 stations; at each
//! dip's least wedge the ball's largest regular radius is climbed to and bisected
//! ([`dip_limit`]). A section moved rigidly along the edge, or one on two planes, keeps one
//! wedge and has no dip.
//!
//! Where a face does not enclose the ball, the trace caps the size named by the open zone of a
//! face as wide as the ball along part of the edge only (the pin's `refuse_irregular_balls`,
//! #2652; `closed::still::open_zone`), its least radius there less the fit margin; that
//! radius unadjusted caps the geometry's limit kept beside it (`TooTight::below`). Uncapped,
//! the size named is the radius that works less the fit margin where the zone read at that
//! radius is open (row PF5595, the pin's `p3.rs`), else that radius.

use std::collections::BTreeMap;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
#[cfg(doc)]
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::math::EFF_ZERO;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Blend, FeetNear, RailSpan, Section, Size};
use scx_surface::{Surface, SurfaceError};

use super::{ABOVE, FOCAL, SETTLED, Tracer, curvature_toward, round_of};
use crate::TraceError;

/// The pin's `STEPS`: the stations of the scan along the edge.
const STEPS: usize = 32;

/// The pin's `lBisections`: the bisections of a station's largest regular radius, and half
/// the golden-section steps of its least along the edge.
const BISECTIONS: usize = 40;

/// The pin's `1.0e-6 * radius`: the trial radius is halved down to this share of the ball's.
const HALVING_FLOOR: f64 = 1e-6;

/// The first check of a station that fails (the pin's `BallCheck`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Check {
    /// No section found, a face with no normal, or a jet not had: not judged.
    Unjudged,
    /// Every check passes.
    Regular,
    /// A face curves tighter than the centre's offset off it (`1 - d k < -FOCAL`).
    NotEnclosed,
    /// A point of the ball's section is not progressive: the envelope folds.
    Regressive,
}

/// A station as judged (the pin's `BallStation`).
#[derive(Debug, Clone, Copy)]
struct Judged {
    check: Check,
    /// The offset judged: the ball's radius, or the offset of the face that encloses least.
    radius: f64,
    /// The face (0 or 1) that encloses least.
    face: usize,
    /// The least over the faces of `1 / k` (infinite where neither curves toward the centre).
    fits: f64,
    /// The least over the faces of `1 - d k` (infinite: not judged).
    enclosed: f64,
    /// The least progress over the section, over `|c'|^2` (infinite: not judged).
    progress: f64,
}

impl Judged {
    /// The pin's `regular` for a station judged at the blend's own size: unjudged counts.
    fn regular(&self) -> bool {
        matches!(self.check, Check::Regular | Check::Unjudged)
    }

    /// Its margin `m` (0: enclosed, 1: progress), as low as it gets where it fails.
    fn margin(&self, m: usize) -> f64 {
        if !self.regular() {
            return f64::NEG_INFINITY;
        }
        if m == 0 { self.enclosed } else { self.progress }
    }
}

/// What the scan that found a ball regular looked at. It says nothing of a dip narrower than its stations
/// are apart, nor of a station whose section it did not find: past a pole of a face the foot is on the far
/// side in the chart, and Newton started from the edge's own point does not come round (row `PF12538`: a
/// rim beside the pole of its ball, where the ball folds). The march has both, its feet and stations as
/// close as the centre's curve bends: the run is judged there once more ([`piece`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Scanned {
    /// How far apart the stations were.
    step: f64,
    /// Whether one had no section.
    unread: bool,
}

/// The parts of the scan's step a run is judged at where the scan had a station with no section.
const PARTS: f64 = 4.0;

/// The dips of a run searched for their least, the lowest ones ([`piece`]).
const DIPS: usize = 3;

/// The spans walked over for a unit.
pub(super) const WALKED: usize = 64;

impl Scanned {
    /// The spans of a march, in order up the spine, that say what this scan did not see over `over`: of
    /// each stretch as long as its step the shortest, for the march steps shortest where the centre's
    /// curve bends most, and those 1, 2, 4 and so on from it in the stretch, so that a dip has stations
    /// beside it as close as it is narrow. None of a stretch where the shortest is half the step or more,
    /// the march having found nothing narrower there than the scan had. Where a station had no section,
    /// also one in each [`PARTS`]th of the step.
    fn unseen(self, spans: &[RailSpan], [lo, hi]: [f64; 2]) -> Vec<&RailSpan> {
        let length = |s: &RailSpan| {
            let [a, b] = s.t();
            b - a
        };
        let inside: Vec<&RailSpan> = (spans.iter())
            .filter(|s| {
                let [a, b] = s.t();
                a.max(lo) < b.min(hi)
            })
            .collect();
        let mut out = Vec::new();
        let mut rest = inside.as_slice();
        while let Some(first) = rest.first() {
            let from = first.t()[0];
            let n = rest.partition_point(|s| s.t()[0] < from + self.step).max(1);
            let (stretch, after) = rest.split_at(n);
            rest = after;
            let least = (stretch.iter().enumerate())
                .min_by(|a, b| length(a.1).total_cmp(&length(b.1)))
                .map_or(0, |(k, _)| k);
            let mut take = vec![false; n];
            if self.unread
                || stretch
                    .get(least)
                    .is_some_and(|s| length(s) < 0.5 * self.step)
            {
                let beside = core::iter::successors(Some(1_usize), |d| d.checked_mul(2));
                let beside = beside.take_while(|&d| d < n);
                for k in beside.flat_map(|d| [least.checked_sub(d), Some(least + d)]) {
                    if let Some(t) = k.and_then(|k| take.get_mut(k)) {
                        *t = true;
                    }
                }
                if let Some(t) = take.get_mut(least) {
                    *t = true;
                }
            }
            let mut part = 0.0;
            for (s, take) in stretch.iter().zip(take) {
                let due = self.unread && s.t()[1] - from >= part * self.step / PARTS;
                if due {
                    part = ((s.t()[1] - from) * PARTS / self.step).floor() + 1.0;
                }
                if take || due {
                    out.push(*s);
                }
            }
        }
        out
    }
}

/// What the scan names where a station fails.
pub(super) enum Irregular {
    /// A face curves tighter than the offset `offset` off it; an offset below `fits` fits.
    /// `bound`, for one constant ball: the face's least radius of curvature toward it there
    /// (the pin's `BallStation::fits`), the geometric limit the pin keeps where no radius
    /// that works is found (`refuse_irregular_balls`' `fit_open_limit`).
    NotEnclosed {
        face: usize,
        offset: f64,
        fits: f64,
        bound: Option<f64>,
    },
    /// The ball of radius `radius` folds over itself; a radius below `fits` fits (`None`:
    /// no smaller ball is regular there either).
    Folds { radius: f64, fits: Option<f64> },
}

impl Irregular {
    /// The size that works (0: none).
    fn works(&self) -> f64 {
        match *self {
            Self::NotEnclosed { fits, .. } => fits,
            Self::Folds { fits, .. } => fits.unwrap_or(0.0),
        }
    }
}

/// The station `s` of `blend` judged (the pin's `judge_ball_at`); `rolls` for one constant
/// ball, `tol` the feet's least distance apart for the progress to be judged.
fn judge(blend: &Blend, s: &FeetNear, rolls: bool, tol: f64) -> Judged {
    let mut j = Judged {
        check: Check::Unjudged,
        radius: s.offsets[0],
        face: 0,
        fits: f64::INFINITY,
        enclosed: f64::INFINITY,
        progress: f64::INFINITY,
    };
    for (k, ((support, uv), (foot, offset))) in blend
        .supports()
        .iter()
        .zip(s.uv)
        .zip(s.feet.into_iter().zip(s.offsets))
        .enumerate()
    {
        let kk = curvature_toward(support.surface(), uv, s.centre - foot);
        let margin = 1.0 - offset * kk;
        if margin < j.enclosed {
            j.enclosed = margin;
            j.face = k;
            if !rolls {
                j.radius = offset;
            }
        }
        // a face that is a round by its definition names its radius from it (as
        // `wider_than_a_face` does), not one over its curvature read from its jets
        let fits = match round_of(support.surface(), foot, tol) {
            Some((_, radius)) if kk > 0.0 && (1.0 / kk - radius).abs() <= tol => radius,
            _ => 1.0 / kk,
        };
        if kk > 0.0 && fits < j.fits {
            j.fits = fits;
        }
    }
    if !j.enclosed.is_finite() {
        return j;
    }
    if j.enclosed < -FOCAL {
        j.check = Check::NotEnclosed;
        return j;
    }
    j.check = Check::Regular;
    let [f0, f1] = s.feet;
    // a focal station, or feet that meet, judge nothing further
    if !rolls || j.enclosed <= FOCAL || !((f1 - f0).length() > tol) {
        return j;
    }
    if let Some(p) = blend.progress(s, blend.section() == Section::Circle) {
        j.progress = p;
        if !(p > 0.0) {
            j.check = Check::Regressive;
        }
    }
    j
}

/// The section of `blend` at `t` (the pin's `ball_section_at`): Newton started at
/// [`seed_at`]'s contacts. `None` where Newton finds no section, or leaves more than
/// [`SETTLED`] of `tol` of its system (not judged).
///
/// The section is Newton's, unproved, as the pin judges its `f64` section (row `PF2500`):
/// whether a scan's station is judged does not hang on Krawczyk's proof of its root, which a
/// face's tighter enclosure can make or break at a knife edge (fillets `f3e98520`). The dip
/// pass alone asks for the proof ([`proved_section_at`]).
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn section_at(
    blend: &Blend,
    t: f64,
    near: [Point2; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FeetNear>, TraceError> {
    section_seeded(blend, t, near, tol, &Drops::default(), budget, stop)
}

/// [`section_at`] with its seeds kept in `drops` (one judgement of one edge's balls,
/// [`Drops`]).
fn section_seeded(
    blend: &Blend,
    t: f64,
    near: [Point2; 2],
    tol: f64,
    drops: &Drops,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FeetNear>, TraceError> {
    let seed = seed_at(blend, t, near, drops, budget, stop)?;
    Ok(blend
        .feet_from(t, seed)
        .ok()
        .filter(|n| n.residual <= SETTLED * tol))
}

/// The seeds of one judgement of an edge's balls ([`irregular`]): [`seed_at`]'s answer for
/// each parameter of the edge and `near` it was asked for (the pin's `Seeds`,
/// `ball_regular.rs`). A ball's limit at one station asks again for each radius it tries
/// there (some 40: its halvings and bisections, [`limit_at`]), and the answer does not depend
/// on the radius: every trial ball keeps the blend's supports and spine, so the edge's point
/// dropped on each support from the same `near` is the same. A drop on a free-form support is
/// a global solve, most of such a judgement's cost
/// (`every-fillet-after-fillet-curvature-front-then-side-r3`, as the pin found). The pin keys
/// its drops by the point alone (its drop takes no start); scx's takes `near` as its start and
/// keeps it where none is found, so `near` is in the key and every answer is the one asked
/// afresh, bit for bit.
#[derive(Default)]
struct Drops(std::sync::Mutex<BTreeMap<[u64; 5], [Point2; 2]>>);

impl Drops {
    /// The key of the drop at `t` from `near`: their bits.
    fn key(t: f64, near: [Point2; 2]) -> [u64; 5] {
        let [a, b] = near;
        [
            t.to_bits(),
            a.x.to_bits(),
            a.y.to_bits(),
            b.x.to_bits(),
            b.y.to_bits(),
        ]
    }

    fn read(&self) -> std::sync::MutexGuard<'_, BTreeMap<[u64; 5], [Point2; 2]>> {
        self.0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    }
}

/// [`section_at`]'s section where Krawczyk's test proves it (its values as Newton left
/// them), for the dip pass: near the radius past which no section is found the section's
/// two contact solutions merge, and Newton settles on roots there that prove nothing (row
/// `PF2330`; scx's design, where the pin takes its `f64` section). `None` where it is not
/// proved.
///
/// # Errors
///
/// The budget's and the stop's.
fn proved_section_at(
    blend: &Blend,
    t: f64,
    near: [Point2; 2],
    drops: &Drops,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FeetNear>, TraceError> {
    let seed = seed_at(blend, t, near, drops, budget, stop)?;
    Ok(blend.station_from(t, seed).ok().map(|s| s.near()))
}

/// Newton's start for the section of `blend` at `t` (the pin's `seed_guesses`): the edge's
/// point there dropped on each support, or `near` on a support where it drops to no foot.
///
/// # Errors
///
/// The budget's and the stop's.
fn seed_at(
    blend: &Blend,
    t: f64,
    near: [Point2; 2],
    drops: &Drops,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Point2; 2], TraceError> {
    let key = Drops::key(t, near);
    if let Some(&seed) = drops.read().get(&key) {
        budget.charge(1)?;
        return Ok(seed);
    }
    let p = blend.spine().point(t);
    let mut seed = near;
    for (s, slot) in blend.supports().iter().zip(&mut seed) {
        budget.charge(1)?;
        match s.surface().invert(p, Some(*slot), None, budget, stop) {
            Ok(f) => *slot = f.foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(TraceError::Stopped),
            // no foot: the guess's contact stands
            Err(_) => {}
        }
    }
    budget.charge(1)?;
    drops.read().insert(key, seed);
    Ok(seed)
}

/// Whether the ball's section is one section moved along its edge (the pin's
/// `section_moves_rigidly`, #21435): a constant ball not continued past its faces, on two
/// analytic faces that the edge's motion carries onto themselves. A straight edge moves along
/// its line: planes along it and cylinders whose axes run along it. A circular edge turns
/// about its axis: planes square to it, and cylinders, cones, spheres and tori about it. Each
/// margin is then the same at every section, so none between the stations is lower.
fn moves_rigidly(tracer: &Tracer<'_>) -> bool {
    let blend = &tracer.blend;
    if !matches!(blend.size(), Size::Constant(_)) || tracer.past != [false; 2] {
        return false;
    }
    // a line moves along `dir`; a circle turns about the axis through `centre` along `dir`
    let (centre, dir, turns) = match blend.spine().single() {
        Some(Curve::Line(l)) => match l.direction().normalized() {
            Some(d) => (l.origin(), d.as_vec(), false),
            None => return false,
        },
        Some(Curve::Circle(c)) => (c.frame().origin(), c.frame().z().as_vec(), true),
        _ => return false,
    };
    // the axes' positions to the resolution their directions are judged to (the pin's
    // `EFF_ZERO`)
    let tol = EFF_ZERO * (1.0 + centre.to_vec().length());
    let off_axis = |p: Point3| {
        let w = p - centre;
        (w - dir * w.dot(dir)).length()
    };
    let along = |axis: Vec3| axis.cross(dir).length() <= EFF_ZERO;
    blend.supports().iter().all(|s| match (s.surface(), turns) {
        (Surface::Plane(p), false) => p.frame().z().as_vec().dot(dir).abs() <= EFF_ZERO,
        (Surface::Plane(p), true) => along(p.frame().z().as_vec()),
        (Surface::Cylinder(c), false) => along(c.frame().z().as_vec()),
        (Surface::Cylinder(c), true) => {
            along(c.frame().z().as_vec()) && off_axis(c.frame().origin()) <= tol
        }
        (Surface::Cone(c), true) => {
            along(c.frame().z().as_vec()) && off_axis(c.frame().origin()) <= tol
        }
        (Surface::Sphere(sp), true) => off_axis(sp.frame().origin()) <= tol,
        (Surface::Torus(t), true) => {
            along(t.frame().z().as_vec()) && off_axis(t.frame().origin()) <= tol
        }
        _ => false,
    })
}

/// The ball or offsets of `tracer`'s blend judged along its edge (the pin's
/// `ball_is_regular`: the scan, then for a ball the dip pass; module docs): `None` where every
/// station is regular or unjudged, else what the worst station names. `seeds` start the
/// station nearest the edge's middle `tm`; each next one starts from the last found. With it what the
/// scan of one ball looked at, where its section does not move rigidly.
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn irregular(
    tracer: &Tracer<'_>,
    tm: f64,
    seeds: [Point2; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Option<Irregular>, Option<Scanned>), TraceError> {
    let Some(rolls) = judged_as(tracer) else {
        return Ok((None, None));
    };
    // a section moved rigidly along the edge keeps its faces' wedge: no dip (below)
    let rigid = moves_rigidly(tracer);
    let drops = Drops::default();
    let (first, unread) = scan(tracer, rolls, rigid, tm, seeds, &drops, budget, stop)?;
    if !rolls || rigid {
        return Ok((first, None));
    }
    let [ta, tb] = tracer.edge_t;
    let step = (tb - ta).abs() / STEPS as f64;
    let judged = dip_pass(tracer, first, &drops, budget, stop)?;
    Ok((judged, Some(Scanned { step, unread })))
}

/// How `tracer`'s blend is judged: `Some(true)` for one ball, `Some(false)` for offsets
/// alone, `None` not judged (module docs). Two planes, which meet in a straight edge along
/// which the section moves rigidly and every station is the same regular one, are not judged
/// (`// perf:` below).
fn judged_as(tracer: &Tracer<'_>) -> Option<bool> {
    let blend = &tracer.blend;
    // one ball rolls where its radius is constant (the pin's `rolls_a_ball`, which reads the
    // radii only): a round, or a chamfer of equal offsets, whose chord section is judged over
    // its feet ([`judge`]); unequal offsets (a chamfer's, the pin's constant-radius solver of
    // two radii) roll none and are judged by their offsets alone. Setbacks held at every
    // station and a constant chord width roll a ball whose radius follows the wedge, which
    // the pin's fixed offsets at one measured wedge are not: not judged here
    let rolls = match blend.size() {
        Size::Constant(_) => true,
        Size::Offsets(_) => false,
        _ => return None,
    };
    // perf: two planes meet in a straight edge; the section moves rigidly along it and every
    // station is the same regular one, and their wedge is the same all along it (the pin
    // scans it all the same: 32 station solves and their progress series per blend, and the
    // dip pass's 32 wedges, row PF1292)
    if blend
        .supports()
        .iter()
        .all(|s| matches!(s.surface(), Surface::Plane(_)))
    {
        return None;
    }
    Some(rolls)
}

/// The pin's `ball_is_regular_scan` (module docs): the ball (`rolls`) or offsets of
/// `tracer`'s blend judged at the scan's stations; `rigid` where its section moves rigidly
/// along the edge ([`moves_rigidly`]). And whether a station had no section.
///
/// # Errors
///
/// The budget's and the stop's.
fn scan(
    tracer: &Tracer<'_>,
    rolls: bool,
    rigid: bool,
    tm: f64,
    seeds: [Point2; 2],
    drops: &Drops,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Option<Irregular>, bool), TraceError> {
    let blend = &tracer.blend;
    // the trace's own first station: where none is found the march refuses it as before
    // (a ball wider than a face by its definition, else the station), and the scan has
    // nothing to add
    budget.charge(1)?;
    let Ok(first) = blend.station_from(tm, seeds) else {
        return Ok((None, true));
    };
    // judged as every station is, at Newton's values (`section_at`)
    let first = first.near();
    // perf: a section moved rigidly along the edge is the same at every station, so the
    // first station judges them all (the pin scans its 32 stations all the same)
    if rigid {
        let at = judge(blend, &first, rolls, tracer.tol);
        let works = if at.regular() {
            return Ok((None, false));
        } else if rolls {
            limit_at(tracer, tm, &at, first.uv, drops, budget, stop)?
        } else if at.check == Check::NotEnclosed {
            at.fits
        } else {
            return Ok((None, false));
        };
        return Ok((Some(named(&at, works, rolls)), false));
    }
    let [ta, tb] = tracer.edge_t;
    let ts: Vec<f64> = (0..STEPS)
        .map(|j| ta + (tb - ta) * (j as f64 + 0.5) / STEPS as f64)
        .collect();
    // marched out from the station nearest the middle, each from the last one found
    let mid = ts
        .iter()
        .enumerate()
        .min_by(|a, b| (a.1 - tm).abs().total_cmp(&(b.1 - tm).abs()))
        .map_or(0, |(j, _)| j);
    let mut judged: Vec<Option<(Judged, [Point2; 2])>> = vec![None; STEPS];
    let mut from_mid = seeds;
    for (n, range) in [
        (mid..STEPS).collect::<Vec<_>>(),
        (0..mid).rev().collect::<Vec<_>>(),
    ]
    .into_iter()
    .enumerate()
    {
        let mut seed = if n == 0 { seeds } else { from_mid };
        for j in range {
            stop.check()?;
            let Some(&t) = ts.get(j) else { break };
            let Some(s) = section_seeded(blend, t, seed, tracer.tol, drops, budget, stop)? else {
                continue;
            };
            seed = s.uv;
            if j == mid {
                from_mid = seed;
            }
            if let Some(slot) = judged.get_mut(j) {
                *slot = Some((judge(blend, &s, rolls, tracer.tol), seed));
            }
        }
    }
    // the worst failing station: the least size that works
    let mut worst: Option<(Judged, f64, f64, [Point2; 2])> = None;
    let fail_at = |at: &Judged,
                   t: f64,
                   seed: [Point2; 2],
                   worst: &mut Option<(Judged, f64, f64, [Point2; 2])>,
                   budget: &mut Budget|
     -> Result<(), TraceError> {
        let works = if rolls {
            limit_at(tracer, t, at, seed, drops, budget, stop)?
        } else if at.check == Check::NotEnclosed {
            at.fits
        } else {
            return Ok(());
        };
        if worst.is_none_or(|(_, w, _, _)| works < w) {
            *worst = Some((*at, works, t, seed));
        }
        Ok(())
    };
    for (&t, got) in ts.iter().zip(&judged) {
        let Some((at, seed)) = got else { continue };
        if !at.regular() {
            fail_at(at, t, *seed, &mut worst, budget)?;
        }
    }
    // the trace's own first station, at `tm` from the reading's feet, is judged too: a face
    // tighter than the offset there was refused before the scan (the march's focal test),
    // and still is, wherever the scan's stations found their sections
    let at = judge(blend, &first, rolls, tracer.tol);
    if at.check == Check::NotEnclosed {
        fail_at(&at, tm, first.uv, &mut worst, budget)?;
    }
    // every station regular: each margin's least between the stations about its least one,
    // unless every section is the same one moved along the edge (pin lines 1360-1470)
    if worst.is_none() {
        let (lo_t, hi_t) = (ta.min(tb), ta.max(tb));
        for m in 0..2 {
            let least = judged
                .iter()
                .enumerate()
                .filter_map(|(j, got)| got.map(|(at, seed)| (j, at.margin(m), seed)))
                .min_by(|a, b| a.1.total_cmp(&b.1));
            let Some((j, value, seed)) = least else {
                continue;
            };
            if !value.is_finite() {
                continue;
            }
            let t_at = |j: usize, end: f64| ts.get(j).copied().unwrap_or(end);
            let (mut da, mut db) = (
                j.checked_sub(1).map_or(lo_t, |i| t_at(i, lo_t)),
                t_at(j + 1, hi_t),
            );
            let margin = |t: f64, budget: &mut Budget| -> Result<Option<Judged>, TraceError> {
                Ok(
                    section_seeded(blend, t, seed, tracer.tol, drops, budget, stop)?
                        .map(|s| judge(blend, &s, rolls, tracer.tol)),
                )
            };
            let value_of = |j: Option<Judged>| j.map_or(f64::INFINITY, |j| j.margin(m));
            let golden = 0.5 * (5.0_f64.sqrt() - 1.0);
            let mut x1 = db - golden * (db - da);
            let mut x2 = da + golden * (db - da);
            let mut s1 = margin(x1, budget)?;
            let mut s2 = margin(x2, budget)?;
            let (mut f1, mut f2) = (value_of(s1), value_of(s2));
            let mut i = 0;
            while i < BISECTIONS && f1 > f64::NEG_INFINITY && f2 > f64::NEG_INFINITY {
                stop.check()?;
                if f1 < f2 {
                    db = x2;
                    x2 = x1;
                    f2 = f1;
                    s2 = s1;
                    x1 = db - golden * (db - da);
                    s1 = margin(x1, budget)?;
                    f1 = value_of(s1);
                } else {
                    da = x1;
                    x1 = x2;
                    f1 = f2;
                    s1 = s2;
                    x2 = da + golden * (db - da);
                    s2 = margin(x2, budget)?;
                    f2 = value_of(s2);
                }
                i += 1;
            }
            let (fail_t, fail) = if f1 <= f2 { (x1, s1) } else { (x2, s2) };
            if let Some(fail) = fail.filter(|f| !f.regular()) {
                fail_at(&fail, fail_t, seed, &mut worst, budget)?;
            }
        }
    }
    let unread = judged.iter().any(Option::is_none);
    let Some((at, mut works, t, seed)) = worst else {
        return Ok((None, unread));
    };
    if rolls && works > 0.0 {
        works = works.min(refine(tracer, at.radius, t, seed, drops, budget, stop)?);
    }
    Ok((Some(named(&at, works, rolls)), unread))
}

/// The refusal of the failing station `at`, whose size `works` works; `rolls` for one
/// constant ball, whose face's least radius of curvature is kept as its bound.
fn named(at: &Judged, works: f64, rolls: bool) -> Irregular {
    match at.check {
        Check::Regressive => Irregular::Folds {
            radius: at.radius,
            fits: (works > 0.0).then_some(works),
        },
        _ => Irregular::NotEnclosed {
            face: at.face,
            offset: at.radius,
            fits: works,
            bound: (rolls
                && at.check == Check::NotEnclosed
                && at.fits.is_finite()
                && at.fits > 0.0)
                .then_some(at.fits),
        },
    }
}

/// The pin's `regular_at` at a trial radius: whether the ball of radius `radius` is regular
/// at `t` (a section not found is not one that works), and the station judged.
fn regular_at(
    tracer: &Tracer<'_>,
    t: f64,
    radius: f64,
    seed: [Point2; 2],
    drops: &Drops,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(bool, Option<Judged>), TraceError> {
    budget.charge(1)?;
    let blend = &tracer.blend;
    let Ok(trial) = Blend::new(
        blend.supports().clone(),
        blend.spine().clone(),
        Size::Constant(Length::from_mm(radius)),
        blend.section(),
    ) else {
        return Ok((false, None));
    };
    let Some(s) = section_seeded(&trial, t, seed, tracer.tol, drops, budget, stop)? else {
        return Ok((false, None));
    };
    let j = judge(&trial, &s, true, tracer.tol);
    Ok((j.regular(), Some(j)))
}

/// A ball's largest regular radius at the station `t` judged `at` at its own radius (the pin's
/// `limit_at`): its own where regular; else halved from half of it until regular (down to
/// [`HALVING_FLOOR`] of it, else 0), then bisected [`BISECTIONS`] times; where the face did
/// not enclose the ball, the face's radius of curvature at the last regular radius.
fn limit_at(
    tracer: &Tracer<'_>,
    t: f64,
    at: &Judged,
    seed: [Point2; 2],
    drops: &Drops,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, TraceError> {
    let radius = at.radius;
    if at.regular() {
        return Ok(radius);
    }
    let (mut lo, mut hi) = (0.0, radius);
    let mut s_lo: Option<Judged> = None;
    let mut tr = 0.5 * radius;
    while tr > HALVING_FLOOR * radius {
        stop.check()?;
        let (ok, st) = regular_at(tracer, t, tr, seed, drops, budget, stop)?;
        if ok {
            lo = tr;
            s_lo = st;
            break;
        }
        hi = tr;
        tr *= 0.5;
    }
    let mut i = 0;
    while i < BISECTIONS && lo > 0.0 {
        stop.check()?;
        let mid = 0.5 * (lo + hi);
        let (ok, st) = regular_at(tracer, t, mid, seed, drops, budget, stop)?;
        if ok {
            lo = mid;
            s_lo = st;
        } else {
            hi = mid;
        }
        i += 1;
    }
    if lo > 0.0
        && at.check == Check::NotEnclosed
        && let Some(s) = s_lo.filter(|s| s.fits.is_finite())
    {
        lo = s.fits;
    }
    Ok(lo)
}

/// The least of a ball's limit ([`limit_at`]) along the edge about the worst station `worst`
/// (the pin's `refine`): bracketed by steps doubling from a 64th of a station's spacing either
/// way (24 at most) while the limit stays under the ball's radius `own`, clamped to an open
/// edge's ends and wrapped round a closed one; then minimized by golden section, twice
/// [`BISECTIONS`] steps. Infinite where nothing below `own` is read.
fn refine(
    tracer: &Tracer<'_>,
    own: f64,
    worst: f64,
    seed: [Point2; 2],
    drops: &Drops,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, TraceError> {
    let [ta, tb] = tracer.edge_t;
    let (lo_t, hi_t) = (ta.min(tb), ta.max(tb));
    let length = hi_t - lo_t;
    if !(length > 0.0) {
        return Ok(f64::INFINITY);
    }
    let closed = edge_closed(tracer);
    let wrap = |t: f64| -> f64 {
        if !closed {
            return t.clamp(lo_t, hi_t);
        }
        lo_t + (t - lo_t).rem_euclid(length)
    };
    let limit = |t: f64, budget: &mut Budget| -> Result<f64, TraceError> {
        let t = wrap(t);
        let Some(s) = section_seeded(&tracer.blend, t, seed, tracer.tol, drops, budget, stop)?
        else {
            return Ok(f64::INFINITY);
        };
        let at = judge(&tracer.blend, &s, true, tracer.tol);
        limit_at(tracer, t, &at, s.uv, drops, budget, stop)
    };
    let (mut da, mut db) = (worst, worst);
    for side in [-1.0, 1.0] {
        let mut step = length / (64.0 * STEPS as f64);
        for _ in 0..24 {
            let next = worst + side * step;
            let end = if side < 0.0 { &mut da } else { &mut db };
            if !closed && (next < lo_t || next > hi_t) {
                *end = if side < 0.0 { lo_t } else { hi_t };
                break;
            }
            *end = next;
            if !(limit(next, budget)? < own) {
                break;
            }
            step *= 2.0;
        }
    }
    let golden = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut x1 = db - golden * (db - da);
    let mut x2 = da + golden * (db - da);
    let mut f1 = limit(x1, budget)?;
    let mut f2 = limit(x2, budget)?;
    for _ in 0..2 * BISECTIONS {
        stop.check()?;
        if f1 < f2 {
            db = x2;
            x2 = x1;
            f2 = f1;
            x1 = db - golden * (db - da);
            f1 = limit(x1, budget)?;
        } else {
            da = x1;
            x1 = x2;
            f1 = f2;
            x2 = da + golden * (db - da);
            f2 = limit(x2, budget)?;
        }
    }
    let least = f1.min(f2);
    Ok(if least > 0.0 { least } else { f64::INFINITY })
}

/// Whether `tracer`'s edge is closed: one vertex at both its ends, on a curve.
fn edge_closed(tracer: &Tracer<'_>) -> bool {
    let closed = tracer.edge.is_closed(tracer.body);
    closed.is_ok_and(|c| c) && tracer.edge.curve(tracer.body).is_ok()
}

/// The shares of itself a trial radius is stepped down by from a ball that folds, the first and the most
/// ([`Piece::limit`]): beside a pole of a face a foot goes far in the chart over a small step (row
/// `PF12538`), and Newton started from the last ball's feet does not follow it over a long one.
const STEP_DOWN: [f64; 2] = [1.0 / 1024.0, 0.05];

/// The steps down at most, to a twentieth of the ball's radius.
const STEPS_DOWN: usize = 70;

/// A piece rolled on past a seam as its ball is judged ([`piece`]).
struct Piece<'a> {
    blend: &'a Blend,
    radius: f64,
    tol: f64,
}

impl Piece<'_> {
    /// The ball of `blend` judged at `t` from the feet `seed`, with its feet: `None` where no
    /// section settles there.
    fn judged(
        &self,
        blend: &Blend,
        t: f64,
        seed: [Point2; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Judged, [Point2; 2])>, TraceError> {
        stop.check()?;
        budget.charge(1)?;
        Ok(blend
            .feet_from(t, seed)
            .ok()
            .filter(|s| s.residual <= SETTLED * self.tol)
            .map(|s| (judge(blend, &s, true, self.tol), s.uv)))
    }

    /// The largest radius whose ball does not fold at `t`, `seed` the feet of the ball that
    /// does: stepped down from it, each ball's feet the next one's start, by steps that double, then
    /// bisected. 0 where none is found, or a ball on the way has no section.
    fn limit(
        &self,
        t: f64,
        mut seed: [Point2; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, TraceError> {
        let trial = |radius: f64, seed, budget: &mut Budget| {
            let Ok(b) = Blend::new(
                self.blend.supports().clone(),
                self.blend.spine().clone(),
                Size::Constant(Length::from_mm(radius)),
                self.blend.section(),
            ) else {
                return Ok(None);
            };
            self.judged(&b, t, seed, budget, stop)
        };
        let (mut lo, mut hi) = (0.0, self.radius);
        let [mut step, most] = STEP_DOWN;
        for _ in 0..STEPS_DOWN {
            let next = hi * (1.0 - step);
            let Some((at, uv)) = trial(next, seed, budget)? else {
                return Ok(0.0);
            };
            seed = uv;
            if at.regular() {
                lo = next;
                break;
            }
            hi = next;
            step = most.min(2.0 * step);
        }
        if lo == 0.0 {
            return Ok(0.0);
        }
        for _ in 0..BISECTIONS {
            let mid = 0.5 * (lo + hi);
            match trial(mid, seed, budget)? {
                Some((at, uv)) if at.regular() => (lo, seed) = (mid, uv),
                _ => hi = mid,
            }
        }
        Ok(lo)
    }
}

/// The least of `f` between `a` and `b` by golden section, in [`DIP_STEPS`] steps: where, and
/// its value. Left once `done` holds of a value.
fn least_between(
    [mut a, mut b]: [f64; 2],
    done: impl Fn(f64) -> bool,
    mut f: impl FnMut(f64) -> Result<f64, TraceError>,
) -> Result<(f64, f64), TraceError> {
    let golden = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut x = [b - golden * (b - a), a + golden * (b - a)];
    let mut y = [f(x[0])?, f(x[1])?];
    for _ in 0..DIP_STEPS {
        if y.into_iter().any(&done) {
            break;
        }
        if y[0] < y[1] {
            b = x[1];
            x = [b - golden * (b - a), x[0]];
            y = [f(x[0])?, y[0]];
        } else {
            a = x[0];
            x = [x[1], a + golden * (b - a)];
            y = [y[1], f(x[1])?];
        }
    }
    let [x0, x1] = x;
    let [y0, y1] = y;
    Ok(if y0 <= y1 { (x0, y0) } else { (x1, y1) })
}

/// The ball of a piece rolled on past a seam judged along it, `over` the stretch both its rails
/// run on (row `PF10674`): [`Irregular::Folds`] where it folds over itself. The scan above
/// judges the ball on the edge's own two faces; on the face it rolls onto, the centre runs on
/// another curve, which may turn more tightly than the ball is wide where the first does not. A
/// foot round of 24 of a pipe of radius 12 on a drum of radius 50 folds so on the drum's rounded
/// rim (radius 6), and is regular along the whole foot.
///
/// The ball is read at the ends and the middle of the piece's spans, from the marched feet, and
/// each least progress between two of them is found by golden section. The size named is one
/// that does not fold at the worst place on the piece's own faces, no maximum: a smaller ball's
/// piece is another one.
///
/// Sampled, as the scan is: [`Owed::BallsFold`] is the basis of the refusal, and a ball found
/// regular is not claimed to be. A dip narrower than the stations can be missed, and a section
/// that does not settle is not read. Judged for one constant radius, as there; a law's piece is
/// not (row `PF10677`).
///
/// The run on the edge's own faces is judged so too (row `PF12538`), on the spans alone that say what the
/// scan before the march did not see (`scanned`, [`Scanned::unseen`]), and of its dips the [`DIPS`]
/// lowest are searched: a proved march has spans by the thousand, and as many dips of rounding alone.
///
/// perf: three sections a span and some 27 more a dip, each a Newton step or two from the marched
/// feet, on a piece rolled on over a seam. On a run some ten sections and more, by the logarithm of its
/// spans, for each of the scan's steps where its spans are short, and [`DIPS`] such searches.
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn piece(
    blend: &Blend,
    spans: &[RailSpan],
    (over, scanned): ([f64; 2], Option<Scanned>),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Irregular>, TraceError> {
    let Size::Constant(radius) = blend.size() else {
        return Ok(None);
    };
    let radius = radius.mm();
    let p = Piece { blend, radius, tol };
    let [lo, hi] = over;
    let looked: Vec<&RailSpan> = match scanned {
        Some(scanned) => {
            stop.check()?;
            budget.charge(spans.len().div_ceil(WALKED) as u64)?;
            scanned.unseen(spans, over)
        }
        None => spans.iter().collect(),
    };
    let mut read: Vec<(f64, f64, [Point2; 2])> = Vec::with_capacity(2 * looked.len() + 1);
    for s in looked {
        let [a, b] = s.t();
        let (from, to) = (a.max(lo), b.min(hi));
        if !(from < to) {
            continue;
        }
        for t in [from, 0.5 * (from + to), to] {
            if read.last().is_some_and(|r| r.0 >= t) {
                continue;
            }
            let w = (t - a) / (b - a);
            let seed = s.controls().map(|c| cubic(c, w));
            if let Some((at, uv)) = p.judged(blend, t, seed, budget, stop)? {
                read.push((t, at.progress, uv));
            }
        }
    }
    // the least progress: at a station, or between the two beside one lower than both
    let mut folds: Vec<(f64, [Point2; 2])> = Vec::new();
    let mut dips: Vec<(f64, usize)> = Vec::new();
    for (i, &(t, y, uv)) in read.iter().enumerate() {
        if y <= 0.0 {
            folds.push((t, uv));
            continue;
        }
        let beside = |j: Option<usize>| j.and_then(|j| read.get(j));
        let lower = |n: Option<&(f64, f64, [Point2; 2])>| n.is_none_or(|n| y <= n.1);
        if y.is_finite() && lower(beside(i.checked_sub(1))) && lower(beside(Some(i + 1))) {
            dips.push((y, i));
        }
    }
    if scanned.is_some() {
        dips.sort_by(|a, b| a.0.total_cmp(&b.0));
        // one that folds at a station is found
        dips.truncate(if folds.is_empty() { DIPS } else { 0 });
    }
    for (_, i) in dips {
        let Some(&(t, _, uv)) = read.get(i) else {
            continue;
        };
        let at = |j: Option<usize>| j.and_then(|j| read.get(j)).map_or(t, |n| n.0);
        let ends = [at(i.checked_sub(1)), at(Some(i + 1))];
        let mut at_uv = uv;
        let (at, least) = least_between(
            ends,
            |y| y <= 0.0,
            |t| {
                let got = p.judged(blend, t, at_uv, budget, stop)?;
                Ok(got.map_or(f64::INFINITY, |(j, near)| {
                    at_uv = near;
                    j.progress
                }))
            },
        )?;
        if least <= 0.0 {
            folds.push((at, at_uv));
        }
    }
    let mut worst: Option<(f64, f64, [Point2; 2])> = None;
    for (t, uv) in folds {
        let fits = p.limit(t, uv, budget, stop)?;
        if worst.is_none_or(|w| fits < w.1) {
            worst = Some((t, fits, uv));
        }
    }
    let Some((t, mut fits, uv)) = worst else {
        return Ok(None);
    };
    if fits > 0.0 {
        // the least limit between the stations about the worst one
        let from = read.iter().rev().find(|r| r.0 < t).map_or(t, |r| r.0);
        let to = read.iter().find(|r| r.0 > t).map_or(t, |r| r.0);
        let (_, least) = least_between(
            [from, to],
            |_| false,
            |t| {
                let Some((at, near)) = p.judged(blend, t, uv, budget, stop)? else {
                    return Ok(f64::INFINITY);
                };
                if at.regular() {
                    return Ok(radius);
                }
                p.limit(t, near, budget, stop)
            },
        )?;
        fits = fits.min(least);
    }
    Ok(Some(Irregular::Folds {
        radius,
        fits: (fits > 0.0).then_some(fits),
    }))
}

/// The point at `w` of the cubic of control points `c`.
fn cubic(c: [Point2; 4], w: f64) -> Point2 {
    let mix = |a: Point2, b: Point2| a + (b - a) * w;
    let [a, b, c, d] = c;
    let [ab, bc, cd] = [mix(a, b), mix(b, c), mix(c, d)];
    mix(mix(ab, bc), mix(bc, cd))
}

/// The pin's `DIP_DEPTH`: the least depth in degrees of a wedge's dip below the nearer of its
/// neighbouring peaks along the edge for it to be judged (#3459); a shallower one varies as
/// slowly as the scan's stations resolve.
const DIP_DEPTH: f64 = 1.0;

/// The pin's `DIP_STEPS`: the golden-section steps that locate a dip's least wedge, and those
/// of its least limit.
const DIP_STEPS: usize = 25;

/// The pin's `QUICK`: the quick pass's radii, as factors on the ball's, each a step of the
/// climb below the last (`0.8 = 1 / CLIMB`).
const QUICK: [f64; 3] = [1.0, 0.8, 0.64];

/// The pin's `CLIMB`: the climb's step up, as a factor on the radius.
const CLIMB: f64 = 1.25;

/// The pin's `CLIMB_STEPS`: the climb's steps up at most (from `r / 64` by [`CLIMB`] past `r`
/// takes 19).
const CLIMB_STEPS: usize = 24;

/// The pin's `HALVINGS`: the climb's halvings down from the ball's radius (`r / 2` to
/// `r / 64`).
const HALVINGS: usize = 6;

/// The pin's `DIP_BISECTIONS`: the bisections between the last regular radius and the first
/// that is not.
const DIP_BISECTIONS: usize = 24;

/// The pin's `1.0e-3` of `dip_pass`: a dip's limit replaces the scan's size that works only
/// where it is less by more than this share of it.
const DIP_LESS: f64 = 1e-3;

/// The supports' unit normals at the edge's `t`, each toward the ball (the pin's
/// `face_normals_at`): the edge's point dropped on each support (Newton started at the
/// support's rail there). `None` where a drop finds no foot, as the pin's (its `drop.success`
/// false): the dip pass then reads no wedge there, the pin's own skip (pin-shape, below).
///
/// pin-shape: a wedge not read counts as no dip (a station's skips the pass, a golden step's
/// reads no dip, a limit's keeps the ball), so a fold where no foot is found is left to the
/// scan's stations, as the pin leaves it. The scx idiom would owe the scan's `Owed` for an
/// unread wedge instead; it would refuse where the pin builds, so the pin's skip is kept.
///
/// # Errors
///
/// [`TraceError::NoFoot`] where a support has no normal at its foot (the pin's
/// `evaluate_normal` fails there and so does its op); the budget's and the stop's.
fn face_normals_at(
    tracer: &Tracer<'_>,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Vec3; 2]>, TraceError> {
    let blend = &tracer.blend;
    let p = blend.spine().point(t);
    let mut normals = [Vec3::ZERO; 2];
    for ((s, normal), face) in blend.supports().iter().zip(&mut normals).zip(tracer.faces) {
        budget.charge(1)?;
        let uv = match s
            .surface()
            .invert(p, Some(s.rail().point(t)), None, budget, stop)
        {
            Ok(f) => f.foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(TraceError::Stopped),
            Err(_) => return Ok(None),
        };
        let n = s
            .surface()
            .normal(uv, ABOVE)
            .ok_or_else(|| TraceError::NoFoot {
                edge: tracer.edge.named(),
                face,
            })?;
        *normal = n.as_vec() * s.side().sign();
    }
    Ok(Some(normals))
}

/// The wedge between the supports at the edge's `t`, in degrees: 180 less the angle between
/// their normals toward the ball (the pin's `wedge_at`). `None` where [`face_normals_at`] has
/// none.
///
/// # Errors
///
/// The budget's and the stop's.
fn wedge_at(
    tracer: &Tracer<'_>,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TraceError> {
    let Some([n0, n1]) = face_normals_at(tracer, t, budget, stop)? else {
        return Ok(None);
    };
    let cos = n0.dot(n1).clamp(-1.0, 1.0);
    Ok(Some(180.0 - fmath::acos(cos).to_degrees()))
}

/// A section of a constant ball tried at a station by the dip pass (the pin's `DipTrial`).
struct DipTrial {
    /// Found and judged [`Check::Regular`].
    good: bool,
    /// Found and judged not regular (a fold, or a face curving tighter than the ball): the
    /// station judged.
    judged_not: Option<Judged>,
    /// The ball's centre, where a section is found.
    centre: Option<Point3>,
}

/// The ball of radius `radius` tried at the edge's `t` (the pin's `dip_trial`): its section,
/// Newton started at the edge's point dropped on each support, or at `near` on a support where
/// it drops to no foot; `near` becomes this section where it is good. scx's station lies in the
/// plane square to the edge at `t` by construction, which the pin checks of its section.
///
/// # Errors
///
/// The budget's and the stop's.
fn dip_trial(
    tracer: &Tracer<'_>,
    t: f64,
    radius: f64,
    near: &mut [Point2; 2],
    drops: &Drops,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<DipTrial, TraceError> {
    let mut trial = DipTrial {
        good: false,
        judged_not: None,
        centre: None,
    };
    budget.charge(1)?;
    let blend = &tracer.blend;
    let Ok(ball) = Blend::new(
        blend.supports().clone(),
        blend.spine().clone(),
        Size::Constant(Length::from_mm(radius)),
        blend.section(),
    ) else {
        return Ok(trial);
    };
    let Some(s) = proved_section_at(&ball, t, *near, drops, budget, stop)? else {
        return Ok(trial);
    };
    let at = judge(&ball, &s, true, tracer.tol);
    trial.centre = Some(s.centre);
    match at.check {
        Check::Regular => {
            trial.good = true;
            *near = s.uv;
        }
        // a fold read in `f64` stands only where the station's series prove it (row
        // `PF2330`): near the radius past which no section is found, the section's solve
        // folds (its two contact solutions merge, the Jacobian singular), and its
        // derivatives along the edge are enclosed there to no sign at all; such a trial
        // proves nothing, as no section found proves nothing
        Check::Regressive => {
            let arc = ball.section() == Section::Circle;
            if ball.progress_below(&s, arc).is_some_and(|p| p < 0.0) {
                trial.judged_not = Some(at);
            }
        }
        Check::NotEnclosed => trial.judged_not = Some(at),
        Check::Unjudged => {}
    }
    Ok(trial)
}

/// The dip pass's limit at the edge's `t`, where the wedge is `wedge` degrees, for the ball of
/// radius `r` (the pin's `dip_limit`): `None` where the ball is fine there or nothing is
/// proved; else the largest radius below `r` whose section is regular there, with the station
/// judged just above it.
///
/// A quick pass at `r`, `0.8 r` and `0.64 r`, each section regular and its centre moving no
/// more than `3 dr / sin(wedge / 2)` from the one before: fine (in a straight wedge the centre
/// runs along the bisector, `dr / sin(wedge / 2)`; the pin's 3 is slack for the faces'
/// curvature). Otherwise a climb from below: the radius halved until a section is regular, then
/// stepped up by [`CLIMB`] (with the same centre test, which catches a solve onto another
/// branch) to the first that is not regular, then bisected [`DIP_BISECTIONS`] times. Inside the
/// bisection a section is judged only by being regular; one whose centre moves more than a whole
/// step's limit has jumped to another branch and proves nothing. The limit stands only where
/// the trial just above it was judged: no section found is never proof, and nor is a fold read
/// in `f64` that the station's enclosed series do not prove ([`Blend::progress_below`], row
/// `PF2330`; the pin takes the reading's sign).
///
/// # Errors
///
/// The budget's and the stop's.
fn dip_limit(
    tracer: &Tracer<'_>,
    t: f64,
    wedge: f64,
    r: f64,
    drops: &Drops,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Judged)>, TraceError> {
    let half = fmath::sin(0.5 * wedge.to_radians());
    if !(half > EFF_ZERO) {
        return Ok(None);
    }
    let step_limit = |from: f64, to: f64| 3.0 * (from - to).abs() / half;
    let moved = |a: Point3, b: Option<Point3>| b.map_or(f64::INFINITY, |b| a.distance(b));
    let [s0, s1] = tracer.blend.supports();
    let rails = [s0.rail().point(t), s1.rail().point(t)];
    let mut near = rails;
    let mut last: Option<(Point3, f64)> = None;
    let mut fine = true;
    for factor in QUICK {
        stop.check()?;
        let radius = r * factor;
        let trial = dip_trial(tracer, t, radius, &mut near, drops, budget, stop)?;
        let steady = last
            .is_none_or(|(centre, from)| moved(centre, trial.centre) <= step_limit(from, radius));
        let (true, true, Some(centre)) = (trial.good, steady, trial.centre) else {
            fine = false;
            break;
        };
        last = Some((centre, radius));
    }
    if fine {
        return Ok(None);
    }
    let mut near = rails;
    let mut lo = 0.0;
    let mut centre = None;
    let mut radius = 0.5 * r;
    for _ in 0..HALVINGS {
        stop.check()?;
        let trial = dip_trial(tracer, t, radius, &mut near, drops, budget, stop)?;
        if trial.good {
            lo = radius;
            centre = trial.centre;
            break;
        }
        radius *= 0.5;
    }
    let Some(mut centre) = centre.filter(|_| lo > 0.0) else {
        return Ok(None);
    };
    let mut hi = None;
    for _ in 0..CLIMB_STEPS {
        stop.check()?;
        let radius = r.min(lo * CLIMB);
        let trial = dip_trial(tracer, t, radius, &mut near, drops, budget, stop)?;
        match trial.centre {
            Some(c) if trial.good && centre.distance(c) <= step_limit(lo, radius) => {
                if radius >= r {
                    return Ok(None); // regular up to the ball's radius
                }
                lo = radius;
                centre = c;
            }
            _ => {
                hi = Some((radius, trial.judged_not));
                break;
            }
        }
    }
    let Some((mut hi, mut above)) = hi else {
        return Ok(None);
    };
    for _ in 0..DIP_BISECTIONS {
        stop.check()?;
        let mid = 0.5 * (lo + hi);
        let trial = dip_trial(tracer, t, mid, &mut near, drops, budget, stop)?;
        match trial.centre {
            Some(c) if trial.good => {
                if centre.distance(c) > step_limit(lo, lo * CLIMB) {
                    return Ok(None); // another branch
                }
                lo = mid;
                centre = c;
            }
            _ => {
                hi = mid;
                above = trial.judged_not;
            }
        }
    }
    Ok(above.filter(|_| lo < r).map(|at| (lo, at)))
}

/// The dip pass (the pin's `dip_pass`, #3459): where the wedge between the faces dips along the
/// edge (a cross hole's opening at its thin wall), the rolling ball of radius `r` can fold over
/// a stretch narrower than the scan's step, and past the radius where its two contacts' offsets
/// touch no section is found in the plane there at all, so the scan sees nothing. At each dip's
/// least wedge, located from the faces' normals on the edge alone ([`wedge_at`], [`dips`]),
/// [`dip_limit`] judges the ball; the least limit along the edge within a station of it is the
/// radius that works.
///
/// `first` is the scan's answer; it stands unless a dip's limit is less than its size that
/// works by more than [`DIP_LESS`] of it, or the scan found every station regular. Decided from
/// the geometry: nothing here is retried.
///
/// # Errors
///
/// The budget's and the stop's.
fn dip_pass(
    tracer: &Tracer<'_>,
    first: Option<Irregular>,
    drops: &Drops,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Irregular>, TraceError> {
    let Size::Constant(r) = tracer.blend.size() else {
        return Ok(first);
    };
    let r = r.mm();
    // a rail continued past its face has no face normal there (the pin's rolled edge)
    if !(r > EFF_ZERO) || tracer.past != [false; 2] {
        return Ok(first);
    }
    let [ta, tb] = tracer.edge_t;
    let (lo_t, hi_t) = (ta.min(tb), ta.max(tb));
    let length = hi_t - lo_t;
    if !(length > 0.0) {
        return Ok(first);
    }
    let closed = edge_closed(tracer);
    let t_at = |j: usize| lo_t + length * (j as f64 + 0.5) / STEPS as f64;
    let mut wedges = Vec::with_capacity(STEPS);
    for j in 0..STEPS {
        stop.check()?;
        let Some(w) = wedge_at(tracer, t_at(j), budget, stop)? else {
            return Ok(first);
        };
        wedges.push(w);
    }
    let step = length / STEPS as f64;
    let wrap = |t: f64| {
        if closed {
            lo_t + (t - lo_t).rem_euclid(length)
        } else {
            t.clamp(lo_t, hi_t)
        }
    };
    let mut result = first;
    for j in dips(&wedges, closed) {
        let (t_w, least) = golden_least(
            t_at(j) - step,
            t_at(j) + step,
            |t, budget| Ok(wedge_at(tracer, wrap(t), budget, stop)?.unwrap_or(f64::INFINITY)),
            budget,
            stop,
        )?;
        let t_w = wrap(t_w);
        let Some((works, above)) = dip_limit(tracer, t_w, least, r, drops, budget, stop)? else {
            continue;
        };
        let (lo, hi) = if closed {
            (t_w - step, t_w + step)
        } else {
            ((t_w - step).max(lo_t), (t_w + step).min(hi_t))
        };
        let (_, near_least) = golden_least(
            lo,
            hi,
            |t, budget| {
                let t = wrap(t);
                let Some(w) = wedge_at(tracer, t, budget, stop)? else {
                    return Ok(r);
                };
                Ok(dip_limit(tracer, t, w, r, drops, budget, stop)?.map_or(r, |(lo, _)| lo))
            },
            budget,
            stop,
        )?;
        let works = works.min(near_least);
        if result
            .as_ref()
            .is_none_or(|got| works < got.works() * (1.0 - DIP_LESS))
        {
            result = Some(named(&Judged { radius: r, ..above }, works, true));
        }
    }
    Ok(result)
}

/// The least of `f` over `[a, b]` by [`DIP_STEPS`] golden-section steps: where, and its value
/// (the pin's `golden_least`).
///
/// # Errors
///
/// `f`'s, and the stop's.
fn golden_least(
    a: f64,
    b: f64,
    mut f: impl FnMut(f64, &mut Budget) -> Result<f64, TraceError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, f64), TraceError> {
    let golden = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut da, mut db) = (a, b);
    let mut x1 = db - golden * (db - da);
    let mut x2 = da + golden * (db - da);
    let mut f1 = f(x1, budget)?;
    let mut f2 = f(x2, budget)?;
    for _ in 0..DIP_STEPS {
        stop.check()?;
        if f1 < f2 {
            db = x2;
            x2 = x1;
            f2 = f1;
            x1 = db - golden * (db - da);
            f1 = f(x1, budget)?;
        } else {
            da = x1;
            x1 = x2;
            f1 = f2;
            x2 = da + golden * (db - da);
            f2 = f(x2, budget)?;
        }
    }
    Ok(if f1 < f2 { (x1, f1) } else { (x2, f2) })
}

/// The stations of a dip in `wedges` (the scan's stations' wedges along an edge, `closed` or
/// not; the pin's `dips`): a local least (across the ends of a closed edge; an open edge's
/// interior only; of two equal stations the later) at least [`DIP_DEPTH`] below the nearer of
/// the peaks either side.
fn dips(wedges: &[f64], closed: bool) -> Vec<usize> {
    let n = wedges.len();
    // the station after (`up`) or before `j`, across a closed edge's ends
    let next = |j: usize, up: bool| -> Option<usize> {
        if up {
            if j + 1 < n {
                Some(j + 1)
            } else {
                closed.then_some(0)
            }
        } else if j > 0 {
            Some(j - 1)
        } else if closed {
            n.checked_sub(1)
        } else {
            None
        }
    };
    let wedge = |j: Option<usize>| j.and_then(|j| wedges.get(j)).copied();
    // the peak reached climbing from `j` one way, within one lap
    let peak = |j: usize, up: bool| -> f64 {
        let (mut i, mut most) = (j, wedge(Some(j)).unwrap_or(f64::INFINITY));
        for _ in 0..n {
            match next(i, up).and_then(|k| wedge(Some(k)).map(|v| (k, v))) {
                Some((k, v)) if v >= most => (i, most) = (k, v),
                _ => break,
            }
        }
        most
    };
    (0..n)
        .filter(|&j| {
            let (Some(here), Some(before), Some(after)) =
                (wedge(Some(j)), wedge(next(j, false)), wedge(next(j, true)))
            else {
                return false;
            };
            here <= before && here < after && peak(j, false).min(peak(j, true)) - here >= DIP_DEPTH
        })
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_curve::{Curve2, Line, Line2};
    use scx_num::frame::Frame;
    use scx_num::vector2d::Vec2;
    use scx_surface::Plane;
    use scx_surface::blend::{Side, Support};

    use super::*;

    /// The square wedge between `z = 0` and `y = 0` along the x axis, a ball of 1.
    fn wedge() -> Blend {
        let plane = |z: Vec3| {
            Arc::new(Surface::Plane(Plane::new(
                Frame::new(Point3::ORIGIN, z, Vec3::X).unwrap(),
            )))
        };
        let rail = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        Blend::new(
            [
                Support::new(plane(Vec3::Z), Side::Front, rail.clone()),
                Support::new(plane(Vec3::new(0.0, -1.0, 0.0)), Side::Back, rail),
            ],
            Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap()),
            Size::Constant(Length::from_mm(1.0)),
            Section::Circle,
        )
        .unwrap()
    }

    /// Row `PF4446`: a drop asked again of one judgement's [`Drops`] (the same parameter,
    /// the same `near`) is the one it found the first time, bit for bit, and costs one unit
    /// in place of its drops on both supports; a drop from another `near`, or of a fresh
    /// judgement, is found afresh with the same answer.
    #[test]
    fn a_drop_asked_again_is_kept_and_answered_as_found() {
        let blend = wedge();
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let near = [Point2::new(0.3, 0.2), Point2::new(0.4, -0.1)];
        let drops = Drops::default();
        let mut ask = |near: [Point2; 2], drops: &Drops| {
            let before = budget.used();
            let seed = seed_at(&blend, 0.5, near, drops, &mut budget, &stop).unwrap();
            (seed, budget.used() - before)
        };
        let (first, cost) = ask(near, &drops);
        assert!(cost >= 3, "{cost}");
        let (again, cached) = ask(near, &drops);
        assert_eq!(cached, 1);
        let bits = |s: [Point2; 2]| s.map(|p| [p.x.to_bits(), p.y.to_bits()]);
        assert_eq!(bits(again), bits(first));
        let (fresh, cost_fresh) = ask(near, &Drops::default());
        assert_eq!((bits(fresh), cost_fresh), (bits(first), cost));
        let other = [Point2::new(0.6, 0.2), Point2::new(0.4, -0.1)];
        let (_, cost_other) = ask(other, &drops);
        assert!(cost_other >= 3, "{cost_other}");
    }
}
