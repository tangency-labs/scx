// Written for solidcorex. Apache-2.0.
//! Where a curve meets a NURBS surface: a line, circle, ellipse, parabola or hyperbola
//! (research 77 §6.3, row RY2) or a NURBS curve (research 80 `BO23g`, lifting 77 Q5).
//! Certified boxes in `(u, v, t)` over the surface's Bézier patches, through
//! [`scx_algo::global_solve`] as [`crate::nurbs_invert`] is. Nothing samples a grid; only
//! the pin's coincidence check samples the curve, to refuse ([`Search::coincident`]).
//!
//! - **Coincident.** Before any search, the pin's coincidence check
//!   ([`Search::coincident`]), for a curve that is not a line (the pin answers lines by its
//!   line intersector first, so a line on the surface keeps its overlap): a curve it reads as lying on the surface is one the pin drops
//!   to the surface as a range (`Surface::global_curve_intersect`) instead of searching.
//!   [`intersect`] leaves the call undecided there, as the pin stops searching there, not
//!   walked through the floor to [`ALONG_PIECES`] (80 `BO41` as built). On a
//!   part of a tube over its seam the check is asked again with its feet held on the part's side, and
//!   a run told then is proved on the net ([`over_seam`], row `PF10413`). [`intersect_ranged`]
//!   answers it by the stretches of the curve that lie on the surface
//!   ([`Search::stretches`]: the pin's `coincident_drop`, sampled, owing
//!   [`Owed::CoincidentRange`](scx_num::cert::Owed::CoincidentRange); 80 `BO23m`). Where it
//!   finds none (a curve touching the surface at the check's samples only, PF2675), the curve
//!   is searched as any other.
//! - **In a flat patch.** A line in the plane of a patch whose net is flat within `tol` is
//!   answered by the places it passes the patch's sides in that plane ([`flat::along_flat_patch`]),
//!   before any search: the boxes below would follow it down to the floor where it crosses a
//!   side and end undecided there (research 88 `N1a`).
//! - **Cull.** Each patch's certified hull ([`Surface::hulls`]) grown by `tol` is a box; the
//!   patches form a balanced tree of them, and a node the curve's slab (a line's `t` range
//!   through the box, a conic's interval box over its range, a NURBS curve's Bézier pieces'
//!   control-hull boxes) misses is dropped with its patches. A line's range on a surviving
//!   patch is its slab through the patch's box and through the slab of the hull along the
//!   patch's normal axis; a NURBS curve's ranges are its pieces whose boxes meet the patch's,
//!   each searched apart (the pin's curve-span against Bézier-patch leaf pairs,
//!   `CsiGlobalSolver`), so no box in `t` holds a knot of the curve inside it, and the curve
//!   over a box is enclosed with its control hull there ([`Curve::enclose_derivs_over`]).
//! - **Boxes.** A box `X = U x V x T` is enclosed by the patch's polynomial
//!   ([`NurbsSurface::partials_over_piece`], about the curve's point at the middle of `T`) and
//!   the curve's interval jet. It is dropped when a component of `F = S(u, v) - C(t)` is
//!   farther than `tol` from 0. Where `g = (S_u x S_v) . C'` excludes 0 over it the curve
//!   meets the surface transversally there, and Krawczyk's test on `F` over the box grown by
//!   an eighth (as `scx-ssi`'s general solve) drops it, proves one crossing in it (refined by
//!   Newton and a tight Krawczyk box), or leaves it open. One left open down to the floor
//!   holds the curve within `tol` of the patch over all of it, a contact at the tolerance (a
//!   line leaving a sharply turning wall's ridge along its tangent, where `g` vanishes only
//!   at the ridge): it is read by its feet as a grazing box is.
//! - **Grazing.** Where `g` holds 0 the box is dropped when `F` along the patch's normal at its
//!   middle is farther than `tol` from 0 ([`Search::clear_of`]: a curve beside a bent patch).
//!   Any other is tested for the foot of the curve point on the patch, before the box's size is
//!   checked against the floor: `G = ((S - C) . S_u,
//!   (S - C) . S_v) = 0` by Krawczyk over `Y` for every `t` in `T` at once, where `Y` is
//!   first a box about the Newton foot of the curve's middle point (hulled with the box's
//!   `U x V`) and then `U x V` grown by an eighth, and the proved box is re-proved over its own
//!   growth while that halves it. Past the patch's clip `Y` is enclosed on the surface's
//!   own pieces where it is C1 across ([`Search::surface`]), not on the patch's polynomial
//!   continued over the next patch; past a crease, as past the extent, the patch continues.
//!   A Krawczyk image that misses a `Y` holding `U x V`'s coincidence proves no foot of `T`
//!   in the box, which is dropped. Proved, every `t` in `T` has exactly one foot in `Y` (and
//!   every point where the curve meets the patch in the box is one), so the curve's signed
//!   distance `delta(t) = (C - S) . n` to that sheet is a smooth function of `t` with
//!   `delta' = C' . n`. `T` is then cut, each piece searching only the growth of its parent's
//!   proved foot box, until each piece is far (`|delta| > tol` by the mean-value form about
//!   its middle, met with `delta`'s direct enclosure), monotone (`delta'` excludes 0: at most
//!   one crossing, found by Newton on `F` and proved by Krawczyk where the ends' signs differ,
//!   and the stretch within `tol` bounded by the slope), or turning (`delta'` holds 0 and
//!   either `delta` is within `tol` over all of it or its curve length is down to the floor:
//!   a possible turning point). A foot that leaves the patch is followed to the floor; one
//!   that leaves the surface's extent marks an edge. A foot box wholly within the coincidence
//!   of a side of the extent, read in the uv ([`crate::no_width`]), is kept as on the side,
//!   not dropped as past it (row PF2008): an arc tangent to the surface along the extent's
//!   edge line is found whichever way its feet round across the side. So is one that far
//!   inside it ([`Search::beside`], row PF2812). Feet past a side are read by the hypotenuse of
//!   `|delta|` and their reach past it, to a 64th of `tol` ([`Search::edge`]). A run with a possible
//!   turning point whose feet stay on the side line, and that reaches neither the curve's
//!   end, nor a crease, nor past the side (a stretch's feet past the side's coincidence, or
//!   the next piece of `t` dropped for feet past it) at either end, is a touch along the edge
//!   line where `delta`'s proved signs past its two ends agree: read as one, not as an
//!   overlap about it; where they differ it is a shallow crossing on the edge line and stays
//!   an overlap; where either is not proved the call is undecided (row PF2048). A run that
//!   does reach one of those at one end lies along the edge line to there, and its feet on
//!   the side end it at the edge at the other too. A run whose every stretch holds one crease
//!   line it runs along, and past whose two ends `delta`'s proved signs agree, touches along that
//!   line and does not end at it where the curve is proved to bend away from the surface wherever it
//!   may turn (row PF12600); else it stays an overlap. A curve lying along the patch's edge
//!   within `tol` stops being cut where `|delta|` plus its feet's reach past the patch is
//!   within `tol`, else at the floor; past [`ALONG_PIECES`] such pieces in one call it is
//!   undecided, not walked to the budget's end. A box whose `(U, V, T)` lies in one already
//!   proved is skipped.
//! - **Undecided.** A box whose image is down to `tol`, or to the default resolution where `tol`
//!   is wider, and is neither dropped, proved nor grazing-proved ends the call with
//!   [`SurfaceError::Undecided`] at its `t`, as does the box past [`FINE_BOXES`] at the floor:
//!   the caller reads it as unclean (a ray tries its next direction), never as an empty answer.
//! - **At a pole.** On a side of the surface that is one point `P` the normal is zero, and no
//!   box there is proved by the steps above. A curve through `P` across the sheet is proved by
//!   the sheet's polar form instead ([`Search::at_pole`]); one that touches it there is
//!   undecided.
//!
//! **Reading.** As the analytic arms ([`crate::intersect`]): the stretches within `tol`
//! (turning and monotone pieces, and a tolerance-wide stretch about each proved crossing) that
//! touch in `t` form runs. A run reaching the curve's ends or the surface extent's edge at
//! both of its ends is an [`CurveSurfaceHit::Overlap`]. So is a line's run along a straight piece
//! of the surface that bends away smoothly past it, from the piece's one side to its other
//! ([`straight`], #1980); otherwise a run with a turning piece is
//! one [`Contact::Tangent`] at its nearest possible turning point (the crossings inside are
//! the same touch at the tolerance); otherwise its crossings are [`Contact::Crossing`], a run
//! that is only a curve end a crossing at that end, also where its feet lie on a side line of the
//! extent ([`Search::only_its_end`]). Crossings found twice (a knot line, the
//! seam of a closed surface, the next patch's grown box) are the same point within `tol` and
//! kept once.
//!
//! The work is charged to the [`Budget`]: one unit for each tree node, and for each box, each
//! piece of `T` and each foot or crossing refined as many units as a piece of the surface has
//! control points, since each such step encloses a piece afresh (a fillet edge lying along a
//! bicubic face once took 180 s at one unit a step); the [`Stop`] is polled at the same points. A search
//! that finishes gives the same bits whatever the budget's limit.

use core::cell::OnceCell;
use core::cmp::Ordering;
use core::convert::Infallible;
use core::f64::consts::TAU;
use std::collections::{BTreeMap, HashMap};
use std::sync::{Arc, Mutex, OnceLock};

use scx_algo::error::{SolveError, SolveFailure};
use scx_algo::global_solve::{
    self, Accumulator, Branch, BranchSolver, ChildOrder, Next, Operation, SolveOptions, Split,
    Unfinished,
};
use scx_algo::krawczyk::{
    Invert, Linearised, Settle, contraction, k_operator, krawczyk_region, newton, newton_until,
};
use scx_algo::solution::SolutionObject;
use scx_algo::split_tree::{NodeId, SplitTree};
use scx_base::hash::FixedState;
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Licence, Proofs};
use scx_num::domain::cut_rounding;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::interval_box::{grow, meets, within};
use scx_num::jet::SurfaceJet;
use scx_num::math::EFF_ZERO;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, Boundary, NurbsSurface, ParamAxis};

pub use flat::net_normal;

use crate::error::SurfaceError;
use crate::hull::Hulls;
use crate::intersect::{Contact, CurveSurfaceHit};
use crate::no_width;
use crate::nurbs_invert;
use crate::surface::{Surface, nurbs_normal};
use crate::trim_image::KNOT_RANGE_SLACK;
use seeded::InOrder;

mod exact_gap;
mod extruded;
mod flat;
mod leaves;
mod over_seam;
mod rim;
pub(crate) mod seeded;
mod side_touch;
mod straight;
mod stretches;

/// A box's image size, in tolerances, at which it is undecided if nothing proved it.
const FLOOR_TOLS: f64 = 1.0;

/// How many times finer than the floor a box's side is cut on the patch's word alone; a side cut
/// that far is cut on only as its own second partials ask ([`Search::split_reach`], row PF10217).
/// A patch whose bound never asks for more is searched by that bound throughout. A wall's own
/// turning asks for `8 tol |S_vv| / |S_v|^2`: on an arc of radius `r` as a rational quarter at most
/// `8.7 tol / r`, so under 9 where `r` is the tolerance itself. The rest is left for what the
/// bound holds besides, the taper and the enclosure's width; 256 itself is a choice.
// perf: chords the search leaves undecided may take longer to end where the bound asks for more:
// by 4 % over a saddle from radius 0.015 to 5 at 2 to 10 % of the narrow one, 29 % at worst.
const PATCH_CUT: f64 = 256.0;

/// The rounding of a surface's points, in units of the last place of their largest coordinate
/// ([`Bend::fine`]).
const BEND_ROUNDINGS: f64 = 64.0;

/// The image size, in floors, below which a grazing box whose two foot boxes fail tries a
/// third about its feet's path ([`Search::foot_path`], row `PT45c`). A cost bound only (the
/// proof is the same Krawczyk test at any size): on larger boxes splitting is cheaper, and
/// at 1e4 the third box adds 0.8% to the `nurbs_hits` tests against 79% on every box, while
/// still deciding the grazes there that end `Undecided` without it.
const FOOT_PATH_FLOORS: f64 = 1e4;

/// The most pieces, in one call, kept within `tol` while their feet leave their patch: a
/// curve lying along a patch's edge, which [`Search::feet`] cuts finely along its whole
/// length (an edge along a loft's end took 4.3M units, 13 s). Past it the call is
/// [`SurfaceError::Undecided`], read as unclean.
const ALONG_PIECES: u32 = 1 << 15;

/// The most boxes at the floor, in one call with all its searches, that are read on where nothing
/// at the floor decides them: dropped by the readings of [`Search::search_range`]'s last steps, or cut on
/// to [`Search::finest`]. A tolerance far wider than the resolution (a pick's aperture) or a patch
/// as small as it (PF10217) leaves more open boxes than any budget. A weld's passes ask for 6 at
/// most. Past it the call is [`SurfaceError::Undecided`], as it was at the first such box. It bounds
/// these boxes alone, not those a search cuts before it is at the floor.
const FINE_BOXES: u32 = 256;

/// The most boxes of one range of the curve whose feet are asked for over a box with room for their
/// image ([`Search::foot_roomy`]) where no narrower one proves them. A weld's corner whose face ends on
/// a side of 0.01 mm, a thousand tolerances, asks for some hundreds. Beside a side of a hundred
/// tolerances each such proof settles so little that without a limit two million units ran out. Past it
/// a box is cut on as if it had none.
const ROOMS: u32 = 1 << 12;

/// The widest image, in [`Search::finest`], of a box asked for its feet over the box with room for
/// them: twice the widest such proof seen over the corners of 162 welds (32). Wider ones only failed
/// there, and split for less. Measured at the resolution, not at a wider tolerance: a corner read at
/// 0.01 (PF10217) asked at a thousand and proved none of 4,096.
const ROOM_FLOORS: f64 = 64.0;

/// The most bisections that place a crossing or a turning point by sign.
const BISECTIONS: u32 = 64;

/// The most re-proofs that tighten a foot's box.
const TIGHTEN_STEPS: u32 = 3;

/// The most values a [`Memo`] keeps: a bound on memory (about 0.6 MB for a curve
/// enclosure's), not a tolerance.
const MEMO_CAP: usize = 1 << 12;

/// The values of one of [`Search`]'s pure functions of bits (an `f64`'s by `to_bits`, a
/// job's index), kept by those bits (row PF4169): the search asks the same ones many times
/// (Newton's foot at one `t` at each of its steps, a piece's feet and images again by the
/// proofs that follow), and a kept value is the one asked, bit for bit, so what is decided
/// with it is unchanged. Emptied past [`MEMO_CAP`]; nothing iterates it, so it reaches no
/// result. The map sits behind an uncontended lock so the search stays `Sync`; a held lock
/// asks afresh and keeps nothing (as the surface's own memo, `Middles`).
struct Memo<const K: usize, V> {
    kept: Mutex<HashMap<Bits<K>, V, FixedState>>,
}

/// A [`Memo`]'s key, hashed one word a bit pattern (the derived hash of an array adds its
/// length and reads the words as bytes).
#[derive(Clone, Copy, PartialEq, Eq)]
struct Bits<const K: usize>([u64; K]);

impl<const K: usize> core::hash::Hash for Bits<K> {
    fn hash<H: core::hash::Hasher>(&self, h: &mut H) {
        for w in self.0 {
            h.write_u64(w);
        }
    }
}

impl<const K: usize, V> Default for Memo<K, V> {
    fn default() -> Self {
        Self {
            kept: Mutex::new(HashMap::with_hasher(FixedState)),
        }
    }
}

impl<const K: usize, V: Copy> Memo<K, V> {
    /// The value kept for `key`, else `f`'s, kept.
    fn get_or(&self, key: [u64; K], f: impl FnOnce() -> V) -> V {
        let key = Bits(key);
        if let Some(kept) = self.kept.try_lock().ok().and_then(|m| m.get(&key).copied()) {
            return kept;
        }
        let value = f();
        if let Ok(mut kept) = self.kept.try_lock() {
            if kept.len() >= MEMO_CAP {
                kept.clear();
            }
            kept.insert(key, value);
        }
        value
    }
}

/// The relative gap, in `t`, at which two stretches still touch (their ends are computed).
const TOUCH_REL: f64 = 64.0 * f64::EPSILON;

/// An interval 3-vector.
type V3 = [Ivl; 3];

/// The foot equations `G` at a point of the patch, for `t` over a range about its middle
/// ([`Search::foot_middle`]).
struct Middle {
    /// `G` over the range.
    g: [Ivl; 2],
    /// `G` at the range's middle, `(C' . S_u, C' . S_v)` over the range, and the range about its
    /// middle: `G` is in `at - slope dt`.
    at: [Ivl; 2],
    slope: [Ivl; 2],
    dt: Ivl,
    /// `G`'s columns at the middle.
    cols: [[Ivl; 2]; 2],
}

/// Why a search stopped.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Halt {
    Exhausted(Exhausted),
    Stopped,
    Undecided(f64),
    Defect(&'static str),
}

impl From<Halt> for SurfaceError {
    fn from(h: Halt) -> Self {
        match h {
            Halt::Exhausted(e) => Self::Exhausted(e),
            Halt::Stopped => Self::Stopped,
            Halt::Undecided(t) => Self::Undecided { t },
            Halt::Defect(reason) => Self::Defect { reason },
        }
    }
}

/// Whether `c` is a line, as the pin's `SmCurve::IsLine(10, EFF_ZERO)` decides before its
/// global curve intersect hands a line to the line intersector: a [`Curve::Line`]; a NURBS
/// curve that is one ([`Curve::as_line`]); or one whose ten samples step evenly
/// along the chord between its ends within [`EFF_ZERO`] and whose tangents lie within one
/// degree of that chord. Other curves are not lines.
fn is_line(c: &Curve) -> bool {
    const SAMPLES: usize = 10;
    let n = match c {
        Curve::Line(_) => return true,
        Curve::Nurbs(n) => n,
        _ => return false,
    };
    let domain = n.domain();
    let (start, end) = (c.point(domain.min()), c.point(domain.max()));
    let base = end - start;
    if base.length_squared() < EFF_ZERO * EFF_ZERO {
        return false;
    }
    if c.as_line().is_some() {
        return true;
    }
    let spans = (SAMPLES - 1) as f64;
    let step = base / spans;
    let mut p1 = start;
    for i in 1..SAMPLES {
        let (t, side) = if i == SAMPLES - 1 {
            (domain.max(), Approach::Below)
        } else {
            (domain.evaluate(i as f64 / spans), Approach::Above)
        };
        let j = c.jet::<1>(t, side);
        let p0 = p1;
        p1 = j.point;
        if (p1 - p0 - step).length_squared() > EFF_ZERO * EFF_ZERO {
            return false;
        }
        if !j.d[0].is_parallel_to(base, 1.0f64.to_radians()) {
            return false;
        }
    }
    true
}

/// Every place the analytic curve `c` over `ce` meets the NURBS surface `n` (`s`'s arm) in
/// `se`, as [`crate::intersect::intersect_curve`] gives them (module docs).
pub(crate) fn intersect(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    n: &NurbsSurface<3>,
    se: &Extent2d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    let tol = res.zone().mm();
    intersect_fine(c, ce, s, n, se, tol, tol, budget, stop)
}

/// As [`intersect`] at the tolerance `tol`, with boxes and pieces cut down to `fine` (at most
/// `tol`) before a box is undecided: a band far wider than the resolution (a ray's aperture,
/// research 88 PT400) is searched as finely as the resolution, not only to the band's width.
#[allow(clippy::too_many_arguments)]
pub(crate) fn intersect_fine(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    n: &NurbsSurface<3>,
    se: &Extent2d,
    tol: f64,
    fine: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    let floor = &mut Floor::new(fine);
    intersect_core(c, ce, s, n, se, tol, floor, None, budget, stop).map(|(hits, _)| hits)
}

/// [`intersect`] where a curve the pin's coincidence check reads as lying on the surface is
/// answered by the stretches of it that do ([`Search::stretches`], Sampled), as the
/// pin's `coincident_drop` does, instead of left undecided. The flag is true where the
/// answer is such ranges (80 `BO23m`). The meetings that break the stretches
/// ([`Search::stretches`]) are asked under `proofs` (row PF4388).
#[allow(clippy::too_many_arguments)]
pub(crate) fn intersect_ranged(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    n: &NurbsSurface<3>,
    se: &Extent2d,
    res: Resolution,
    mid: MidFoot<'_, '_>,
    hunt: Hunt<'_, '_>,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<CurveSurfaceHit>, bool), SurfaceError> {
    let tol = res.zone().mm();
    intersect_core(
        c,
        ce,
        s,
        n,
        se,
        tol,
        &mut Floor::new(tol),
        Some((mid, hunt, proofs)),
        budget,
        stop,
    )
}

/// How finely the searches of one call look, and what they may still spend on it: a call over a box
/// across a seam, or past stretches along a side, makes several.
struct Floor {
    /// The size a box or a piece is cut down to before it is undecided ([`intersect_fine`]).
    fine: f64,
    /// The boxes the call has left past that ([`FINE_BOXES`]).
    left: u32,
}

impl Floor {
    const fn new(fine: f64) -> Self {
        Self {
            fine,
            left: FINE_BOXES,
        }
    }
}

/// How [`Search::coincident`] drops the middle of the curve to the surface: by the certified
/// global search, or (a decision site's sampled arm, [`Owed::CoincidenceCheck`]) by the pin's
/// seeds and Newton, with the arm's licence, so no Prove code can ask for it.
///
/// [`Owed::CoincidenceCheck`]: scx_num::cert::Owed::CoincidenceCheck
#[derive(Debug, Clone, Copy)]
pub(crate) enum MidFoot<'a, 'f> {
    /// [`nurbs_invert::invert`].
    Certified,
    /// [`nurbs_invert::sampled_invert`], under the sampled arm's licence.
    Sampled(&'a Licence<'f>),
}

/// What [`intersect_core`] is told of a ranged call ([`intersect_ranged`]): how the middle
/// foot is found, how the meetings are hunted, and the mode the stretches' meetings are asked
/// under.
type Ranged<'a, 'f, 'b, 'g> = (MidFoot<'a, 'f>, Hunt<'b, 'g>, Proofs);

/// How [`intersect_ranged`] finds where a curve the coincidence check does not read as lying
/// on the surface meets it: by the certified search ([`Search::run`]), or (a decision site's
/// sampled arm, [`Owed::CurveSurfaceSeeds`], row PF3756) by the pin's seeds and Newton
/// ([`Search::seeded`]), with the arm's licence. A line is searched either way: the pin
/// answers it by its line intersector, not by these seeds.
///
/// [`Owed::CurveSurfaceSeeds`]: scx_num::cert::Owed::CurveSurfaceSeeds
#[derive(Debug, Clone, Copy)]
pub(crate) enum Hunt<'a, 'f> {
    /// [`Search::run`] and [`Search::answer`].
    Certified,
    /// [`Search::seeded`], under the sampled arm's licence.
    Seeded(&'a Licence<'f>),
}

/// [`intersect_in`] over `se`, or, where `se` runs past the domain's end in a direction
/// the surface repeats in ([`NurbsSurface::period`]), over each part of it taken by whole
/// periods into the domain ([`ParamDomain::wrapped`](scx_num::domain::ParamDomain::wrapped)),
/// each hit's `uv` moved back into `se` by whole periods (PF3595).
///
/// A face across a closed net's seam has a box from below the domain's start to above it (an
/// aircraft's fuselage skin, a periodic net in u over `[0, 1]`, its face's box
/// `[-0.28, 0.28]`): its points past the start are the net's near its end. Clipped to the
/// domain, the box kept only the part above the start, and an edge crossing the face below it
/// met nothing there, so the section ending at that edge ended at no merged point
/// (`Defect(LooseSection)`). The parts hold every parameter of `se` (`wrapped`'s outward
/// rounding), and the surface over each is the face's there, point for point.
///
/// One place found from both parts, where the curve crosses the seam inside `se`, is one hit:
/// a point within `tol` of a point of the other part is dropped, and two overlaps whose ends
/// meet within `tol` there are one, where the curve does not leave the face between the two
/// ([`one_contact`]). A point inside an overlap of the other part is that
/// overlap's.
/// perf: one search per part, only for a box across a closed net's seam.
#[allow(clippy::too_many_arguments)]
fn intersect_core(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    n: &NurbsSurface<3>,
    se: &Extent2d,
    tol: f64,
    floor: &mut Floor,
    ranged: Option<Ranged<'_, '_, '_, '_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<CurveSurfaceHit>, bool), SurfaceError> {
    let Some(SeamParts { parts, past, proof }) = seam_parts(n, se, tol, &mut paid(budget, stop))?
    else {
        let whole = [false; 2];
        return intersect_in(c, ce, s, n, (se, whole), tol, floor, ranged, budget, stop)
            .map(|(hits, told)| (hits, told == Told::Ranged));
    };
    // the directions `se` is cut in at a seam: the surface past that side is the next part's
    let cut = parts.first().map_or([false; 2], |a| {
        let other = |x: fn(&Extent2d) -> f64| parts.iter().any(|p| x(p) != x(a));
        [other(|p| p.min().x), other(|p| p.min().y)]
    });
    // each hit with its part and, a point, its parameter there
    let mut found: Vec<(usize, CurveSurfaceHit, Option<Point2>)> = Vec::new();
    let mut any_ranged = false;
    // the runs a tube's parts tell unproved, each to be of a run proved over the parts together
    let mut to_prove: Option<Vec<Ivl>> = None;
    for (k, part) in parts.iter().enumerate() {
        let (hits, told) =
            intersect_in(c, ce, s, n, (part, cut), tol, floor, ranged, budget, stop)?;
        any_ranged |= told == Told::Ranged;
        if let Told::OverSeam(open) = told {
            to_prove.get_or_insert_default().extend(open);
        }
        for mut h in hits {
            let mut there = None;
            if let CurveSurfaceHit::Point { t, uv, point, .. } = &mut h {
                there = Some(*uv);
                *uv = lifted(n, se, *uv, *point, tol).ok_or(SurfaceError::Undecided { t: *t })?;
            }
            found.push((k, h, there));
        }
    }
    found.sort_by(|a, b| start(&a.1).total_cmp(&start(&b.1)));
    let out = across_parts(c, ce, (s, n), (se, &parts, cut), found, tol, budget, stop)?;
    let runs: Vec<Extent1d> = (out.iter())
        .filter_map(|h| match h {
            CurveSurfaceHit::Overlap { t } => Some(*t),
            CurveSurfaceHit::Point { .. } => None,
        })
        .collect();
    // A run lies on the parts, which may reach past `se`: it is one of `se` where they reach no
    // way in space, else only where it is proved on what is known to be `se`'s. Where a part's were
    // told by a search the check refused before (`to_prove`), a run is always proved.
    // perf: the partials over each span of the parts, only where a run was found on them.
    let close = match past {
        _ if runs.is_empty() => true,
        Some(past) if to_prove.is_none() => {
            past_little(n, &parts, past, tol, &mut paid(budget, stop))?
        }
        _ => false,
    };
    if !close || to_prove.is_some() {
        for &run in &runs {
            let held = match &proof {
                Some((se, parts)) => {
                    over_seam::run_holds(c, s, n, se, parts, run, end_reach(tol), budget, stop)?
                }
                None => false,
            };
            if !held {
                return Err(SurfaceError::Undecided { t: run.mid() });
            }
        }
    }
    // A run that ends at the cut goes on in the next part, and neither part's reading of its
    // own piece is one of the whole: a piece told as points is asked nothing above. Only a
    // proved run that holds it answers for it.
    for piece in to_prove.into_iter().flatten() {
        let held = match &proof {
            Some((se, parts)) => {
                over_seam::piece_held(c, s, n, se, parts, &runs, piece, tol, budget, stop)?
            }
            None => false,
        };
        if !held {
            return Err(SurfaceError::Undecided { t: piece.mid() });
        }
    }
    Ok((out, any_ranged))
}

/// A point told of one of [`seam_parts`]' parts, with its parameter there ([`across_parts`]).
#[derive(Clone)]
struct Kept {
    part: usize,
    place: Place,
    uv: Point2,
    /// For a touch, not at the curve's end, whose foot lies on the cut: per direction, the cut's
    /// side it lies on (`true` the domain's high end). The part does not show it by itself: the
    /// curve is nearest the part there because the part ends, and may go on toward the face, or
    /// through it, in the next one.
    cuts: [Option<bool>; 2],
    /// Whether the contact is shown: by its part, or by the parts on both sides of the cut.
    shown: bool,
    hit: CurveSurfaceHit,
}

impl Kept {
    /// Whether its foot lies on the cut ([`Self::cuts`]): a touch its part does not show.
    fn provisional(&self) -> bool {
        self.cuts != [None; 2]
    }

    /// Whether its foot lies on a side of its part that is a side of the face, not the cut between two
    /// parts.
    fn at_own_side(&self, parts: &[Extent2d], domain: Extent2d, cut: [bool; 2]) -> bool {
        let Some(p) = parts.get(self.part) else {
            return false;
        };
        let (lo, hi) = (domain.min(), domain.max());
        [
            (self.uv.x, p.x_min(), p.x_max(), lo.x, hi.x, cut[0]),
            (self.uv.y, p.y_min(), p.y_max(), lo.y, hi.y, cut[1]),
        ]
        .into_iter()
        .any(|(x, a, b, lo, hi, cut)| {
            (x <= a && !(cut && a <= lo)) || (x >= b && !(cut && b >= hi))
        })
    }

    /// Whether this touch and `other` on the cut, one contact, are nearest the curve on both sides of it:
    /// on one cut alone, its opposite sides, their parts the same in the other direction. At a
    /// corner of two cuts four parts meet, and two of them do not show what the others hold.
    fn meets(&self, other: &Self, parts: &[Extent2d]) -> bool {
        let (Some(a), Some(b)) = (parts.get(self.part), parts.get(other.part)) else {
            return false;
        };
        match (self.cuts, other.cuts) {
            ([Some(x), None], [Some(y), None]) => x != y && a.y_interval() == b.y_interval(),
            ([None, Some(x)], [None, Some(y)]) => x != y && a.x_interval() == b.x_interval(),
            _ => false,
        }
    }
}

/// How far past a run's end, in tolerances, [`leaves_past`] asks whether the curve has left the face.
const PAST_END: f64 = 4.0;

/// Whether the curve is proved farther than the gate's tolerance from the face, all of its `parts`,
/// [`PAST_END`] tolerances on from its place at `t`, `on` its way or against it; or ends at `t`.
// perf: one place, against at most `DECIDE_PIECES` pieces of the net a part.
fn leaves_past(
    gate: &Gate<'_>,
    ce: &Extent1d,
    n: &NurbsSurface<3>,
    parts: &[Extent2d],
    (t, on): (f64, bool),
    budget: &mut Budget,
) -> Result<bool, SurfaceError> {
    if if on { t >= ce.max() } else { t <= ce.min() } {
        return Ok(true);
    }
    let [d] = gate.c.jet::<1>(t, Approach::Above).d;
    let step = PAST_END * gate.tol / d.length();
    let past = if on { t + step } else { t - step };
    if !past.is_finite() {
        return Ok(false);
    }
    off_the_face(gate, n, parts, past.clamp(ce.min(), ce.max()), budget)
}

/// Whether the curve at `t` is proved farther than the gate's tolerance from the face, all of its
/// `parts`: the surface may go on beside it.
fn off_the_face(
    gate: &Gate<'_>,
    n: &NurbsSurface<3>,
    parts: &[Extent2d],
    t: f64,
    budget: &mut Budget,
) -> Result<bool, SurfaceError> {
    let Some((p, off)) = nurbs_invert::enclosed_point(gate.c, t) else {
        return Ok(false);
    };
    let far = (p, (Ivl::from(gate.tol) + Ivl::from(off)).hi);
    for part in parts {
        let Some(clip) = part.intersect(n.domain()) else {
            return Ok(false);
        };
        let told = nurbs_invert::clip_farther_than(n, &clip, far, budget, gate.stop, &mut |_| ())?;
        if told != Some(true) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The hits `found` in `parts`, in the curve's order, each with its part and, a point, its
/// parameter there: those told of two parts once ([`intersect_core`]). `cut` is the directions
/// the parts are cut in.
///
/// A touch on the cut that its part does not show ([`Kept::shown`]) is the contact the next part
/// tells there, or a touch where the parts on both sides of the cut are nearest the curve at it
/// ([`Kept::meets`]), or the end of a run along the cut whose other end the next touch is, the curve
/// proved within `tol` of the face all the way between them ([`over_seam::run_holds`]) and off it
/// past both (row `PF11683`: an edge that is the wall's own seam); else it says only that the part ends, and the call is undecided (row `PF9162`: a curve that crosses a wall once, 16
/// tolerances past the seam, was a touch at the seam and a crossing). So is a touch of one part and a
/// run of the next that the curve does not leave the face between: one stretch, told as two; the curve
/// leaves it also where it goes on along the surface beside the face ([`off_the_face`]). Only where
/// the touch is within `tol` of the run's end, at a side of the face, and the curve is proved off the
/// face a few tolerances on ([`leaves_past`]), is it that end: the run goes on to it (row `PF11683`: a
/// face that ends a rounding past the seam, whose part there holds a point of the run).
///
/// # Errors
///
/// [`SurfaceError::Undecided`] as above, and the errors of [`one_contact`].
#[allow(clippy::too_many_arguments)]
fn across_parts(
    c: &Curve,
    ce: &Extent1d,
    (s, n): (&Surface, &NurbsSurface<3>),
    (se, parts, cut): (&Extent2d, &[Extent2d], [bool; 2]),
    found: Vec<(usize, CurveSurfaceHit, Option<Point2>)>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    let gate = Gate { c, tol, stop };
    let domain = n.domain();
    let cuts = |uv: Point2| {
        let (lo, hi) = (domain.min(), domain.max());
        let side = |x: f64, lo: f64, hi: f64| {
            if x <= lo {
                Some(false)
            } else {
                (x >= hi).then_some(true)
            }
        };
        [
            side(uv.x, lo.x, hi.x).filter(|_| cut[0]),
            side(uv.y, lo.y, hi.y).filter(|_| cut[1]),
        ]
    };
    // Whether two places of the curve, of two parts, are one contact: not [`Gate::apart`], and the curve
    // stays by one part or the other between them (as [`Search::dedup`] asks in one part).
    let mut near = |at: [&Place; 2], ks: [usize; 2], known: &[Point2]| {
        let [x, y] = at;
        if ks[0] == ks[1] {
            gate.step(budget)?;
            return Ok(false);
        }
        if gate.apart(x, y, budget)? {
            return Ok(false);
        }
        let clips = ks
            .into_iter()
            .filter_map(|k| parts.get(k)?.intersect(n.domain()));
        one_contact(c, ce, (s, n), clips, tol, [x.t, y.t], known, budget, stop)
    };
    // The overlaps, joined where two of different parts meet at the seam.
    let mut runs: Vec<(usize, Extent1d)> = Vec::new();
    for &(k, ref h, _) in &found {
        let CurveSurfaceHit::Overlap { t } = *h else {
            continue;
        };
        let on = match runs.last() {
            Some(&(j, r)) if j != k => {
                t.min() <= r.max() || {
                    let ends = [r.max(), t.min()].map(|t| gate.place(t));
                    near(ends.each_ref(), [j, k], &[])?
                }
            }
            _ => false,
        };
        match runs.last_mut() {
            Some((_, r)) if on => {
                *r = Extent1d::new(r.min(), r.max().max(t.max())).unwrap_or(*r);
            }
            _ => runs.push((k, t)),
        }
    }
    let mut kept: Vec<Kept> = Vec::new();
    for (k, h, there) in found {
        let (&CurveSurfaceHit::Point { t, contact, .. }, Some(uv)) = (&h, there) else {
            continue;
        };
        let in_run = runs
            .iter()
            .any(|&(j, r)| j != k && r.min() <= t && t <= r.max());
        if in_run {
            continue;
        }
        let end = t <= ce.min() || t >= ce.max();
        let cuts = if contact == Contact::Crossing || end {
            [None; 2]
        } else {
            cuts(uv)
        };
        let new = Kept {
            part: k,
            place: gate.place(t),
            uv,
            cuts,
            shown: cuts == [None; 2],
            hit: h,
        };
        let mut seen = false;
        for old in &mut kept {
            // `found` is in the curve's order
            if near(
                [&old.place, &new.place],
                [old.part, new.part],
                &[old.uv, new.uv],
            )? {
                if old.provisional() && !new.provisional() {
                    *old = new.clone();
                } else if old.meets(&new, parts) {
                    // least at the cut on both sides of it: the turn is there
                    old.shown = true;
                }
                seen = true;
                break;
            }
        }
        if !seen {
            kept.push(new);
        }
    }
    let closed = matches!(c, Curve::Circle(_) | Curve::Ellipse(_)) && ce.length() >= TAU;
    // A curve along the cut itself, of which each part told an end alone.
    // perf: only for a touch no part shows, whose call was undecided: a place past each end, and the
    // proof of the run between it and the touch beside it.
    let mut i = 0;
    while let [a, b] = kept.get(i..i + 2).unwrap_or_default() {
        let ends = |k: &Kept, on: bool, budget: &mut Budget| {
            let touch = matches!(
                k.hit,
                CurveSurfaceHit::Point {
                    contact: Contact::Tangent,
                    ..
                }
            );
            let past = if on {
                k.place.t >= ce.max()
            } else {
                k.place.t <= ce.min()
            };
            Ok::<_, SurfaceError>(
                touch
                    && (past
                        || k.at_own_side(parts, domain, cut)
                            && leaves_past(&gate, ce, n, parts, (k.place.t, on), budget)?),
            )
        };
        let run = Extent1d::new(a.place.t, b.place.t)
            .filter(|_| !closed && a.part != b.part && !(a.shown && b.shown));
        let Some(run) = run else {
            i += 1;
            continue;
        };
        if ends(a, false, budget)?
            && ends(b, true, budget)?
            && over_seam::run_holds(c, s, n, se, parts, run, tol, budget, stop)?
        {
            let at = runs.partition_point(|(_, r)| r.max() < run.min());
            runs.insert(at, (a.part, run));
            kept.drain(i..i + 2);
        } else {
            i += 1;
        }
    }
    if let Some(k) = kept.iter().find(|k| !k.shown) {
        return Err(SurfaceError::Undecided { t: k.place.t });
    }
    // perf: the way from a touch to the next run on each side, where another part tells that run.
    let mut told_by_run = vec![false; kept.len()];
    for (k, taken) in kept.iter().zip(&mut told_by_run) {
        let CurveSurfaceHit::Point { t, contact, .. } = k.hit else {
            continue;
        };
        if contact != Contact::Tangent {
            continue;
        }
        let next = runs.partition_point(|(_, r)| r.max() < t);
        let before = next.checked_sub(1);
        let ways = [
            before.and_then(|i| Some((i, *runs.get(i)?, true))),
            runs.get(next).map(|&r| (next, r, false)),
        ];
        for (i, (j, r), after) in ways.into_iter().flatten() {
            let way = if after { [r.max(), t] } else { [t, r.min()] };
            if j == k.part || way[0] >= way[1] {
                continue;
            }
            let end = gate.place(if after { r.max() } else { r.min() });
            let apart = gate.apart(&end, &k.place, budget)?;
            // The curve may lie on the surface all the way between the two and be off the face: at a
            // nearly whole turn's two sides. The proof below asks for the surface.
            let halfway = 0.5 * way[0] + 0.5 * way[1];
            if apart && !closed && off_the_face(&gate, n, parts, halfway, budget)? {
                continue;
            }
            let clips = [j, k.part]
                .into_iter()
                .filter_map(|p| parts.get(p)?.intersect(domain));
            if !one_contact(c, ce, (s, n), clips, tol, way, &[k.uv], budget, stop)? {
                continue;
            }
            // The run's own end, told by a part that holds nothing more of it.
            let ends_here = !closed
                && !apart
                && k.at_own_side(parts, domain, cut)
                && leaves_past(&gate, ce, n, parts, (t, after), budget)?;
            let joined = Extent1d::new(r.min().min(t), r.max().max(t)).filter(|_| ends_here);
            let (Some(joined), Some((_, run))) = (joined, runs.get_mut(i)) else {
                return Err(SurfaceError::Undecided { t });
            };
            *run = joined;
            *taken = true;
        }
    }
    let mut out: Vec<CurveSurfaceHit> = (kept.into_iter().zip(told_by_run))
        .filter(|(_, taken)| !taken)
        .map(|(k, _)| k.hit)
        .collect();
    out.extend(
        runs.into_iter()
            .map(|(_, t)| CurveSurfaceHit::Overlap { t }),
    );
    out.sort_by(|a, b| start(a).total_cmp(&start(b)));
    Ok(out)
}

/// `uv`, a parameter of one of [`seam_parts`]' parts of `se`, moved back into `se` by whole
/// periods of `n` in each direction it repeats in (PF3595): `uv` itself where `se`
/// holds it, else the one parameter of that point nearest `se`'s middle.
pub(crate) fn seam_home(n: &NurbsSurface<3>, se: &Extent2d, uv: Point2) -> Point2 {
    let periods = [ParamAxis::U, ParamAxis::V].map(|a| n.period(a));
    let home = |x: f64, lo: f64, hi: f64, period: Option<f64>| match period {
        // One the box holds as it is stays: a place on the net's own knots.
        Some(_) if lo <= x && x <= hi => x,
        Some(p) if p > 0.0 => x + p * ((0.5 * (lo + hi) - x) / p).round(),
        _ => x,
    };
    Point2::new(
        home(uv.x, se.min().x, se.max().x, periods[0]),
        home(uv.y, se.min().y, se.max().y, periods[1]),
    )
}

/// The parameter in `se` of a hit at `uv`, a parameter of one of [`seam_parts`]' parts, and `point`:
/// [`seam_home`]'s, or where that is past a side of `se`, the parts reaching further than it, the one
/// beside it on that side. `None` where the net at it is not at `point` ([`stands_at`]): the hit is
/// not shown to be one of `se`.
pub(crate) fn lifted(
    n: &NurbsSurface<3>,
    se: &Extent2d,
    uv: Point2,
    point: Point3,
    tol: f64,
) -> Option<Point2> {
    let at = seam_home(n, se, uv);
    let at = Point2::new(
        at.x.clamp(se.min().x, se.max().x),
        at.y.clamp(se.min().y, se.max().y),
    );
    stands_at(n, at, point, tol).then_some(at)
}

/// Whether `n` at `uv` is within [`end_reach`] of `point`: asked of a hit's parameter once it is
/// moved home, where a period, or a copy told by it alone, may have put it elsewhere (row `PF9314`).
fn stands_at(n: &NurbsSurface<3>, uv: Point2, point: Point3, tol: f64) -> bool {
    n.point([uv.x, uv.y], [Approach::Above; 2])
        .is_ok_and(|q| point.distance(Point3::from(q)) <= end_reach(tol))
}

/// Whether the strip `past` of the parameter `axis`, from the cut on, over `other` of the other one,
/// is all within half of `tol` of the surface's end on the cut's other side: the step between the
/// net's two end rows ([`NurbsSurface::cut_gap`], which no partial counts) and the way along the
/// strip by its enclosed partials. What meets the strip is then within the tolerance of that end,
/// and the search up to there answers it. Not where either has no bound.
///
/// The step is counted, not asked to be nothing: a net closed to a last place would else have its
/// other end searched for every box that is a rounding too wide.
///
/// The strip is read on the net's own knots ([`NurbsSurface::own_parts`]), and `pay` is asked for the
/// spans of each block of it before they are read ([`span_blocks`]): it may be a few roundings long
/// and still hold thousands of them. Where its place on the knots is not told, it is not little.
// perf: the two end rows, paid for, then the partials over the strip only where the step leaves room.
fn reaches_little<E>(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    past: Ivl,
    other: Ivl,
    tol: f64,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<bool, E> {
    let gap = n.cut_gap_paid(axis, &mut *pay)?;
    let Some(step) = gap.filter(|&g| g <= 0.5 * tol) else {
        return Ok(false);
    };
    let wide = Ivl::from(past.hi) - Ivl::from(past.lo);
    // A strip a period long would pass the step more than once.
    if n.period(axis).is_none_or(|p| wide.hi >= p) {
        return Ok(false);
    }
    let across = axis.opposite();
    let beside = match n.period(across) {
        Some(_) => n.own_parts(across, other),
        None => Some(vec![other]),
    };
    let Some((strip, beside)) = n.own_parts(axis, past).zip(beside) else {
        return Ok(false);
    };
    for (along, rows) in strip.into_iter().flat_map(|t| span_blocks(n, axis, t)) {
        for (over, spans) in (beside.iter()).flat_map(|&t| span_blocks(n, across, t)) {
            pay(rows * spans)?;
            let (uv, order) = match axis {
                ParamAxis::U => ([along, over], (1, 0)),
                ParamAxis::V => ([over, along], (0, 1)),
            };
            let Ok(jet) = n.partials_over_continued::<1>(uv, 0, About::Middle) else {
                return Ok(false);
            };
            // each block's partial over the whole of the strip's length, which holds the way through all
            let little = (jet.get(order.0, order.1))
                .is_some_and(|d| (dot(d, d).sqrt() * wide + Ivl::from(step)).hi <= 0.5 * tol);
            if !little {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The most spans of one direction a bound is taken over at once, between two looks at the budget
/// and the stop ([`span_blocks`]).
const SPANS_AT_ONCE: usize = 8;

/// `t`, a range of `n`'s own knots along `axis`, cut at its lines into ranges of at most
/// [`SPANS_AT_ONCE`] spans, each with how many it holds. The first line is found by halving, so the
/// knots outside `t` cost nothing.
fn span_blocks(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    t: Ivl,
) -> impl Iterator<Item = (Ivl, u64)> + '_ {
    let mut from = Some(t.lo);
    core::iter::from_fn(move || {
        let lo = from?;
        let lines = (n.knot_vector(axis).breakpoints_from(lo))
            .map(|(at, _)| at)
            .filter(|&at| lo < at)
            .take_while(|&at| at < t.hi)
            .take(SPANS_AT_ONCE);
        let (count, last) = lines.fold((0, lo), |(k, _), at| (k + 1, at));
        if count == SPANS_AT_ONCE {
            from = Some(last);
            return Some((Ivl::new(lo, last), count as u64));
        }
        from = None;
        Some((Ivl::new(lo, t.hi), count as u64 + 1))
    })
}

/// The parts of a net's own domain a box is searched on ([`seam_parts`]).
pub(crate) struct SeamParts {
    /// The parts: together they hold all the box holds, and may hold more.
    pub(crate) parts: Vec<Extent2d>,
    /// How much further than the box they reach in `u` and in `v`, rounded up. `None` where that is
    /// not told by their width: the box's copy cannot be told, or its copies are not the knots', as
    /// where the period does not meet them ([`NurbsSurface::period_meets_knots`]) and the last spans
    /// are on no other copy, however wide the box is.
    past: Option<[f64; 2]>,
    /// The box a run is proved on, and its parts: the one asked for, but along a direction whose
    /// copies are not told only what of it lies on the knots as they are. `None` where nothing does.
    proof: Option<(Extent2d, Vec<Extent2d>)>,
}

/// What a search pays for work done before it: `budget`, and `stop` asked first.
pub(crate) fn paid(
    budget: &mut Budget,
    stop: &Stop,
) -> impl FnMut(u64) -> Result<(), SurfaceError> {
    move |units| {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(units).map_err(SurfaceError::Exhausted)
    }
}

/// Whether what the `parts` reach `past` their box ([`SeamParts`]) is within half of `tol` of it in
/// space, by the partials over them. What lies on them is then on the box, within the tolerance of
/// its sides.
///
/// `pay` is asked for the spans of each block of the parts before they are read ([`span_blocks`]).
///
/// # Errors
///
/// The first error of `pay`.
fn past_little<E>(
    n: &NurbsSurface<3>,
    parts: &[Extent2d],
    past: [f64; 2],
    tol: f64,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<bool, E> {
    if past == [0.0; 2] {
        return Ok(true);
    }
    for part in parts {
        let [u, v] = [part.x_interval(), part.y_interval()].map(|r| Ivl::new(r.min(), r.max()));
        for (u, us) in span_blocks(n, ParamAxis::U, u) {
            for (v, vs) in span_blocks(n, ParamAxis::V, v) {
                pay(us * vs)?;
                let Some(block) = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi) else {
                    return Ok(false);
                };
                // a quarter of `tol` along each axis, by its own partial
                let least = no_width::slack_uv(n, &block, 0.25 * tol);
                if past.iter().zip(least).any(|(&by, least)| by > least) {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

/// The parts of `se` taken by whole periods into `n`'s domain in each direction `n` repeats
/// in, where `se` runs past the domain there; `None` where no direction needs it. An end past
/// the cut by only a rounding ([`cut_rounding`]) is at the cut where the strip past it is within
/// `tol` of it in space too ([`reaches_little`]): a box read off a whole closed net ends there, and a
/// sliver part past it would read the net's other end again. A few steps of a parameter far out can
/// be many tolerances long, and are searched (row `PF9314`).
///
/// `pay` is asked for each block of the net's end rows before it is read
/// ([`NurbsSurface::cut_gap_paid`]).
///
/// # Errors
///
/// The first error of `pay`.
pub(crate) fn seam_parts<E>(
    n: &NurbsSurface<3>,
    se: &Extent2d,
    tol: f64,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<SeamParts>, E> {
    let mut part = |axis: ParamAxis, lo: f64, hi: f64| -> Result<Option<Along>, E> {
        let asked = (lo, hi);
        if n.read_in_place(axis, lo, hi) {
            return Ok(None);
        }
        // The cut at the knots' own ends, which the period need not meet to the bit.
        let (a, b) = n.knot_vector(axis).ends();
        let near = |cut: f64| cut_rounding(n.period(axis).unwrap_or(0.0), cut);
        let other = match axis {
            ParamAxis::U => Ivl::new(se.min().y, se.max().y),
            ParamAxis::V => Ivl::new(se.min().x, se.max().x),
        };
        // perf: the partials over a strip, only for a box that passes a cut by a rounding.
        let mut none = |past: Ivl| reaches_little(n, axis, past, other, tol, pay);
        // One that lies past the cut altogether keeps its own places: nothing up to the cut answers it.
        let lo = if a - near(a) <= lo && lo < a && a <= hi && none(Ivl::new(lo, a))? {
            a
        } else {
            lo
        };
        let hi = if b < hi && hi <= b + near(b) && lo <= b && none(Ivl::new(b, hi))? {
            b
        } else {
            hi
        };
        if n.read_in_place(axis, lo, hi) {
            return Ok(None);
        }
        let width = |lo: f64, hi: f64| Ivl::from(hi) - Ivl::from(lo);
        let period = n.period(axis).unwrap_or(0.0);
        // So far out that its copy is not told, on all of the knots: a search says nothing of
        // what it does not look at.
        let own = n.parts_read(axis, Ivl::new(lo, hi));
        // The width of the parts tells what they hold besides the box only where its copies are the
        // knots over again, and are told or all there: what a period leaves of the knots or runs past
        // them, less than a rounding of their ends, counts as well.
        let copied = n.period_meets_knots(axis) && (own.is_some() || hi - lo >= period);
        let mut parts = own.unwrap_or_else(|| vec![Ivl::new(a, b)]);
        let past = if lo <= a && b <= hi {
            Some(0.0)
        } else {
            copied.then(|| {
                let long = (parts.iter()).fold(Ivl::from(0.0), |sum, t| sum + width(t.lo, t.hi));
                let off = Ivl::from((width(a, b) - Ivl::from(period)).mag());
                (Ivl::from((long - width(lo, hi)).hi.max(0.0)) + off).hi
            })
        };
        // A range that comes to the cut from one side alone is read at the knots' other end too. That
        // end is within half of `tol` of the one searched where the two rows are, and is then
        // answered there.
        let at = |t: &Ivl, end: f64| t.lo <= end && end <= t.hi;
        let lone = |t: &Ivl| t.lo == t.hi && (t.lo == a || t.lo == b);
        if parts.len() > 1
            && parts.iter().any(lone)
            && (n.cut_gap_over_paid(axis, (other.lo, other.hi), &mut *pay)?)
                .is_some_and(|step| step <= 0.5 * tol)
        {
            let last = parts.iter().any(|t| at(t, b));
            let first = parts.iter().any(|t| !lone(t) && at(t, a));
            parts.retain(|t| !lone(t) || if t.lo == a { !last } else { !first });
        }
        let ranges = parts.into_iter().map(|t| (t.lo, t.hi)).collect::<Vec<_>>();
        let proof = if copied {
            Some((asked, ranges.clone()))
        } else {
            let on = (lo.max(a), hi.min(b));
            (on.0 <= on.1).then(|| (on, vec![on]))
        };
        Ok(Some(Along {
            ranges,
            past,
            proof,
        }))
    };
    let us = part(ParamAxis::U, se.min().x, se.max().x)?;
    let vs = part(ParamAxis::V, se.min().y, se.max().y)?;
    if us.is_none() && vs.is_none() {
        return Ok(None);
    }
    let [us, vs] = [
        us.unwrap_or_else(|| Along::as_is(se.min().x, se.max().x)),
        vs.unwrap_or_else(|| Along::as_is(se.min().y, se.max().y)),
    ];
    let boxes = |us: &[(f64, f64)], vs: &[(f64, f64)]| {
        (us.iter())
            .flat_map(|&(u0, u1)| {
                vs.iter()
                    .filter_map(move |&(v0, v1)| Extent2d::from_bounds(u0, v0, u1, v1))
            })
            .collect::<Vec<_>>()
    };
    let proof = (us.proof.as_ref().zip(vs.proof.as_ref()))
        .and_then(|((u, us), (v, vs))| Some((boxes(&[*u], &[*v]).pop()?, boxes(us, vs))));
    Ok(Some(SeamParts {
        parts: boxes(&us.ranges, &vs.ranges),
        past: us.past.zip(vs.past).map(|(u, v)| [u, v]),
        proof,
    }))
}

/// The two ends of a range of a parameter.
type Range = (f64, f64);

/// What [`seam_parts`] tells along one direction, as [`SeamParts`] has it for both.
struct Along {
    ranges: Vec<Range>,
    past: Option<f64>,
    proof: Option<(Range, Vec<Range>)>,
}

impl Along {
    /// Of a range read as it is.
    fn as_is(lo: f64, hi: f64) -> Self {
        Self {
            ranges: vec![(lo, hi)],
            past: Some(0.0),
            proof: Some(((lo, hi), vec![(lo, hi)])),
        }
    }
}

/// [`intersect_core`] over a box `se` that needs no taking into the domain; `cut` is the
/// directions it is a part in, cut from a larger box at a seam.
#[allow(clippy::too_many_arguments)]
fn intersect_in(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    n: &NurbsSurface<3>,
    (se, cut): (&Extent2d, [bool; 2]),
    tol: f64,
    floor: &mut Floor,
    ranged: Option<Ranged<'_, '_, '_, '_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<CurveSurfaceHit>, Told), SurfaceError> {
    stop.check().map_err(|_| SurfaceError::Stopped)?;
    let Some(clip) = se.intersect(n.domain()) else {
        return Ok((Vec::new(), Told::Proved));
    };
    if along_linear_boundary(c, ce, n, &clip, tol) {
        return Ok((vec![CurveSurfaceHit::Overlap { t: *ce }], Told::Proved));
    }
    if let Some(hits) = extruded::along_extrusion(c, ce, n, &clip, tol, budget, stop)? {
        return Ok((hits, Told::Proved));
    }
    if let Some(hits) = extruded::on_profile(c, ce, n, &clip, tol, budget, stop)? {
        return Ok((hits, Told::Proved));
    }
    if extruded::clear_of(c, ce, n, &clip, tol, budget, stop)? {
        return Ok((Vec::new(), Told::Proved));
    }
    if let Some(hits) = flat::along_flat_patch(c, ce, n, &clip, tol, budget, stop)? {
        return Ok((hits, Told::Proved));
    }
    let mut work = rim::Work::new(&mut *budget, stop);
    let sides = rim::along_straight_side(c, ce, n, &clip, tol, &mut work)?;
    let along: Vec<Extent1d> = sides.iter().map(|a| a.t).collect();
    if along.is_empty() {
        return searched(c, ce, s, n, (clip, cut), tol, floor, ranged, budget, stop);
    }
    // perf: the stretches along a straight side take no search; the rest of `ce` is searched
    // as before, in up to one more piece than it was.
    let mut hits: Vec<CurveSurfaceHit> = Vec::new();
    let mut told = Told::Proved;
    let mut from = ce.min();
    // the line before the one bound and after the other is proved off the patch, or in the one
    // contact with the stretch
    let first = sides
        .iter()
        .filter_map(|a| a.clear[0])
        .fold(ce.min(), f64::max);
    let last = sides
        .iter()
        .filter_map(|a| a.clear[1])
        .fold(ce.max(), f64::min);
    for piece in along.iter().map(|t| Some(*t)).chain([None]) {
        let to = piece.map_or_else(|| ce.max(), |t| t.min());
        let (lo, hi) = (from.max(first), to.min(last));
        if let Some(rest) = Extent1d::new(lo, hi).filter(|r| r.length() > 0.0) {
            let found = searched(
                c,
                &rest,
                s,
                n,
                (clip, cut),
                tol,
                floor,
                ranged,
                budget,
                stop,
            )?;
            hits.extend(found.0);
            match (&mut told, found.1) {
                (Told::OverSeam(all), Told::OverSeam(open)) => all.extend(open),
                (told, Told::OverSeam(open)) => *told = Told::OverSeam(open),
                (_, Told::Proved | Told::Ranged) => {}
            }
        }
        if let Some(t) = piece {
            from = t.max();
        }
    }
    let hits = with_stretches(c, ce, (s, n), clip, &along, hits, tol, budget, stop)?;
    Ok((hits, told))
}

/// The `hits` of the pieces between the stretches `along` a straight side, and the stretches. A hit
/// of a piece that reaches a stretch is the same touch as the stretch, as is a point within `tol` of
/// its end (PF5192: the end of a piece a rounding short of the stretch, the same place) where the
/// line does not leave the face between the two ([`one_contact`]).
#[allow(clippy::too_many_arguments)]
fn with_stretches(
    c: &Curve,
    ce: &Extent1d,
    (s, n): (&Surface, &NurbsSurface<3>),
    clip: Extent2d,
    along: &[Extent1d],
    hits: Vec<CurveSurfaceHit>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    let gate = Gate { c, tol, stop };
    let ends: Vec<Place> = (along.iter())
        .flat_map(|a| [a.min(), a.max()])
        .map(|t| gate.place(t))
        .collect();
    let mut runs = along.to_vec();
    let mut apart: Vec<CurveSurfaceHit> = Vec::new();
    for h in hits {
        match h {
            CurveSurfaceHit::Point { t, uv, .. } => {
                let mut held = along.iter().any(|a| a.min() <= t && t <= a.max());
                let here = gate.place(t);
                for e in &ends {
                    if held {
                        break;
                    }
                    if !gate.apart(e, &here, budget)? {
                        let at = [e.t.min(t), e.t.max(t)];
                        held = one_contact(c, ce, (s, n), [clip], tol, at, &[uv], budget, stop)?;
                    }
                }
                if !held {
                    apart.push(h);
                }
            }
            CurveSurfaceHit::Overlap { t } => {
                match runs
                    .iter_mut()
                    .find(|a| t.min() <= a.max() && a.min() <= t.max())
                {
                    Some(r) => {
                        *r =
                            Extent1d::new(r.min().min(t.min()), r.max().max(t.max())).unwrap_or(*r);
                    }
                    None => apart.push(h),
                }
            }
        }
    }
    let mut hits = apart;
    hits.extend(runs.into_iter().map(|t| CurveSurfaceHit::Overlap { t }));
    hits.sort_by(|a, b| start(a).total_cmp(&start(b)));
    Ok(hits)
}

/// Whether the curve does not leave the face between the two places `at`, in order, within `tol` of
/// one another ([`Search::one_visit`]): the face is `clips` together, `known` feet there.
/// Undecided where it is proved neither way.
// perf: a search's set-up for each of `clips`, over the hulls it keeps, and, where the known feet
// prove nothing, a foot from the middle of each patch about the two places; only for a point beside
// a stretch's end, or beside one told of the next part.
#[allow(clippy::too_many_arguments)]
fn one_contact(
    c: &Curve,
    ce: &Extent1d,
    (s, n): (&Surface, &NurbsSurface<3>),
    clips: impl IntoIterator<Item = Extent2d>,
    tol: f64,
    at: [f64; 2],
    known: &[Point2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    if at[0].total_cmp(&at[1]).is_eq() {
        return Ok(true);
    }
    let undecided = SurfaceError::Undecided {
        t: 0.5 * (at[0] + at[1]),
    };
    let Some(hulls) = s.hulls() else {
        return Err(undecided);
    };
    let searches: Vec<Search<'_>> = clips
        .into_iter()
        .filter_map(|clip| Search::new(c, ce, n, &hulls, clip, tol, stop))
        .collect();
    let Some(first) = searches.first() else {
        return Err(undecided);
    };
    let mut near: Vec<_> = (searches.iter())
        .flat_map(|on| known.iter().map(move |uv| (on, uv.to_array())))
        .collect();
    if !near.is_empty()
        && let Some(one) = first.one_visit(at, &near, budget)?
    {
        return Ok(one);
    }
    for on in &searches {
        // a stretch may end a little past the tolerance ([`end_reach`]): any foot is a start
        for t in at {
            let foot = on.nearest_foot(t, f64::INFINITY, budget)?;
            near.extend(foot.map(|r| (on, r.uv.to_array())));
        }
    }
    first.one_visit(at, &near, budget)?.ok_or(undecided)
}

/// How the hits of a search were found.
#[derive(Debug, Clone, PartialEq)]
enum Told {
    /// Each proved, the curve not read as lying on the surface.
    Proved,
    /// By the search of a tube's part, the curve read as lying on the whole tube: a run is the
    /// answer only where [`over_seam::run_holds`] proves it (row `PF10413`). With the pieces of `t`
    /// whose run is not shown to end in the part ([`Search::open`]).
    OverSeam(Vec<Ivl>),
    /// By the ranges or the seeds of a ranged call.
    Ranged,
}

/// The foot of the curve's point at `t` from `uv`, by Newton in floating point on the
/// surface `n` itself, clamped to `clip`.
fn float_foot(
    c: &Curve,
    n: &NurbsSurface<3>,
    clip: [Ivl; 2],
    t: f64,
    uv: [f64; 2],
) -> Option<[f64; 2]> {
    let q = c.point(t);
    let [cu, cv] = clip;
    let mut uv = uv;
    for _ in 0..scx_algo::krawczyk::NEWTON_STEPS {
        let j = n.jet::<2>(uv, [Approach::Above; 2]).ok()?;
        let p = |i, k| j.get(i, k).map(|a: [f64; 3]| Vec3::new(a[0], a[1], a[2]));
        let (s, su, sv) = (p(0, 0)?, p(1, 0)?, p(0, 1)?);
        let (suu, suv, svv) = (p(2, 0)?, p(1, 1)?, p(0, 2)?);
        let r = s - q.to_vec();
        let (g0, g1) = (r.dot(su), r.dot(sv));
        let (a, b, c) = (
            su.dot(su) + r.dot(suu),
            su.dot(sv) + r.dot(suv),
            sv.dot(sv) + r.dot(svv),
        );
        let det = a * c - b * b;
        if !(det.is_finite() && det != 0.0) {
            break;
        }
        let (du, dv) = ((c * g0 - b * g1) / det, (a * g1 - b * g0) / det);
        let next = [
            (uv[0] - du).clamp(cu.lo, cu.hi),
            (uv[1] - dv).clamp(cv.lo, cv.hi),
        ];
        let step = (next[0] - uv[0]).abs().max((next[1] - uv[1]).abs());
        uv = next;
        if step.partial_cmp(&(4.0 * f64::EPSILON * (1.0 + uv[0].abs().max(uv[1].abs()))))
            != Some(Ordering::Greater)
        {
            break;
        }
    }
    (uv[0].is_finite() && uv[1].is_finite()).then_some(uv)
}

/// The point nearest the curve's point at `t` on the side of `clip` the foot `uv` is
/// clamped to in the direction `a` (0 the `u`, 1 the `v`), by Newton along it. `None` where
/// it is not clamped there. A Newton step off the side cut back to it is no step along it
/// where the sides lean, so [`float_foot`] may stop short of that point.
fn slid_along(
    c: &Curve,
    n: &NurbsSurface<3>,
    clip: [Ivl; 2],
    t: f64,
    mut uv: [f64; 2],
    a: usize,
) -> Option<[f64; 2]> {
    let at = *uv.get(a)?;
    let side = clip.get(a)?;
    if at != side.lo && at != side.hi {
        return None;
    }
    let q = c.point(t).to_vec();
    let other = 1 - a;
    let room = *clip.get(other)?;
    for _ in 0..scx_algo::krawczyk::NEWTON_STEPS {
        let j = n.jet::<2>(uv, [Approach::Above; 2]).ok()?;
        let p = |k: usize| {
            let (i, k) = if other == 0 { (k, 0) } else { (0, k) };
            j.get(i, k).map(|x: [f64; 3]| Vec3::new(x[0], x[1], x[2]))
        };
        let (r, d, dd) = (p(0)? - q, p(1)?, p(2)?);
        let step = r.dot(d) / (d.dot(d) + r.dot(dd));
        if !step.is_finite() {
            return None;
        }
        let x = uv.get_mut(other)?;
        let next = (*x - step).clamp(room.lo, room.hi);
        let moved = (next - *x).abs();
        *x = next;
        if moved <= 4.0 * f64::EPSILON * (1.0 + next.abs()) {
            break;
        }
    }
    Some(uv)
}

/// The curve parameter a hit starts at.
fn start(h: &CurveSurfaceHit) -> f64 {
    match h {
        CurveSurfaceHit::Point { t, .. } => *t,
        CurveSurfaceHit::Overlap { t } => t.min(),
    }
}

/// [`intersect_core`]'s search, after the steps that decide a line up front.
///
/// The coincidence check of a certified call only refuses. Over a `part` of a box across a seam it
/// follows the curve over the seam onto the other part, and would leave the whole box undecided for
/// a curve along the seam, where the search proves each part's stretch and the two are joined
/// (row `PF10413`). So on a tube with straight rulings ([`over_seam::straight_tube`]) a curve it
/// refuses is asked about once more, with its feet held on the part's side of the seam, and searched
/// if it is not refused then ([`Told::OverSeam`]): a run found so is an answer only where
/// [`over_seam::run_holds`] proves it. On any other net the first refusal stands: there the search
/// has wrong answers of its own beside creases and poles, which the check keeps back.
#[allow(clippy::too_many_arguments)]
fn searched(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    n: &NurbsSurface<3>,
    (clip, cut): (Extent2d, [bool; 2]),
    tol: f64,
    floor: &mut Floor,
    ranged: Option<Ranged<'_, '_, '_, '_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<CurveSurfaceHit>, Told), SurfaceError> {
    let Some(hulls) = s.hulls() else {
        return Err(SurfaceError::Undecided { t: ce.mid() });
    };
    let Some(mut search) = Search::new(c, ce, n, &hulls, clip, tol, stop) else {
        return Ok((Vec::new(), Told::Proved));
    };
    search.joined = joined_seams(n, search.seams, search.clip, cut);
    search.floor = FLOOR_TOLS * floor.fine.min(tol);
    search.fine = floor.left;
    search.finest = search.floor.min(Resolution::DEFAULT.zone().mm());
    // The pin answers a line by its line intersector before any coincidence check, so a line
    // lying on the surface keeps its overlap answer from the search.
    let mid = ranged.map_or(MidFoot::Certified, |r| r.0);
    let line = is_line(c);
    let along = !line && search.coincident(mid, false, ranged.is_some(), budget)?;
    // perf: a second check, only for a curve along a tube's seam that was refused before.
    let over_seam = along
        && cut != [false; 2]
        && ranged.is_none()
        && over_seam::straight_tube(n, tol, budget, stop)?
        && !search.coincident(mid, true, false, budget)?;
    search.open = over_seam.then(Vec::new);
    if along && !over_seam {
        if ranged.is_none() {
            return Err(SurfaceError::Undecided { t: ce.mid() });
        }
        let proofs = ranged.map_or(Proofs::Prove, |r| r.2);
        let ranges = search.stretches(proofs, budget)?;
        if !ranges.is_empty() {
            let hits = ranges
                .into_iter()
                .map(|t| CurveSurfaceHit::Overlap { t })
                .collect();
            return Ok((hits, Told::Ranged));
        }
        // PF2675: the check samples a few points, and a curve touching the surface at some of
        // them (a circle tangent to a wall at two corners of its extent and at its own start)
        // reads as lying on it, where the stretches, walked over every piece, find none. Such
        // a curve lies on the surface nowhere (to the walk's step, as the stretches owe), so
        // it is searched as any other curve: the certified search decides its touches, or
        // leaves the call undecided. The pin answers it by its drop's ranges, none: no
        // meeting at all (`Surface::global_curve_intersect`), the touches lost.
        // perf: the stretches' walk, then the search, on such a curve (SD320: 5.6x the pin on a
        // fusion cap's join, the search's feet near the tangent corners).
    }
    if let Some((_, Hunt::Seeded(licence), proofs)) = ranged
        && !line
    {
        // perf: a call with a run of roots on a side line of the extent that neither a
        // stretch along the side nor the curve's drop explains pays the seeds, the drop and
        // then the certified search (PF3756, PF4388).
        if let Some(found) = search
            .seeded(licence, proofs, budget)
            .map_err(SurfaceError::from)?
        {
            floor.left = search.fine;
            let (hits, dropped) = found;
            return Ok((hits, if dropped { Told::Ranged } else { Told::Proved }));
        }
    }
    let ran = search.run(budget);
    floor.left = search.fine;
    ran.map_err(SurfaceError::from)?;
    let hits = search.answer(budget).map_err(SurfaceError::from)?;
    // perf: one nearest approach per side line of the extent for each touch (row PF5365).
    let hits = search
        .touches_to_sides(hits, &[], budget)
        .map_err(SurfaceError::from)?;
    floor.left = search.fine;
    let told = if over_seam {
        Told::OverSeam(search.open.take().unwrap_or_default())
    } else {
        Told::Proved
    };
    Ok((hits, told))
}

// ---------------------------------------------------------------- along a straight boundary

/// Whether the straight curve `c` ([`Curve::as_line`]) lies, over all of `ce`, within `tol` of
/// one span of a straight (degree-1) boundary of `n` inside `clip`: an
/// [`CurveSurfaceHit::Overlap`] over `ce`,
/// decided before any search (a box edge along a loft's polyline end, which [`Search`] cuts
/// to [`ALONG_PIECES`] and leaves undecided).
///
/// A boundary is a side of the domain whose knots are clamped there, so the surface along it
/// is its first or last row (or column) of the net; with degree 1 along it, each span is the
/// segment of two control points, whatever the weights. Certificate: the two ends `P0`, `P1`
/// of the line over `ce` (interval-evaluated) are within `tol` of the points `Q0`, `Q1` of
/// one segment at their clamped projections (interval-evaluated, the points from the
/// homogeneous net where rational). Then for every `l` in `[0, 1]` the point `(1 - l) Q0 +
/// l Q1` is on the segment and within `(1 - l)|P0 - Q0| + l |P1 - Q1| <= tol` of the line's
/// point at the same fraction, so all of `ce` lies within `tol` of the surface at the span's
/// parameters, which must lie in `clip`.
fn along_linear_boundary(
    c: &Curve,
    ce: &Extent1d,
    n: &NurbsSurface<3>,
    clip: &Extent2d,
    tol: f64,
) -> bool {
    if !(ce.min().is_finite() && ce.max().is_finite()) {
        return false;
    }
    let at = |t: f64| match c {
        Curve::Line(l) => Some(l.point_over(Ivl::from(t))),
        Curve::Nurbs(l) if c.as_line().is_some() && l.domain().contains_value(t, 0.0) => {
            Some(c.enclose_derivs_over::<1>(Ivl::from(t)).point)
        }
        _ => None,
    };
    let (Some(p0), Some(p1)) = (at(ce.min()), at(ce.max())) else {
        return false;
    };
    let ends = [p0, p1].map(|p| [p.x, p.y, p.z]);
    let net = n.points();
    let point = |i: usize, j: usize| -> Option<V3> {
        match (n.weighted_points(), n.weights()) {
            (Some(wp), Some(w)) => {
                let (wp, w) = (wp.get(i, j)?, Ivl::from(*w.get(i, j)?));
                Some(wp.map(|x| Ivl::from(x) / w))
            }
            _ => net.get(i, j).map(|p| p.map(Ivl::from)),
        }
    };
    let (rows, cols) = (net.nrows(), net.ncols());
    let sides = [
        (ParamAxis::U, false),
        (ParamAxis::U, true),
        (ParamAxis::V, false),
        (ParamAxis::V, true),
    ];
    sides.into_iter().any(|(across, at_max)| {
        let along = match across {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        if n.degree(along) != 1 || !clamped_at(n.knots(across), n.degree(across), at_max) {
            return false;
        }
        let (domain, reach, span_of) = match across {
            ParamAxis::U => (
                n.domain().x_interval(),
                clip.x_interval(),
                clip.y_interval(),
            ),
            ParamAxis::V => (
                n.domain().y_interval(),
                clip.y_interval(),
                clip.x_interval(),
            ),
        };
        let reaches = if at_max {
            reach.max() >= domain.max()
        } else {
            reach.min() <= domain.min()
        };
        if !reaches {
            return false;
        }
        let (count, line) = match across {
            ParamAxis::U => (cols, if at_max { rows - 1 } else { 0 }),
            ParamAxis::V => (rows, if at_max { cols - 1 } else { 0 }),
        };
        let at = |k: usize| match across {
            ParamAxis::U => point(line, k),
            ParamAxis::V => point(k, line),
        };
        let knots = n.knots(along);
        (0..count.saturating_sub(1)).any(|k| {
            let (Some(&k0), Some(&k1)) = (knots.get(k + 1), knots.get(k + 2)) else {
                return false;
            };
            if k0 >= k1 || k0 < span_of.min() || k1 > span_of.max() {
                return false;
            }
            let (Some(a), Some(b)) = (at(k), at(k + 1)) else {
                return false;
            };
            ends.iter().all(|&p| near_segment(p, a, b, tol))
        })
    })
}

/// Whether the knots' first (or, `at_max`, last) `degree + 1` are equal.
fn clamped_at(knots: &[f64], degree: usize, at_max: bool) -> bool {
    let end = if at_max { knots.last() } else { knots.first() };
    let Some(&end) = end else {
        return false;
    };
    let p1 = degree + 1;
    knots.len() >= p1
        && if at_max {
            knots.iter().rev().take(p1).all(|&k| k == end)
        } else {
            knots.iter().take(p1).all(|&k| k == end)
        }
}

/// Whether `p` is certainly within `tol` of the segment `a b`: of its point at the clamped
/// projection of `p`'s middle, each enclosed by intervals.
fn near_segment(p: V3, a: V3, b: V3, tol: f64) -> bool {
    let mid = |x: V3| Point3::from_array(x.map(Ivl::mid));
    let (_, s) = scx_num::line::nearest_on_segment(mid(p), mid(a), mid(b));
    let s = Ivl::from(s);
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    let q: V3 = [a0 + s * (b0 - a0), a1 + s * (b1 - a1), a2 + s * (b2 - a2)];
    let gap = sub(p, q);
    let d2 = dot(gap, gap);
    d2.is_finite() && d2.hi <= tol * tol * (1.0 - 4.0 * f64::EPSILON)
}

// ---------------------------------------------------------------- interval vectors

fn v3(v: Vec3<Ivl>) -> V3 {
    [v.x, v.y, v.z]
}

fn sub(a: V3, b: V3) -> V3 {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [a0 - b0, a1 - b1, a2 - b2]
}

fn dot(a: V3, b: V3) -> Ivl {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    a0 * b0 + a1 * b1 + a2 * b2
}

fn cross(a: V3, b: V3) -> V3 {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0]
}

/// The least heights of the partials' parallelogram: across `S_v` (`|S_u x S_v| / |S_v|`), the
/// least a unit of `u` moves off a `u` side's line, and across `S_u`. 0 where not had.
fn heights(su: V3, sv: V3) -> (f64, f64) {
    let n = cross(su, sv);
    // each component by its own square: the normal's may change sign over a wide box
    let size = |[x, y, z]: V3| Vec3::new(x, y, z).norm();
    let area = size(n);
    let over = |s: V3| {
        let h = (area / size(s)).lo;
        if h.is_finite() { h.max(0.0) } else { 0.0 }
    };
    (over(sv), over(su))
}

/// The least heights of the parallelogram of a `S_u` and a `S_v`, each as its enclosure holds,
/// in the tangent plane of any foot whose partials they hold too: over `S_v`, then over `S_u`.
/// 0 where the normals turn too far for one.
fn flat_heights(su: V3, sv: V3) -> [f64; 2] {
    let n = cross(su, sv);
    let area = dot(n, n) / Vec3::new(n[0], n[1], n[2]).norm();
    let over = |[x, y, z]: V3| {
        let h = (area / Vec3::new(x, y, z).norm()).lo;
        if h.is_finite() { h.max(0.0) } else { 0.0 }
    };
    [over(sv), over(su)]
}

/// `k`, a box about the feet of a piece of a curve, narrowed by how far each lies from the
/// foot `km` at its middle. The feet are `F = C - delta n`, so `F - F_m` is `step` (`C'` times
/// the time from the middle) less `delta n`, plus `dm n` for the middle's `delta`; it is also
/// `S_u du + S_v dv`. Read along `e` square to `S_v` in the sheet, that gives `du` with next to
/// nothing of `dv`, and so the other way. A box of `u` and `v` proved apart is as wide in `u`
/// as the curve is long in `v` where the partials are not square (row PF2812).
fn moved_from(
    k: [Ivl; 2],
    (km, dm): ([Ivl; 2], Ivl),
    (su, sv): (V3, V3),
    (n, delta): (V3, Ivl),
    step: V3,
) -> [Ivl; 2] {
    // the middle's normal and the piece's, each somewhere in `n`
    let normal = n.map(|x| x * dm - x * delta);
    let along = |x: Ivl, m: Ivl, s: V3, other: V3, by: Ivl| {
        let mid = |a: V3| a.map(|c| Ivl::from(c.mid()));
        let e = cross(mid(n), mid(other));
        let d = (dot(e, step) + dot(e, normal) - dot(e, other) * by) / dot(e, s);
        let near = m + d;
        if near.is_finite() {
            x.narrowed(near)
        } else {
            x
        }
    };
    let ([ku, kv], [mu, mv]) = (k, km);
    [
        along(ku, mu, su, sv, kv - mv),
        along(kv, mv, sv, su, ku - mu),
    ]
}

/// The largest magnitude of a component.
fn mag(a: V3) -> f64 {
    a.iter().fold(0.0_f64, |m, x| m.max(x.mag()))
}

fn finite<const N: usize>(a: &[Ivl; N]) -> bool {
    a.iter().all(|x| x.is_finite())
}

fn width(x: Ivl) -> f64 {
    x.hi - x.lo
}

/// `m^-1 r` for a symmetric `m`, by Cramer's rule; `None` where its determinant may be 0.
fn solved([[a, b], [_, d]]: [[Ivl; 2]; 2], [x, y]: [Ivl; 2]) -> Option<[Ivl; 2]> {
    let det = a * d - b.square();
    excludes_zero(det).then(|| [(d * x - b * y) / det, (a * y - b * x) / det])
}

fn excludes_zero(x: Ivl) -> bool {
    x.lo > 0.0 || x.hi < 0.0
}

/// `k` met with `y`, or `None` where they do not meet: a box proved over a box wider than
/// `y` answers only for the part in `y` ([`Search::foot_at`]).
fn held_in(k: [Ivl; 2], y: [Ivl; 2]) -> Option<[Ivl; 2]> {
    let [ku, kv] = k;
    let [yu, yv] = y;
    Some([ku.meet(yu)?, kv.meet(yv)?])
}

fn mids<const N: usize>(columns: &[[Ivl; N]; N]) -> [[f64; N]; N] {
    columns.map(|c| c.map(Ivl::mid))
}

/// The Jacobian by rows from its columns.
fn rows<const N: usize>(columns: &[[Ivl; N]; N]) -> [[Ivl; N]; N] {
    core::array::from_fn(|r| {
        core::array::from_fn(|c| {
            columns
                .get(c)
                .and_then(|col| col.get(r))
                .copied()
                .unwrap_or_else(Ivl::whole)
        })
    })
}

/// What Krawczyk's operator says of a box.
enum Test<const N: usize> {
    /// No root in it.
    None,
    /// Exactly one root in the box, held by the operator's image (met with the box).
    Unique([Ivl; N]),
    /// Neither.
    Open,
}

/// Krawczyk's operator over `x` about `mid`, with the inverse `c` (rows) of the Jacobian
/// there, the system `f` at `mid` and its Jacobian `columns` over `x`.
fn k_test<const N: usize>(
    mid: &[f64; N],
    c: &[[f64; N]; N],
    f: &[Ivl; N],
    columns: &[[Ivl; N]; N],
    x: &[Ivl; N],
) -> Test<N> {
    let (cm, _) = contraction(c, &rows(columns));
    let k = k_operator(mid, c, f, &cm, x);
    if k.iter().zip(x).any(|(a, b)| a.hi < b.lo || a.lo > b.hi) {
        return Test::None;
    }
    if !k.iter().zip(x).all(|(a, b)| a.lo > b.lo && a.hi < b.hi) {
        return Test::Open;
    }
    let mut out = k;
    for (o, b) in out.iter_mut().zip(x) {
        *o = o.narrowed(*b);
    }
    Test::Unique(out)
}

/// The end of `side` that the root box side `x` holds, its lower end first: a root proved in a
/// box that holds an end of the curve or a side of the extent is taken there.
fn on_end(x: Ivl, side: Ivl) -> Option<f64> {
    [side.lo, side.hi]
        .into_iter()
        .find(|&e| x.lo <= e && e <= x.hi)
}

/// Each side's width times `reach`: the cut that weighs a side's parameter width with its
/// image, kept on a surface with a pole ([`Search::search_range`]).
fn widths_times(x: &[Ivl; 3], reach: [f64; 3]) -> [f64; 3] {
    let [u, v, t] = *x;
    let [ru, rv, rt] = reach;
    [width(u) * ru, width(v) * rv, width(t) * rt]
}

/// The image a search box may have along a parameter for its feet to be proved
/// ([`Search::split_reach`]): `T / 8`, `T = least / bend` the image over which the partial
/// turns by its own length, `least` its least squared length and `bend` the most length of
/// its second partial. Zero where that is not a number.
fn feet_target(least: f64, bend: f64) -> f64 {
    let t = least / bend / 8.0;
    if t.is_nan() { 0.0 } else { t }
}

/// The largest length a 3-vector enclosure holds.
fn length(a: V3) -> f64 {
    a.iter().map(|c| c.mag() * c.mag()).sum::<f64>().sqrt()
}

/// The least squared length a 3-vector enclosure holds.
fn least_sq(a: V3) -> f64 {
    a.iter().map(|c| c.mig() * c.mig()).sum()
}

/// The two halves of `x` across the side whose image is widest: `reach`, each side's width
/// times the largest magnitude in its column, or the side's width where that is not a
/// positive number. `None` when that side cannot be split in `f64`.
fn halve<const N: usize>(x: &[Ivl; N], reach: &[f64; N]) -> Option<[[Ivl; N]; 2]> {
    let mut best: Option<(usize, f64)> = None;
    for (i, (side, &s)) in x.iter().zip(reach).enumerate() {
        let w = width(*side);
        let r = if s.is_finite() && s > 0.0 { s } else { w };
        if best.is_none_or(|(_, b)| r > b) {
            best = Some((i, r));
        }
    }
    let (best, _) = best?;
    let side = x.get(best)?;
    let [lo, hi] = halves(*side)?;
    let (mut a, mut b) = (*x, *x);
    *a.get_mut(best)? = lo;
    *b.get_mut(best)? = hi;
    Some([a, b])
}

/// An interval's two halves, `None` when it holds no double inside.
fn halves(x: Ivl) -> Option<[Ivl; 2]> {
    let m = 0.5 * (x.lo + x.hi);
    (m > x.lo && m < x.hi).then(|| [Ivl::new(x.lo, m), Ivl::new(m, x.hi)])
}

// ---------------------------------------------------------------- the curve's range

/// The curve's parameter range to search: `ce`, one turn of a closed conic from
/// `ce.min()`, a line's `t` through `bbox`, and an open conic's `t` past which it is
/// farther from `bbox`'s middle than its corners are. `None` where nothing is left.
fn range(c: &Curve, ce: &Extent1d, bbox: &Extent3d) -> Option<(Ivl, bool)> {
    let full = Ivl::new(ce.min(), ce.max());
    let mid = bbox.mid();
    let reach = 0.5 * bbox.size().length();
    let out = |a: f64, b: f64| {
        let r = full.meet(Ivl::new(a, b))?;
        r.is_finite().then_some(r)
    };
    match c {
        Curve::Line(l) => {
            let [a, b] = slab(bbox, l.origin(), l.direction())?;
            out(a, b).map(|r| (r, false))
        }
        Curve::Circle(_) | Curve::Ellipse(_) if ce.length() >= TAU => {
            Some((Ivl::new(ce.min(), ce.min() + TAU), true))
        }
        Curve::Circle(_) | Curve::Ellipse(_) => full.is_finite().then_some((full, false)),
        Curve::Parabola(p) => {
            // |P(s) - V| >= F s^2.
            let f = p.focal().mm();
            let d = (p.frame().origin() - mid).length() + reach;
            let s = (d / f).sqrt() * (1.0 + 1e-12) + 1e-12;
            out(-s, s).map(|r| (r, false))
        }
        Curve::Hyperbola(h) => {
            // |H(t) - C| >= a cosh t.
            let a = h.semi_x().mm();
            let d = (h.frame().origin() - mid).length() + reach;
            // acosh(x) <= ln(2x) for x >= 1: a range a little long is still a bound
            let s = fmath::ln(2.0 * (d / a).max(1.0)) * (1.0 + 1e-12) + 1e-12;
            out(-s, s).map(|r| (r, false))
        }
        Curve::Nurbs(n) => {
            let d = n.domain();
            out(d.min(), d.max()).map(|r| (r, false))
        }
        _ => None,
    }
}

/// The `t` range over which `o + t d` lies in `b`, widened by a few ulps for the rounding.
fn slab(b: &Extent3d, o: Point3, d: Vec3) -> Option<[f64; 2]> {
    let (lo, hi) = (b.min(), b.max());
    let mut t = [f64::NEG_INFINITY, f64::INFINITY];
    for (o, d, lo, hi) in [
        (o.x, d.x, lo.x, hi.x),
        (o.y, d.y, lo.y, hi.y),
        (o.z, d.z, lo.z, hi.z),
    ] {
        clip_slab(&mut t, o, d, lo, hi)?;
    }
    Some(t)
}

/// `t` clipped to where `o + t d` is in `[lo, hi]`; `None` where it is nowhere.
fn clip_slab(t: &mut [f64; 2], o: f64, d: f64, lo: f64, hi: f64) -> Option<()> {
    let [t0, t1] = t;
    if d == 0.0 {
        return (lo <= o && o <= hi).then_some(());
    }
    let (a, b) = ((lo - o) / d, (hi - o) / d);
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    let pad =
        4.0 * f64::EPSILON * (a.abs().max(b.abs()) + (o.abs() + lo.abs().max(hi.abs())) / d.abs());
    *t0 = t0.max(a - pad);
    *t1 = t1.min(b + pad);
    (*t0 <= *t1).then_some(())
}

/// A NURBS curve's Bézier pieces met with `range`, each with its control hull's box
/// ([`Curve::enclose_over`]); empty for the other kinds.
fn nurbs_pieces(c: &Curve, range: Ivl) -> Vec<(Ivl, Option<Extent3d>)> {
    let Curve::Nurbs(n) = c else {
        return Vec::new();
    };
    let breaks: Vec<f64> = n.knot_vector().breakpoints().map(|(k, _)| k).collect();
    let mut out = Vec::with_capacity(breaks.len());
    for w in breaks.windows(2) {
        let &[a, b] = w else { continue };
        let (lo, hi) = (a.max(range.lo), b.min(range.hi));
        if lo >= hi {
            continue;
        }
        let p = c.enclose_over(lo, hi);
        let bx = Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi);
        out.push((Ivl::new(lo, hi), bx));
    }
    if out.is_empty() && range.lo <= range.hi {
        // A range of one point: the piece it lies in.
        let p = c.point_over(range);
        let bx = Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi);
        out.push((range, bx));
    }
    out
}

// ---------------------------------------------------------------- the search

/// One patch to search: its hull's index, its rectangle clipped to the extent, and its
/// span indices.
#[derive(Debug, Clone, Copy)]
struct Job {
    hull: usize,
    /// Its place in [`Search::jobs`] (and [`Search::slack`]).
    index: usize,
    clip: [Ivl; 2],
    span: [usize; 2],
}

/// Merges each job whose clip, in one direction, is no wider than the rounding at the knot it
/// lies against into its neighbour across that knot (the job with the same clip in the other
/// direction that ends on that knot), so the search never sees the sliver; the neighbour's clip
/// grows to cover it. Its box stays its own patch's (the sliver's is the whole next patch's
/// hull): over the sliver the neighbour's patch moves only by rounding, well inside the `tol`
/// its box is grown by. Only a thin job looks for its neighbour, so the pass is linear in the
/// jobs where there is no sliver. u first, then v, so a corner sliver goes to its u neighbour and
/// then, with it, to the v neighbour.
///
/// Such a sliver is a patch the clip reaches only by rounding: a face's uv box made from its
/// trim curves passes a knot of the surface by the rounding of whatever made those curves
/// (booleans/1140: v to 0.25 + 1.2e-15, past the knot at 0.25 by 5.4 units in the last place
/// of 1). On it no box can be halved, and Krawczyk neither proves nor excludes a root near the
/// knot, so the search would halt `Undecided`. The cutoff is that rounding: a parameter made
/// by rounded arithmetic from values of the size of the knot `k` is off by some units in the
/// last place of `max(|k|, 1)`, bounded as a trim piece's range past the knots is,
/// [`KNOT_RANGE_SLACK`] (64 units) times `max(|k|, 1)`. Over that stretch the neighbour is its
/// own polynomial continued past the knot (as [`NurbsSurface::partials_over_piece`] encloses
/// it), off the surface by the parameter's rounding times the partials: the rounding of a
/// point on the knot line. The pin reads the face's domain by tolerance, with no pieces. A
/// sliver with no neighbour among the jobs (nothing else meets the clip) is kept.
///
/// That rounding is a point's, so it is measured in space as well (PF1575): a sliver is also
/// thin where its image across it, its width times the largest speed of the surface that way
/// (the first partial enclosed over the sliver, on its own piece and on the neighbour's piece
/// continued over it, [`image_thin`]), is within [`KNOT_RANGE_SLACK`] times the size of its
/// points. A parameter read back from a point by inversion is off by the point's rounding over
/// the speed, not by the knot's: the traced wall's cap (`traced_wall`, the round past its
/// strip) has v to 3 + 5.3e-14, past the knot at 3 by 120 units in the last place of 3 (over
/// the parameter cutoff, 4.3e-14), yet across it the wall moves 5.3e-14 mm among points of
/// size 10, 30 units in their last place. Both cutoffs are the same 64 units of rounding, of the
/// knot's size and of the points' size; neither reaches a tolerance.
///
/// perf: one first-partial enclosure of the piece for each patch the clip cuts short in the
/// direction merged (the patches along the face's uv box), and one of the neighbour's piece
/// for each such patch thin in space (PF1575).
fn merge_slivers(n: &NurbsSurface<3>, jobs: &mut Vec<Job>, boxes: &mut Vec<Extent3d>) {
    // a clip as [along the direction merged, across it], and back (the swap is its own inverse)
    let turn = |c: [Ivl; 2], v: bool| {
        let [x, y] = c;
        if v { [y, x] } else { [x, y] }
    };
    for v in [false, true] {
        let mut i = 0;
        while let Some(&s) = jobs.get(i) {
            let [along, across] = turn(s.clip, v);
            let (lo, hi) = (along.lo, along.hi);
            let thin = |k: f64| hi - lo <= KNOT_RANGE_SLACK * k.abs().max(1.0);
            // in space, only for a patch the clip cuts short that way (a whole span is no
            // rounding's sliver): on its own piece now, on the neighbour's below
            let knots = n
                .knot_vector(if v { ParamAxis::V } else { ParamAxis::U })
                .knots();
            let [su, sv] = s.span;
            let i_span = if v { sv } else { su };
            let cut = knots
                .get(i_span)
                .zip(knots.get(i_span + 1))
                .is_some_and(|(&a, &b)| hi - lo < b - a);
            let spaced = cut && image_thin(n, s.span, s.clip, v);
            // most jobs are no sliver: only a thin one looks for its neighbour
            let next = (thin(lo) || thin(hi) || spaced)
                .then(|| {
                    jobs.iter().enumerate().position(|(m, j)| {
                        let [ja, jc] = turn(j.clip, v);
                        let at = |k: f64| thin(k) || (spaced && image_thin(n, j.span, s.clip, v));
                        m != i
                            && jc.lo == across.lo
                            && jc.hi == across.hi
                            && ((ja.hi == lo && at(lo)) || (ja.lo == hi && at(hi)))
                    })
                })
                .flatten();
            let Some(m) = next else {
                i += 1;
                continue;
            };
            if let Some(j) = jobs.get_mut(m) {
                let [ja, jc] = turn(j.clip, v);
                j.clip = turn([ja.hull(along), jc], v);
            }
            jobs.remove(i);
            boxes.remove(i);
        }
    }
}

/// Whether `clip` is thin in space across direction `v` (u where false) on the piece of `n`
/// on `span` (continued past its knots where `clip` reaches out): the clip's width that way
/// times the largest speed of the piece that way over `clip` (its first partial, enclosed) is
/// within [`KNOT_RANGE_SLACK`] times the size of its points there (at least 1). False where the
/// enclosure is not had or not finite.
fn image_thin(n: &NurbsSurface<3>, span: [usize; 2], clip: [Ivl; 2], v: bool) -> bool {
    let Ok(jet) = n.partials_over_piece::<1>(span, clip, About::Middle) else {
        return false;
    };
    let Some(d) = (if v { jet.get(0, 1) } else { jet.get(1, 0) }) else {
        return false;
    };
    let sup = |x: Ivl| x.lo.abs().max(x.hi.abs());
    let speed = (d.iter().map(|&x| sup(x) * sup(x)).sum::<f64>()).sqrt();
    let size = jet.point().iter().map(|&x| sup(x)).fold(1.0, f64::max);
    let width = if v { clip[1] } else { clip[0] };
    let across = (width.hi - width.lo) * speed;
    across.is_finite() && across <= KNOT_RANGE_SLACK * size
}

/// The item of a tree node: the first patch below it.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Item {
    job: usize,
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct NoObject;

impl SolutionObject for NoObject {
    fn parameter_count(&self) -> Option<usize> {
        Some(3)
    }
    fn parameter_interval(&self, _axis: usize) -> Option<Extent1d> {
        None
    }
    fn tolerance(&self) -> f64 {
        0.0
    }
}

/// What a search box's feet are ([`Search::feet_in`]).
#[derive(Debug, Clone, Copy)]
enum Found {
    /// Proved over the first box, in the second.
    Feet([Ivl; 2], [Ivl; 2]),
    /// None in the box.
    Empty,
}

/// The most pieces [`Search::stays_between`] reads of the curve between two points within `tol` of
/// one another.
const VISIT_PIECES: usize = 256;

/// A crossing found: its `t` and `uv`.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Root {
    t: f64,
    uv: Point2,
}

/// A foot piece the patch search found, left for [`Search::feet`] until every patch is
/// searched (BO-tilt, 81 §34): `roots` and `stretches` are how many of each the search had
/// when it found the piece, so its findings go back in that order.
#[derive(Debug, Clone, Copy)]
struct Pending {
    job: Job,
    y: [Ivl; 2],
    t: Ivl,
    roots: usize,
    stretches: usize,
}

/// How near the face a piece of a curve is whose feet lie past a side of the extent, read
/// from its `|delta|` ([`Search::edge`]).
#[derive(Debug, Clone, Copy)]
struct Edge {
    /// Where `|delta|` is at most this, the piece is within `tol` of the face. Negative where
    /// no `|delta|` shows it.
    near: f64,
    /// Where `|delta|` is past this, the piece is farther than `tol` from the face. Negative
    /// where every `|delta|` is.
    far: f64,
    /// Whether the feet's reach past the side is proved above 0 and enclosed to a small part of
    /// `tol` ([`EDGE_PARTS`]): cutting the piece tells no more.
    narrow: bool,
}

/// How many boxes [`Search::covered`] reads for one that holds its own reach: each is a
/// quarter wider than the one before asks, so a few settle a side whose partials change by a
/// part of themselves over the reach; one that needs more has none.
const COVERS: usize = 5;

/// The part of `tol` the feet's reach past a side of the extent is read to, and of the floor a
/// piece there is cut to, before what it leaves open is unsure ([`Search::feet`]).
const EDGE_PARTS: f64 = 64.0;

/// The farthest from the surface an overlap's end may stand for a coincidence of `tol`, a 64th
/// of it more, rounded down: proved at each end of a certified [`crate::CurveSurfaceHit::Overlap`]
/// on a NURBS surface. What takes such an end for within `tol` asks this of it.
// The part is `EDGE_PARTS`', proved by `Search::end_placed`.
#[must_use]
pub fn end_reach(tol: f64) -> f64 {
    (Ivl::from(tol) * Ivl::from(1.0 + 1.0 / EDGE_PARTS)).lo
}

/// A place of a curve kept for comparing with others ([`Gate`]).
#[derive(Clone)]
struct Place {
    t: f64,
    point: Point3,
    /// The stored point and the true one it is rounded from, enclosed once, when first asked for.
    held: OnceCell<[Ivl; 3]>,
}

/// Tells places of the curve `c` farther than `tol` from one another apart.
struct Gate<'a> {
    c: &'a Curve,
    tol: f64,
    stop: &'a Stop,
}

impl Gate<'_> {
    fn place(&self, t: f64) -> Place {
        Place {
            t,
            point: self.c.point(t),
            held: OnceCell::new(),
        }
    }

    /// Whether `a` and `b` are proved farther than `tol` from one another: the two stored points,
    /// and the true ones they are rounded from. The stored points' distance alone does not say it:
    /// two places a hair within `tol` can be read a rounding past it (PF9667, t2's review 1344O).
    /// Two not proved apart are asked by proof whether they are one contact.
    // perf: a unit for the pair, and one for each place's enclosure, made once and only where the
    // stored points are farther than `tol` from another's.
    fn apart(&self, a: &Place, b: &Place, budget: &mut Budget) -> Result<bool, Halt> {
        self.step(budget)?;
        self.compare(a, b, budget)
    }

    /// [`Self::apart`], the pair's unit charged before.
    fn compare(&self, a: &Place, b: &Place, budget: &mut Budget) -> Result<bool, Halt> {
        if a.point.distance(b.point) <= self.tol {
            return Ok(false);
        }
        let (a, b) = (self.held(a, budget)?, self.held(b, budget)?);
        let tol = Ivl::from(self.tol);
        Ok(distance_squared(a, b).lo > (tol * tol).hi)
    }

    fn held(&self, a: &Place, budget: &mut Budget) -> Result<[Ivl; 3], Halt> {
        if let Some(held) = a.held.get() {
            return Ok(*held);
        }
        self.step(budget)?;
        let (c, p) = (self.c.point_over(Ivl::from(a.t)), a.point);
        let held = [(c.x, p.x), (c.y, p.y), (c.z, p.z)].map(|(c, p)| c.hull(Ivl::from(p)));
        Ok(*a.held.get_or_init(|| held))
    }

    fn step(&self, budget: &mut Budget) -> Result<(), Halt> {
        budget.charge(1).map_err(Halt::Exhausted)?;
        self.stop.check().map_err(|_| Halt::Stopped)
    }
}

/// Places of a curve by their enclosures along one axis, asked for those not proved farther than the
/// gate's tolerance from another along it. The rest are apart, as [`Gate::apart`] proves it.
struct Beside<'a> {
    gate: Gate<'a>,
    axis: usize,
    /// Each place with its number, by the lower end of its enclosure.
    places: BTreeMap<(InOrder, usize), Place>,
    /// The widest enclosure among them.
    widest: f64,
}

impl<'a> Beside<'a> {
    /// None yet; the axis is the one `points` go farthest along.
    fn new(gate: Gate<'a>, points: &(impl Iterator<Item = Point3> + Clone)) -> Self {
        let along = |x: fn(Point3) -> f64| {
            let (lo, hi) = (points.clone().map(x))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |a, x| {
                    (a.0.min(x), a.1.max(x))
                });
            hi - lo
        };
        let [x, y, z] = [along(|p| p.x), along(|p| p.y), along(|p| p.z)];
        let axis = if x >= y && x >= z {
            0
        } else if y >= z {
            1
        } else {
            2
        };
        Self {
            gate,
            axis,
            places: BTreeMap::new(),
            widest: 0.0,
        }
    }

    fn over(&self, place: &Place, budget: &mut Budget) -> Result<Ivl, Halt> {
        let [x, y, z] = self.gate.held(place, budget)?;
        Ok([x, y, z].get(self.axis).copied().unwrap_or(x))
    }

    fn add(&mut self, number: usize, place: Place, budget: &mut Budget) -> Result<(), Halt> {
        let over = self.over(&place, budget)?;
        self.widest = (self.widest).max((Ivl::from(over.hi) - Ivl::from(over.lo)).hi);
        self.places.insert((InOrder(over.lo), number), place);
        Ok(())
    }

    /// The numbers of the places not proved apart from `here`, the last first.
    // perf: a unit for `here`'s enclosure, which its lookup goes with, and one for each place the axis
    // does not tell apart from it.
    fn of(&self, here: &Place, budget: &mut Budget) -> Result<Vec<usize>, Halt> {
        let over = self.over(here, budget)?;
        let tol = Ivl::from(self.gate.tol);
        let first = (Ivl::from(over.lo) - tol - Ivl::from(self.widest)).lo;
        let last = (Ivl::from(over.hi) + tol).hi;
        let mut near = Vec::new();
        let from = (InOrder(first), 0);
        for ((lo, number), there) in self.places.range(from..) {
            if lo.0 > last {
                break;
            }
            self.gate.step(budget)?;
            if !self.gate.compare(there, here, budget)? {
                near.push(*number);
            }
        }
        near.sort_unstable_by(|a, b| b.cmp(a));
        Ok(near)
    }
}

/// `t` a turn on: the sum is rounded, and so is the turn (`TAU` is the number below it).
fn a_turn_on(t: f64) -> Ivl {
    Ivl::from(t) + Ivl::new(TAU, TAU.next_up())
}

/// Where the crossing at `t` lies in a run over `(lo, hi)`: `t`, or, only in a run read across
/// the start of a closed curve's turn (`wraps`), `t` a turn on. `None` where it is not of the run.
fn place_in((lo, hi): (f64, f64), wraps: bool, t: f64) -> Option<f64> {
    [Some(t), wraps.then_some(t + TAU)]
        .into_iter()
        .flatten()
        .find(|x| (lo..=hi).contains(x))
}

/// The most parts [`Search::strip`] reads of a strip past a side: a few times `tol` deep
/// and long, all but the part next to the curve clear at once.
const STRIP_BOXES: usize = 64;

/// The least sine at which a curve crosses a side of the surface, or a crease, rather than runs along
/// it ([`Search::crossed_sides`], [`Search::runs_along`]): the pin's `COINCIDENT_TANGENT_SINE`, below which an edge runs in
/// the face, not across, as the join has it.
const LEAST_LEAVING: f64 = 0.017;

/// The most halvings [`Search::leaves_from_end`] cuts a stretch by.
const LEAVE_HALVINGS: u32 = 8;

/// A stretch of `t` over which the curve is within `tol` of the surface (or may be).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Stretch {
    lo: f64,
    hi: f64,
    /// `delta'` may vanish on it: a possible turning point.
    turning: bool,
    /// The least `|delta|` at its middle, for the tangent's place.
    near: f64,
    /// A `t` and a `uv` near the foot there.
    at: f64,
    uv: Point2,
    /// Where its feet reach against the surface's extent.
    feet: Feet,
    /// Its feet reach a crease of the surface inside the extent: a knot line where the
    /// surface is only C0 by its knots ([`Search::crease_of`]).
    crease: Option<Crease>,
    /// For a stretch whose feet are not proved inside the extent: its job's place in
    /// [`Search::jobs`] and a box holding the one foot of every `t` in it, for
    /// [`Search::leaves_from_end`].
    foot: Option<(usize, [Ivl; 2])>,
    /// For a turning stretch: its job's place in [`Search::jobs`] and the box
    /// proved to hold the feet of every `t` in it, for [`Search::bent_over`].
    sheet: Option<(usize, [Ivl; 2])>,
    /// For a stretch of a monotone piece: the boxes proved about the feet of the piece's low
    /// and high ends, on the branch of the surface the piece's feet lie on
    /// ([`Search::foot_at`]), for [`Search::end_hit`].
    ends: Option<[[Ivl; 2]; 2]>,
    /// Whether the curve at its low and high end is proved within [`end_reach`] of the
    /// surface by `delta` there ([`Search::monotone`]). Not proved is not far:
    /// [`Search::end_placed`] measures such an end where it is to end an overlap.
    held: [bool; 2],
    /// The side of the surface (whether `delta` is positive) the curve leaves the tolerance by
    /// at its low and high end, where its own monotone piece proves `delta` beyond the tolerance
    /// there ([`Search::monotone`]); `None` where it does not.
    left: [Option<bool>; 2],
}

/// The knot lines inside the extent, only C0 by their knots, that a box of feet holds.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Crease {
    /// One, across this axis at this parameter.
    Line(ParamAxis, f64),
    /// More than one.
    Several,
}

/// Where a stretch's feet reach against the surface's extent.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Feet {
    /// Within the extent, and not within the coincidence of a side ([`Search::beside`]).
    Inside,
    /// Within the coincidence of a side's line, read in the uv ([`Search::beside`],
    /// [`Search::on_clip`]): they lie on the side line, so the curve has not left the extent
    /// there. A run of such stretches that reaches nothing else at either end is a touch
    /// along the edge line, not an overlap (row PF2048, [`Search::answer`]).
    OnSide,
    /// Past the extent.
    Past,
}

/// The turn of a stretch is taken at its one end where `delta'` there is under this share of what it is
/// at the other, and halfway about half: a curve that starts on its touch has `delta'` 0 there to the
/// rounding of the foot alone. A choice of the place, no proof: three slopes do not bound how far off the
/// turn is. That there is a contact, and how many, is told before and apart from it.
const TURN_AT_END: f64 = 1.0 / 1_048_576.0;

/// The least and the greatest `t` of `best` and the turning stretches of `run` that share an end with
/// it, to the rounding of `t`, their feet against the extent as its own are.
fn with_next(run: &[Stretch], best: &Stretch) -> (f64, f64) {
    let at = |a: f64, b: f64| (a - b).abs() <= TOUCH_REL * (b.abs() + 1.0);
    run.iter()
        .filter(|s| s.turning && s.feet == best.feet)
        .fold((best.lo, best.hi), |(lo, hi), s| {
            (
                if at(s.hi, best.lo) { lo.min(s.lo) } else { lo },
                if at(s.lo, best.hi) { hi.max(s.hi) } else { hi },
            )
        })
}

/// The stretch of `run` nearest the surface of those that may turn.
fn nearest_turn(run: &[Stretch]) -> Option<&Stretch> {
    run.iter()
        .filter(|s| s.turning)
        .min_by(|a, b| a.near.total_cmp(&b.near).then(a.at.total_cmp(&b.at)))
}

/// Whether the curve goes through the surface over `run`: no piece of it turns, and at its two ends
/// `delta` is proved beyond the tolerance on opposite sides. It then meets the surface once: where
/// that is past a side of the extent no root says so, and the run is a touch of the side, not an
/// overlap. A curve that stays within the tolerance to its own end is not proved to leave.
fn goes_through(run: &[Stretch]) -> bool {
    let sign = |at_lo: bool| -> Option<bool> {
        let end = |s: &Stretch| if at_lo { s.lo } else { -s.hi };
        let bound = run.iter().map(end).fold(f64::INFINITY, f64::min);
        let mut at = run
            .iter()
            .filter(|s| end(s) <= bound)
            .map(|s| if at_lo { s.left[0] } else { s.left[1] });
        let first = at.next()??;
        at.all(|s| s == Some(first)).then_some(first)
    };
    !run.iter().any(|s| s.turning)
        && matches!((sign(true), sign(false)), (Some(a), Some(b)) if a != b)
}

impl Stretch {
    /// Its feet reach past the surface's extent (on a side line or beyond).
    fn edge(&self) -> bool {
        self.feet != Feet::Inside
    }
}

/// The surface and patch enclosed over a box, for Krawczyk on `F = S - C`.
struct Enclosed {
    /// `S - o` over the box, `o` the curve's point at the middle of its `t`.
    s: V3,
    /// The curve's centre less `o`, for a circle (`None` for any other curve).
    centre: Option<V3>,
    f: V3,
    columns: [V3; 3],
    /// `(S_u x S_v) . C'`.
    g: Ivl,
    /// `|S_u x S_v|`.
    normal: Ivl,
    /// The side's width times the largest magnitude of its column.
    reach: [f64; 3],
}

/// The patches a search over one clip and tolerance visits, built once for them and kept on
/// the surface's hulls ([`Hulls::index`], row PF4799), as the pin keeps one cache, its tree
/// built, on the surface (`smsurf_GetSurfaceCache`, `Surface::global_curve_intersect_in`)
/// and hands it to every curve-surface call: a boolean asks one face for each edge it
/// meets, the same patches and tree each time. Nothing in it reads the curve.
struct Patches {
    /// Each patch meeting the clip, clipped, slivers merged ([`merge_slivers`]).
    jobs: Vec<Job>,
    /// The tree of their boxes, each its hull's grown by `tol`, and the union of those
    /// boxes; `None` where there are no patches (or no tree of them).
    found: Option<(SplitTree<Item>, Extent3d)>,
}

impl Patches {
    /// The patches of `n` (with its `hulls`) meeting `clip`, their boxes grown by `tol`.
    fn of(n: &NurbsSurface<3>, hulls: &Hulls, clip: Extent2d, tol: f64) -> Self {
        let mut jobs = Vec::new();
        let mut boxes = Vec::new();
        let (ku, kv) = (n.knot_vector(ParamAxis::U), n.knot_vector(ParamAxis::V));
        for k in 0.. {
            let Some(hull) = hulls.get(k) else { break };
            let uv = hull.uv();
            let Some(part) = uv.intersect(clip) else {
                continue;
            };
            let m = uv.mid();
            let (Ok(su), Ok(sv)) = (ku.span(m.x, Approach::Above), kv.span(m.y, Approach::Above))
            else {
                continue;
            };
            let Some(b) = hull.bbox().and_then(|b| b.expanded(tol)) else {
                continue;
            };
            jobs.push(Job {
                hull: k,
                index: 0,
                clip: [
                    Ivl::new(part.x_min(), part.x_max()),
                    Ivl::new(part.y_min(), part.y_max()),
                ],
                span: [su, sv],
            });
            boxes.push(b);
        }
        merge_slivers(n, &mut jobs, &mut boxes);
        for (i, j) in jobs.iter_mut().enumerate() {
            j.index = i;
        }
        let all = boxes.iter().copied().reduce(Extent3d::union);
        let found = all.and_then(|all| Some((tree(&boxes)?, all)));
        Self { jobs, found }
    }
}

/// How far past the sides of a patch's clip its feet are read, per direction
/// ([`Search::band`]).
#[derive(Clone, Copy)]
struct Band {
    /// The coincidence: a foot that far past a side is within `tol` of it.
    on: [f64; 2],
    /// The reach: a point of the curve within `tol` of the side has a foot nearer than this
    /// ([`Search::covered`]). Both endless where it is not had.
    near: [f64; 2],
}

/// How a patch's sides turn, for the cut ([`Search::split_reach`]).
#[derive(Debug, Clone, Copy)]
struct Bend {
    /// `|S_uu|` and `|S_vv|` over the patch, each the largest length its enclosure holds.
    most: [f64; 2],
    /// The patch's own widths.
    whole: [f64; 2],
    /// The rounding of its points, below which no image is told from none.
    fine: f64,
}

struct Search<'a> {
    c: &'a Curve,
    ce: Extent1d,
    n: &'a NurbsSurface<3>,
    hulls: &'a Hulls,
    clip: [Ivl; 2],
    tol: f64,
    /// The image size a box, and the curve length a piece, is cut to before it is undecided
    /// or a possible turning point: [`FLOOR_TOLS`] tolerances, or finer ([`intersect_fine`]).
    floor: f64,
    /// The image size a box at the floor that nothing decides is cut on to before the call is
    /// undecided: the default resolution where the tolerance is wider, as at an edge recorded to
    /// 0.01, else the floor.
    finest: f64,
    stop: &'a Stop,
    /// The units one step charges: the control points of one piece of the surface.
    step_cost: u64,
    range: Ivl,
    closed: bool,
    /// The patches over the clip and their tree, kept on the hulls for the clip and `tol`
    /// ([`Patches::of`]).
    patches: Arc<Patches>,
    /// A conic's interval box over the range, a NURBS curve's union of its pieces' (a
    /// line's slab is exact).
    curve_box: Option<Extent3d>,
    /// A NURBS curve's Bézier pieces in the range: each one's `t` and its control hull's
    /// box (`None` where the hull is not finite: it may meet anything). Empty for the
    /// other kinds.
    pieces: Vec<(Ivl, Option<Extent3d>)>,
    /// The sides of the surface that are exactly one point, each with its fixed parameter and
    /// the point.
    poles: Vec<(ParamAxis, f64, Point3)>,
    /// For `u` then `v`, the domain's width where the surface closes on itself across that
    /// direction ([`seam_periods`]): a foot at one end of the domain is the same point at the
    /// other.
    seams: [Option<f64>; 2],
    /// Those of [`Self::seams`] the extent goes on across ([`joined_seams`]).
    joined: [Option<f64>; 2],
    /// Where asked for, each run told as points, not as an overlap, and not shown to end within the
    /// extent: at one end it reaches neither the curve's end nor a side or a crease, and the curve
    /// is not proved to leave the tolerance there; or its feet there are not proved short of the
    /// cut ([`Self::this_side_of_cut`]). A cut parts it from the next part's ([`intersect_core`]),
    /// and is no end of the run.
    open: Option<Vec<Ivl>>,
    roots: Vec<Root>,
    stretches: Vec<Stretch>,
    pending: Vec<Pending>,
    /// The pieces of `t` dropped because their feet lie wholly past a side of the extent,
    /// beyond its coincidence ([`Search::feet`]): a run whose end touches one leaves the
    /// extent there (row PF2048).
    exits: Vec<Ivl>,
    /// The pieces of `t` over which the sign of `delta` is proved, `|delta| > tol` (a far
    /// piece in [`Search::feet`], or the part of a monotone piece past its stretch), with
    /// whether it is positive: a run on a side line tells a touch from a crossing by the
    /// signs past its two ends (row PF2048, [`Search::sign_past`]).
    signs: Vec<(Ivl, bool)>,
    /// The pieces of `t` whose feet lie past a side of the extent and whose distance from the
    /// face is proved neither past `tol` nor within it ([`Search::off_face`]): a none there is
    /// not proved. One that no run reaches makes the answer undecided ([`Search::answer`]); one
    /// a run reaches is where the run's end lies (row PF2739).
    /// Each with a foot of it, to measure from.
    unsure: Vec<(Ivl, [f64; 2])>,
    /// The pieces kept so far whose feet left their patch ([`ALONG_PIECES`]).
    along: u32,
    /// The boxes at the floor that nothing there decided it may still read on ([`FINE_BOXES`]).
    fine: u32,
    /// The coincidence in the uv over each job's clip, `[u, v]` ([`Search::band`]): a foot
    /// within it of a side of the extent is on that side ([`Search::on_clip`]). Taken when
    /// first asked.
    slack: Vec<OnceLock<Band>>,
    /// [`Search::curve`]'s enclosures, by `t` and `o` (row PF4169).
    curves: Memo<5, (V3, V3)>,
    /// [`Search::foot_image`]'s images, by the job, `y` and `ts` (row PF4169).
    images: Memo<7, Option<[Ivl; 2]>>,
    /// [`Search::newton_foot`]'s feet, by the job, `t` and the hint (row PF4169).
    newtons: Memo<4, Option<[f64; 2]>>,
}

impl<'a> Search<'a> {
    fn new(
        c: &'a Curve,
        ce: &Extent1d,
        n: &'a NurbsSurface<3>,
        hulls: &'a Hulls,
        clip: Extent2d,
        tol: f64,
        stop: &'a Stop,
    ) -> Option<Self> {
        let clip_ivl = [
            Ivl::new(clip.x_min(), clip.x_max()),
            Ivl::new(clip.y_min(), clip.y_max()),
        ];
        let key = [
            clip.x_min().to_bits(),
            clip.y_min().to_bits(),
            clip.x_max().to_bits(),
            clip.y_max().to_bits(),
            tol.to_bits(),
        ];
        let patches = hulls.index(key, || Patches::of(n, hulls, clip, tol));
        let all = patches.found.as_ref()?.1;
        let slack = patches.jobs.iter().map(|_| OnceLock::new()).collect();
        let (range, closed) = range(c, ce, &all)?;
        let pieces = nurbs_pieces(c, range);
        let curve_box = match c {
            Curve::Line(_) => None,
            Curve::Nurbs(_) => pieces
                .iter()
                .map(|(_, b)| *b)
                .try_fold(None, |acc: Option<Extent3d>, b| {
                    b.map(|b| Some(acc.map_or(b, |a| a.union(b))))
                })
                .flatten(),
            _ => {
                let p = c.point_over(range);
                Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi)
            }
        };
        let seams = seam_periods(n);
        let joined = joined_seams(n, seams, clip_ivl, [false; 2]);
        Some(Self {
            c,
            ce: *ce,
            n,
            hulls,
            clip: clip_ivl,
            tol,
            slack,
            floor: FLOOR_TOLS * tol,
            finest: FLOOR_TOLS * tol,
            stop,
            step_cost: [ParamAxis::U, ParamAxis::V]
                .map(|a| n.degree(a) as u64 + 1)
                .iter()
                .product(),
            range,
            closed,
            patches,
            curve_box,
            pieces,
            poles: poles(n),
            seams,
            joined,
            open: None,
            roots: Vec::new(),
            stretches: Vec::new(),
            pending: Vec::new(),
            exits: Vec::new(),
            signs: Vec::new(),
            unsure: Vec::new(),
            along: 0,
            fine: FINE_BOXES,
            curves: Memo::default(),
            images: Memo::default(),
            newtons: Memo::default(),
        })
    }

    /// Tells places of the curve apart, within the search's tolerance.
    fn gate(&self) -> Gate<'_> {
        Gate {
            c: self.c,
            tol: self.tol,
            stop: self.stop,
        }
    }

    /// Charges one step: the units of [`Self::step_cost`].
    fn tick(&self, budget: &mut Budget) -> Result<(), Halt> {
        self.pay(self.step_cost, budget)
    }

    /// Charges `units` before the work they stand for, and asks the stop.
    fn pay(&self, units: u64, budget: &mut Budget) -> Result<(), Halt> {
        budget.charge(units).map_err(Halt::Exhausted)?;
        self.stop.check().map_err(|_| Halt::Stopped)
    }

    fn run(&mut self, budget: &mut Budget) -> Result<(), Halt> {
        let patches = Arc::clone(&self.patches);
        // (a search is made only over patches with a tree: `Search::new`)
        let empty = SplitTree::new();
        let tree = patches.found.as_ref().map_or(&empty, |(t, _)| t);
        let options = SolveOptions::new(Operation::Intersect, 0.0);
        let stop = self.stop;
        let out = global_solve::solve(
            [tree],
            Accumulator::<NoObject>::new(options),
            self,
            budget,
            stop,
        );
        match out {
            Ok(_) => self.all_feet(budget),
            Err(Unfinished { error, .. }) => Err(match error {
                SolveError::Eval(h) => h,
                SolveError::Failed {
                    failure: SolveFailure::BranchesExhausted { limit },
                    ..
                } => Halt::Exhausted(Exhausted { limit }),
                SolveError::Failed {
                    failure: SolveFailure::Cancelled,
                    ..
                } => Halt::Stopped,
                _ => Halt::Defect("the patch search failed"),
            }),
        }
    }

    /// Runs [`Self::feet`] on every piece the patch search left, once every patch is searched,
    /// so a box no proof decides halts the call before any piece is cut down (a curve lying
    /// along the surface within `tol` cuts to the floor along its whole length). The roots
    /// and stretches go back in the order an inline call would have left them.
    fn all_feet(&mut self, budget: &mut Budget) -> Result<(), Halt> {
        let pending = core::mem::take(&mut self.pending);
        if pending.is_empty() {
            return Ok(());
        }
        let roots = core::mem::take(&mut self.roots);
        let stretches = core::mem::take(&mut self.stretches);
        let (mut all_roots, mut all_stretches) = (Vec::new(), Vec::new());
        let (mut r, mut s) = (0, 0);
        for p in pending {
            all_roots.extend_from_slice(roots.get(r..p.roots).unwrap_or_default());
            all_stretches.extend_from_slice(stretches.get(s..p.stretches).unwrap_or_default());
            (r, s) = (p.roots, p.stretches);
            self.feet(&p.job, p.y, p.t, budget)?;
            all_roots.append(&mut self.roots);
            all_stretches.append(&mut self.stretches);
        }
        all_roots.extend_from_slice(roots.get(r..).unwrap_or_default());
        all_stretches.extend_from_slice(stretches.get(s..).unwrap_or_default());
        self.roots = all_roots;
        self.stretches = all_stretches;
        Ok(())
    }

    /// Whether the curve may come within `tol` of `b` (grown by `tol` already).
    fn may_meet(&self, b: &Extent3d) -> bool {
        match (self.c, &self.curve_box) {
            (Curve::Line(l), _) => slab(b, l.origin(), l.direction())
                .and_then(|[a, z]| self.range.meet(Ivl::new(a, z)))
                .is_some(),
            (Curve::Nurbs(_), cb) => {
                cb.is_none_or(|cb| cb.intersect(*b).is_some())
                    && self
                        .pieces
                        .iter()
                        .any(|(_, pb)| pb.is_none_or(|pb| pb.intersect(*b).is_some()))
            }
            (_, Some(cb)) => cb.intersect(*b).is_some(),
            _ => true,
        }
    }

    /// The `t` ranges to search on a patch: a line's slab through the patch's box and its
    /// hull's slab along its axis, a conic's whole range, a NURBS curve's pieces whose
    /// boxes meet the patch's (each piece apart, so no box in `t` holds a knot inside it).
    fn job_ranges(&self, job: &Job) -> Vec<Ivl> {
        if let Curve::Nurbs(_) = self.c {
            let Some(b) = self
                .hulls
                .get(job.hull)
                .and_then(super::hull::Hull::bbox)
                .and_then(|b| b.expanded(self.tol))
            else {
                return Vec::new();
            };
            return self
                .pieces
                .iter()
                .filter(|(_, pb)| pb.is_none_or(|pb| pb.intersect(b).is_some()))
                .map(|(t, _)| *t)
                .collect();
        }
        self.job_range(job).into_iter().collect()
    }

    /// [`Search::job_ranges`] for a line or a conic: at most one range.
    fn job_range(&self, job: &Job) -> Option<Ivl> {
        let hull = self.hulls.get(job.hull)?;
        let Curve::Line(l) = self.c else {
            return Some(self.range);
        };
        let b = hull.bbox()?.expanded(self.tol)?;
        let [a, z] = slab(&b, l.origin(), l.direction())?;
        let mut t = [a, z];
        if let Some(axis) = hull.axis() {
            let r = hull.range_along(axis);
            let (o, d) = (l.origin().to_vec().dot(axis), l.direction().dot(axis));
            let pad = self.tol + 4.0 * f64::EPSILON * (r.lo.abs().max(r.hi.abs()) + o.abs());
            clip_slab(&mut t, o, d, r.lo - pad, r.hi + pad)?;
        }
        let [a, z] = t;
        self.range.meet(Ivl::new(a, z))
    }

    fn origin(&self, t: f64) -> [f64; 3] {
        let p = self.c.point(t);
        if p.x.is_finite() && p.y.is_finite() && p.z.is_finite() {
            [p.x, p.y, p.z]
        } else {
            [0.0; 3]
        }
    }

    /// `S - o` and its partials to order `N` over `uv`: on the patch's piece inside its clip,
    /// and past a side of the clip on the surface's own pieces there (the hull of each over
    /// its part), so a foot box reaching into the next patch is proved on that patch, not on
    /// this one's polynomial continued past their knot; past a crease the piece before it
    /// continues ([`Self::parts`]).
    fn surface<const N: usize>(
        &self,
        job: &Job,
        uv: [Ivl; 2],
        o: [f64; 3],
    ) -> Option<SurfaceJet<[Ivl; 3], N>> {
        let [u, v] = uv;
        let [cu, cv] = job.clip;
        let [su, sv] = job.span;
        if within(&[u, v], &[cu, cv]) {
            return self
                .n
                .partials_over_piece::<N>(job.span, uv, About::Point(o))
                .ok();
        }
        let pu = self.parts(ParamAxis::U, u, cu, su)?;
        let pv = self.parts(ParamAxis::V, v, cv, sv)?;
        let mut out: Option<SurfaceJet<[Ivl; 3], N>> = None;
        for &(iu, xu) in &pu {
            for &(iv, xv) in &pv {
                let j = self
                    .n
                    .partials_over_piece::<N>([iu, iv], [xu, xv], About::Point(o))
                    .ok()?;
                out = Some(match out {
                    None => j,
                    Some(h) => SurfaceJet::from_fn(|i, k| match (h.get(i, k), j.get(i, k)) {
                        (Some(a), Some(b)) => {
                            let [a0, a1, a2] = a;
                            let [b0, b1, b2] = b;
                            [a0.hull(b0), a1.hull(b1), a2.hull(b2)]
                        }
                        _ => h.point(),
                    }),
                });
            }
        }
        out
    }

    /// `x` cut into the pieces of the surface along `axis`, each with its span, in order: the
    /// part inside `clip` on the patch's span `own`, the parts past it on the spans they lie
    /// in, walking out from the clip while the surface is C1 across each knot passed
    /// (multiplicity below `p`). Past a crease the piece before it continues to `x`'s end, as
    /// the search reads a crease as it reads the extent's side ([`Self::at_crease`]); past
    /// the domain the end span continues. `None` where a span is not found.
    fn parts(&self, axis: ParamAxis, x: Ivl, clip: Ivl, own: usize) -> Option<Vec<(usize, Ivl)>> {
        let kv = self.n.knot_vector(axis);
        let knots = kv.knots();
        let p = self.n.degree(axis);
        // The knots are in order: a knot's multiplicity is the run of it, found by halving,
        // not by a pass over them all at each span walked (PF3666: a sweep's skin through the
        // pin's 907 stations walked every span of it at every part, and its cut ran past
        // 1000 s).
        let smooth =
            |k: f64| knots.partition_point(|&q| q <= k) - knots.partition_point(|&q| q < k) < p;
        // `[lo, hi]` walking out from the clip (`up`: from `lo`), its parts in that order
        let side = |lo: f64, hi: f64, up: bool| -> Option<Vec<(usize, Ivl)>> {
            let a = kv.span(lo, Approach::Above).ok()?;
            let b = kv.span(hi, Approach::Below).ok()?.max(a);
            let mut spans: Vec<usize> = (a..=b)
                .filter(|&i| matches!((knots.get(i), knots.get(i + 1)), (Some(k0), Some(k1)) if k0 < k1))
                .collect();
            if !up {
                spans.reverse();
            }
            let mut out: Vec<(usize, Ivl)> = Vec::new();
            let mut cur = own;
            for i in spans {
                let (k0, k1) = (*knots.get(i)?, *knots.get(i + 1)?);
                let part = Ivl::new(if i == a { lo } else { k0 }, if i == b { hi } else { k1 });
                if i != cur {
                    if !smooth(if up { k0 } else { k1 }) {
                        let rest = if up {
                            Ivl::new(part.lo, hi)
                        } else {
                            Ivl::new(lo, part.hi)
                        };
                        out.push((cur, rest));
                        break;
                    }
                    cur = i;
                }
                out.push((i, part));
            }
            Some(out)
        };
        let mut out: Vec<(usize, Ivl)> = Vec::new();
        if x.lo < clip.lo {
            let mut below = side(x.lo, x.hi.min(clip.lo), false)?;
            below.reverse();
            out.extend(below);
        }
        let (lo, hi) = (x.lo.max(clip.lo), x.hi.min(clip.hi));
        if lo <= hi {
            out.push((own, Ivl::new(lo, hi)));
        }
        if x.hi > clip.hi {
            out.extend(side(x.lo.max(clip.hi), x.hi, true)?);
        }
        let mut joined: Vec<(usize, Ivl)> = Vec::new();
        for (i, part) in out {
            match joined.last_mut() {
                Some(last) if last.0 == i => last.1 = last.1.hull(part),
                _ => joined.push((i, part)),
            }
        }
        Some(joined)
    }

    /// `C - o` and `C'` over `t` (a NURBS curve's met with its control hulls over `t`,
    /// [`Curve::enclose_derivs_over`]; the other kinds' as [`Curve::jet_over`] gives them).
    fn curve(&self, t: Ivl, o: [f64; 3]) -> (V3, V3) {
        let [o0, o1, o2] = o;
        let key = [t.lo, t.hi, o0, o1, o2].map(f64::to_bits);
        self.curves.get_or(key, || self.curve_new(t, o))
    }

    /// [`Search::curve`], enclosed afresh.
    fn curve_new(&self, t: Ivl, o: [f64; 3]) -> (V3, V3) {
        let j = self.c.enclose_derivs_over::<1>(t);
        let [o0, o1, o2] = o;
        // A line's origin less `o` first where the surface is enclosed so: the point itself rounds
        // at the size of its coordinates, the difference at that of the way between them (row
        // `PF8543`).
        if let Curve::Line(l) = self.c
            && self.n.far_out()
        {
            let (at, d) = (l.origin(), l.direction());
            let from = |x: f64, o: f64, d: f64| Ivl::from(x) - Ivl::from(o) + Ivl::from(d) * t;
            let c = [
                from(at.x, o0, d.x),
                from(at.y, o1, d.y),
                from(at.z, o2, d.z),
            ];
            let [d] = j.d;
            return (c, v3(d));
        }
        let p = j.point;
        let c = [
            p.x - Ivl::from(o0),
            p.y - Ivl::from(o1),
            p.z - Ivl::from(o2),
        ];
        let [d] = j.d;
        (c, v3(d))
    }

    // ------------------------------------------------------------ F = S - C

    fn system(&self, job: &Job, x: &[Ivl; 3]) -> Option<Enclosed> {
        let [u, v, t] = *x;
        let o = self.origin(t.mid());
        let j = self.surface::<1>(job, [u, v], o)?;
        let (s, su, sv) = (j.point(), j.get(1, 0)?, j.get(0, 1)?);
        let (c, dc) = self.curve(t, o);
        let f = sub(s, c);
        let nn = cross(su, sv);
        let g = dot(nn, dc);
        let normal = dot(nn, nn).sqrt();
        let minus = dc.map(|x| Ivl::from(0.0) - x);
        let reach = [width(u) * mag(su), width(v) * mag(sv), width(t) * mag(dc)];
        let centre = match self.c {
            Curve::Circle(k) => {
                let c = k.frame().origin();
                let [o0, o1, o2] = o;
                Some([
                    Ivl::from(c.x) - Ivl::from(o0),
                    Ivl::from(c.y) - Ivl::from(o1),
                    Ivl::from(c.z) - Ivl::from(o2),
                ])
            }
            _ => None,
        };
        (finite(&f) && finite(&su) && finite(&sv) && finite(&dc)).then_some(Enclosed {
            s,
            centre,
            f,
            columns: [su, sv, minus],
            g,
            normal,
            reach,
        })
    }

    /// Whether the curve is proved farther than `tol` from the patch over `x`, `e` the system
    /// there: `F . m` by its mean-value form, `m` the patch's normal at the middle, is past
    /// `tol |m|`. The patch moves across `m` only to second order, so a curve that runs beside
    /// a bent patch is clear in boxes far wider than `F` shows along the axes.
    /// The middle is evaluated only where `F`'s enclosure, already in `e`, says it can be.
    fn clear_of(&self, job: &Job, x: &[Ivl; 3], e: &Enclosed) -> bool {
        let mid = x.map(Ivl::mid);
        let [su, sv, _] = e.columns;
        let m = cross(su.map(|c| c.mid().into()), sv.map(|c| c.mid().into()))
            .map(|c| Ivl::from(c.mid()));
        let moves = e
            .columns
            .iter()
            .zip(x.iter().zip(mid))
            .fold(Ivl::from(0.0), |sum, (&c, (&x, mid))| {
                sum + dot(c, m) * (x - Ivl::from(mid))
            });
        let far = (Ivl::from(self.tol) * dot(m, m).sqrt()).hi;
        // The enclosure's middle is `F` at the box's only to second order, hence the half.
        if dot(e.f.map(|f| f.mid().into()), m).mag() <= 0.5 * moves.mag() + far {
            return false;
        }
        self.system(job, &mid.map(Ivl::from))
            .is_some_and(|at| (dot(at.f, m) + moves).mig() > far)
    }

    /// Whether the patch over the box lies farther than `tol` from the whole of a circle
    /// curve, whatever the box's `t`. A point `P` is `sqrt((rho - r)^2 + h^2)` from the
    /// circle of radius `r` about centre `O` in the plane of `x` and `y`, `h = (P - O) . z`
    /// and `rho = |((P - O) . x, (P - O) . y)|`; read over `S`'s enclosure, the box's `t`
    /// not read at all. A patch inside a closed circle (a twisted sweep inside the torus whose
    /// tube's circle is the curve, booleans case 2005) lies within the circle's box over
    /// every arc wider than the gap, so `F` and its mean-value form clear it only on short
    /// arcs, each box paying the feet's Krawczyk test first (row PF4299).
    fn off_circle(&self, e: &Enclosed) -> bool {
        let (Curve::Circle(k), Some(centre)) = (self.c, e.centre) else {
            return false;
        };
        let f = k.frame();
        let w = sub(e.s, centre);
        let axis = |a: Vec3| [Ivl::from(a.x), Ivl::from(a.y), Ivl::from(a.z)];
        let [a, b, h] = [*f.x(), *f.y(), *f.z()].map(|d| dot(w, axis(d)));
        let r = k.radius().mm();
        let rho = (a.square() + b.square()).sqrt();
        let off = rho - Ivl::from(r);
        // the frame's axes are unit and square to the rounding: a few ulps of the lengths
        let reach = w.iter().map(|c| c.mag()).sum::<f64>() + r;
        let far = self.tol + 8.0 * f64::EPSILON * reach;
        (off.square() + h.square()).lo > far * far * (1.0 + 4.0 * f64::EPSILON)
    }

    /// Whether the patch over the box `x` is proved farther than `tol` from the curve over its
    /// `t` by the distance across the curve: with `Q = C(tm)` and `d` the middle of `C'`, a
    /// point `P` of the patch is `|(P - Q) x d - (t - tm) (C' x d)| / |d|` or more from `C(t)`.
    /// `F` along the axes shows a curve that runs aslant past the corner of a patch no farther
    /// off than its largest component, and past a ball's pole the feet have no box to prove
    /// (`S_u` is 0 there): a line 1.27 tolerances from the pole was undecided (row PF2812).
    // perf: one point of the curve and two cross products per box read by its feet.
    fn off_tangent(&self, x: &[Ivl; 3], e: &Enclosed) -> bool {
        let [_, _, t] = *x;
        let tm = t.mid();
        let (on, _) = self.curve(Ivl::from(tm), self.origin(tm));
        let [_, _, back] = e.columns;
        let d = back.map(|c| Ivl::from(-c.mid()));
        let dt = t - Ivl::from(tm);
        // the third column is `-C'`
        let turn = cross(back, d).map(|c| c * dt);
        let [a, b, c] = cross(sub(e.s, on), d);
        let [p, q, r] = turn;
        let across = (a + p).square() + (b + q).square() + (c + r).square();
        across.lo > (self.tol_squared() * dot(d, d)).hi
    }

    /// Krawczyk's test on `F` over `x`, refined to a tight box where it proves a root.
    fn test_f(&self, job: &Job, x: &[Ivl; 3]) -> Test<3> {
        let m = x.map(Ivl::mid);
        let (Some(at), Some(over)) = (self.system(job, &m.map(Ivl::from)), self.system(job, x))
        else {
            return Test::Open;
        };
        let Some(c) = mids(&at.columns).inverse_of_columns() else {
            return Test::Open;
        };
        match k_test(&m, &c, &at.f, &over.columns, x) {
            Test::Unique(coarse) => Test::Unique(self.tighten(job, m, x).unwrap_or(coarse)),
            other => other,
        }
    }

    /// Newton's root of `F` from `start` and a tight Krawczyk box about it, where that box
    /// lies in `x`. Newton runs until `F` no longer falls ([`Settle::Residual`]): from a
    /// box's middle its second step is often the longer, as on a ray through the seam of
    /// two bands of a lofted tube (booleans case 1140, top view), and stopping where the
    /// step first grows left `F` at `1e-3` and the box about it wide (row PF2709).
    fn tighten(&self, job: &Job, start: [f64; 3], x: &[Ivl; 3]) -> Option<[Ivl; 3]> {
        let point = |p: [f64; 3]| -> Result<Linearised<3>, Infallible> {
            Ok(self
                .system(job, &p.map(Ivl::from))
                .map(|e| (e.f.map(Ivl::mid), mids(&e.columns))))
        };
        let r = newton_until(start, Settle::Residual, point)
            .ok()
            .flatten()?;
        let cr = self
            .system(job, &r.map(Ivl::from))
            .and_then(|e| mids(&e.columns).inverse_of_columns())?;
        let value =
            |y: [Ivl; 3]| -> Result<_, Infallible> { Ok(self.system(job, &y).map(|e| e.f)) };
        let jacobian =
            |y: [Ivl; 3]| -> Result<_, Infallible> { Ok(self.system(job, &y).map(|e| e.columns)) };
        let t = krawczyk_region(r, cr, value, jacobian).ok().flatten()?;
        within(&t.root, x).then_some(t.root)
    }

    // ------------------------------------------------------------ the foot

    /// `G = ((S - C) . S_u, (S - C) . S_v)` over `y` for `t` in `ts`, and its columns.
    fn foot_system(
        &self,
        job: &Job,
        y: [Ivl; 2],
        ts: Ivl,
        o: [f64; 3],
    ) -> Option<([Ivl; 2], [[Ivl; 2]; 2])> {
        let j = self.surface::<2>(job, y, o)?;
        let (s, su, sv) = (j.point(), j.get(1, 0)?, j.get(0, 1)?);
        let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
        let (c, _) = self.curve(ts, o);
        let r = sub(s, c);
        let g = [dot(r, su), dot(r, sv)];
        let uv = dot(su, sv) + dot(r, suv);
        let cols = [
            [dot(su, su) + dot(r, suu), uv],
            [uv, dot(sv, sv) + dot(r, svv)],
        ];
        (finite(&g) && cols.iter().all(finite)).then_some((g, cols))
    }

    /// `G` at the point `m` for every `t` in `ts`, and its columns at `ts`'s middle `tm`
    /// (row `PT45d`): `G`'s direct enclosure met with its mean-value form in `t`,
    /// `G(m, tm) - (C'(ts) . S_u, C'(ts) . S_v) (ts - tm)`. The direct form holds `C` over
    /// `ts` in a box along the axes, so a curve moving along `S_v` widens the `S_u` row as
    /// much as the `S_v` row; a grazing curve's foot proof then fails on that width alone
    /// (fillets case 14755: the `S_u` row 6.6e-6 wide where the feet move 5e-7). The
    /// mean-value form's two parts are given too, for [`Search::foot_image_new`].
    fn foot_middle(&self, job: &Job, m: [f64; 2], ts: Ivl, o: [f64; 3]) -> Option<Middle> {
        let j = self.surface::<2>(job, m.map(Ivl::from), o)?;
        let (s, su, sv) = (j.point(), j.get(1, 0)?, j.get(0, 1)?);
        let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
        let tm = ts.mid();
        let (c, dc) = self.curve(ts, o);
        let (cm, _) = self.curve(Ivl::from(tm), o);
        let (r, rm) = (sub(s, c), sub(s, cm));
        let dt = ts - Ivl::from(tm);
        let at = [dot(rm, su), dot(rm, sv)];
        let slope = [dot(dc, su), dot(dc, sv)];
        let g = [
            dot(r, su).narrowed(at[0] - slope[0] * dt),
            dot(r, sv).narrowed(at[1] - slope[1] * dt),
        ];
        let uv = dot(su, sv) + dot(rm, suv);
        let cols = [
            [dot(su, su) + dot(rm, suu), uv],
            [uv, dot(sv, sv) + dot(rm, svv)],
        ];
        let finite = finite(&g) && finite(&at) && finite(&slope) && cols.iter().all(finite);
        finite.then_some(Middle {
            g,
            at,
            slope,
            dt,
            cols,
        })
    }

    /// The box holding the one foot in `y` of every `t` in `ts`, proved by Krawczyk (module
    /// docs); `None` where the test does not prove it.
    fn foot_over(&self, job: &Job, y: [Ivl; 2], ts: Ivl) -> Option<[Ivl; 2]> {
        let [ku, kv] = self.foot_image(job, y, ts)?;
        let [yu, yv] = y;
        let inside = |k: Ivl, y: Ivl| k.lo > y.lo && k.hi < y.hi;
        (inside(ku, yu) && inside(kv, yv)).then(|| [ku.narrowed(yu), kv.narrowed(yv)])
    }

    /// Krawczyk's image of `y` for the feet of `ts`.
    fn foot_image(&self, job: &Job, y: [Ivl; 2], ts: Ivl) -> Option<[Ivl; 2]> {
        let [yu, yv] = y;
        let bits = [yu.lo, yu.hi, yv.lo, yv.hi, ts.lo, ts.hi].map(f64::to_bits);
        let key = [
            job.index as u64,
            bits[0],
            bits[1],
            bits[2],
            bits[3],
            bits[4],
            bits[5],
        ];
        self.images.get_or(key, || self.foot_image_new(job, y, ts))
    }

    /// Whether the extent is one patch's (its slivers merged). Three rules are used only there: the
    /// second image of [`Self::foot_image_new`], [`Self::past_joint`] and [`goes_through`]. Each is
    /// read from one patch's pieces, and where the surface creases between two patches the pieces
    /// of both sides do not add up to it: opposite signs at a run's two ends, with no piece
    /// turning, are no single passage through a crease, and a tighter foot box changes which
    /// pieces a side keeps (overlaps told 60 tolerances off the face, contacts missed).
    ///
    /// The count is a conservative start, not a proof: it shuts out smooth joints with the
    /// creased ones. A wider rule has to show that the next patch continues this one.
    fn one_patch(&self) -> bool {
        self.patches.jobs.len() == 1
    }

    /// Whether two tangents of the curve over its whole range may be a right angle or more apart. Such a
    /// curve can come back to the surface beside the place it went through, and a passage is told as
    /// a point. Each passage is told at its own `t` ([`Self::dedup`]), but one run may hold two of
    /// them: [`goes_through`] is not asked of such a curve (PF9162: S-curves three tolerances long
    /// lost one of their two or three contacts).
    // perf: one enclosure of the curve's derivative for each run that goes through
    fn may_fold(&self) -> bool {
        let whole = Ivl::new(self.ce.min(), self.ce.max());
        let (_, dc) = self.curve(whole, self.origin(whole.mid()));
        let apart = dot(dc, dc).lo;
        apart.is_nan() || apart <= 0.0
    }

    /// [`Search::foot_image`], taken afresh: the operator with `G` over `ts` met with the one
    /// in which `t - tm` stands once, `K_0 + (P (C' . S_u, C' . S_v)) (ts - tm)` for the
    /// preconditioner `P` and `K_0` the operator at `tm`. Both hold `K` at each `t`. Where
    /// `S_u` and `S_v` are far from square the rows of `P` nearly cancel, and with `t - tm` in
    /// each row of `G` a curve along `S_u` widens the image along `S_v` by a multiple of its own
    /// step however small the box is (a line leaving a loft wall's corner along the section,
    /// the wall's rulings at 35 degrees to it). Over several patches the first alone
    /// ([`Self::one_patch`]).
    // perf: a second image per foot box, from what the first has read (the nurbs_hits tests +0.7%
    // instructions with the rest of PF9162)
    fn foot_image_new(&self, job: &Job, y: [Ivl; 2], ts: Ivl) -> Option<[Ivl; 2]> {
        let o = self.origin(ts.mid());
        let m = y.map(Ivl::mid);
        let at = self.foot_middle(job, m, ts, o)?;
        let c = mids(&at.cols).inverse_of_columns()?;
        let (_, cols) = self.foot_system(job, y, ts, o)?;
        let (cx, _) = contraction(&c, &rows(&cols));
        let [ku, kv] = k_operator(&m, &c, &at.g, &cx, &y);
        if !self.one_patch() {
            return Some([ku, kv]);
        }
        let [mu, mv] = k_operator(&m, &c, &at.at, &cx, &y);
        let [ru, rv] = at.slope;
        let [su, sv] = c.map(|[a, b]| ru * Ivl::from(a) + rv * Ivl::from(b));
        Some([ku.narrowed(mu + su * at.dt), kv.narrowed(mv + sv * at.dt)])
    }

    /// What the feet of `ts` in `y` (a box holding the search box's `U x V`, `uv`) are: proved
    /// in a box ([`Self::foot_tight`]), or none in `uv` with its surroundings past the extent's
    /// sides ([`Self::near_clip`]). Those are read in parts: `uv` with the coincidence past its
    /// sides ([`Self::on_clip`]), and the strips past them, where a foot is read by its
    /// distance like any other ([`Self::strips`]). `y` is hulled with the first, and Krawczyk's
    /// image of it holds every foot in it: where the image misses that part no foot of `ts`
    /// lies there. A foot the image shows elsewhere in `y` is another box's (row PF2812: a line
    /// leaving a ridge had its foot in the next box, inside `y`, and the search was left
    /// undecided). The hull is the box the proof needs, stated up front, not a second try: `y`
    /// alone, grown from a search box at the floor, can be narrower than the band past a side
    /// across a slow direction (`tol / |S_v|`, row PF2739), and could then prove nothing.
    /// `None` where neither is proved.
    fn feet_in(&self, job: &Job, y: [Ivl; 2], ts: Ivl, uv: [Ivl; 2]) -> Option<Found> {
        let path = if self.at_side(uv) {
            self.path_outside(job, y, uv, ts)
        } else {
            None
        };
        if path.is_none()
            && let Some(k) = self.foot_tight(job, y, ts)
        {
            return Some(Found::Feet(y, k));
        }
        let [yu, yv] = y;
        let on = self.on_clip(job, uv);
        let [bu, bv] = on;
        let k = self.foot_image(job, [yu.hull(bu), yv.hull(bv)], ts)?;
        if !finite(&k) || meets(&k, &on) {
            return None;
        }
        self.strips(job, uv, ts, path)
    }

    /// What the feet of `ts` are in the strips past the extent's sides that `c` reaches, out to
    /// where ([`Self::near_clip`]) a point of `c` within `tol` may have its foot: none within
    /// `tol`, or the one proved in `path`, the box about the feet's path where that leaves the
    /// search's own ([`Self::path_outside`]); `None` where neither is proved. The strips run as
    /// far along the side as across it: a foot past the side beside the next box is no point of
    /// the extent, and that box may be dropped as farther than `tol` from the curve though `c`
    /// is not (row PF2812: a line up a ridge, its feet 1.8e-4 past the side and 1e-6 beside the
    /// box).
    // perf: per box at a side of the extent whose image misses it, one foot's proof and up to
    // `STRIP_BOXES` parts a side, each two enclosures and at most one image.
    fn strips(&self, job: &Job, c: [Ivl; 2], ts: Ivl, path: Option<[Ivl; 2]>) -> Option<Found> {
        let near = self.near_clip(job, c);
        if near == c {
            return Some(Found::Empty);
        }
        let ([nu, nv], [cu, cv]) = (near, c);
        // along the side as far as a foot may lie from `c`
        let [ru, rv] = self.reach_beside(job, c);
        let along = |c: Ivl, r: f64| Ivl::new(c.lo - r, c.hi + r);
        let (lu, lv) = (along(cu, ru), along(cv, rv));
        let foot = path.and_then(|y| self.foot_tight(job, y, ts).map(|k| (y, k)));
        let mut met = false;
        for (axis, strip, below) in [
            (ParamAxis::U, [Ivl::new(nu.lo, cu.lo), lv], true),
            (ParamAxis::U, [Ivl::new(cu.hi, nu.hi), lv], false),
            (ParamAxis::V, [lu, Ivl::new(nv.lo, cv.lo)], true),
            (ParamAxis::V, [lu, Ivl::new(cv.hi, nv.hi)], false),
        ] {
            let across = match axis {
                ParamAxis::U => strip[0],
                ParamAxis::V => strip[1],
            };
            if across.lo < across.hi {
                if !finite(&strip) {
                    return None;
                }
                met |= self.strip(job, (axis, below), strip, ts, foot)?;
            }
        }
        match foot {
            Some((y, k)) if met => Some(Found::Feet(y, k)),
            _ => Some(Found::Empty),
        }
    }

    /// The box about the path of the feet of `ts` near `c`, where Newton's feet of its ends and
    /// middle do not all lie in `y`. A proof over `y` needs the feet strictly inside it, so where
    /// they lie tells the box to prove before any proof, and one of the two is tried. Newton may
    /// reach another sheet's foot and pass over a `y` that would have proved: the search box is
    /// then cut, or left undecided at the floor, never answered by the wrong foot. The box is
    /// [`Self::foot_path`]'s, not hulled with `c`, which the path past a side may lie clear of.
    // perf: three feet by Newton per foot box of a search box at a side of the extent.
    fn path_outside(&self, job: &Job, y: [Ivl; 2], c: [Ivl; 2], ts: Ivl) -> Option<[Ivl; 2]> {
        let hint = c.map(Ivl::mid);
        let [a, b, z] = [ts.lo, ts.mid(), ts.hi].map(|at| self.newton_foot(job, at, hint));
        let feet = [a?, b?, z?];
        if feet.iter().all(|f| within(&f.map(Ivl::from), &y)) {
            return None;
        }
        let ([[au, av], [bu, bv], [zu, zv]], [cu, cv]) = (feet, c);
        let about = |a: f64, b: f64, z: f64, c: Ivl| {
            let (lo, hi) = (a.min(b).min(z), a.max(b).max(z));
            // the path half as wide again each way, and room where it stands still
            let pad = 0.5 * (hi - lo) + 0.125 * width(c);
            Ivl::new(lo - pad, hi + pad)
        };
        Some([about(au, bu, zu, cu), about(av, bv, zv, cv)]).filter(finite)
    }

    /// [`Self::strips`] for one strip past a side of `axis` (`below` it, or above): each part of
    /// it, cut across its widest image, is farther than `tol` from the curve (`F` along the axes,
    /// or [`Self::strip_far`]), or Krawczyk's image of it misses it, or it lies in the box of
    /// `foot`, the one foot there. Whether that foot may lie in the strip; `None` past
    /// [`STRIP_BOXES`] parts.
    fn strip(
        &self,
        job: &Job,
        side: (ParamAxis, bool),
        strip: [Ivl; 2],
        ts: Ivl,
        foot: Option<([Ivl; 2], [Ivl; 2])>,
    ) -> Option<bool> {
        let mut met = false;
        let mut stack = vec![strip];
        for _ in 0..STRIP_BOXES {
            let Some(part) = stack.pop() else {
                return Some(met);
            };
            if let Some((_, k)) = foot.filter(|(y, _)| within(&part, y)) {
                met |= meets(&k, &part);
                continue;
            }
            let [u, v] = part;
            let e = self.system(job, &[u, v, ts])?;
            if e.f.iter().any(|f| f.lo > self.tol || f.hi < -self.tol)
                || self.strip_far(job, side, part, ts, &e)
                || self
                    .foot_image(job, part, ts)
                    .is_some_and(|k| finite(&k) && !meets(&k, &part))
            {
                continue;
            }
            let [ru, rv, _] = e.reach;
            let halves = if ru > rv {
                halves(u).map(|h| h.map(|u| [u, v]))
            } else {
                halves(v).map(|h| h.map(|v| [u, v]))
            };
            stack.extend(halves?);
        }
        stack.is_empty().then_some(met)
    }

    /// Whether the patch over `strip` is proved farther than `tol` from the curve over `ts`,
    /// read along `m`, its partial across the side less that one's part along it: `F . m` by its
    /// mean-value form from the strip's edge at the side, as [`Self::clear_of`] reads it along
    /// the normal. The patch leaves that edge along `m`, so a strip wider than it is far off is
    /// clear at once.
    fn strip_far(
        &self,
        job: &Job,
        (axis, below): (ParamAxis, bool),
        strip: [Ivl; 2],
        ts: Ivl,
        over: &Enclosed,
    ) -> bool {
        let [u, v] = strip;
        let x = [u, v, ts];
        let edge = |x: Ivl| if below { x.hi } else { x.lo };
        let at = match axis {
            ParamAxis::U => [edge(u), v.mid(), ts.mid()],
            ParamAxis::V => [u.mid(), edge(v), ts.mid()],
        };
        let Some(from) = self.system(job, &at.map(Ivl::from)) else {
            return false;
        };
        let [su, sv, _] = from.columns;
        let (across, other) = match axis {
            ParamAxis::U => (su, sv),
            ParamAxis::V => (sv, su),
        };
        let middle = |s: V3| s.map(|c| Ivl::from(c.mid()));
        let (across, other) = (middle(across), middle(other));
        let share = Ivl::from((dot(across, other) / dot(other, other)).mid());
        if !share.is_finite() {
            return false;
        }
        let m = middle(sub(across, other.map(|c| c * share)));
        let moves = over
            .columns
            .iter()
            .zip(x.iter().zip(at))
            .fold(Ivl::from(0.0), |sum, (&c, (&x, at))| {
                sum + dot(c, m) * (x - Ivl::from(at))
            });
        let far = (Ivl::from(self.tol) * dot(m, m).sqrt()).hi;
        (dot(from.f, m) + moves).mig() > far
    }

    /// [`Search::foot_over`], then tightened: the one foot in `y` lies in `k`, so a proof
    /// over `k` grown says where in it (the operator over a wide `y` keeps that width).
    fn foot_tight(&self, job: &Job, y: [Ivl; 2], ts: Ivl) -> Option<[Ivl; 2]> {
        let mut k = self.foot_over(job, y, ts)?;
        for _ in 0..TIGHTEN_STEPS {
            let Some(next) = self.foot_over(job, grow(&k), ts) else {
                break;
            };
            let [a, b] = k;
            let [c, d] = next;
            let shrunk = width(c) < 0.5 * width(a) || width(d) < 0.5 * width(b);
            k = [c.narrowed(a), d.narrowed(b)];
            if !shrunk {
                break;
            }
        }
        Some(k)
    }

    /// The box holding the foot in `y` of every `t` in `ts`, where that foot is already
    /// proved to be the only one in `y` for a `t` range holding `ts` ([`Self::feet`]'s
    /// pieces): the box [`Self::foot_tight`] proves in Krawczyk's image of `y` met with `y`;
    /// `None` where it proves none, and the piece is cut as before. The image holds every
    /// root in `y` whether or not it lies inside `y`, so with the foot's uniqueness proved
    /// over the wider range the meet holds the foot where [`Self::foot_over`] leaves the test
    /// open. Without it a foot near `y`'s side leaves the image a hair past that side at
    /// every `t`, and cutting `t` cannot close the proof (PF1936: the image `1.3e-5` past `y`
    /// down to `t` at its rounding). Refinement, not a retry (rf2 ruling, 12-05): 1. the same
    /// certified Krawczyk test, with no looser terms; 2. one image, then one
    /// [`Self::foot_tight`]; 3. the box never leaves `y`.
    fn foot_known(&self, job: &Job, y: [Ivl; 2], ts: Ivl) -> Option<[Ivl; 2]> {
        let image = self.foot_image(job, y, ts)?;
        if !meets(&image, &y) {
            return None;
        }
        let [iu, iv] = image;
        let [yu, yv] = y;
        let k = [iu.narrowed(yu), iv.narrowed(yv)];
        self.foot_tight(job, k, ts)
    }

    /// A box about `y` with room for the operator's own rounding, and the box in it that holds
    /// the one foot in that room of every `t` in `ts`; `None` where the test proves none.
    ///
    /// It is asked where a foot in `y` is already proved to be the only one there, for a `t` range
    /// holding `ts`, and by [`Self::search_range`] before that is known. The first image only chooses
    /// the room: that there is one foot, and only one, is what the test over the room proves.
    ///
    /// `y` is a proved foot box grown by a rounding. Where the curve runs along a parameter line it
    /// is as narrow across it as that proof's rounding, and Krawczyk's image, whose width there is
    /// the enclosures' rounding over `ts`, is never strictly inside it, however small `ts` is cut
    /// (row `PF6918`). The room is the hull of `y` and that image, grown each way by the image's
    /// width. The same certified test over it, with no looser terms, proves one foot in the room for
    /// each `t` in `ts`. The room holds `y`, and `y` holds a foot of each: so that one foot is
    /// `y`'s, and no other patch's or sheet's. Refinement, not a retry (rf2 ruling, 12-05): one box,
    /// stated up front from the image already taken.
    fn foot_roomy(&self, job: &Job, y: [Ivl; 2], ts: Ivl) -> Option<([Ivl; 2], [Ivl; 2])> {
        let image = self.foot_image(job, y, ts)?;
        if !finite(&image) || !meets(&image, &y) {
            return None;
        }
        let [ku, kv] = image;
        let [yu, yv] = y;
        let room = |k: Ivl, y: Ivl| {
            let (h, pad) = (k.hull(y), Ivl::from(width(k)));
            (Ivl::from(h.lo) - pad).hull(Ivl::from(h.hi) + pad)
        };
        let room = [room(ku, yu), room(kv, yv)];
        Some((room, self.foot_tight(job, room, ts)?))
    }

    /// A tight box about the foot in `y` of the point at `t`, from `hint`.
    ///
    /// Three boxes, in a fixed order, each holding the foot the caller proved in `y`: the box
    /// about Newton's foot met with `y` (a `y` narrower than that box across a side the feet
    /// lie on, as a curve level with a wall's top edge has, keeps the box; row PF2009), then
    /// `y` itself tightened
    /// ([`Self::foot_tight`]), then the hull of the two. Where the curve's feet run along a
    /// parameter line, `y` is as narrow there as its rounding and no proof closes inside it,
    /// which the hull is for. Refinement, not a retry (rf2 ruling, 12-05):
    /// 1. every box gets the same certified Krawczyk test ([`Self::foot_over`]), with no
    ///    looser terms;
    /// 2. the boxes are stated up front and bounded: three, the tightening at most
    ///    `TIGHTEN_STEPS`;
    /// 3. the answer never leaves `y`: the hull's proved box is met with `y`, and one that
    ///    misses it is refused ([`held_in`]).
    fn foot_at(&self, job: &Job, y: [Ivl; 2], t: f64, hint: [f64; 2]) -> Option<[Ivl; 2]> {
        let ts = Ivl::from(t);
        let about = self.newton_foot(job, t, hint).map(|r| {
            r.map(|x| {
                // (`NurbsSurface::far_out` weighs the sums' rounding against this box)
                let pad = 1e-9 * (1.0 + x.abs());
                Ivl::new(x - pad, x + pad)
            })
        });
        about
            .and_then(|b| held_in(b, y))
            .and_then(|b| self.foot_over(job, b, ts))
            .or_else(|| self.foot_tight(job, y, ts))
            .or_else(|| {
                let ([bu, bv], [yu, yv]) = (about?, y);
                let k = self.foot_over(job, [bu.hull(yu), bv.hull(yv)], ts)?;
                held_in(k, y)
            })
    }

    /// A tighter box than `k` holding the one foot in `k` of every `t` in `ts`, for a piece
    /// whose foot box reaches past the patch's clip (row PF2009): the hull of the proved feet
    /// of `ts`'s ends and middle ([`Self::foot_at`]), grown each way by half its own width and
    /// met with `k`, proved by [`Self::foot_tight`]. `None` where any step proves nothing.
    ///
    /// A box proved over a wide `y` keeps most of that width when the operator contracts
    /// slowly there (a curve along the patch's top edge whose foot box spans half the patch
    /// across it: the image shrinks by about a tenth a step and the tightening stops), so
    /// `delta` over the piece is as wide as the patch, the piece is never far nor near, and
    /// a stretch within `tol` along the edge is cut to the floor until [`ALONG_PIECES`]. The
    /// box only narrows where the foot lies: the same certified Krawczyk test, with no looser
    /// terms, over a box inside `k`, which holds the piece's one foot (rf2 ruling, 12-05:
    /// refinement, not a retry; one box, stated up front).
    fn foot_along(&self, job: &Job, k: [Ivl; 2], ts: Ivl) -> Option<[Ivl; 2]> {
        let hint = k.map(Ivl::mid);
        let [a, b, c] = [ts.lo, ts.mid(), ts.hi].map(|t| self.foot_at(job, k, t, hint));
        let feet = [a?, b?, c?];
        let side = |i: usize| -> Option<Ivl> {
            let (lo, hi) = feet
                .iter()
                .try_fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), f| {
                    f.get(i).map(|x| (lo.min(x.lo), hi.max(x.hi)))
                })?;
            let pad = 0.5 * (hi - lo);
            Some(Ivl::new(lo - pad, hi + pad))
        };
        let box_ = held_in([side(0)?, side(1)?], k)?;
        self.foot_tight(job, box_, ts)
    }

    /// Newton's foot of the curve's point at `t` on the patch's polynomial, from `hint`.
    fn newton_foot(&self, job: &Job, t: f64, hint: [f64; 2]) -> Option<[f64; 2]> {
        let [hu, hv] = hint;
        let key = [job.index as u64, t.to_bits(), hu.to_bits(), hv.to_bits()];
        self.newtons
            .get_or(key, || self.newton_foot_new(job, t, hint))
    }

    /// [`Search::newton_foot`], taken afresh.
    fn newton_foot_new(&self, job: &Job, t: f64, hint: [f64; 2]) -> Option<[f64; 2]> {
        let o = self.origin(t);
        let ts = Ivl::from(t);
        let at = |uv: [f64; 2]| -> Result<Linearised<2>, Infallible> {
            Ok(self
                .foot_system(job, uv.map(Ivl::from), ts, o)
                .map(|(g, c)| (g.map(Ivl::mid), mids(&c))))
        };
        newton(hint, at).ok().flatten()
    }

    /// The box `Y` to prove the feet of `t` in for a box `U x V x T`: `U x V` grown by an
    /// eighth, then that box's hull with a box about Newton's foot of the curve's point at
    /// `T`'s middle as wide as `U x V` each way (the feet move with `t`, so a box about the
    /// middle's foot holds them where `U x V` itself is off-centre). Each holds `U x V`, so a
    /// proof over it accounts for every root in the box; [`Self::foot_path`] is tried after.
    fn foot_boxes(&self, job: &Job, x: &[Ivl; 3]) -> [Option<[Ivl; 2]>; 2] {
        let [u, v, t] = *x;
        let plain = grow(&[u, v]);
        let centred = self
            .newton_foot(job, t.mid(), [u.mid(), v.mid()])
            .map(|[fu, fv]| {
                let side = |f: f64, i: Ivl, g: Ivl| {
                    let w = width(i);
                    Ivl::new(f - w, f + w).hull(g)
                };
                let [pu, pv] = plain;
                [side(fu, u, pu), side(fv, v, pv)]
            })
            .filter(finite);
        [centred, Some(plain)]
    }

    /// The box `Y` about the path of the feet of `t` over `T`, for a box `U x V x T` whose
    /// [`Self::foot_boxes`] both fail and whose image is within [`FOOT_PATH_FLOORS`] floors
    /// (row `PT45c`): the hull of Newton's feet of `T`'s ends
    /// and middle, grown each way by half its own width and by `U x V`'s, then hulled with
    /// `U x V` grown by an eighth. A curve grazing the surface can move its foot farther over
    /// `T` than `U x V` is wide once the box's image is down to the floor (the arc of fillets
    /// case 14755 at a rail's end moves its feet about twice the box's width in `v`). It
    /// holds `U x V`, so a proof over it accounts for every root in the box.
    fn foot_path(&self, job: &Job, x: &[Ivl; 3]) -> Option<[Ivl; 2]> {
        let [u, v, t] = *x;
        let hint = [u.mid(), v.mid()];
        let [a, b, c] = [t.lo, t.mid(), t.hi].map(|at| self.newton_foot(job, at, hint));
        let (a, b, c) = (a?, b?, c?);
        let [pu, pv] = grow(&[u, v]);
        let side = |[fa, fb, fc]: [f64; 3], i: Ivl, g: Ivl| {
            let lo = fa.min(fb).min(fc);
            let hi = fa.max(fb).max(fc);
            let pad = 0.5 * (hi - lo) + width(i);
            Ivl::new(lo - pad, hi + pad).hull(g)
        };
        let [[au, av], [bu, bv], [cu, cv]] = [a, b, c];
        Some([side([au, bu, cu], u, pu), side([av, bv, cv], v, pv)]).filter(finite)
    }

    /// The unit normal's components over `k`, about `o`, with `S - o`.
    fn normal_over(&self, job: &Job, k: [Ivl; 2], o: [f64; 3]) -> Option<(V3, V3)> {
        let j = self.surface::<1>(job, k, o)?;
        let nn = cross(j.get(1, 0)?, j.get(0, 1)?);
        let len = dot(nn, nn).sqrt();
        excludes_zero(len).then(|| (j.point(), nn.map(|x| x / len)))
    }

    /// `delta = (C - S) . n` at `t` with its foot in `k`.
    fn delta_at(&self, job: &Job, k: [Ivl; 2], t: f64) -> Option<Ivl> {
        let o = self.origin(t);
        let (s, n) = self.normal_over(job, k, o)?;
        let (c, _) = self.curve(Ivl::from(t), o);
        Some(dot(sub(c, s), n))
    }

    // ------------------------------------------------------------ one patch

    fn search(&mut self, job: &Job, budget: &mut Budget) -> Result<(), Halt> {
        for t0 in self.job_ranges(job) {
            self.search_range(job, t0, budget)?;
        }
        Ok(())
    }

    /// The box search of a patch over one range `t0` of the curve.
    fn search_range(&mut self, job: &Job, t0: Ivl, budget: &mut Budget) -> Result<(), Halt> {
        let [cu, cv] = job.clip;
        let start = [cu, cv, t0];
        let floor = self.floor;
        // How the patch's sides turn, for the cut (`Self::split_reach`): once a range.
        let bend = self.bend(job, [cu, cv], t0);
        let mut proved: Vec<[Ivl; 3]> = Vec::new();
        let mut stack = vec![start];
        // The feet still proved over a box with room for their image.
        let mut rooms = ROOMS;
        while let Some(x) = stack.pop() {
            self.tick(budget)?;
            if proved.iter().any(|r| within(&x, r)) {
                continue;
            }
            let [u, v, t] = x;
            let Some(e) = self.system(job, &x) else {
                // too wide for the piece's form: smaller boxes may succeed
                let reach = [width(u), width(v), width(t)];
                let halves = halve(&x, &reach).ok_or_else(|| Halt::Undecided(t.mid()))?;
                let [lo, hi] = halves;
                stack.push(hi);
                stack.push(lo);
                continue;
            };
            if e.f.iter().any(|f| f.lo > self.tol || f.hi < -self.tol) {
                continue;
            }
            if self.off_circle(&e) {
                continue;
            }
            // Down to the floor the curve lies within the tolerance of the patch over the
            // whole box: a contact at the tolerance, read by its feet whatever `g` reads. Each
            // side's image is weighed against the image its feet are proved at (PF2708,
            // `Self::split_reach`); a surface with a pole weighs the images themselves.
            let weighed = if self.poles.is_empty() {
                self.split_reach(job, &x, &e, bend, budget)?
            } else {
                e.reach
            };
            let at_floor = weighed.iter().fold(0.0_f64, |m, &r| m.max(r)) <= floor;
            let crossing = excludes_zero(e.g);
            // No crossing in a box at a side of the extent, or one past the side, says nothing
            // of how near the side the curve passes: it may cross the surface continued past
            // it. Its feet do (row PF7063: a line grazing a round wall's rim, 8e-6 tolerances
            // from it, was no hit).
            // perf: a foot's proof per box at a side of the extent where the crossing test
            // finds none on the face.
            let mut by_feet = !crossing || at_floor;
            if crossing {
                let grown = grow(&x);
                match self.test_f(job, &grown) {
                    Test::None if !self.at_side([u, v]) => continue,
                    Test::None => by_feet = true,
                    Test::Unique(root) => {
                        if self.take_root(job, &start, &root, &grown) || !self.at_side([u, v]) {
                            proved.push(grown);
                            continue;
                        }
                        by_feet = true;
                    }
                    Test::Open => {}
                }
            }
            if by_feet {
                if self.clear_of(job, &x, &e) || self.off_tangent(&x, &e) || self.at_pole(job, &x) {
                    continue;
                }
                // The feet of `T` proved over up to four boxes, in a fixed order: the two of
                // `foot_boxes`, then on small boxes the one about the feet's path, then
                // the first with room for its image (`foot_roomy`). Refinement,
                // not a retry (rf2 ruling, 12-05): 1. each box gets the same certified
                // Krawczyk test (`foot_tight`), with no looser terms; 2. the boxes are stated
                // up front and bounded (two, the other two only below `FOOT_PATH_FLOORS` and
                // `ROOM_FLOORS` floors); 3. the answer never leaves the patch's clip: feet are kept only
                // where `k` meets `U x V` here, and the pending analysis drops a foot box
                // that misses `job.clip` (`Search::feet`).
                let mut found = self
                    .foot_boxes(job, &x)
                    .into_iter()
                    .flatten()
                    .find_map(|y| self.feet_in(job, y, t, [u, v]))
                    .or_else(|| {
                        // only on small boxes: a wider box splits for less
                        if e.reach.iter().fold(0.0_f64, |m, &r| m.max(r)) > FOOT_PATH_FLOORS * floor
                        {
                            return None;
                        }
                        let y = self.foot_path(job, &x)?;
                        self.foot_tight(job, y, t).map(|k| Found::Feet(y, k))
                    });
                // Beside a side of the patch hardly longer than `tol` the image of a small box is wider
                // than the box, whatever it is cut to: it is proved over the box with room for
                // that image, which holds `U x V` as the others do.
                // perf: one image and one proof, charged as a box is, per small box that none of
                // the three boxes settles, at most `ROOMS` a range; asked only at the floor, a
                // weld's corner took 50 s for 0.5.
                let small =
                    e.reach.iter().fold(0.0_f64, |m, &r| m.max(r)) <= ROOM_FLOORS * self.finest;
                if found.is_none() && small && rooms > 0 {
                    rooms -= 1;
                    self.tick(budget)?;
                    found = (self.foot_boxes(job, &x).into_iter().flatten().next())
                        .and_then(|y| self.foot_roomy(job, y, t))
                        .map(|(room, k)| Found::Feet(room, k));
                }
                if let Some(Found::Empty) = found {
                    continue;
                }
                if found.is_none()
                    && !self.poles.is_empty()
                    && self.tangent_at_pole(job, &x, at_floor)
                {
                    continue;
                }
                if let Some(Found::Feet(y, k)) = found {
                    // The feet of `T` lie in `k`: none in `U x V` where `k` misses it, so the
                    // box holds nothing, but the feet in `k` are another box's to analyse
                    // (row `PT45d`: marking `y` proved there skipped that box, and a curve
                    // grazing the surface within `tol` lost its touch). Feet past a side of
                    // the extent the curve may still be within `tol` of are read here
                    // (`clear_of_side`, PF2008, PF2812): no other box holds them.
                    if meets(&k, &[u, v]) || !self.clear_of_side(job, [u, v], y, k) {
                        self.pending.push(Pending {
                            job: *job,
                            y,
                            t,
                            roots: self.roots.len(),
                            stretches: self.stretches.len(),
                        });
                        // Every root with `(u, v)` in `y` and `t` in `T` is a foot it
                        // analysed.
                        let [yu, yv] = y;
                        proved.push([yu, yv, t]);
                    }
                    continue;
                }
            }
            if at_floor {
                let Some(left) = self.fine.checked_sub(1) else {
                    return Err(Halt::Undecided(t.mid()));
                };
                self.fine = left;
                // `F` was read along the axes alone, where a point is up to `sqrt(3)` as far.
                // perf: one enclosure of the second partials of a box that ended the call
                // undecided before.
                // Both readings are of the surface only on the knots of the patch they were taken on.
                if self.on_its_span(job, [u, v])
                    && (dot(e.f, e.f).lo > self.tol_squared().hi || self.comes_nearer(job, &x))
                {
                    continue;
                }
            }
            // A tolerance wider than the resolution bounds what is one place, not how finely the
            // search may look: beside a face's side a box as wide as such a tolerance may be
            // neither clear of the curve nor have its feet proved, and its parts be both
            // (PF11658: a line 0.0106 from a box of a net read at 0.01).
            // perf: more cuts only of a box that ended the call undecided before, at most
            // [`FINE_BOXES`] of them.
            if at_floor && weighed.iter().all(|&r| r <= self.finest) {
                return Err(Halt::Undecided(t.mid()));
            }
            // Cut across the widest image, each side's measured against the image its feet
            // can be proved at (PF2708, `Self::split_reach`). On a surface with a pole the
            // image across the pole's turn shrinks to nothing while Krawczyk's test and the
            // polar proof need the box narrow there: such a surface keeps the width-weighted
            // image, chosen from the surface before the search, not on a failure.
            let reach = if self.poles.is_empty() {
                weighed
            } else {
                widths_times(&x, e.reach)
            };
            let [lo, hi] = halve(&x, &reach).ok_or_else(|| Halt::Undecided(t.mid()))?;
            stack.push(hi);
            stack.push(lo);
        }
        Ok(())
    }

    /// The [`Bend`] of the patch over `y`; `None` where the second partials are not enclosed
    /// there.
    fn bend(&self, job: &Job, y: [Ivl; 2], t: Ivl) -> Option<Bend> {
        let k = self.bends_over(job, y, t)?;
        let far = self.patches.found.as_ref().map_or(0.0, |(_, b)| {
            [
                b.x_min(),
                b.y_min(),
                b.z_min(),
                b.x_max(),
                b.y_max(),
                b.z_max(),
            ]
            .iter()
            .fold(0.0_f64, |m, x| m.max(x.abs()))
        });
        Some(Bend {
            most: k,
            whole: y.map(width),
            fine: BEND_ROUNDINGS * f64::EPSILON * far,
        })
    }

    /// `|S_uu|` and `|S_vv|` over `y`, each the largest length its enclosure holds; `None` where
    /// they are not enclosed there.
    fn bends_over(&self, job: &Job, y: [Ivl; 2], t: Ivl) -> Option<[f64; 2]> {
        let j = self.surface::<2>(job, y, self.origin(t.mid()))?;
        let k = [length(j.get(2, 0)?), length(j.get(0, 2)?)];
        k.iter().all(|k| k.is_finite()).then_some(k)
    }

    /// The image of each side of a box that the cut weighs (PF2708): its image, `e.reach`,
    /// scaled by `floor / target` for a side of the patch whose `target` ([`feet_target`]) is
    /// below the floor, so the cut takes each side down to the image its feet are proved at,
    /// and a box is at the floor only once every side is.
    ///
    /// A box that is neither dropped nor crossed is read by its feet, Krawczyk's test on
    /// `G = ((S - C) . S_u, (S - C) . S_v)` over a foot box `Y`. `G`'s diagonal entry for `v`
    /// is `|S_v|^2 + (S - C) . S_vv`. Over `Y` its first term moves from `|S_v|^2` by up to
    /// `2 |S_v| |S_vv| w` (`w` `Y`'s width that way), a share `2 i / T` of itself, with
    /// `i = w |S_v|` `Y`'s image and `T = |S_v|^2 / |S_vv|` the image over which `S_v` turns
    /// by its own length; likewise for `u`. That share is the part of the entry's spread the
    /// cut controls (the second term's is the curve's distance from the patch, which no cut
    /// changes). The foot boxes span the search box each way about the foot
    /// ([`Self::foot_boxes`]), twice its image, and the share must be at most a half (the
    /// operator over `Y` must also hold the step from `Y`'s middle and the second term to
    /// fall inside `Y`): the search box's image at most `T / 8`. Near a side where `S_v` is
    /// short and turning, as a screwed disc's wall at the ridge (the 23570 case's bottom wall:
    /// `|S_v|` 0.041 turning at up to `|S_vv|` 35 over the patch, `T` 4.9e-5 against a floor
    /// of 1.33e-5), cutting by image alone stopped every side at the floor with `v`'s foot box
    /// too wide to prove. `T` is read from the box's least `|S_u|`, `|S_v|` and the patch's
    /// bound on the second partials, taken once a range (`bend`; none, and the cut is by
    /// image). This is the cause the width-weighted cut met by chance: it weighs `v`'s
    /// parameter width, wide where `S_v` is short.
    ///
    /// The patch's bound holds for its most turning place. On a cone's patch from a radius of 0.015
    /// to one of 5 the wide end turns some 300 times as much as the narrow one: a line ending on the
    /// narrow one was cut to a thousandth of the floor and less, in millions of boxes, none proved
    /// (row PF10217). So a side cut to a [`PATCH_CUT`]th of the floor that the bound would cut on is
    /// weighed by the box's own second partials from there, for one more step of the budget. The
    /// bound only places cuts; what a box is proved by is unchanged.
    ///
    /// The feet move along `S_v` with the curve, so the part of `t`'s image along it is weighed
    /// alike (row PF2812): a line up the ridge, a floor long, spread its feet over 3.3e-4 of `v`,
    /// two thirds of the box they are proved in.
    ///
    /// Two targets say nothing and weigh nothing. One within the rounding of the patch's points
    /// ([`Bend::fine`]) no cut reaches; one as wide as the whole patch no box of it passes. Both
    /// come from a patch a sliver wide, whose second partial is the rounding of its poles over
    /// the square of its width: a rail beside a patch 7e-12 wide, 1e5 from the origin, had `T`
    /// of 4e-15 all along it, and 8 mm of it was cut to 1e-11.
    fn split_reach(
        &self,
        job: &Job,
        x: &[Ivl; 3],
        e: &Enclosed,
        bend: Option<Bend>,
        budget: &mut Budget,
    ) -> Result<[f64; 3], Halt> {
        let Some(Bend {
            most: [ku, kv],
            whole: [wu, wv],
            fine,
        }) = bend
        else {
            return Ok(e.reach);
        };
        let [su, sv, back] = e.columns;
        let [ru, rv, rt] = e.reach;
        let weight = |s: V3, (k, whole): (f64, f64)| {
            let least = least_sq(s);
            let g = feet_target(least, k);
            // of use to the feet only between the rounding of the points and the whole patch
            if g > fine && g < self.floor.min(whole * least.sqrt()) {
                self.floor / g
            } else {
                1.0
            }
        };
        let (mut gu, mut gv) = (weight(su, (ku, wu)), weight(sv, (kv, wv)));
        let past = |g: f64, r: f64| r <= self.floor / PATCH_CUT && r * g > self.floor;
        let (past_u, past_v) = (past(gu, ru), past(gv, rv));
        if past_u || past_v {
            // perf: one enclosure of the second partials per box with a side a `PATCH_CUT`th of the
            // floor that the patch's bound would still cut, charged as a box is
            self.tick(budget)?;
            let [u, v, t] = *x;
            if let Some([bu, bv]) = self.bends_over(job, grow(&[u, v]), t) {
                if past_u {
                    gu = weight(su, (ku.min(bu), wu));
                }
                if past_v {
                    gv = weight(sv, (kv.min(bv), wv));
                }
            }
        }
        // the part of the curve's image along a partial, which its feet move by
        let along = |s: V3, by: f64| {
            let part = rt * dot(back, s).mag() / (least_sq(s).sqrt() * mag(back));
            if by > 1.0 && part.is_finite() {
                part.min(rt) * by
            } else {
                0.0
            }
        };
        Ok([ru * gu, rv * gv, rt.max(along(su, gu)).max(along(sv, gv))])
    }

    /// Whether the curve meets the patch over `x` at a pole of the surface and nowhere else
    /// there, to `tol`; the crossing is then kept.
    ///
    /// Let the side `v = v0` be the point `P`, `h = v - v0` and `x` reach `v0`. By the mean
    /// value on each axis, `S_u = h A` and `S - P = h B`, with `A` in the enclosure of `S_uv`
    /// over the box and `B` in that of `S_v`. So the normal is `h (A x S_v)`, and where
    /// `(S_uv x S_v) . C'` excludes 0 over the enclosures the curve crosses the sheet on one
    /// side of its polar normal, and no `B` is parallel to a `C'`. With `s` the curve's nearest
    /// parameter to `P` and `d` the most the side is from `C(s)` (its own rounding from one
    /// point included), a meeting has `h B = (C(s) - S(u, v0)) + (t - s) C'`, so
    /// `h <= d |C'| / |B x C'|` and it lies within `d |B| |C'| / |B x C'|` of `P`: that is held
    /// to `tol`. The sides in `u` are the same with the axes exchanged.
    fn at_pole(&mut self, job: &Job, x: &[Ivl; 3]) -> bool {
        let [u, v, t] = *x;
        let Some(&(axis, side, pole)) = self.poles.iter().find(|(axis, side, _)| {
            let i = match axis {
                ParamAxis::U => u,
                ParamAxis::V => v,
            };
            i.lo <= *side && *side <= i.hi
        }) else {
            return false;
        };
        let w = width(t);
        let ts = Ivl::new(t.lo - w, t.hi + w);
        let mut s = t.mid();
        for _ in 0..scx_algo::krawczyk::NEWTON_STEPS {
            let j = self.c.jet::<1>(s, Approach::Above);
            let [dc] = j.d;
            let step = (j.point - pole).dot(dc) / dc.dot(dc);
            let next = s - step;
            if !(ts.lo..=ts.hi).contains(&next) {
                return false;
            }
            let done = next == s;
            s = next;
            if done {
                break;
            }
        }
        let o = [pole.x, pole.y, pole.z];
        let Some(j) = self.surface::<2>(job, [u, v], o) else {
            return false;
        };
        let away = match axis {
            ParamAxis::U => j.get(1, 0),
            ParamAxis::V => j.get(0, 1),
        };
        let (Some(away), Some(twist)) = (away, j.get(1, 1)) else {
            return false;
        };
        let (_, dc) = self.curve(ts, o);
        let across = dot(cross(twist, away), dc);
        if !(finite(&twist) && finite(&away) && finite(&dc)) {
            return false;
        }
        let crosses = excludes_zero(across);
        let end = match axis {
            ParamAxis::U => [Ivl::from(side), v],
            ParamAxis::V => [u, Ivl::from(side)],
        };
        let Some(at) = self.surface::<1>(job, end, self.origin(s)) else {
            return false;
        };
        let at = at.point();
        // The curve passes the pole itself farther than `tol`: no meeting is held there, and a
        // smaller box is clear of it or holds one of its own (row PF2812: the largest component
        // alone, below, took a pole 1.70 tolerances off as met).
        let (off, _) = self.curve(Ivl::from(s), [pole.x, pole.y, pole.z]);
        if dot(off, off).lo > self.tol_squared().hi {
            return false;
        }
        let apart = cross(away, dc);
        let sine = dot(apart, apart).sqrt().mig();
        if sine <= 0.0 {
            // `C'` may be parallel to a `B`: the curve arrives along a meridian's line.
            return self.along_meridian_at_pole((axis, side, pole), x, ts, s, away, dc);
        }
        let spread = Ivl::from(mag(at)) * Ivl::from(mag(away)) * Ivl::from(mag(dc));
        if (spread / Ivl::from(sine)).hi > self.tol {
            return false;
        }
        let reach = if crosses {
            // The curve leaves the sheet's points at least as fast as `|across| / |A x S_v|`.
            let polar = cross(twist, away);
            let slope = across.mig() / dot(polar, polar).sqrt().hi;
            if slope > 0.0 {
                self.tol / slope
            } else {
                f64::INFINITY
            }
        } else {
            // The polar normal turns across `C'` over the box (a line out of a spindle's
            // apex, square to its axis), so crossing and touching are not told apart. A
            // point of the curve within `tol` of the sheet here still has `C(s) - P + (t - s)
            // C' = h B + e`, `|e| <= tol`, so, crossed with `B`, `|t - s| |B x C'| <= (d +
            // tol) |B|`: the curve is near the sheet only about `s`. Where that stretch holds
            // an end of the curve the meeting is at that end, which is read as a crossing
            // there whichever it is; elsewhere it stays undecided. The pin answers such a
            // line on the surface's NURB (`Surface::base_global_line_intersect_from`, `p8`).
            let d = dot(at, at).sqrt();
            let b = dot(away, away).sqrt();
            ((d + Ivl::from(self.tol)) * b / Ivl::from(sine)).hi
        };
        let r = self.range;
        // The stretch is clamped to `ts`, the box's `t` grown by its width each way, not to
        // the box's own `t`: a loose `reach` can carry it a box width past the box. Two such
        // stretches about distinct points could in principle join into one run read as an
        // overlap (PF4225). No case was found that reaches it (a pole root lies within `tol`
        // of `P`): over circles through one or both poles of the exact sphere, circles
        // dipping past a pole, small circles about one and lines out of a cone's apex,
        // stretches clamped to the box's own `t` gave the same hits as these (research 88
        // "PF4225 as built"; `tests/pole_reach.rs` keeps the pole circles). Clamp them to
        // the box's `t` if a case ever shows the join.
        let (lo, hi) = ((s - reach).max(ts.lo), (s + reach).min(ts.hi));
        if hi < r.lo || lo > r.hi {
            return true;
        }
        if !crosses && r.lo < lo && hi < r.hi {
            return false;
        }
        let s = s.clamp(r.lo, r.hi);
        let uv = match axis {
            ParamAxis::U => Point2::new(side, v.mid()),
            ParamAxis::V => Point2::new(u.mid(), side),
        };
        self.roots.push(Root { t: s, uv });
        self.stretches.push(Stretch {
            lo: lo.max(r.lo),
            hi: hi.min(r.hi),
            turning: false,
            near: 0.0,
            at: s,
            uv,
            feet: Feet::Inside,
            crease: None,
            foot: None,
            sheet: None,
            ends: None,
            held: [false; 2],
            left: [None; 2],
        });
        true
    }

    /// Whether the box `c` lies on the span whose piece `job` reads. A job's clip may hold a sliver of the
    /// next patch too ([`merge_slivers`]), and there the piece is its own polynomial continued.
    fn on_its_span(&self, job: &Job, c: [Ivl; 2]) -> bool {
        ([ParamAxis::U, ParamAxis::V].into_iter().zip(job.span).zip(c)).all(|((axis, k), i)| {
            let knots = self.n.knots(axis);
            matches!((knots.get(k), knots.get(k + 1)), (Some(&a), Some(&b)) if a <= i.lo && i.hi <= b)
        })
    }

    /// Whether the surface may crease at the parameter `x` of `axis`: a knot there at least as many
    /// times as the degree ([`Self::at_crease`]).
    fn creases_at(&self, axis: ParamAxis, x: f64) -> bool {
        let knots = self.n.knots(axis);
        let first = knots.partition_point(|&k| k < x);
        // the knots are in order, so the last of as many equal ones is that far on
        knots.get(first + self.n.degree(axis).max(1) - 1) == Some(&x)
    }

    /// Whether the curve over its `t` is nearest the surface at no point of the box `x`, which lies on the
    /// span its job reads ([`Self::on_its_span`]): along one
    /// of the partials the patch comes nearer all over the box (`(S - C) . S_u` or
    /// `(S - C) . S_v` keeps one sign), and the box does not end that way at the side of the
    /// extent nor at a crease ([`Self::creases_at`]). The nearest points are then in another box,
    /// however near this one is. At a crease the surface may turn away: on a ridge towards the
    /// curve the patches on both sides come nearer up to it, and the ridge is nearest.
    fn comes_nearer(&self, job: &Job, x: &[Ivl; 3]) -> bool {
        let [u, v, t] = *x;
        let Some((g, _)) = self.foot_system(job, [u, v], t, self.origin(t.mid())) else {
            return false;
        };
        ([ParamAxis::U, ParamAxis::V].into_iter().zip(g))
            .zip([u, v].into_iter().zip(self.clip))
            .any(|((axis, g), (i, whole))| {
                (g.hi < 0.0 && i.hi < whole.hi && !self.creases_at(axis, i.hi))
                    || (g.lo > 0.0 && i.lo > whole.lo && !self.creases_at(axis, i.lo))
            })
    }

    /// A line touching the sheet at a pole `P` along the meridians' common tangent there, the
    /// sheet curving away from it (PF5192: a round's pipe closing to a pole on the crease line
    /// it rides, each of its sections leaving the pole along the line). The feet of the line's
    /// points just past `P` sit where the sheet's other partial vanishes, so a floor box near
    /// the pole proves none, and [`Self::at_pole`] does not take a box short of the pole's
    /// side. Read on the box's sheet out to the side `v0` (or `u0`), with `h = v - v0`:
    /// `S - P = h S_v(u, v0) + h^2 Q`, `Q` in half the enclosure of `S_vv` there (Taylor's
    /// integral remainder; `S(u, v0) = P`, the side collapsed). With `a` the line's unit
    /// direction, `r` its nearest parameter to `P` and `d = |C(r) - P|`, a meeting has, square
    /// to `a`, `|h^2 Q_perp + h S_v,perp| <= d + tol`, so where `q = min |Q_perp| > 0` (the
    /// sheet curving away from the line) and `e = max |S_v,perp|`, `|h| <= H` with
    /// `q H^2 - e H = d + tol`; along `a`,
    /// `|t - r| |C'| <= H |a . S_v| + H^2 |a . Q| + |a . (C(r) - P)| + tol`. The meeting is so
    /// held about `r`, the sheet on one side of the line: a touch, kept as a turning stretch
    /// at the pole (read as one `Tangent`). Only where no foot is proved in the box; a box
    /// missing that stretch, or further than `H` from the side, holds nothing. `H` is read
    /// again over the box within `H` of the side while it narrows (each `H` holds every
    /// meeting). A box is taken only where the touch is of second order, `e H <= d + tol`
    /// (a line crossing the pole is not one: such a floor box stays undecided, as before);
    /// above the floor its stretch is the whole `|t - r|` bound about `r`, else the box
    /// splits.
    // perf: one second-order enclosure of the box out to the pole's side, on a surface with
    // a pole, at boxes whose feet are unproved (it saves the splits down to the floor about
    // the touch: a turned frame took 40 s on the floor boxes alone).
    fn tangent_at_pole(&mut self, job: &Job, x: &[Ivl; 3], floor: bool) -> bool {
        let Curve::Line(line) = self.c else {
            return false;
        };
        let [u, v, t] = *x;
        let [cu, cv] = job.clip;
        let Some(&(axis, side, pole)) = self.poles.iter().find(|(axis, side, _)| {
            let c = match axis {
                ParamAxis::U => cu,
                ParamAxis::V => cv,
            };
            c.lo <= *side && *side <= c.hi
        }) else {
            return false;
        };
        let dir = line.direction();
        let speed = (dir.x * dir.x + dir.y * dir.y + dir.z * dir.z).sqrt();
        if !(speed > 0.0 && speed.is_finite()) {
            return false;
        }
        let a: V3 = [dir.x, dir.y, dir.z].map(|c| Ivl::from(c) / Ivl::from(speed));
        let o = [pole.x, pole.y, pole.z];
        // the line's nearest parameter to `P`
        let origin = line.point(0.0);
        let r = ((pole - origin).dot(dir)) / (speed * speed);
        let (from, _) = self.curve(Ivl::from(r), o);
        let gap = dot(from, from).sqrt().hi;
        if gap.is_nan() || gap > self.tol {
            return false;
        }
        let slack = Ivl::from(gap) + Ivl::from(self.tol);
        let perp = |w: V3| {
            let k = dot(w, a);
            [w[0] - k * a[0], w[1] - k * a[1], w[2] - k * a[2]]
        };
        let along = |w: V3| dot(w, a).mag();
        let (off, other) = match axis {
            ParamAxis::U => (u, v),
            ParamAxis::V => (v, u),
        };
        // `(H, reach, e H)` over the box's `off` within `H0` of the side (out to it)
        let bound = |me: &Self, h0: f64| -> Option<(f64, f64, f64)> {
            let lo = off.lo.min(side).max(side - h0);
            let hi = off.hi.max(side).min(side + h0);
            let span = Ivl::new(lo, hi);
            let (wide, at_side) = match axis {
                ParamAxis::U => ([span, other], [Ivl::from(side), other]),
                ParamAxis::V => ([other, span], [other, Ivl::from(side)]),
            };
            let j2 = me.surface::<2>(job, wide, o)?;
            let j1 = me.surface::<1>(job, at_side, o)?;
            let (second, first) = match axis {
                ParamAxis::U => (j2.get(2, 0)?, j1.get(1, 0)?),
                ParamAxis::V => (j2.get(0, 2)?, j1.get(0, 1)?),
            };
            let half = second.map(|c| c * Ivl::from(0.5));
            let (qp, ep) = (perp(half), perp(first));
            let q = qp.iter().map(|c| c.mig() * c.mig()).sum::<f64>().sqrt()
                * (1.0 - 4.0 * f64::EPSILON);
            let e = dot(ep, ep).sqrt().hi;
            if !(q > 0.0 && e.is_finite()) {
                return None;
            }
            let (qi, ei) = (Ivl::from(q), Ivl::from(e));
            let h =
                ((ei + (ei * ei + Ivl::from(4.0) * qi * slack).sqrt()) / (Ivl::from(2.0) * qi)).hi;
            let hi_ = Ivl::from(h);
            let reach = ((hi_ * Ivl::from(along(first))
                + hi_ * hi_ * Ivl::from(along(half))
                + Ivl::from(along(from))
                + Ivl::from(self.tol))
                / Ivl::from(speed))
            .hi;
            (h.is_finite() && reach.is_finite()).then_some((h, reach, (ei * hi_).hi))
        };
        // Each `H` holds every meeting in the box, so the box within `H` of the side holds
        // them too: the bound is read again there, a few times, while it narrows.
        let Some(mut held) = bound(self, f64::INFINITY) else {
            return false;
        };
        for _ in 0..4 {
            match bound(self, held.0) {
                Some(next) if next.0 < held.0 => held = next,
                _ => break,
            }
        }
        let (h, reach, first) = held;
        // the box's distance from the side: a box past `H` holds no meeting
        let near = (off.lo - side).max(side - off.hi).max(0.0);
        let (lo, hi) = ((r - reach).max(t.lo), (r + reach).min(t.hi));
        if lo > hi || near > h {
            return true;
        }
        // The box is taken only where the touch is of second order (the first-order term
        // within the slack: a line crossing the pole, or a sheet leaving it across the line,
        // is not one); its stretch is the box's part of it at the floor, else all of it.
        if first > slack.hi {
            return false;
        }
        let (lo, hi) = if floor {
            (lo, hi)
        } else {
            (r - reach, r + reach)
        };
        let range = self.range;
        if hi < range.lo || lo > range.hi {
            return true;
        }
        let uv = match axis {
            ParamAxis::U => Point2::new(side, v.mid()),
            ParamAxis::V => Point2::new(u.mid(), side),
        };
        self.stretches.push(Stretch {
            lo: lo.max(range.lo),
            hi: hi.min(range.hi),
            turning: true,
            near: gap,
            at: r.clamp(range.lo, range.hi),
            uv,
            feet: Feet::Inside,
            crease: None,
            foot: None,
            sheet: None,
            ends: None,
            held: [false; 2],
            left: [None; 2],
        });
        true
    }

    /// [`Self::at_pole`] where `B x C'` does not exclude zero over the box: the curve may
    /// arrive at the pole `P` along the line of one of the sheet's meridians (23057: the
    /// profile circle of one revolve running on, past the other's pole, as its generator).
    /// The polar bound then has no sine, so the sides of the meeting are read instead: with
    /// `h = v - v0` of one sign on the patch (the pole a side of the domain) and the box's
    /// `t` on one side of `r`, the end of the box nearest the curve's nearest parameter `s`
    /// to `P`, a meeting has `h B - (t - r) C' = (C(r) - P) - e` with `|e| <= tol`. Where
    /// `h (t - r) (B . C')` is never positive over the enclosures, the cross term of its
    /// square is never negative, so `|t - r| |C'| <= d + tol` with `d = |C(r) - P|`, and the
    /// sheet's point is within `d + tol` of `P`: the curve is near the sheet only about `r`,
    /// held to `d <= tol`. Where that stretch holds an end of the curve the meeting is that
    /// end, read as a crossing there (as [`Self::at_pole`] reads a touch it cannot tell from a
    /// crossing); a stretch clear of the curve's range proves the box empty; elsewhere it stays
    /// undecided. A second exact bound picked by which enclosure excludes zero, not a retry.
    #[allow(clippy::too_many_arguments)]
    fn along_meridian_at_pole(
        &mut self,
        (axis, side, pole): (ParamAxis, f64, Point3),
        x: &[Ivl; 3],
        ts: Ivl,
        s: f64,
        away: V3,
        dc: V3,
    ) -> bool {
        let [_, _, t] = *x;
        // the end of the box nearest `s`, so that `t - r` keeps one sign over the box
        let r = if s >= t.hi || (s > t.lo && t.hi - s <= s - t.lo) {
            t.hi
        } else {
            t.lo
        };
        let lead = if r == t.hi { -1.0 } else { 1.0 };
        let d = self.n.domain();
        let from_min = match axis {
            ParamAxis::U => side == d.x_min(),
            ParamAxis::V => side == d.y_min(),
        };
        let sign = if from_min { lead } else { -lead };
        let along = dot(away, dc);
        // `h (t - r) (B . C') <= 0` everywhere
        let apart = if sign > 0.0 {
            along.hi <= 0.0
        } else {
            along.lo >= 0.0
        };
        if !apart {
            return false;
        }
        let o = [pole.x, pole.y, pole.z];
        let (from, _) = self.curve(Ivl::from(r), o);
        let gap = dot(from, from).sqrt().hi;
        let speed = dot(dc, dc).sqrt().mig();
        if !(gap <= self.tol && speed > 0.0) {
            return false;
        }
        let reach = ((Ivl::from(gap) + Ivl::from(self.tol)) / Ivl::from(speed)).hi;
        let range = self.range;
        let (lo, hi) = ((r - reach).max(ts.lo), (r + reach).min(ts.hi));
        if hi < range.lo || lo > range.hi {
            return true;
        }
        if range.lo < lo && hi < range.hi {
            return false;
        }
        // the curve's end the stretch holds
        let at = if lo <= range.lo { range.lo } else { range.hi };
        let [u, v, _] = *x;
        let uv = match axis {
            ParamAxis::U => Point2::new(side, v.mid()),
            ParamAxis::V => Point2::new(u.mid(), side),
        };
        self.roots.push(Root { t: at, uv });
        self.stretches.push(Stretch {
            lo: lo.max(range.lo),
            hi: hi.min(range.hi),
            turning: false,
            near: 0.0,
            at,
            uv,
            feet: Feet::Inside,
            crease: None,
            foot: None,
            sheet: None,
            ends: None,
            held: [false; 2],
            left: [None; 2],
        });
        true
    }

    /// Keeps a root Krawczyk proved in `region` where it lies on the patch's clip (a root
    /// just past a curve end, within the stretch it is near over, is taken at that end). A
    /// root within the coincidence past a side of the extent, read in the uv, is on that
    /// side and taken there, as a foot is (`on_clip`, PF2008): a crossing on the face's
    /// boundary edge proved tight enough to fall a rounding past it is still that crossing
    /// (row PF2414, two counter-wound coils' boundary edges crossing on each other's faces).
    /// A root whose box meets the clip is taken at the box's middle moved onto the clip,
    /// still in the box: a box straddling a side has its middle past the side as often as
    /// not, and a ray through the seam of two faces could lose its crossing on both (SD38).
    /// Whether the root was on the clip.
    fn take_root(
        &mut self,
        job: &Job,
        start: &[Ivl; 3],
        root: &[Ivl; 3],
        region: &[Ivl; 3],
    ) -> bool {
        let [ru, rv, rt] = *root;
        let [su, sv, _] = *start;
        let uv = if meets(&[ru, rv], &[su, sv]) || meets(&[ru, rv], &self.on_clip(job, [su, sv])) {
            let [cu, cv] = self.clip;
            Point2::new(
                on_end(ru, cu).unwrap_or_else(|| ru.mid().clamp(su.lo, su.hi)),
                on_end(rv, cv).unwrap_or_else(|| rv.mid().clamp(sv.lo, sv.hi)),
            )
        } else {
            return false;
        };
        let ce = Ivl::new(self.ce.min(), self.ce.max());
        let t = on_end(rt, ce).unwrap_or_else(|| rt.mid());
        // Within the coincidence of two sides at once the root may stand `sqrt 2` of it from their
        // corner (row PF2812: a hit 1.27 tolerances off): not a root there, the box's feet decide.
        let Some(uv) = self.placed_root([ru, rv], uv, t) else {
            return false;
        };
        // The stretch within `tol`: `|delta'| >= mig(g) / mag(|N|)` over the region.
        let w = self.system(job, region).map_or(0.0, |e| {
            let slope = e.g.mig() / e.normal.mag();
            if slope > 0.0 {
                self.tol / slope
            } else {
                f64::INFINITY
            }
        });
        let [_, _, gt] = *region;
        let (lo, hi) = ((t - w).max(gt.lo), (t + w).min(gt.hi));
        let r = self.range;
        if hi < r.lo || lo > r.hi {
            return true;
        }
        let t = t.clamp(r.lo, r.hi);
        let crease = self.crease_of([ru, rv]);
        self.roots.push(Root { t, uv });
        self.stretches.push(Stretch {
            lo: lo.max(r.lo),
            hi: hi.min(r.hi),
            turning: false,
            near: 0.0,
            at: t,
            uv,
            feet: Feet::Inside,
            crease,
            foot: None,
            sheet: None,
            ends: None,
            held: [false; 2],
            left: [None; 2],
        });
        true
    }

    /// Whether `c`, a part of the clip, reaches a side of the extent that is no seam.
    fn at_side(&self, c: [Ivl; 2]) -> bool {
        let far = [f64::INFINITY; 2];
        self.past_side(&self.past_clip(c, far), &self.clip)
    }

    /// Cuts `t0` until each piece is far, monotone or turning, with the feet in `y` (proved
    /// unique there for every `t` in `t0`).
    fn feet(&mut self, job: &Job, y: [Ivl; 2], t0: Ivl, budget: &mut Budget) -> Result<(), Halt> {
        let floor = self.floor;
        let mut stack = vec![(t0, y)];
        while let Some((t, y)) = stack.pop() {
            self.tick(budget)?;
            // perf: one more image and proof for a piece whose box proves nothing, in place of
            // its halves' (row PF6918)
            let Some((y, k)) = self
                .foot_tight(job, y, t)
                .or_else(|| self.foot_known(job, y, t))
                .map(|k| (y, k))
                .or_else(|| self.foot_roomy(job, y, t))
            else {
                // proved over `t0`, so over `t`: the operator's own looseness
                let [lo, hi] = halves(t).ok_or_else(|| Halt::Undecided(t.mid()))?;
                stack.push((hi, y));
                stack.push((lo, y));
                continue;
            };
            // perf: three feet and one more proof per piece whose foot box leaves the clip
            // (the nurbs_hits tests +2.9% instructions, up to 1.9x on a 23M-unit line along
            // a straight side; row PF2009, SD197). Where the narrower box proves nothing, the piece
            // keeps the box already proved: no other route is taken.
            let k = if within(&k, &job.clip) {
                k
            } else {
                self.foot_along(job, k, t).unwrap_or(k)
            };
            // the one foot over `t` lies in `k`: a sub-piece searches only
            // the box around it, not the whole of `y`
            let [gu, gv] = grow(&k);
            let [yu, yv] = y;
            let sub = [yu.narrowed(gu), yv.narrowed(gv)];
            // A foot box past the clip is another patch's where it lies past a side inside the
            // extent, or past a seam side. Past another side of the extent it is dropped unread
            // only where no point of the extent is within `tol` of its feet
            // ([`Self::clear_of_near`]); nearer, `delta` and the reach past the side are read first
            // (row PF2812: it was dropped wherever it reached past the uv coincidence, though
            // the curve passed within `tol` of a corner).
            // One within that coincidence that lies across a side between two patches misses the clip
            // of both, and each took it for the other's: the run of a line along a knot line
            // stopped short of the side's tolerance, and the answer was undecided (row PF8784). A
            // side's patch reads it wherever it reaches the patch's own part of the side.
            let on = self.on_clip(job, job.clip);
            let clear = !meets(&k, &job.clip) && !within(&k, &on);
            // Wholly past a seam the surface goes on across, the box is the part's beyond it,
            // however far it reaches past the extent beside that: its reach there is that part's
            // to read. Over several patches this is not asked ([`Self::one_patch`]).
            let out = clear
                && !(self.one_patch() && self.past_joint(&k, &on))
                && self.past_side(&k, &self.on_clip(job, self.clip));
            let beyond = clear && (out || !meets(&k, &on));
            // Across a crease the patch goes on past its own part of the side while the face turns
            // away: such a piece is read by its distance from the part itself, below.
            let astride = clear && !beyond && self.at_crease(k);
            if beyond && (!out || self.clear_of_near(job, k)) {
                if out {
                    self.exits.push(t);
                }
                continue;
            }
            let tm = t.mid();
            let hint = k.map(Ivl::mid);
            // `delta' = C' . n` and `delta = (C - S) . n` over `t` with the feet in `k`, from
            // one enclosure of the normal there
            let o = self.origin(tm);
            let (Some(km), Some((s, n))) =
                (self.foot_at(job, y, tm, hint), self.normal_over(job, k, o))
            else {
                return Err(Halt::Undecided(tm));
            };
            let (c, dc) = self.curve(t, o);
            let slope = dot(dc, n);
            let dm = self.delta_at(job, km, tm).ok_or(Halt::Undecided(tm))?;
            let delta = dm + slope * (t - Ivl::from(tm));
            let delta = delta.narrowed(dot(self::sub(c, s), n));
            if delta.lo > self.tol || delta.hi < -self.tol {
                if beyond {
                    self.exits.push(t);
                } else if !astride {
                    self.signs.push((t, delta.lo > self.tol));
                }
                continue;
            }
            let len = width(t) * mag(dc);
            let at_floor = len <= floor;
            // Kept across a crease only where the whole piece is within `tol` of the patch's own
            // part; else cut there, each patch keeping the pieces on its side, and what stays
            // open below the floor is unsure (t2's review of PF8784).
            // perf: one more enclosure of the first partials per such piece, and its halvings
            // down to a crease beside a side.
            if astride && !self.near_inside(job, job.clip, k, delta, tm) {
                if len <= floor / EDGE_PARTS {
                    self.unsure.push((t, km.map(Ivl::mid)));
                    self.exits.push(t);
                } else {
                    let [lo, hi] = halves(t).ok_or(Halt::Undecided(tm))?;
                    let sub = if at_floor { y } else { sub };
                    stack.push((hi, sub));
                    stack.push((lo, sub));
                }
                continue;
            }
            // Past a side of the extent, how near the face the curve is by its `|delta|`
            // ([`Self::edge`], PF2008, PF2739, PF2812).
            // perf: one or two enclosures of the second partials per such box.
            let past = !within(&k, &self.clip) && self.past_side(&k, &self.clip);
            let (edge, k) = if past {
                self.edge(job, k, n, (km, dm, delta), (t, dc))
            } else {
                (None, k)
            };
            let wholly = past && !meets(&k, &self.clip);
            if wholly && edge.is_some_and(|e| delta.mig() > e.far) {
                self.exits.push(t);
                continue;
            }
            // A turning piece wholly past the side whose `delta` runs from the doubt about the
            // reach to beyond it is cut on: its own width leaves it open, not the tolerance (an
            // arc 1.07 tolerances from a ball's rim was undecided).
            // perf: a few more pieces, on such stretches alone.
            let loose = |e: &Edge| {
                wholly && !excludes_zero(slope) && delta.mig() > e.near && delta.mag() > e.far
            };
            let done = if past {
                edge.is_some_and(|e| (e.narrow && !loose(&e)) || delta.mag() <= e.near)
                    || len <= floor / EDGE_PARTS
            } else {
                within(&k, &job.clip) || at_floor || self.near_inside(job, job.clip, k, delta, tm)
            };
            if !done {
                let [lo, hi] = halves(t).ok_or(Halt::Undecided(tm))?;
                // Below the floor the feet's box is thinner than its proof's rounding where the
                // curve runs along a side's line (1e-16 wide): the box the piece was proved
                // over proves its halves too (row PF2812).
                let sub = if at_floor { y } else { sub };
                stack.push((hi, sub));
                stack.push((lo, sub));
                continue;
            }
            // Past a side, on it only where the curve lies within `tol` of the face in space: a
            // monotone piece keeps its stretch where `|delta|` is within `near`, and between
            // `near` and `far` it is unsure; a turning one is kept where its least `|delta|` may
            // be within `near`. Another that meets the extent reaches past the side; one wholly
            // past it leaves there, unsure, not none. Past only a seam side, the surface goes on
            // across the seam: on the side, as before.
            let mut tols = (self.tol, self.tol);
            // Feet inside the extent but within the coincidence of a side's line are on the side,
            // as those as far past it are, whichever way they round (row PF2812: a line along a
            // patch's bottom edge to its corner was an overlap on one patch and a touch on its
            // mirror image, by the last bit of the net's points, and the Boolean refused).
            let feet = if within(&k, &self.clip) {
                if self.beside_extent(job, k) {
                    Feet::OnSide
                } else {
                    Feet::Inside
                }
            } else if !past {
                if within(&k, &self.on_clip(job, self.clip)) {
                    Feet::OnSide
                } else {
                    Feet::Past
                }
            } else if let Some(e) =
                edge.filter(|e| e.near >= 0.0 && (excludes_zero(slope) || delta.mig() <= e.near))
            {
                tols = (e.near, e.far.max(e.near));
                Feet::OnSide
            } else if !wholly {
                Feet::Past
            } else {
                self.unsure.push((t, km.map(Ivl::mid)));
                self.exits.push(t);
                continue;
            };
            let crease = self.crease_of(k);
            let uv = Point2::new(km[0].mid(), km[1].mid());
            if excludes_zero(slope) {
                self.monotone(job, y, t, k, slope, (feet, crease, tols), budget)?;
                continue;
            }
            if delta.mag() <= tols.0 || at_floor {
                if !within(&k, &job.clip) {
                    self.along += 1;
                    if self.along > ALONG_PIECES {
                        return Err(Halt::Undecided(tm));
                    }
                }
                self.stretches.push(Stretch {
                    lo: t.lo,
                    hi: t.hi,
                    turning: true,
                    near: dm.mig(),
                    at: tm,
                    uv,
                    feet,
                    crease,
                    foot: (feet != Feet::Inside).then_some((job.index, k)),
                    sheet: Some((job.index, k)),
                    ends: None,
                    held: [false; 2],
                    left: [None; 2],
                });
                continue;
            }
            let [lo, hi] = halves(t).ok_or(Halt::Undecided(tm))?;
            stack.push((hi, sub));
            stack.push((lo, sub));
        }
        Ok(())
    }

    /// Whether the curve lies on the patch as the pin reads it before any search
    /// (`Surface::simple_coincidence_checker`, partial coincidence allowed, as
    /// `Surface::global_curve_intersect` calls it): the middle of the range dropped to the
    /// surface by the global foot, then `degree + 5` pairs of points stepping out from it to
    /// both ends, each dropped by Newton from the last foot on its side. A point is coincident
    /// when its foot is within `tol` and the curve's tangent is within about one degree of
    /// the surface there (`|t . n| < 0.017`); a fourth hit ends the sampling. The curve is
    /// coincident when its hits span more than one parameter and are not only the range's
    /// ends. Asked before the search, as the pin asks it, and a second time, `held`, only for a
    /// part of a tube over its seam that the first refused ([`searched`]); the feet are charged to
    /// `budget`.
    ///
    /// `stops` is whether the caller takes the sampled stretches such a curve is answered by: only
    /// then does a foot past a side stop on it. Any other call is left undecided by this check,
    /// where the search may prove the answer. `held` keeps the feet on their own side of the line
    /// a net repeats at.
    fn coincident(
        &self,
        mid_foot: MidFoot<'_, '_>,
        held: bool,
        stops: bool,
        budget: &mut Budget,
    ) -> Result<bool, Halt> {
        let ce = self.ce;
        let degree = match self.c {
            Curve::Line(_) => 1,
            Curve::Nurbs(n) => n.degree(),
            _ => 2,
        };
        let halt = |e: SurfaceError| match e {
            SurfaceError::Exhausted(x) => Err(Halt::Exhausted(x)),
            SurfaceError::Stopped => Err(Halt::Stopped),
            _ => Ok(None),
        };
        let mid = ce.mid();
        let [cu, cv] = self.clip;
        let Some(domain) = Extent2d::from_bounds(cu.lo, cv.lo, cu.hi, cv.hi) else {
            return Ok(false);
        };
        let p = self.c.point(mid);
        let dropped = match mid_foot {
            MidFoot::Certified => {
                nurbs_invert::invert(self.n, p, None, Some(&domain), budget, self.stop)
            }
            MidFoot::Sampled(licence) => nurbs_invert::sampled_invert(
                licence,
                self.n,
                p,
                None,
                Some(&domain),
                self.tol,
                budget,
                self.stop,
            ),
        };
        let first = match dropped {
            Ok(inv) => {
                let f = inv.into_foot();
                Some((f.at, f.distance))
            }
            Err(e) => halt(e)?,
        };
        let Some((mid_uv, mid_d)) = first else {
            return Ok(false);
        };
        // The pin's solve stays on the extent: a foot past a side stops on it and is found
        // (`Surface::local_point_solve_1`, `snap_to_boundaries`), as the stretches' stations do
        // ([`Self::station`]). One across a seam is the point on the clip's side of it (PF1280).
        // No distance past the side picks the certified search instead (row PF8360): it runs out
        // of pieces ([`ALONG_PIECES`]) by the curve's length and the patch's slope as well. A
        // circle a five hundredth of `tol` past the side of a half ball is proved at radius 10
        // and undecided at radius 100; at a rim of the first, from 0.9 of `tol`.
        let hit = |t: f64, uv: Point2, d: f64| -> bool {
            let near = if domain.contains_point(uv, 0.0) {
                uv
            } else {
                self.across_seam(uv).unwrap_or(uv)
            };
            let at = Point2::new(near.x.clamp(cu.lo, cu.hi), near.y.clamp(cv.lo, cv.hi));
            let d = if at == uv {
                d
            } else {
                match self.n.point(at.to_array(), [Approach::Above; 2]) {
                    Ok(q) => (self.c.point(t) - Point3::from(q)).length(),
                    Err(_) => return false,
                }
            };
            if at != near && !stops {
                return false;
            }
            let n = nurbs_normal(self.n, at, [Approach::Above; 2]);
            let dir = self.c.tangent_dir(t, Approach::Above);
            d <= self.tol && matches!((n, dir), (Some(n), Some(dir)) if dir.dot(*n).abs() < 0.017)
        };
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut hits = 0u32;
        let mut ends_only = true;
        if hit(mid, mid_uv, mid_d) {
            (lo, hi) = (mid, mid);
            hits += 1;
            ends_only = false;
        }
        let mut guess = [mid_uv, mid_uv];
        let count = degree + 5;
        'sample: for i in 0..count {
            let frac = ((i + 1) as f64 / count as f64) / 2.0;
            let fracs = if i == count - 1 {
                [0.0, 1.0]
            } else {
                [0.5 - frac, 0.5 + frac]
            };
            for (g, frac) in guess.iter_mut().zip(fracs) {
                let t = ce.min() + (ce.max() - ce.min()) * frac;
                let p = self.c.point(t);
                let foot = if held {
                    nurbs_invert::foot_on_this_side(self.n, p, *g, budget, self.stop)
                } else {
                    nurbs_invert::local_foot(self.n, p, *g, budget, self.stop)
                };
                let foot = match foot {
                    Ok(f) => f,
                    Err(e) => halt(e)?,
                };
                let Some((uv, d)) = foot else { continue };
                if !hit(t, uv, d) {
                    continue;
                }
                if t != ce.min() && t != ce.max() {
                    ends_only = false;
                }
                lo = lo.min(t);
                hi = hi.max(t);
                *g = uv;
                hits += 1;
                if hits > 3 {
                    break 'sample;
                }
            }
        }
        Ok(hi > lo && !ends_only)
    }

    /// Whether the feet `k` of a piece reach a crease of the surface inside the extent: an
    /// interior knot line whose multiplicity is at least the degree there, where the surface
    /// is only C0 (a ruled sheet's polyline vertex). A curve lying on a patch up to such a
    /// line leaves the surface there as it would at the extent's edge: the run ends because
    /// the surface turns away, not because the curve does, so it is an overlap up to the
    /// crease (PF1075: a block edge along a ruled sheet's first stretch, read as a touch in
    /// its middle). A crossing at a crease alone stays a crossing ([`Self::only_a_crossing`]),
    /// as one at the extent's edge does.
    fn at_crease(&self, k: [Ivl; 2]) -> bool {
        self.crease_of(k).is_some()
    }

    /// The crease the feet `k` reach ([`Self::at_crease`]), if any.
    fn crease_of(&self, k: [Ivl; 2]) -> Option<Crease> {
        let mut lines = [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .zip(k.into_iter().zip(self.clip))
            .flat_map(|(axis, (k, whole))| {
                let knots = self.n.knots(axis);
                let p = self.n.degree(axis).max(1);
                knots.iter().enumerate().filter_map(move |(i, &x)| {
                    // the first of a run of equal knots, inside the extent and in the feet
                    (knots.get(i.wrapping_sub(1)) != Some(&x)
                        && x > whole.lo
                        && x < whole.hi
                        && k.lo <= x
                        && x <= k.hi
                        && knots.iter().skip(i).take_while(|&&q| q == x).count() >= p)
                        .then_some(Crease::Line(axis, x))
                })
            });
        let first = lines.next()?;
        Some(if lines.next().is_some() {
            Crease::Several
        } else {
            first
        })
    }

    /// Whether the run `run` about `(lo, hi)` is proved a touch along a crease: every stretch's feet hold
    /// the one line, the curve runs along the line and not across it (its chord makes less than
    /// [`LEAST_LEAVING`] with it), it is proved to leave the surface by the same side past both ends, and
    /// wherever it may turn it is proved to bend away from the surface to that side
    /// ([`Self::bent_over`]). There the signed slope `delta'` goes strictly one way, so it is 0 once at most
    /// on each side of the line, and between those stretches it is not 0: the curve lies on the surface
    /// over no length of the run. The surface does not turn away at the ends of such a run, the curve
    /// does. Across the line it may be the surface that turns away there (row PF1075), and along it the
    /// wall may lie flat under the curve for a way and fall off at both ends: neither is shown a touch,
    /// and the run stays the overlap it was.
    ///
    /// Row PF12600: a barrel's four quarters meet at knots only C0 by their count, though smooth. A bar's
    /// edge touching the barrel on such a line was an overlap as long as the tolerance lets it be, 0.02
    /// each way, with a vertex at both its ends, where the same touch beside the line was one point.
    // perf: a pass over the run; for a run all on one line one over the signs for each end, and where
    // those agree the first partials at one place, two points of the curve, and a unit and the second
    // partials over its feet for each stretch that may turn.
    fn touches_along_crease(
        &self,
        run: &[Stretch],
        (lo, hi): (f64, f64),
        budget: &mut Budget,
    ) -> Result<bool, Halt> {
        let Some(line @ Some(Crease::Line(axis, _))) = run.first().map(|s| s.crease) else {
            return Ok(false);
        };
        if run.iter().any(|s| s.crease != line) {
            return Ok(false);
        }
        let along = run
            .iter()
            .find(|s| s.turning)
            .is_some_and(|s| self.runs_along(axis, s.uv, [lo, hi]));
        Ok(along && self.bends_away(run, (lo, hi), budget)?)
    }

    /// Whether the curve is proved to leave the surface by the same side past both ends of `run` about
    /// `(lo, hi)`, and to bend away to that side wherever it may turn ([`Self::bent_over`]): it lies on
    /// the surface over no length of the run.
    fn bends_away(
        &self,
        run: &[Stretch],
        (lo, hi): (f64, f64),
        budget: &mut Budget,
    ) -> Result<bool, Halt> {
        let Some(side) = self
            .sign_past(lo, true)
            .filter(|&a| self.sign_past(hi, false) == Some(a))
        else {
            return Ok(false);
        };
        if self.corner_within(lo, hi) {
            return Ok(false);
        }
        for s in run.iter().filter(|s| s.turning) {
            self.tick(budget)?;
            if self.bent_over(s) != Some(side) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The touch a run about `(lo, hi)` is that crosses a crease and is one place: it reaches no side of
    /// the extent and no crease but one line, it is proved to bend away from the surface wherever it may
    /// turn ([`Self::bends_away`], the one rule for a touch at a crease), and the point given, where it
    /// turns, is proved within the tolerance of the surface and no part of the run is farther than `tol`
    /// from it along the curve. Else `None`, and the run stays the overlap it was.
    ///
    /// A run along the crease needs no such bound ([`Self::touches_along_crease`]). Across it the surface
    /// may turn away at the line (row PF1075), and the two sides may each have a touch of their own: the
    /// bound makes them one place. Row PF12536: a groove's line across a bar's crest, where the net has a
    /// joint, came within `tol` of it and no nearer, and lay on it over 1.7e-5 mm with no contact at
    /// either end.
    // perf: PF12536: for a run that ends at a crease on both sides, a pass over it; for one across one line
    // what `bends_away` and `tangent` ask, a distance, and two lengths of the curve, paid by the piece.
    fn one_touch(
        &self,
        run: &[Stretch],
        (lo, hi): (f64, f64),
        budget: &mut Budget,
    ) -> Result<Option<CurveSurfaceHit>, Halt> {
        budget.charge(run.len() as u64).map_err(Halt::Exhausted)?;
        self.stop.check().map_err(|_| Halt::Stopped)?;
        let mut lines = run.iter().filter_map(|s| s.crease);
        let first = lines.next();
        let one = matches!(first, Some(Crease::Line(..))) && lines.all(|l| Some(l) == first);
        // the chord first: it is no more than twice the bound, and most overlaps are longer
        if !one
            || run.iter().any(Stretch::edge)
            || self.c.point(lo).distance(self.c.point(hi)) > 2.0 * self.tol
            || !self.bends_away(run, (lo, hi), budget)?
        {
            return Ok(None);
        }
        let Some(best) = nearest_turn(run) else {
            return Ok(None);
        };
        let Some(hit) = self.tangent(run, best, budget)? else {
            return Ok(None);
        };
        let CurveSurfaceHit::Point { t, uv, .. } = hit else {
            return Ok(None);
        };
        let near = |k: [f64; 2]| self.foot_within(k.map(Ivl::from), t, self.tol).is_some();
        if !(lo <= t && t <= hi && near(uv.to_array())) {
            return Ok(None);
        }
        Ok(self.within_of(t, (lo, hi), budget)?.then_some(hit))
    }

    /// Whether no part of the curve over `(lo, hi)` is farther than `tol` from its point at `t` in there,
    /// by its length on either side.
    // perf: PF12536: the two lengths, paid by the piece ([`Curve::length_up_to`]).
    fn within_of(&self, t: f64, (lo, hi): (f64, f64), budget: &mut Budget) -> Result<bool, Halt> {
        for (a, b) in [(lo, t), (t, hi)] {
            // no length on that side of the point
            let Some(part) = Extent1d::new(a, b).filter(|_| a < b) else {
                continue;
            };
            match self
                .c
                .length_up_to(part, self.tol, self.tol, budget, self.stop)
            {
                Ok(Some(_)) => {}
                Err(CurveError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(Halt::Stopped),
                // longer, or not told
                Ok(None) | Err(_) => return Ok(false),
            }
        }
        Ok(true)
    }

    /// Whether the curve may have a corner between two `t`: a NURBS curve's knot there at least as many
    /// times as its degree. Its slope may step back there.
    fn corner_within(&self, a: f64, b: f64) -> bool {
        let Curve::Nurbs(c) = self.c else {
            return false;
        };
        let knots = c.knots();
        let p = c.degree().max(1);
        let (from, to) = (
            knots.partition_point(|&k| k <= a),
            knots.partition_point(|&k| k < b),
        );
        (from..to).any(|i| knots.get(i) == knots.get(i + p - 1))
    }

    /// The side the curve is proved to bend to from the surface all over the turning stretch `s`
    /// (whether `delta''` is positive); `None` where it is not proved, as where the curve lies along the
    /// surface.
    ///
    /// With `S` the foot, `n` the unit normal, `d = C - S = delta n` and `r = (C' . S_u, C' . S_v)`:
    /// `delta' = C' . n`, the feet move by `w = J^-1 r` (`J` the columns of [`Self::foot_system`]), and
    /// `n' . S_i = -(II w)_i`, so `delta'' = C'' . n - a . (II w)`, `a = I^-1 r` the coordinates of `C'` in
    /// the tangent plane. The second partials over a knot line are the hull of both sides', so a wall flat
    /// on one side of it is not proved bent.
    fn bent_over(&self, s: &Stretch) -> Option<bool> {
        let (job, k) = s.sheet?;
        let job = self.patches.jobs.get(job)?;
        let t = Ivl::new(s.lo, s.hi);
        let o = self.origin(t.mid());
        let j = self.surface::<2>(job, k, o)?;
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let (_, n) = self.normal_over(job, k, o)?;
        let (_, moved) = self.foot_system(job, k, t, o)?;
        let [_, ddc] = self.c.enclose_derivs_over::<2>(t).d;
        let (_, dc) = self.curve(t, o);
        let r = [dot(dc, su), dot(dc, sv)];
        let uv = dot(su, sv);
        let [au, av] = solved([[dot(su, su), uv], [uv, dot(sv, sv)]], r)?;
        let [wu, wv] = solved(moved, r)?;
        let [l, m, q] = [j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?].map(|x| dot(x, n));
        let bend = dot(v3(ddc), n) - (au * (l * wu + m * wv) + av * (m * wu + q * wv));
        excludes_zero(bend).then_some(bend.lo > 0.0)
    }

    /// The surface's first partials at `uv`, from above where it has two.
    fn partials_at(&self, uv: Point2) -> Option<(Vec3, Vec3)> {
        let j = self.n.jet::<1>([uv.x, uv.y], [Approach::Above; 2]).ok()?;
        let p = |i, k| j.get(i, k).map(|a: [f64; 3]| Vec3::new(a[0], a[1], a[2]));
        Some((p(1, 0)?, p(0, 1)?))
    }

    /// Whether the curve's chord between two `t` makes less than [`LEAST_LEAVING`] with the knot line
    /// of `axis` through `uv`, read in the surface's tangent plane there.
    fn runs_along(&self, axis: ParamAxis, uv: Point2, [a, b]: [f64; 2]) -> bool {
        let Some((su, sv)) = self.partials_at(uv) else {
            return false;
        };
        // the line of a knot of `u` runs the way `v` goes
        let along = match axis {
            ParamAxis::U => sv,
            ParamAxis::V => su,
        };
        let across = su.cross(sv).cross(along);
        let d = self.c.point(b) - self.c.point(a);
        d.dot(across).abs() < LEAST_LEAVING * d.length() * across.length()
    }

    /// `c` with each side that lies on a side of the clip moved out by the coincidence in the
    /// uv there (a part of no width, [`Self::band`], as `scx-ssi` takes a piece's extent): a
    /// foot box wholly that far past the extent's side is on the side, not past it. So a curve
    /// that touches the surface along the extent's edge line is not lost where its feet round
    /// past the side (row PF2008: an arc at order 2 to a wall along its bottom edge, its feet
    /// at `v = -1e-17`). The sides inside the clip, between patches, stay as they are.
    fn on_clip(&self, job: &Job, c: [Ivl; 2]) -> [Ivl; 2] {
        self.past_clip(c, self.bands(job).on)
    }

    /// Whether the feet `k` lie wholly within the coincidence ([`Self::band`]) of the line of a
    /// side of the extent that is no seam, inside it or past it.
    // perf: the job's bands (two enclosures of its first partials, once) also where its feet
    // stay inside, on a patch at a side of the extent only.
    fn beside_extent(&self, job: &Job, k: [Ivl; 2]) -> bool {
        if self.past_clip(job.clip, [1.0; 2]) == job.clip {
            return false;
        }
        let d = self.n.domain();
        let ends = [d.x_interval(), d.y_interval()];
        let on = self.bands(job).on;
        (0..2).any(|a| {
            let (Some(x), Some(c), Some(e), Some(&r)) =
                (k.get(a), self.clip.get(a), ends.get(a), on.get(a))
            else {
                return false;
            };
            let seam = self.joined.get(a).copied().flatten().is_some();
            let near = |side: f64| x.lo >= side - r && x.hi <= side + r;
            (near(c.lo) && !(seam && c.lo <= e.min())) || (near(c.hi) && !(seam && c.hi >= e.max()))
        })
    }

    /// `c`, a part of the clip, with each side that lies on a side of the clip moved out so far
    /// that a curve's point within `tol` of `c` has a foot in it ([`Self::covered`]). Read over
    /// the whole clip once ([`Self::bands`]), else, where a patch turns so far that no height is
    /// had over all of it, over `c`; endless where none is had there either.
    fn near_clip(&self, job: &Job, c: [Ivl; 2]) -> [Ivl; 2] {
        if self.past_clip(c, [1.0; 2]) == c {
            return c;
        }
        self.past_clip(c, self.reach_beside(job, c))
    }

    /// How far from `c`, a part of the clip, a foot of a point within `tol` of it may lie, per
    /// direction ([`Self::near_clip`]).
    // perf: up to `COVERS` enclosures of the first partials per box at a side of a patch with no
    // height over its whole clip.
    fn reach_beside(&self, job: &Job, c: [Ivl; 2]) -> [f64; 2] {
        let Band { on, near } = self.bands(job);
        if near[0].is_finite() {
            near
        } else {
            self.covered(job, c, on).unwrap_or(near)
        }
    }

    /// Whether no point of `c`, a part of the clip, is within `tol` of a piece of the curve
    /// whose feet, the only ones in `y`, lie in `k`, clear of `c`; `false` where that is not
    /// proved. `k` past a side of `c` inside the clip is the box's beside it.
    // perf: one more enclosure of the first partials per foot box past a side that neither
    // the band nor `y` settles.
    fn clear_of_side(&self, job: &Job, c: [Ivl; 2], y: [Ivl; 2], k: [Ivl; 2]) -> bool {
        if !meets(&k, &self.past_clip(c, [f64::INFINITY; 2])) {
            return true;
        }
        let near = self.near_clip(job, c);
        // a point of `c` within `tol` has a foot in `near`, so in `y`: it is no other
        if finite(&near) && !meets(&k, &near) && within(&near, &y) {
            return true;
        }
        let ([cu, cv], [ku, kv]) = (c, k);
        let r = self.reach_over(job, [cu.hull(ku), cv.hull(kv)]);
        !meets(&k, &self.past_clip(c, r))
    }

    /// [`Self::clear_of_side`] for feet `k` past a side of `job`'s clip and the points of the
    /// clip near them: those as far along it as a point within `tol` may lie, by the partials
    /// over the box that holds them and `k`. A sheet that comes back from outside that box is
    /// another search box's.
    // perf: one enclosure of the first partials per such foot box.
    fn clear_of_near(&self, job: &Job, k: [Ivl; 2]) -> bool {
        let at = |x: Ivl, c: Ivl| Ivl::new(x.lo.clamp(c.lo, c.hi), x.hi.clamp(c.lo, c.hi));
        let ([ku, kv], [cu, cv]) = (k, job.clip);
        let c = [at(ku, cu), at(kv, cv)];
        if !meets(&k, &self.past_clip(c, [f64::INFINITY; 2])) {
            return true;
        }
        let Band { on, near } = self.bands(job);
        let ([ou, ov], [nu, nv]) = (on, near);
        let pad = |near: f64, on: f64| if near.is_finite() { near } else { 2.0 * on };
        let (pu, pv) = (pad(nu, ou), pad(nv, ov));
        let about = |x: Ivl, k: Ivl, r: f64| Ivl::new(x.lo - r, x.hi + r).hull(k);
        let r = self.reach_over(job, [about(c[0], ku, pu), about(c[1], kv, pv)]);
        r[0] <= pu && r[1] <= pv && !meets(&k, &self.past_clip(c, r))
    }

    /// How far apart in each parameter, at most, a foot and a point within `tol` of the curve's
    /// point there lie, both in `over`; endless where no bound is had. `C - P` is the step
    /// `F - P` less a part along the normal `n` at the foot, so it is no shorter than the step's
    /// part square to `n`, and that is `du` times the height of the partials' parallelogram in
    /// the tangent plane: `n . (S_u x S_v) / |S_v|`, each somewhere in `over`.
    fn reach_over(&self, job: &Job, over: [Ivl; 2]) -> [f64; 2] {
        let heights = || {
            let j = self.surface::<1>(job, over, [0.0; 3])?;
            Some(flat_heights(j.get(1, 0)?, j.get(0, 1)?))
        };
        let [hu, hv] = heights().unwrap_or([0.0; 2]);
        [self.past(hu, 0.0), self.past(hv, 0.0)]
    }

    /// How far past the sides of `c`, per direction, a box must reach to hold a foot of every
    /// point of the curve within `tol` of a point `P` of `c`: twice `tol` over the least height
    /// of the partials' parallelogram, read over the box itself, from `first` on. The box's
    /// nearest point to the curve's lies within `tol` of it too, so within `2 tol` of `P`, and a
    /// step from `P` to the box's sides is longer: it is inside, a foot. The partials are thus
    /// bounded wherever the reach is used (row PF2812: read over the coincidence alone, a side
    /// the patch slows down past had its curve at `0.98 tol` dropped). `None` where [`COVERS`]
    /// boxes do not hold their own reach.
    fn covered(&self, job: &Job, c: [Ivl; 2], first: [f64; 2]) -> Option<[f64; 2]> {
        let mut r = first;
        for _ in 0..COVERS {
            let ([cu, cv], [ru, rv]) = (c, r);
            let wide = |x: Ivl, r: f64| Ivl::new(x.lo - r, x.hi + r);
            let j = self.surface::<1>(job, [wide(cu, ru), wide(cv, rv)], [0.0; 3])?;
            let (hu, hv) = heights(j.get(1, 0)?, j.get(0, 1)?);
            let far = [2.0 * self.past(hu, 0.0), 2.0 * self.past(hv, 0.0)];
            if !(far[0].is_finite() && far[1].is_finite()) {
                return None;
            }
            if far[0] <= r[0] && far[1] <= r[1] {
                return Some(r);
            }
            // the next box is read past what this one asks: its partials change over it
            let [fu, fv] = far;
            r = [ru.max(1.25 * fu), rv.max(1.25 * fv)];
        }
        None
    }

    /// How far past a side, in its parameter, a foot may lie within `tol` of it where a unit
    /// moves at least `height` off the side's line, at least the coincidence `on`; endless
    /// where there is no height.
    fn past(&self, height: f64, on: f64) -> f64 {
        let x = (Ivl::from(self.tol) / Ivl::from(height)).hi;
        if height > 0.0 && x.is_finite() {
            x.max(on)
        } else {
            f64::INFINITY
        }
    }

    /// [`Self::band`] of `job`, taken once.
    fn bands(&self, job: &Job) -> Band {
        let band = || self.band(job);
        self.slack
            .get(job.index)
            .map_or_else(band, |cell| *cell.get_or_init(band))
    }

    /// `c` with each side that lies on a side of the clip moved out by `r`, per direction.
    fn past_clip(&self, c: [Ivl; 2], [ru, rv]: [f64; 2]) -> [Ivl; 2] {
        let grow = |x: Ivl, side: Ivl, r: f64| {
            let lo = if x.lo <= side.lo { x.lo - r } else { x.lo };
            let hi = if x.hi >= side.hi { x.hi + r } else { x.hi };
            Ivl::new(lo, hi)
        };
        let [cu, cv] = c;
        let [su, sv] = self.clip;
        [grow(cu, su, ru), grow(cv, sv, rv)]
    }

    /// The coincidence `tol` read in the uv past the sides of `job`'s clip, per direction:
    /// `tol / |S_u|` past a u side and `tol / |S_v|` past a v side, so a foot that far past a
    /// side, the other parameter fixed, is within `tol` of the side's point in space. Each
    /// speed is bounded over the band itself, not only the clip: first over the clip
    /// ([`no_width::slack_uv`]), then over the clip grown by that slack on every side, on the
    /// surface's pieces there as the search reads a foot past its clip ([`Self::surface`]),
    /// and each direction keeps the smaller slack, which lies in the grown box where its
    /// speed bound holds. One slack for both directions, the larger speed's, held a slow
    /// direction to a fraction of `tol`, so a curve hugging the side of a patch whose speeds
    /// differ a lot, within `tol` in space, had its feet dropped as past it (row PF2739).
    /// `[0, 0]` where a bound is not had.
    ///
    /// Then the farthest a foot may lie past each side with the face still within `tol`
    /// ([`Self::near_clip`]), over the clip grown by that ([`Self::covered`]); endless
    /// where that is not had.
    ///
    /// perf: up to two and [`COVERS`] enclosures of the patch's first partials per job, taken
    /// only where a foot's box passes a side of its job's clip (one before PF2739).
    fn band(&self, job: &Job) -> Band {
        let none = Band {
            on: [0.0; 2],
            near: [f64::INFINITY; 2],
        };
        let [ju, jv] = job.clip;
        let Some(e) = Extent2d::from_bounds(ju.lo, jv.lo, ju.hi, jv.hi) else {
            return none;
        };
        let [r0u, r0v] = no_width::slack_uv(self.n, &e, self.tol);
        let wide = |x: Ivl, r: f64| Ivl::new(x.lo - r, x.hi + r);
        let grown = [wide(ju, r0u), wide(jv, r0v)];
        let Some(j) = self.surface::<1>(job, grown, [0.0; 3]) else {
            return none;
        };
        let (Some(du), Some(dv)) = (j.get(1, 0), j.get(0, 1)) else {
            return none;
        };
        let norm = |[x, y, z]: V3| Vec3::new(x, y, z).norm().hi;
        let (su, sv) = (norm(du), norm(dv));
        let r = |r0: f64, s: f64| {
            if s.is_finite() {
                r0.min(no_width::slack_of(s, self.tol))
            } else {
                0.0
            }
        };
        let on = [r(r0u, su), r(r0v, sv)];
        let near = self.covered(job, job.clip, on).unwrap_or(none.near);
        Band { on, near }
    }

    /// Whether the curve over a piece whose feet lie in `k`, with `delta` enclosed, is within
    /// `tol` of the patch inside `clip` (`job.clip`, or the extent) itself: `|delta|` plus
    /// [`Self::reach_past`] is within `tol`. A curve along the patch's edge whose feet stay
    /// tight across it then stops being cut there, not at the floor.
    fn near_inside(&self, job: &Job, clip: [Ivl; 2], k: [Ivl; 2], delta: Ivl, tm: f64) -> bool {
        self.reach_past(job, clip, k, tm)
            .is_some_and(|out| delta.mag() + out <= self.tol)
    }

    /// How far, in space, a foot in `k` lies at most from its nearest point of `clip`: in each
    /// direction the overshoot past `clip` times the largest length of the partial over `k`
    /// hulled with its nearest point of `clip` (the path from a foot back to the clip). `None`
    /// where the partials are not had or not finite.
    fn reach_past(&self, job: &Job, clip: [Ivl; 2], k: [Ivl; 2], tm: f64) -> Option<f64> {
        let back =
            |x: Ivl, c: Ivl| x.hull(Ivl::new(x.lo.clamp(c.lo, c.hi), x.hi.clamp(c.lo, c.hi)));
        let [ku, kv] = k;
        let [cu, cv] = clip;
        let j = self.surface::<1>(job, [back(ku, cu), back(kv, cv)], self.origin(tm))?;
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let past = |x: Ivl, c: Ivl| (c.lo - x.lo).max(0.0) + (x.hi - c.hi).max(0.0);
        // the length of each partial, enclosed (not its largest component)
        let speed = |[x, y, z]: V3| Vec3::new(x, y, z).norm();
        let (lu, lv) = (speed(su), speed(sv));
        let out = past(ku, cu) * lu.hi + past(kv, cv) * lv.hi;
        out.is_finite().then_some(out)
    }

    /// How near the extent the curve over a piece is where its feet `F` lie in `k`, past a side
    /// of the extent that is no seam, with the unit normals `n` over `k` and `delta` (row
    /// PF2812). `C - P = delta n + (F - P)` for a point `P` of the extent, so its square is
    /// `delta^2 + |F - P|^2` within `2 |delta| b`, `b` a bound of `|n . (F - P)|`: `n` is square
    /// to the partials at `F`, so `b` is half the second partials times the step's squares. The
    /// step `F - P = S_u du + S_v dv` has partials the box that holds both encloses.
    /// - **At least:** `|F - P|^2` is the form `g11 du^2 + 2 g12 du dv + g22 dv^2`, `du` at
    ///   least the overshoot past a u side and `dv` free, or at least the overshoot past a v
    ///   side: its least value is at the corner where the form rises both ways from there,
    ///   else no less than the square of an overshoot times the height of the partials'
    ///   parallelogram.
    /// - **At most:** the length to one `P`: the corner, or the side's point the form is
    ///   least at (on a sheared patch not the foot's own `v`), where that lies on the side.
    ///
    /// `P` is taken over the box about `k` that holds every `P` within two tolerances of a foot
    /// by the partials there; the feet are proved over `y` alone, so a sheet that comes back to
    /// the curve from outside that box is another search box's. `None` where `k` reaches past
    /// two opposite sides or the partials are not had.
    /// With it, `k` narrowed ([`moved_from`]) from the foot `km` at the middle of the piece `t`,
    /// with `delta` there `dm`. `dc` encloses `C'` over `t`.
    fn edge(
        &self,
        job: &Job,
        k: [Ivl; 2],
        n: V3,
        (km, dm, delta): ([Ivl; 2], Ivl, Ivl),
        (t, dc): (Ivl, V3),
    ) -> (Option<Edge>, [Ivl; 2]) {
        let tm = t.mid();
        let d = self.n.domain();
        let ends = [d.x_interval(), d.y_interval()];
        // the extent, open at a seam side
        let [cu, cv] = self.clip;
        let open = |c: Ivl, x: Ivl, e: Extent1d, seam: Option<f64>| {
            let lo = if seam.is_some() && c.lo <= e.min() {
                c.lo.min(x.lo)
            } else {
                c.lo
            };
            let hi = if seam.is_some() && c.hi >= e.max() {
                c.hi.max(x.hi)
            } else {
                c.hi
            };
            Ivl::new(lo, hi)
        };
        let ([ku, kv], [eu, ev], [mu, mv]) = (k, ends, self.joined);
        let clip = [open(cu, ku, eu, mu), open(cv, kv, ev, mv)];
        let [cu, cv] = clip;
        let o = self.origin(tm);
        // `k` with its nearest points of the extent
        let back =
            |x: Ivl, c: Ivl| x.hull(Ivl::new(x.lo.clamp(c.lo, c.hi), x.hi.clamp(c.lo, c.hi)));
        let [bu, bv] = [back(ku, cu), back(kv, cv)];
        let reach = 2.0 * self.tol;
        // The partials over that box and every `P` within the reach: grown first by what the
        // heights over the whole clip ask, and where that is short by what they ask there.
        let over = |[ru, rv]: [f64; 2]| {
            let wide = |x: Ivl, r: f64| Ivl::new(x.lo - r, x.hi + r);
            let j = self.surface::<2>(job, [wide(bu, ru), wide(bv, rv)], o)?;
            let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
            let (hu, hv) = heights(su, sv);
            let most = [
                (Ivl::from(reach) / Ivl::from(hu)).hi,
                (Ivl::from(reach) / Ivl::from(hv)).hi,
            ];
            (hu > 0.0 && hv > 0.0 && most[0].is_finite() && most[1].is_finite()).then_some((
                j,
                (su, sv),
                [hu, hv],
                most,
            ))
        };
        let Band { on, near } = self.bands(job);
        let pad = |a: f64, b: f64| if a.is_finite() { 1.25 * a } else { 2.5 * b };
        let first = [pad(near[0], on[0]), pad(near[1], on[1])];
        let short = |most: [f64; 2], pad: [f64; 2]| most[0] > pad[0] || most[1] > pad[1];
        let got = over(first).and_then(|got| {
            if !short(got.3, first) {
                return Some((got, first));
            }
            let pad = [1.25 * got.3[0], 1.25 * got.3[1]];
            over(pad)
                .filter(|again| !short(again.3, pad))
                .map(|again| (again, pad))
        });
        // Where the partials give no height (a corner whose two sides run on into each other)
        // no least reach is had; the most is, along the parameters.
        let (j, (su, sv), [hu, hv], most, pad) = if let Some(((j, s, h, most), pad)) = got {
            (j, s, h, Some(most), pad)
        } else {
            let Some(j) = self.surface::<2>(job, [bu, bv], o) else {
                return (None, k);
            };
            let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
                return (None, k);
            };
            (j, (su, sv), [0.0; 2], None, [0.0; 2])
        };
        let k = moved_from(
            k,
            (km, dm),
            (su, sv),
            (n, delta),
            dc.map(|c| c * (t - Ivl::from(tm))),
        );
        let [ku, kv] = k;
        // each direction's side past which `k` reaches, as a sign, and the overshoot
        let past = |x: Ivl, c: Ivl| {
            let (sign, by) = match (x.lo < c.lo, x.hi > c.hi) {
                (true, true) => return None,
                (true, false) => (-1.0, Ivl::from(c.lo) - x),
                (false, true) => (1.0, x - Ivl::from(c.hi)),
                (false, false) => (0.0, Ivl::from(0.0)),
            };
            Some((sign, Ivl::new(by.lo.max(0.0), by.hi.max(0.0))))
        };
        let (Some((gu, du)), Some((gv, dv))) = (past(ku, cu), past(kv, cv)) else {
            return (None, k);
        };
        let (Some(suu), Some(suv), Some(svv)) = (j.get(2, 0), j.get(1, 1), j.get(0, 2)) else {
            return (None, k);
        };
        // The partials at the feet alone: a step from there is they times it, less half the
        // second partials times its squares. On a side the patch slows down past, the partials
        // over the whole step leave its length too loose to place the curve (row PF2812).
        // perf: one more enclosure of the first partials per box past a side.
        let Some((fu, fv)) = self
            .surface::<1>(job, k, o)
            .and_then(|j| Some((j.get(1, 0)?, j.get(0, 1)?)))
        else {
            return (None, k);
        };
        let from_foot = |a: Ivl, b: Ivl| -> V3 {
            let sum = |[x, y, z]: V3, [p, q, r]: V3| [x + p, y + q, z + r];
            let times = |s: V3, by: Ivl| s.map(|c| c * by);
            let half = Ivl::from(0.5);
            let first = sum(times(fu, a), times(fv, b));
            let second = sum(
                sum(times(suu, half * a.square()), times(suv, a * b)),
                times(svv, half * b.square()),
            );
            sub(first, second)
        };
        // `|n . (F - P)|` for a step of at most `a` and `b`
        let (nuu, nuv, nvv) = (dot(n, suu).mag(), dot(n, suv).mag(), dot(n, svv).mag());
        let bend = |a: f64, b: f64| {
            let (a, b) = (Ivl::from(a), Ivl::from(b));
            let two = Ivl::from(2.0);
            ((Ivl::from(nuu) * a * a + two * Ivl::from(nuv) * a * b + Ivl::from(nvv) * b * b) / two)
                .hi
        };
        let (g11, g12, g22) = (dot(su, su), dot(su, sv), dot(sv, sv));
        let (lu, lv) = (Ivl::from(du.lo), Ivl::from(dv.lo));
        let mut least = (lu * Ivl::from(hu))
            .square()
            .lo
            .max((lv * Ivl::from(hv)).square().lo);
        if du.lo > 0.0 && dv.lo > 0.0 {
            let lean = g12 * Ivl::from(gu * gv);
            if (lean * lu + g22 * lv).lo >= 0.0 && (lean * lv + g11 * lu).lo >= 0.0 {
                let two = Ivl::from(2.0);
                least = least.max((g11 * lu * lu + two * lean * lu * lv + g22 * lv * lv).lo);
            }
        }
        // Past one side, along the direction `e` in the sheet square to the other partial: the
        // step to a point of the side, however far along it `most` lets it lie, and no point
        // farther in is nearer where `e` rises with the parameter all over the box.
        if let Some([mu, mv]) = most {
            let across = |s: V3, other: V3, sign: f64, step: V3| {
                let e = cross(
                    n.map(|x| Ivl::from(x.mid())),
                    other.map(|x| Ivl::from(x.mid())),
                );
                let g = Ivl::from(if dot(e, s).mid() < 0.0 { -sign } else { sign });
                let rises = (dot(e, s) * g * Ivl::from(sign)).lo > 0.0;
                let by = (dot(e, step) * g / dot(e, e).sqrt()).lo;
                if rises && by > 0.0 {
                    Ivl::from(by).square().lo
                } else {
                    0.0
                }
            };
            let any = |m: f64| Ivl::new(-m, m);
            if du.lo > 0.0 {
                let step = from_foot(du * Ivl::from(gu), any(mv));
                least = least.max(across(su, fv, gu, step));
            }
            if dv.lo > 0.0 {
                let step = from_foot(any(mu), dv * Ivl::from(gv));
                least = least.max(across(sv, fu, gv, step));
            }
        }
        // Past a corner whose sides lean, the nearest point is the corner though the feet lie
        // past one side alone. The steps to it from the feet, for each corner of a side past
        // which they all lie that is in the box: along `e`, the middle of such a step, the points
        // of the extent rise to the corner, so none is nearer than the corner is along `e` (row
        // PF7063: lines 1.27 tolerances past an acute corner, read past one side, were
        // undecided).
        // A seam side has none: the surface goes on across it.
        // perf: up to three steps per box past a side with a corner within the reach.
        let mut corners: Vec<[Ivl; 2]> = Vec::new();
        if let Some([mu, mv]) = most {
            let sides = |x: Ivl, c: Ivl, e: Extent1d, seam: Option<f64>| {
                let shut = |at_end: bool| !(seam.is_some() && at_end);
                [
                    shut(c.hi >= e.max()).then(|| (1.0, x - Ivl::from(c.hi))),
                    shut(c.lo <= e.min()).then(|| (-1.0, x - Ivl::from(c.lo))),
                ]
            };
            let [seam_u, seam_v] = self.joined;
            for (pu, a) in sides(ku, cu, eu, seam_u).into_iter().flatten() {
                for (pv, b) in sides(kv, cv, ev, seam_v).into_iter().flatten() {
                    let past = (gu == pu && du.lo > 0.0) || (gv == pv && dv.lo > 0.0);
                    if !past || a.mag() > mu || b.mag() > mv {
                        continue;
                    }
                    let step = from_foot(a, b);
                    let e = step.map(|c| Ivl::from(c.mid()));
                    let rises = |s: V3, sign: f64| (dot(e, s) * Ivl::from(sign)).lo > 0.0;
                    let by = (dot(e, step) / dot(e, e).sqrt()).lo;
                    if by > 0.0 && rises(su, pu) && rises(sv, pv) {
                        least = least.max(Ivl::from(by).square().lo);
                    }
                    corners.push([a, b]);
                }
            }
        }
        // The step from a foot to the `P` measured: along the side to its nearest point, where
        // that lies on the side and in the box.
        let slide = |by: Ivl, x: Ivl, c: Ivl, g: Ivl, room: f64| {
            let r = -(g12.mid() / g.mid());
            let far = (Ivl::from(r.abs()) * Ivl::from(by.hi)).hi;
            if far <= room && x.lo - far >= c.lo && x.hi + far <= c.hi {
                r
            } else {
                0.0
            }
        };
        let (a, b) = match (gu == 0.0, gv == 0.0) {
            (false, true) => (du, du * Ivl::from(slide(du, kv, cv, g22, pad[1]))),
            (true, false) => (dv * Ivl::from(slide(dv, ku, cu, g11, pad[0])), dv),
            _ => (du * Ivl::from(gu), dv * Ivl::from(gv)),
        };
        // the length of a step to a point of the extent, at most
        let long = |a: Ivl, b: Ivl| {
            let back = sv.map(|c| Ivl::from(0.0) - c * b);
            let step = sub(su.map(|c| c * a), back);
            let tight = from_foot(a, b);
            dot(step, step).sqrt().hi.min(dot(tight, tight).sqrt().hi)
        };
        let tol2 = self.tol_squared();
        // `x` with `x^2 + 2 x b = tol^2 - at^2`: from below with `b`, from above with `-b`
        let up_to = |at: Ivl, b: f64| (tol2 - at + Ivl::from(b).square()).sqrt();
        let (mut out, mut near) = (f64::INFINITY, -1.0_f64);
        for [a, b] in corners.into_iter().chain([[a, b]]) {
            let by = long(a, b);
            out = out.min(by);
            if by <= self.tol {
                let b = bend(a.mag(), b.mag());
                near = near.max((up_to(Ivl::from(by).square(), b) - Ivl::from(b)).lo);
            }
        }
        let far = most.map_or(self.tol, |[a, b]| {
            let b = bend(a, b);
            if (Ivl::from(least) - Ivl::from(b).square()).lo > tol2.hi {
                -1.0
            } else {
                (up_to(Ivl::from(least), b) + Ivl::from(b)).hi.min(self.tol)
            }
        });
        // With no least reach above 0 (feet on both sides of the side's line, or partials that
        // give no height) the piece is cut on, however small the most is: its halves may lie on
        // one side each.
        let narrow = least > 0.0 && out - Ivl::from(least).sqrt().lo <= self.tol / EDGE_PARTS;
        let edge = (near.is_finite() && far.is_finite()).then_some(Edge { near, far, narrow });
        (edge, k)
    }

    /// A piece of `t` over which `delta` is monotone (`slope` excludes 0): its crossing
    /// where the ends' signs may differ, and its stretch where `|delta|` is within `tol`
    /// (`self.tol`, or less for feet past a side of the extent, [`Edge::near`]). Past a side,
    /// the part where `|delta|` may be within `far` ([`Edge::far`]) is unsure
    /// ([`Search::unsure`]): it holds the stretch, so a run reaches it.
    #[expect(clippy::too_many_arguments, reason = "the piece and its proof, taken")]
    fn monotone(
        &mut self,
        job: &Job,
        y: [Ivl; 2],
        t: Ivl,
        k: [Ivl; 2],
        slope: Ivl,
        (feet, crease, (tol, far)): (Feet, Option<Crease>, (f64, f64)),
        budget: &mut Budget,
    ) -> Result<(), Halt> {
        let hint = k.map(Ivl::mid);
        let end = |s: &Self, at: f64| {
            s.foot_at(job, y, at, hint)
                .and_then(|kk| Some((kk, s.delta_at(job, kk, at)?)))
                .ok_or(Halt::Undecided(at))
        };
        let ((klo, dlo), (khi, dhi)) = (end(self, t.lo)?, end(self, t.hi)?);
        // Monotone, so `delta` lies between its ends' values over the piece.
        let span = dlo.hull(dhi);
        let (m, big) = (slope.mig(), slope.mag());
        let pad = TOUCH_REL * (t.lo.abs().max(t.hi.abs()) + 1.0);
        // `delta` from its low end: between `dlo + m s` and `dlo + M s` rising (falling
        // mirrored), `s = t - t.lo`; within `tol` only between these.
        let within = |tol: f64| {
            if span.lo > tol || span.hi < -tol {
                return None;
            }
            let (a, b) = if slope.lo > 0.0 {
                (t.lo + (-tol - dlo.hi) / big, t.lo + (tol - dlo.lo) / m)
            } else {
                (t.lo + (dlo.lo - tol) / big, t.lo + (dlo.hi + tol) / m)
            };
            let (a, b) = ((a - pad).max(t.lo), (b + pad).min(t.hi));
            (a <= b).then_some((a, b))
        };
        // Where `|delta|` may be within `far` it is unsure, the stretch within `tol` aside;
        // the two meet, as `|delta|` is monotone, so a stretch reaches the part next to it.
        if let Some((a, b)) = (far > tol).then(|| within(far)).flatten() {
            self.unsure.push((Ivl::new(a, b), hint));
        }
        let Some((a, b)) = within(tol) else {
            if span.lo > tol || span.hi < -tol {
                self.signs.push((t, span.lo > tol));
            }
            return Ok(());
        };
        // Where the slope changes a lot over the piece those two lines leave the stretch far too
        // long (from a slope near 0 it ran to the piece's end, at any `delta` there: row PF2812).
        // `delta` is monotone, so each end past which it is proved beyond `tol` is moved in,
        // halving towards the other end, until `delta` at the end itself is proved within
        // `most`. No width of the bracket stands for that: near `t = 1e6` the rounding of `t`
        // alone let an end stand two 64ths past `tol`. Where the enclosures are too wide to
        // prove it, the end stays outside and is not `held`.
        // perf: one foot per end of a stretch inside a piece, and at most `BISECTIONS` more
        // where the lines leave it too long.
        let rising = slope.lo > 0.0;
        let above = |d: Ivl| if rising { d.lo > tol } else { d.hi < -tol };
        let below = |d: Ivl| if rising { d.hi < -tol } else { d.lo > tol };
        // Past the extent `delta` is no distance from the face.
        let most = end_reach(tol);
        let holds = |d: Ivl| feet != Feet::Past && d.mag() <= most;
        let place = |mut near: f64, mut far: f64, past: &dyn Fn(Ivl) -> bool| {
            let mut held = end(self, far).is_ok_and(|e| e.1.mag() <= most);
            for _ in 0..BISECTIONS {
                let m = 0.5 * (near + far);
                if held || m == near || m == far {
                    break;
                }
                let d = end(self, m)?.1;
                if past(d) {
                    far = m;
                    held = d.mag() <= most;
                } else {
                    near = m;
                }
            }
            Ok::<_, Halt>((far, held && feet != Feet::Past))
        };
        let (b, high) = if above(dhi) {
            place(a, b, &above)?
        } else {
            (b, holds(dhi))
        };
        let (a, low) = if below(dlo) {
            place(b, a, &below)?
        } else {
            (a, holds(dlo))
        };
        let held = [low, high];
        // Past the stretch `delta` is beyond `tol`: below it on the side it rises from.
        if a > t.lo {
            self.signs.push((Ivl::new(t.lo, a), !rising));
        }
        if b < t.hi {
            self.signs.push((Ivl::new(b, t.hi), rising));
        }
        let positive = dlo.lo > 0.0 && dhi.lo > 0.0;
        let negative = dlo.hi < 0.0 && dhi.hi < 0.0;
        if !(positive || negative) {
            self.crossing(job, y, t, hint, (dlo, dhi), budget)?;
        }
        self.stretches.push(Stretch {
            lo: a,
            hi: b,
            turning: false,
            near: dlo.mig().min(dhi.mig()),
            at: 0.5 * (a + b),
            uv: Point2::new(hint[0], hint[1]),
            feet,
            crease,
            foot: (feet != Feet::Inside).then_some((job.index, k)),
            sheet: None,
            ends: Some([klo, khi]),
            held,
            left: [below(dlo).then_some(!rising), above(dhi).then_some(rising)],
        });
        Ok(())
    }

    /// The crossing in a monotone piece whose ends' signs may differ: Newton on `F` and
    /// Krawczyk where they prove it, else by the sign of `delta` (monotone, so one root).
    fn crossing(
        &mut self,
        job: &Job,
        y: [Ivl; 2],
        t: Ivl,
        hint: [f64; 2],
        (dlo, dhi): (Ivl, Ivl),
        budget: &mut Budget,
    ) -> Result<(), Halt> {
        self.tick(budget)?;
        let [hu, hv] = hint;
        let x = [y[0], y[1], t];
        if let Some(r) = self.tighten(job, [hu, hv, t.mid()], &grow(&x)) {
            let [ru, rv, rt] = r;
            if meets(&[ru, rv], &job.clip) && rt.lo <= t.hi && rt.hi >= t.lo {
                self.roots.push(Root {
                    t: rt.mid().clamp(self.range.lo, self.range.hi),
                    uv: Point2::new(ru.mid(), rv.mid()),
                });
            }
            return Ok(());
        }
        // A sign change proved (or a root at an end): bisect on the sign.
        let rising = dhi.mid() > dlo.mid();
        let (mut lo, mut hi) = (t.lo, t.hi);
        let mut uv = hint;
        for _ in 0..BISECTIONS {
            let m = 0.5 * (lo + hi);
            if !(m > lo && m < hi) {
                break;
            }
            self.tick(budget)?;
            let Some(km) = self.foot_at(job, y, m, uv) else {
                return Err(Halt::Undecided(m));
            };
            uv = km.map(Ivl::mid);
            let Some(d) = self.delta_at(job, km, m) else {
                return Err(Halt::Undecided(m));
            };
            if !excludes_zero(d) {
                lo = m;
                hi = m;
                break;
            }
            if (d.lo > 0.0) == rising {
                hi = m;
            } else {
                lo = m;
            }
        }
        let tc = 0.5 * (lo + hi);
        let [u, v] = uv;
        if meets(&[Ivl::from(u), Ivl::from(v)], &job.clip) {
            // `delta` holding 0 at `tc`, or at an end the halving ran to, says no more than its
            // own width does: 2e4 from the origin it was 3e-5 wide where the curve passes 30
            // tolerances off (PF9162). A crossing is a place the curve is proved near the
            // surface, continued past a side where the foot is there.
            // perf: one point of each for a crossing Krawczyk's test on `F` does not prove
            let o = self.origin(tc);
            let (at, _) = self.curve(Ivl::from(tc), o);
            let near = self
                .surface::<0>(job, [u, v].map(Ivl::from), o)
                .is_some_and(|s| length(sub(s.point(), at)) <= end_reach(self.tol));
            if !near {
                return Err(Halt::Undecided(tc));
            }
            self.roots.push(Root {
                t: tc,
                uv: Point2::new(u, v),
            });
        }
        Ok(())
    }

    // ------------------------------------------------------------ the reading

    /// The hits from the roots and stretches (module docs).
    fn answer(&mut self, budget: &mut Budget) -> Result<Vec<CurveSurfaceHit>, Halt> {
        let mut stretches = core::mem::take(&mut self.stretches);
        stretches.sort_by(|a, b| a.lo.total_cmp(&b.lo).then(a.hi.total_cmp(&b.hi)));
        // Sorted by `lo`, a stretch joins the last run where it starts within `touch` of the
        // run's highest `hi` (the same test as against each of its stretches, kept as one
        // number so the grouping is linear in the stretches: PR1a).
        let mut runs: Vec<Vec<Stretch>> = Vec::new();
        let mut top = f64::NEG_INFINITY;
        for s in stretches {
            let touch = TOUCH_REL * (s.lo.abs() + 1.0);
            match runs.last_mut() {
                Some(run) if s.lo <= top + touch => {
                    top = top.max(s.hi);
                    run.push(s);
                }
                _ => {
                    top = s.hi;
                    runs.push(vec![s]);
                }
            }
        }
        self.join_along(&mut runs, budget)?;
        let (lo_end, hi_end) = if self.closed {
            (self.range.lo, self.range.hi)
        } else {
            (self.ce.min(), self.ce.max())
        };
        let reaches = |run: &[Stretch], lo: bool| {
            let touch = TOUCH_REL * (lo_end.abs().max(hi_end.abs()) + 1.0);
            if lo {
                run.iter().any(|s| s.lo <= lo_end + touch)
            } else {
                run.iter().any(|s| s.hi >= hi_end - touch)
            }
        };
        // A closed curve's runs at both ends of the turn are one run across its start.
        let mut wrapped = false;
        if self.closed && runs.len() > 1 {
            let first = runs.first().is_some_and(|r| reaches(r, true));
            let last = runs.last().is_some_and(|r| reaches(r, false));
            if first
                && last
                && let (Some(tail), false) = (runs.pop(), runs.is_empty())
                && let Some(head) = runs.first_mut()
            {
                let shifted = head.iter().map(|s| Stretch {
                    lo: s.lo + TAU,
                    hi: s.hi + TAU,
                    at: s.at + TAU,
                    // `t + 2 pi` is rounded: its own point is measured
                    held: [false; 2],
                    ..*s
                });
                let mut merged = tail;
                merged.extend(shifted);
                *head = merged;
                wrapped = true;
            }
        }
        let mut hits = self.unsure_reached(&runs)?;
        let mut open = self.open.take();
        let mut roots = core::mem::take(&mut self.roots);
        let mut absorbed = vec![false; roots.len()];
        for (i, run) in runs.iter().enumerate() {
            let lo = run.iter().map(|s| s.lo).fold(f64::INFINITY, f64::min);
            let hi = run.iter().map(|s| s.hi).fold(f64::NEG_INFINITY, f64::max);
            let wraps = wrapped && i == 0;
            // the crossings of this run, each at its `t` in the run, with its place in `roots`
            let of_run: Vec<(usize, f64, Point2)> = roots
                .iter()
                .enumerate()
                .filter_map(|(j, r)| Some((j, place_in((lo, hi), wraps, r.t)?, r.uv)))
                .collect();
            let along_crease = self.touches_along_crease(run, (lo, hi), budget)?;
            // How the run ends on one side: at the curve's end or the extent's edge, at a
            // crease (the surface turning away: the overlap ends at the crossing found there,
            // else at the crease's stretch), or neither. A run that touches along the crease does
            // not end there ([`Self::touches_along_crease`]).
            // `on_side`: whether a stretch whose feet lie on a side line within its
            // coincidence ends the run at the edge, as every edge stretch does; else only
            // feet past the side's coincidence or an exit do (PF2048, below).
            let side = |at_lo: bool, on_side: bool| -> Option<Option<f64>> {
                let bound = if at_lo { lo } else { hi };
                let end = !self.closed && reaches(run, at_lo);
                let last = || {
                    run.iter()
                        .filter(move |s| if at_lo { s.lo <= bound } else { s.hi >= bound })
                };
                let edge = if on_side {
                    last().any(Stretch::edge)
                } else {
                    last().any(|s| s.feet == Feet::Past) || self.exits_at(bound, at_lo)
                };
                if end || edge {
                    return Some(None);
                }
                if along_crease || !last().any(|s| s.crease.is_some()) {
                    return None;
                }
                let at_crease = of_run
                    .iter()
                    .filter(|(_, _, uv)| self.at_crease([Ivl::from(uv.x), Ivl::from(uv.y)]))
                    .map(|&(_, t, _)| t);
                let from_stretch = run
                    .iter()
                    .filter(|s| s.crease.is_some() && s.turning)
                    .map(|s| if at_lo { s.lo } else { s.hi });
                let pick = |a: f64, b: f64| if at_lo { a.min(b) } else { a.max(b) };
                Some(at_crease.reduce(pick).or_else(|| from_stretch.reduce(pick)))
            };
            let whole = self.closed && !wraps && reaches(run, true) && reaches(run, false);
            // told as an overlap, below, the run is the caller's to prove; told else, this is asked
            let ends_here = open.is_none() || whole || {
                let ends = |at_lo: bool| {
                    let bound = if at_lo { lo } else { hi };
                    (side(at_lo, false).is_some() || self.sign_past(bound, at_lo).is_some())
                        && self.this_side_of_cut(run, bound, at_lo)
                };
                ends(true) && ends(false)
            };
            let inside = |t: f64| place_in((lo, hi), wraps, t).is_some();
            // A run with a possible turning point whose end stretches have feet on a side line
            // of the extent within its coincidence, and that reaches neither the curve's end,
            // nor past the side, nor a crease at either end, may be a touch along the edge
            // line (row PF2048: an arc tangent to a wall along its bottom edge line) or a
            // shallow crossing on it (a rail crossing a wall's top edge line at a small
            // angle). The proved signs of `delta` past its two ends tell them apart
            // ([`Search::sign_past`]): one sign is a touch, read as one Tangent; opposite signs
            // are a crossing, read as before (an overlap about it); a sign not proved at
            // either end leaves the call undecided. No width or count decides it. One that
            // leaves the extent or ends at a crease at one end runs along the edge line to
            // there, and its feet on the side line end it at the edge at the other end too,
            // as before (PF1793: a round's profile edge lying along a face's side from its
            // corner). A run of a closed curve's whole turn has no ends to leave by: it lies along
            // the side line all the way round, an overlap (row PF8360: a ball's equator, the side
            // of the half ball under it).
            let (s_lo, s_hi) = (side(true, true), side(false, true));
            let (s_lo, s_hi) = match (side(true, false), side(false, false)) {
                (None, None)
                    if !whole
                        && s_lo.is_some()
                        && s_hi.is_some()
                        && run.iter().any(|s| s.turning) =>
                {
                    match (self.sign_past(lo, true), self.sign_past(hi, false)) {
                        (Some(a), Some(b)) if a == b => (None, None),
                        (Some(_), Some(_)) => (s_lo, s_hi),
                        _ => return Err(Halt::Undecided(0.5 * (lo + hi))),
                    }
                }
                _ => (s_lo, s_hi),
            };
            // #1980: a run that goes on past both ends of a straight piece of the surface, or past one
            // of them, is the stretch along that piece and no touch: it ends where the surface
            // starts to bend away, as at a crease. The run's crossings are that one contact, as
            // they are a touch's: just past such an end the line stands off by the rounding alone,
            // whose sign says nothing.
            // A line's end on the span beside such a piece, where the surface already bends away, makes a
            // run with no turn: the line lies along it there all the same (row PF13385).
            // perf: not for the run about a place where the line only ends on the surface.
            let starts = || {
                (self.c.as_line()).is_some_and(|l| {
                    (hi - lo) * l.direction().length() > 2.0 * flat::NEAR_TOLS * self.tol
                }) && !self.closed
                    && (reaches(run, true) || reaches(run, false))
            };
            let along = if !whole
                && (s_lo.is_none() || s_hi.is_none())
                && (run.iter().any(|s| s.turning) || starts())
            {
                self.lies_along(run, [s_lo.is_none(), s_hi.is_none()], budget)?
            } else {
                None
            };
            let (s_lo, s_hi) = along.map_or((s_lo, s_hi), |[from, to]| {
                (s_lo.or(Some(Some(from))), s_hi.or(Some(Some(to))))
            });
            // PF2712: a run from the curve's end whose feet are proved past the extent wherever
            // the curve is beyond the end's coincidence leaves the surface there: no overlap,
            // the end's own contact (a G1 profile's edge leaving its vertex over a wall's corner,
            // close to the wall continued past its side).
            let from_end = [true, false]
                .into_iter()
                .find(|&at_lo| !self.closed && reaches(run, at_lo) && !reaches(run, !at_lo));
            // The curve does not cross the surface there: it meets it at its end and leaves
            // within the coincidence of the surface continued, so the hit is a Tangent, as a
            // line leaving a patch from its side is read.
            if let Some(at_lo) = from_end
                && s_lo.is_some()
                && s_hi.is_some()
                && !whole
                && !self.only_a_crossing(run, &roots, inside)
                && self.leaves_from_end(run, if at_lo { lo_end } else { hi_end }, budget)?
                && let Some(hit) = {
                    let t = if at_lo { lo_end } else { hi_end };
                    self.end_foot(run, t)
                        .and_then(|uv| self.point_hit(t, uv, Contact::Tangent))
                }
            {
                for (r, a) in roots.iter().zip(absorbed.iter_mut()) {
                    *a |= inside(r.t);
                }
                if let Some(open) = open.as_mut().filter(|_| !ends_here) {
                    open.push(Ivl::new(lo, hi));
                }
                hits.push(hit);
                continue;
            }
            // PF12562: a curve that starts on the extent's edge line and goes on along it, through
            // the surface: its end is its one contact, as it is where the feet lie inside.
            if let Some(at_lo) = from_end
                && s_lo.is_some()
                && s_hi.is_some()
                && !roots.iter().any(|r| inside(r.t))
                && let Some(uv) = {
                    let ends = if at_lo { (lo_end, hi) } else { (hi_end, lo) };
                    self.only_its_end(run, ends, at_lo, budget)?
                }
            {
                if let Some(open) = open.as_mut().filter(|_| !ends_here) {
                    open.push(Ivl::new(lo, hi));
                }
                roots.push(Root {
                    t: if at_lo { lo_end } else { hi_end },
                    uv,
                });
                absorbed.push(false);
                continue;
            }
            if whole
                || (s_lo.is_some()
                    && s_hi.is_some()
                    && !self.only_a_crossing(run, &roots, inside)
                    && !(self.one_patch() && goes_through(run) && !self.may_fold()))
            {
                if !whole
                    && !wraps
                    && !reaches(run, true)
                    && !reaches(run, false)
                    && let Some(hit) = self.one_touch(run, (lo, hi), budget)?
                {
                    for (r, a) in roots.iter().zip(absorbed.iter_mut()) {
                        *a |= inside(r.t);
                    }
                    if let Some(open) = open.as_mut().filter(|_| !ends_here) {
                        open.push(Ivl::new(lo, hi));
                    }
                    hits.push(hit);
                    continue;
                }
                let (a, b) = if whole {
                    (lo_end, hi_end)
                } else {
                    let (lo, hi) = (s_lo.flatten().unwrap_or(lo), s_hi.flatten().unwrap_or(hi));
                    (lo.max(lo_end), if wraps { hi } else { hi.min(hi_end) })
                };
                // A whole turn's two ends are measured like any other: the run reaches them to
                // the rounding of `t` alone, and a seam point not proved near is no end.
                let placed =
                    |t: f64, at_lo: bool| self.end_placed(run, t, at_lo).ok_or(Halt::Undecided(t));
                let (low, high) = (placed(a, true)?, placed(b, false)?);
                if low > high {
                    // two places proved near, and nothing said of what lies between them
                    return Err(Halt::Undecided(0.5 * (low + high)));
                }
                // An end moved in goes back out to a crossing of the run it passed, where the
                // face is proved near the curve at the very `t` the answer then carries.
                let reach = end_reach(self.tol);
                let met = || {
                    of_run
                        .iter()
                        .filter(|&&(_, t, uv)| {
                            (a..=b).contains(&t)
                                && !(low..=high).contains(&t)
                                && self
                                    .foot_within([uv.x, uv.y].map(Ivl::from), t, reach)
                                    .is_some()
                        })
                        .map(|&(_, t, _)| t)
                };
                let (low, high) = (met().fold(low, f64::min), met().fold(high, f64::max));
                let t = Extent1d::new(low, high).ok_or(Halt::Undecided(low))?;
                // Only the crossings the overlap holds are part of it: one past its ends stays
                // a hit of its own, but for a stretch along a straight piece (above).
                for &(j, at, _) in &of_run {
                    if (along.is_some() || (low..=high).contains(&at))
                        && let Some(a) = absorbed.get_mut(j)
                    {
                        *a = true;
                    }
                }
                hits.push(CurveSurfaceHit::Overlap { t });
                continue;
            }
            if let Some(open) = open.as_mut().filter(|_| !ends_here) {
                open.push(Ivl::new(lo, hi));
            }
            if let Some(best) = nearest_turn(run) {
                for (r, a) in roots.iter().zip(absorbed.iter_mut()) {
                    *a |= inside(r.t);
                }
                hits.extend(self.tangent(run, best, budget)?);
                continue;
            }
            let any = roots.iter().any(|r| inside(r.t));
            if !any {
                let open_end = !self.closed && (reaches(run, true) || reaches(run, false));
                let edge = run.iter().any(Stretch::edge);
                if open_end && !edge {
                    let at_lo = reaches(run, true);
                    let t = if at_lo { lo_end } else { hi_end };
                    let uv = self.end_hit(run, t, at_lo).ok_or(Halt::Undecided(t))?;
                    roots.push(Root { t, uv });
                    absorbed.push(false);
                } else if !edge {
                    return Err(Halt::Undecided(0.5 * (lo + hi)));
                } else {
                    let hit = self.touch_at_side(run, (lo, hi), budget)?;
                    // Nearest at an end the curve is not shown to leave the face by: it comes
                    // nearer past there, and its contact may be told farther along.
                    if self.past_seam_side_alone(run) {
                        for (at_lo, bound) in [(true, lo), (false, hi)] {
                            if side(at_lo, false).is_none()
                                && self.sign_past(bound, at_lo).is_none()
                                && !self.farther_at(bound, &hit, budget)?
                            {
                                return Err(Halt::Undecided(start(&hit)));
                            }
                        }
                    }
                    hits.push(hit);
                }
            }
        }
        for (r, a) in roots.iter().zip(&absorbed) {
            if !a && let Some(h) = self.point_hit(r.t, r.uv, Contact::Crossing) {
                hits.push(h);
            }
        }
        self.open = open;
        hits.sort_by(order);
        self.dedup(hits, budget)
    }

    /// The hits in order, a point left out where it is an earlier one's contact told again (a knot
    /// line's, the seam's, the next patch's grown box's copy of it): not [`Gate::apart`] from it, and the
    /// curve does not leave the face between the two ([`Self::one_visit`]). A tangent wins over a
    /// crossing. The place alone does not say it (PF9667): a curve bent tighter than `tol` comes
    /// back to within `tol` of a contact it has left, and that is a second contact, at its own `t`.
    /// Where neither is proved the call is undecided, of one run too: a run holds the stretches the
    /// curve may be within `tol` over, and a short way out may lie in it.
    // perf: at most `VISIT_PIECES` curve boxes and feet for two points within `tol` of one another at
    // two places of the curve; each point's place enclosed once, and a unit for every two points
    // that lie near each other along one axis ([`Beside`]): a curve to and fro through the face
    // thousands of times costs as many units as it has contacts, not as many as it has pairs.
    fn dedup(
        &self,
        hits: Vec<CurveSurfaceHit>,
        budget: &mut Budget,
    ) -> Result<Vec<CurveSurfaceHit>, Halt> {
        let points = hits.iter().filter_map(|h| match h {
            CurveSurfaceHit::Point { point, .. } => Some(*point),
            CurveSurfaceHit::Overlap { .. } => None,
        });
        if points.clone().nth(1).is_none() {
            return Ok(hits);
        }
        // the points of `out`, each by its number there
        let mut points = Beside::new(self.gate(), &points);
        let mut out: Vec<CurveSurfaceHit> = Vec::with_capacity(hits.len());
        'hits: for h in hits {
            if let CurveSurfaceHit::Point { t, uv, contact, .. } = h {
                let here = points.gate.place(t);
                // the last first: the copies of a contact stand together
                for i in points.of(&here, budget)? {
                    let Some(CurveSurfaceHit::Point {
                        t: s,
                        uv: su,
                        contact: c,
                        ..
                    }) = out.get_mut(i)
                    else {
                        continue;
                    };
                    let near = [*su, uv].map(|x| (self, x.to_array()));
                    if self
                        .one_visit([*s, t], &near, budget)?
                        .ok_or(Halt::Undecided(0.5 * (*s + t)))?
                    {
                        if contact == Contact::Tangent {
                            *c = Contact::Tangent;
                        }
                        continue 'hits;
                    }
                }
                points.add(out.len(), here, budget)?;
            }
            out.push(h);
        }
        Ok(out)
    }

    /// Whether the curve stays within `tol` of the face from `a` on to `b`, `a <= b` (either way round
    /// a closed curve), its feet sought from `near`, each in the extent of its search: `Some(true)`
    /// where it is proved to, or where the two are the same number, `Some(false)` where a place
    /// between them (each way round) is proved farther than `tol` from the surface, `None` where
    /// neither is proved. The other way round goes on to `a` a turn on, which no number is: `a + TAU`
    /// is rounded, and far out a step of `t` is a way of many tolerances ([`a_turn_on`]).
    fn one_visit(
        &self,
        [a, b]: [f64; 2],
        near: &[(&Search<'_>, [f64; 2])],
        budget: &mut Budget,
    ) -> Result<Option<bool>, Halt> {
        if a.total_cmp(&b).is_eq() {
            return Ok(Some(true));
        }
        if !self.closed {
            return self.stays_between(Ivl::new(a, b), near, VISIT_PIECES, budget);
        }
        // the short way first: a copy of the start a turn on is a step or two from it
        let other = self.stays_on_to(b, a_turn_on(a), near, budget)?;
        if other == Some(true) {
            return Ok(other);
        }
        let one = self.stays_between(Ivl::new(a, b), near, VISIT_PIECES, budget)?;
        Ok(match (one, other) {
            (Some(true), _) => Some(true),
            (Some(false), Some(false)) => Some(false),
            _ => None,
        })
    }

    /// [`Self::stays_between`] from `b` on to a place somewhere in `to`: `Some(true)` where the curve
    /// is proved to stay all over the two, `Some(false)` where it is proved to leave before `to`
    /// begins (a place in `to` may be past the end of the way).
    fn stays_on_to(
        &self,
        b: f64,
        to: Ivl,
        near: &[(&Search<'_>, [f64; 2])],
        budget: &mut Budget,
    ) -> Result<Option<bool>, Halt> {
        let sure = if b < to.lo {
            Some(Ivl::new(b, to.lo))
        } else if to.hi < b {
            Some(Ivl::new(to.hi, b))
        } else {
            None
        };
        if let Some(sure) = sure {
            let stays = self.stays_between(sure, near, VISIT_PIECES, budget)?;
            if stays != Some(true) {
                return Ok(stays);
            }
        }
        let rest = if sure.is_some() {
            to
        } else {
            to.hull(Ivl::from(b))
        };
        let stays = self.stays_between(rest, near, VISIT_PIECES, budget)?;
        Ok(stays.filter(|stays| *stays))
    }

    /// Whether the curve over `over` stays within `tol` of the face, its feet sought from `near`:
    /// `Some(true)` where every piece of it is proved to (its box within `tol` of one point of the
    /// face), `Some(false)` where the middle of one is proved farther than `tol` from the whole
    /// surface, `None` past `most` pieces. The widest pieces first.
    fn stays_between(
        &self,
        over: Ivl,
        near: &[(&Search<'_>, [f64; 2])],
        most: usize,
        budget: &mut Budget,
    ) -> Result<Option<bool>, Halt> {
        let mut pieces = std::collections::VecDeque::from([over]);
        for _ in 0..most {
            let Some(piece) = pieces.pop_front() else {
                return Ok(Some(true));
            };
            self.tick(budget)?;
            let box_of = |t: Ivl| {
                let c = self.c.point_over(t);
                [c.x, c.y, c.z]
            };
            let (whole, m) = (box_of(piece), piece.mid());
            let foot = near
                .iter()
                .flat_map(|(on, uv)| on.feet_from(m, *uv).map(move |f| (on, f)))
                .filter_map(|(on, uv)| Some((on.gap_at(uv?.map(Ivl::from), m).1, uv?)))
                .min_by(|a, b| a.0.hi.total_cmp(&b.0.hi));
            if let Some((_, uv)) = foot {
                let s = self.n.point_over(uv.map(Ivl::from), [Approach::Above; 2]);
                if self.within_tol(whole, s) {
                    continue;
                }
            }
            if foot.is_none_or(|(gap, _)| gap.lo > self.tol_squared().hi) {
                let far = match nurbs_invert::enclosed_point(self.c, m) {
                    Some((p, off)) => {
                        let d = (Ivl::from(self.tol) + Ivl::from(off)).hi;
                        nurbs_invert::all_farther_than(self.n, p, d, budget, self.stop)
                    }
                    None => Ok(false),
                };
                match far {
                    Ok(true) => return Ok(Some(false)),
                    Ok(false) => {}
                    Err(SurfaceError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
                    Err(SurfaceError::Stopped) => return Err(Halt::Stopped),
                    Err(_) => return Ok(None),
                }
            }
            let Some([lo, hi]) = halves(piece) else {
                return Ok(None);
            };
            pieces.extend([lo, hi]);
        }
        Ok(None)
    }

    /// Whether a run from the curve's end at `end` leaves the surface: every piece of it is
    /// proved either within the end's coincidence (the curve's enclosure over it lies within
    /// `tol` of the end's enclosure, [`Self::within_tol`]) or to have its one foot wholly past a
    /// side of the extent with its coincidence ([`Self::past_wholly`], the box
    /// [`Self::foot_tight`] proves in
    /// the stretch's own foot box; that box itself always meets the extent with its
    /// coincidence, as every kept stretch's does). A piece neither proves is halved, to
    /// [`LEAVE_HALVINGS`]; a stretch with no foot box (its feet proved inside) or a piece
    /// still open after that proves nothing, and the run stays as it was read. Certified
    /// throughout: enclosures and Krawczyk boxes, no sample (PF2712).
    ///
    /// A curve that crosses the side at an angle is within `tol` of it for longer than `tol`: at
    /// 41 degrees over 1.5 of them, and from one to 1.5 it is out of the end's coincidence with
    /// its feet not yet the side's coincidence past it. A run that crosses the side
    /// ([`Self::crossed_sides`]) needs its feet past the side itself (row PF8250: a cutter's edge
    /// leaving the contact line of a round over the flat top the round is tangent to was
    /// an overlap 1.5 tolerances long, a piece of the union with no point at its other end).
    // perf: only for a run reaching the curve's end with feet past the extent at its
    // other end: one curve enclosure and at most one foot proof per piece, up to
    // `2^LEAVE_HALVINGS` pieces a stretch.
    fn leaves_from_end(
        &self,
        run: &[Stretch],
        end: f64,
        budget: &mut Budget,
    ) -> Result<bool, Halt> {
        let p = self.c.point_over(Ivl::from(end));
        let p = [p.x, p.y, p.z];
        let crossed = self.crossed_sides(run, end);
        let crosses = crossed.contains(&true);
        // Past the side crossed, where one is: a curve along another side's line, a rounding or
        // a tenth of `tol` outside it, has not left there (PF9162).
        let past = |[ku, kv]: [Ivl; 2], band: &[Ivl; 2]| {
            let ([cu, cv], [au, av]) = (self.clip, crossed);
            let k = [
                if au || !crosses { ku } else { cu },
                if av || !crosses { kv } else { cv },
            ];
            self.past_wholly(&k, band)
        };
        for s in run {
            let Some((j, y)) = s.foot else {
                return Ok(false);
            };
            let Some(job) = self.patches.jobs.get(j) else {
                return Ok(false);
            };
            // `y` holds the one foot of every `t` of the stretch: past the side itself, so are they.
            // A piece's own proof needs its foot strictly inside the box, and at the stretch's
            // ends it lies on `y`'s side, however short the piece (row PF8250): `y` with room.
            let (band, y) = if crosses {
                if past(y, &self.clip) {
                    continue;
                }
                (self.clip, grow(&y))
            } else {
                (self.on_clip(job, self.clip), y)
            };
            let mut stack = vec![(Ivl::new(s.lo, s.hi), 0_u32)];
            while let Some((t, depth)) = stack.pop() {
                self.tick(budget)?;
                let b = self.c.enclose_over(t.lo, t.hi);
                if self.within_tol([b.x, b.y, b.z], p) {
                    continue;
                }
                if self.foot_tight(job, y, t).is_some_and(|k| past(k, &band)) {
                    continue;
                }
                match halves(t) {
                    Some([a, b]) if depth < LEAVE_HALVINGS => {
                        stack.push((a, depth + 1));
                        stack.push((b, depth + 1));
                    }
                    _ => return Ok(false),
                }
            }
        }
        Ok(true)
    }

    /// The directions in which a run from the curve's end at `end` crosses a side of the extent its
    /// far feet lie past: its chord makes [`LEAST_LEAVING`] or more with the side's line, read in the surface's
    /// tangent plane there. One that goes off the surface beside the side, along it, does not. In
    /// floating point: it picks how far past the side the feet are to be proved, no more.
    fn crossed_sides(&self, run: &[Stretch], end: f64) -> [bool; 2] {
        let far = |s: &Stretch| (s.lo - end).abs().max((s.hi - end).abs());
        let Some(s) = run.iter().max_by(|a, b| far(a).total_cmp(&far(b))) else {
            return [false; 2];
        };
        let t = if (s.hi - end).abs() >= (s.lo - end).abs() {
            s.hi
        } else {
            s.lo
        };
        let (Some((_, [yu, yv])), Some((su, sv))) = (s.foot, self.partials_at(s.uv)) else {
            return [false; 2];
        };
        let (n, d) = (su.cross(sv), self.c.point(t) - self.c.point(end));
        let across = |side: Vec3| {
            let b = n.cross(side);
            d.dot(b).abs() >= LEAST_LEAVING * d.length() * b.length() && b.length() > 0.0
        };
        let [cu, cv] = self.clip;
        [
            self.past_wholly(&[yu, cv], &self.clip) && across(sv),
            self.past_wholly(&[cu, yv], &self.clip) && across(su),
        ]
    }

    /// The uv of the curve's end `t`'s foot on the extent, for a run [`Self::leaves_from_end`]
    /// proved: the middle of the end's own foot box ([`Self::foot_at`] in the foot box of the
    /// run's stretch holding `t`), else of that stretch's foot box, moved onto the extent,
    /// taken only where the surface's enclosure there lies within `tol` of the curve's at
    /// `t` ([`Self::within_tol`]). `None` where neither is: the run stays an overlap.
    fn end_foot(&self, run: &[Stretch], t: f64) -> Option<Point2> {
        let touch = TOUCH_REL * (t.abs() + 1.0);
        let s = run
            .iter()
            .find(|s| s.lo - touch <= t && t <= s.hi + touch)?;
        let (j, y) = s.foot?;
        let job = self.patches.jobs.get(j)?;
        let own = self.foot_at(job, y, t, y.map(Ivl::mid));
        own.into_iter().chain([y]).find_map(|k| {
            let (uv, gap) = self.gap_at(k, t);
            (gap.hi <= self.tol_squared().lo).then_some(uv)
        })
    }

    /// The uv of the foot of the curve's low (`at_lo`) or high end `t` for a run that ends
    /// there within `tol` of the surface and does not cross it: the middle of a box proved
    /// about the foot of that end ([`Stretch::ends`]), so on the branch the run's feet lie on,
    /// moved onto the extent and taken only where the surface at that very uv is proved within
    /// `tol` of the curve's end, a distance of exactly `tol` included: by the two enclosures
    /// ([`Self::gap_at`]), or, where they hold distances on both sides of `tol`, by the two
    /// points in exact arithmetic ([`exact_gap::is_within`]). `None` where no stretch of the
    /// run that holds the end gives such a uv: the hit is not proved. A stretch's own `uv` is
    /// no stand-in: it is only near the feet of the piece it was cut from, which may run far
    /// along the curve past the coincidence (PF6533: an edge ending `1e-9` off a wall had its
    /// hit's `uv` `0.0325` along the wall from the edge's end).
    fn end_hit(&self, run: &[Stretch], t: f64, at_lo: bool) -> Option<Point2> {
        let touch = TOUCH_REL * (t.abs() + 1.0);
        let end = |s: &Stretch| {
            let [lo, hi] = s.ends?;
            let (at, k) = if at_lo { (s.lo, lo) } else { (s.hi, hi) };
            ((at - t).abs() <= touch).then_some(k)
        };
        run.iter()
            .filter_map(end)
            .find_map(|k| self.foot_within(k, t, self.tol))
    }

    /// The middle of the foot box `k` moved onto the extent, where the surface there is proved
    /// within `reach` of the curve's point at `t`, `reach` itself included: by the two
    /// enclosures ([`Self::gap_at`]), or, where they hold distances on both sides of it, by the
    /// two points in exact arithmetic ([`exact_gap::is_within`]).
    fn foot_within(&self, k: [Ivl; 2], t: f64, reach: f64) -> Option<Point2> {
        let (uv, gap) = self.gap_at(k, t);
        let most = Ivl::from(reach) * Ivl::from(reach);
        let near = gap.hi <= most.lo
            || (gap.lo <= most.hi
                && exact_gap::is_within(self.c, t, self.n, uv, reach) == Some(true));
        near.then_some(uv)
    }

    /// The end of an overlap for the low (`at_lo`) or high end `t` of `run`: a parameter where
    /// the curve is proved within [`end_reach`] of the face, by `delta` ([`Stretch::held`]) or
    /// by a point of the face that near it ([`Self::near_from`]). That is `t` itself where it is
    /// proved there. Else the run's last stretch may be within `tol` only over a part of it (its
    /// feet cross a side of the extent, or it was cut no finer): the end is moved in to the
    /// first place along the run that is proved, and back out by halving until the curve between
    /// it and a place that was not proved lies in a box a 64th of `tol` across. Only the point
    /// given is proved near: a place not proved is not proved far, so this is no claim that the
    /// overlap is as long as it could be. `None` where no place of the run is proved.
    // perf: one float foot and one distance for an end no `delta` holds; for one that is moved,
    // as many for each stretch passed, and up to `BISECTIONS` more.
    fn end_placed(&self, run: &[Stretch], t: f64, at_lo: bool) -> Option<f64> {
        let end = |s: &Stretch| {
            if at_lo {
                (s.lo, s.held[0])
            } else {
                (s.hi, s.held[1])
            }
        };
        if run.iter().any(|s| end(s) == (t, true)) {
            return Some(t);
        }
        // the stretches that hold `x`, each on its own branch of the surface (a seam's two)
        let touch = TOUCH_REL * (t.abs() + 1.0);
        let at = |x: f64| {
            run.iter()
                .filter(move |s| s.lo - touch <= x && x <= s.hi + touch)
                .find_map(|s| self.near_from(x, [s.uv.x, s.uv.y]))
        };
        if at(t).is_some() {
            return Some(t);
        }
        // the inner end of each stretch in turn, from this end of the run
        let mut inner: Vec<(f64, [f64; 2])> = run
            .iter()
            .map(|s| (if at_lo { s.hi } else { s.lo }, [s.uv.x, s.uv.y]))
            .filter(|&(x, _)| if at_lo { x > t } else { x < t })
            .collect();
        inner.sort_by(|a, b| (a.0 - t).abs().total_cmp(&(b.0 - t).abs()));
        let mut far = t;
        let mut found = None;
        for (x, uv) in inner {
            if let Some(foot) = self.near_from(x, uv) {
                found = Some((x, foot));
                break;
            }
            far = x;
        }
        let (mut near, mut foot) = found?;
        // the same place met from the proved foot: a foot not found from a stretch's middle
        // is not a curve that has left
        if let Some(uv) = self.near_from(far, foot) {
            (near, foot) = (far, uv);
            far = t;
        }
        // The box of the curve between the two, not their distance: on a closed curve they may
        // stand side by side with most of a turn between them.
        let fine = self.tol / EDGE_PARTS;
        let close = |a: f64, b: f64| {
            let b = self.c.enclose_over(a.min(b), a.max(b));
            distance_squared([b.x, b.y, b.z], [b.x, b.y, b.z]).hi <= fine * fine
        };
        for _ in 0..BISECTIONS {
            let m = 0.5 * (near + far);
            if m == near || m == far || close(near, far) {
                break;
            }
            match self.near_from(m, foot).or_else(|| at(m)) {
                Some(uv) => (near, foot) = (m, uv),
                None => far = m,
            }
        }
        Some(near)
    }

    /// A point of the face proved within [`end_reach`] of the curve's point at `t`: its foot by
    /// Newton from `uv` ([`Self::float_foot`]) or, where that is clamped to a side of the
    /// extent, the nearest point of the side's line ([`Self::slid_along`]). The feet are only
    /// where to measure: any point of the face that near is the proof.
    fn near_from(&self, t: f64, uv: [f64; 2]) -> Option<[f64; 2]> {
        self.near_within(t, uv, end_reach(self.tol))
    }

    /// Points of the face the curve's point at `t` may be near: `uv` itself (at a pole, or on a
    /// side, no step may lead off it to a nearer one), its foot by Newton, and the nearest of the
    /// side's line for each side that foot is clamped to.
    fn feet_from(&self, t: f64, uv: [f64; 2]) -> [Option<[f64; 2]>; 4] {
        let foot = self.float_foot(t, uv);
        let slid = |a| self.slid_along(t, foot?, a);
        [Some(uv), foot, slid(0), slid(1)]
    }

    /// As [`Self::near_from`], proved within `reach`.
    fn near_within(&self, t: f64, uv: [f64; 2], reach: f64) -> Option<[f64; 2]> {
        let near = |uv: &[f64; 2]| self.foot_within(uv.map(Ivl::from), t, reach).is_some();
        let foot = self.float_foot(t, uv)?;
        Some(foot)
            .filter(near)
            .or_else(|| (0..2).find_map(|a| self.slid_along(t, foot, a).filter(near)))
    }

    /// The point nearest the curve's point at `t` on the side of the extent the foot `uv` is
    /// clamped to in the direction `a` ([`slid_along`]).
    fn slid_along(&self, t: f64, uv: [f64; 2], a: usize) -> Option<[f64; 2]> {
        slid_along(self.c, self.n, self.clip, t, uv, a)
    }

    /// The middle of the foot box `k` moved onto the extent, with the enclosure of the square
    /// of the distance from the surface there to the curve's point at `t`.
    fn gap_at(&self, [ku, kv]: [Ivl; 2], t: f64) -> (Point2, Ivl) {
        let [cu, cv] = self.clip;
        let uv = [ku.mid().clamp(cu.lo, cu.hi), kv.mid().clamp(cv.lo, cv.hi)];
        let q = self.n.point_over(uv.map(Ivl::from), [Approach::Above; 2]);
        let c = self.c.point_over(Ivl::from(t));
        (
            Point2::new(uv[0], uv[1]),
            distance_squared(q, [c.x, c.y, c.z]),
        )
    }

    /// The parameter of the root the box `root` holds, at the curve's `t`: `uv`, the side of the
    /// extent the box holds or its middle, unless the surface there is proved farther than `tol`
    /// from the curve's point, else the box's middle or the foot from it, whichever is nearest.
    /// `None` where each is proved farther: no parameter tried is the root's.
    ///
    /// Row `PF9314`: with knots from `2^30` a root's box is a few steps of the parameter wide and
    /// held a side of the extent `2e-3` off it, which was answered.
    // perf: a point of the surface and one of the curve for each root.
    fn placed_root(&self, root: [Ivl; 2], uv: Point2, t: f64) -> Option<Point2> {
        let most = self.tol_squared().hi;
        let gap = |x: Point2| self.gap_at([Ivl::from(x.x), Ivl::from(x.y)], t);
        if gap(uv).1.lo <= most {
            return Some(uv);
        }
        let middle = self.gap_at(root, t).0;
        let foot = self.float_foot(t, [middle.x, middle.y]);
        [Some(middle), foot.map(|[u, v]| Point2::new(u, v))]
            .into_iter()
            .flatten()
            .map(gap)
            .filter(|(_, far)| far.lo <= most)
            .min_by(|a, b| a.1.hi.total_cmp(&b.1.hi))
            .map(|(x, _)| x)
    }

    /// `tol` squared, rounded outward.
    fn tol_squared(&self) -> Ivl {
        let tol = Ivl::from(self.tol);
        tol * tol
    }

    /// Whether every point of the box `a` lies within `tol` of every point of the box `b`:
    /// the square of their difference's enclosure at most `tol` squared, rounded outward.
    fn within_tol(&self, a: [Ivl; 3], b: [Ivl; 3]) -> bool {
        distance_squared(a, b).hi <= self.tol_squared().lo
    }

    /// Whether the feet `k` lie wholly past a side of `grown` (the extent with its sides'
    /// coincidence) that is no seam, as [`Self::past_side`] reads a side.
    fn past_wholly(&self, k: &[Ivl; 2], grown: &[Ivl; 2]) -> bool {
        let d = self.n.domain();
        let ends = [d.x_interval(), d.y_interval()];
        (0..2).any(|a| {
            let (Some(x), Some(g), Some(c), Some(e)) =
                (k.get(a), grown.get(a), self.clip.get(a), ends.get(a))
            else {
                return false;
            };
            let seam = self.joined.get(a).copied().flatten().is_some();
            (x.hi < g.lo && !(seam && c.lo <= e.min()))
                || (x.lo > g.hi && !(seam && c.hi >= e.max()))
        })
    }

    /// Whether the feet `k` reach past a side of `grown` (the extent with its sides'
    /// coincidence) that is no seam: past a side where the surface closes on itself
    /// ([`Self::seams`], the clip's side on the domain's end) the feet are on the surface
    /// across the seam, and the curve has not left it.
    fn past_side(&self, k: &[Ivl; 2], grown: &[Ivl; 2]) -> bool {
        let d = self.n.domain();
        let ends = [d.x_interval(), d.y_interval()];
        (0..2).any(|a| {
            let (Some(x), Some(g), Some(c), Some(e)) =
                (k.get(a), grown.get(a), self.clip.get(a), ends.get(a))
            else {
                return false;
            };
            let seam = self.joined.get(a).copied().flatten().is_some();
            (x.lo < g.lo && !(seam && c.lo <= e.min()))
                || (x.hi > g.hi && !(seam && c.hi >= e.max()))
        })
    }

    /// Whether the feet `k` lie wholly past a side of `grown` (the one patch's clip with its
    /// coincidence) that is a seam the surface goes on across.
    fn past_joint(&self, k: &[Ivl; 2], grown: &[Ivl; 2]) -> bool {
        let d = self.n.domain();
        let ends = [d.x_interval(), d.y_interval()];
        (0..2).any(|a| {
            let (Some(x), Some(g), Some(c), Some(e)) =
                (k.get(a), grown.get(a), self.clip.get(a), ends.get(a))
            else {
                return false;
            };
            self.joined.get(a).copied().flatten().is_some()
                && (x.hi < g.lo && c.lo <= e.min() || x.lo > g.hi && c.hi >= e.max())
        })
    }

    /// Whether the curve at `t` is proved farther from every point of the face than its point at `hit`
    /// is from the point told there ([`Self::nearest_in`] stops a rounding short of the end the
    /// distance falls to). The foot found at `t` bounds nothing from below: a Newton step cut back to a side
    /// is not the point nearest on it (row `PF9162`).
    // perf: the net's patches over the clip, each cut when its turn comes, charged and polled first, and
    // at most `DECIDE_PIECES`; only for a run held by the face's own seam side alone.
    fn farther_at(&self, t: f64, hit: &CurveSurfaceHit, budget: &mut Budget) -> Result<bool, Halt> {
        let CurveSurfaceHit::Point { t: at, uv, .. } = hit else {
            return Ok(false);
        };
        let [cu, cv] = self.clip;
        let clip = Extent2d::from_bounds(cu.lo, cv.lo, cu.hi, cv.hi);
        let (Some(clip), Some((p, off))) = (clip, nurbs_invert::enclosed_point(self.c, t)) else {
            return Ok(false);
        };
        let at_hit = self.gap_at([Ivl::from(uv.x), Ivl::from(uv.y)], *at).1;
        let d = (Ivl::from(at_hit.hi).sqrt() + Ivl::from(off)).hi;
        let far = (p, d);
        match nurbs_invert::clip_farther_than(self.n, &clip, far, budget, self.stop, &mut |_| ()) {
            Ok(far) => Ok(far == Some(true)),
            Err(SurfaceError::Exhausted(e)) => Err(Halt::Exhausted(e)),
            Err(SurfaceError::Stopped) => Err(Halt::Stopped),
            Err(_) => Ok(false),
        }
    }

    /// Whether each piece of `run` whose feet are not proved inside the extent has them at a side
    /// that lies on the surface's seam, the face ending there ([`joined_seams`]), within its
    /// coincidence ([`Self::band`]) or past it, and at no other side: nothing else holds the run.
    fn past_seam_side_alone(&self, run: &[Stretch]) -> bool {
        let d = self.n.domain();
        let ends = [d.x_interval(), d.y_interval()];
        run.iter().filter(|s| s.edge()).all(|s| {
            let Some((job, k)) = s
                .foot
                .and_then(|(j, k)| Some((self.patches.jobs.get(j)?, k)))
            else {
                return false;
            };
            let (mut own, mut other) = (false, false);
            let axes = self.clip.iter().zip(ends).zip(k).zip(self.bands(job).on);
            for ((((c, e), k), r), (seam, joined)) in axes.zip(self.seams.iter().zip(&self.joined))
            {
                let ends_here = seam.is_some() && joined.is_none();
                for (at, on_seam) in [
                    (k.lo <= c.lo + r, c.lo <= e.min()),
                    (k.hi >= c.hi - r, c.hi >= e.max()),
                ] {
                    own |= at && ends_here && on_seam;
                    other |= at && !(ends_here && on_seam);
                }
            }
            own && !other
        })
    }

    /// Every unsure piece ([`Search::unsure`]: dropped past a side, not proved farther than
    /// `tol` from the face) is reached by a run, itself or through unsure pieces touching it:
    /// there it is where the run ends, between where `|delta|` plus the reach past the side
    /// reads it within `tol` and where the distance is proved past `tol`. One no run reaches
    /// may be within `tol` of the face where the answer would read none: undecided (row
    /// PF2739). A closed curve's pieces are also tried a turn either way.
    ///
    /// One within the coincidence of an end of the curve that is itself proved within `tol` of
    /// the face is that end's contact ([`Self::end_beside`]), wherever in it the curve leaves
    /// `tol`: the hits returned, one for each such end no run reaches.
    fn unsure_reached(&self, runs: &[Vec<Stretch>]) -> Result<Vec<CurveSurfaceHit>, Halt> {
        let mut hits: Vec<CurveSurfaceHit> = Vec::new();
        if self.unsure.is_empty() {
            return Ok(hits);
        }
        let touch = |x: f64| TOUCH_REL * (x.abs() + 1.0);
        let spans: Vec<Ivl> = runs
            .iter()
            .map(|run| {
                let lo = run.iter().map(|s| s.lo).fold(f64::INFINITY, f64::min);
                let hi = run.iter().map(|s| s.hi).fold(f64::NEG_INFINITY, f64::max);
                Ivl::new(lo - touch(lo), hi + touch(hi))
            })
            .collect();
        let turns: &[f64] = if self.closed {
            &[0.0, TAU, -TAU]
        } else {
            &[0.0]
        };
        let reached = |g: Ivl| {
            turns
                .iter()
                .any(|&d| spans.iter().any(|s| g.lo + d <= s.hi && g.hi + d >= s.lo))
        };
        let mut unsure = self.unsure.clone();
        unsure.sort_by(|a, b| a.0.lo.total_cmp(&b.0.lo));
        let mut groups: Vec<(Ivl, [f64; 2])> = Vec::new();
        for (u, uv) in unsure {
            match groups.last_mut() {
                Some((g, _)) if u.lo <= g.hi + touch(g.hi) => *g = g.hull(u),
                _ => groups.push((u, uv)),
            }
        }
        for (g, uv) in groups {
            if reached(g) {
                continue;
            }
            let (t, uv) = self
                .end_beside(g, uv)
                .ok_or_else(|| Halt::Undecided(g.mid()))?;
            let seen = hits
                .iter()
                .any(|h| matches!(h, CurveSurfaceHit::Point { t: at, .. } if *at == t));
            if !seen && !reached(Ivl::from(t)) {
                hits.push(
                    self.point_hit(t, uv, Contact::Tangent)
                        .ok_or(Halt::Undecided(t))?,
                );
            }
        }
        Ok(hits)
    }

    /// The end of an open curve whose contact holds the piece `g` of it, and the point of the
    /// face there: the curve from the end over `g` lies within `tol` of the end (its enclosure),
    /// and the end within `tol` of the face, measured from the foot `uv` (exactly where the
    /// enclosures leave it open: [`Self::foot_within`]).
    ///
    /// Row PF8360: a line standing in a ball's cut rim, its end the tolerance less a rounding
    /// from the rim, is within `tol` of the face for a ten thousandth of `tol`. No piece of it
    /// was proved within, so no run reached the pieces beside the end, though the end alone
    /// decides them.
    // perf: one curve enclosure for each end and at most two feet, for a piece that was
    // undecided without them.
    fn end_beside(&self, g: Ivl, uv: [f64; 2]) -> Option<(f64, Point2)> {
        if self.closed {
            return None;
        }
        [self.ce.min(), self.ce.max()].into_iter().find_map(|end| {
            let p = self.c.point_over(Ivl::from(end));
            let over = self.c.enclose_over(g.lo.min(end), g.hi.max(end));
            if !self.within_tol([over.x, over.y, over.z], [p.x, p.y, p.z]) {
                return None;
            }
            let [u, v] = self.near_within(end, uv, self.tol)?;
            Some((end, Point2::new(u, v)))
        })
    }

    /// Whether a run whose low (`at_lo`) or high end is `bound` goes on past a side of the
    /// extent there: a piece of `t` whose feet lie wholly past the side ([`Search::exits`])
    /// starts (or ends) where the run ends. A run whose feet lie on the side line within its
    /// coincidence and that ends because the curve turns away from the surface touches none:
    /// an arc tangent to a wall along its bottom edge line is one touch, not an overlap about
    /// it (row PF2048). A closed curve's run read across its start is also tried a turn back.
    fn exits_at(&self, bound: f64, at_lo: bool) -> bool {
        let touch = TOUCH_REL * (bound.abs() + 1.0);
        let meets_end = |b: f64| {
            self.exits.iter().any(|e| {
                let end = if at_lo { e.hi } else { e.lo };
                (end - b).abs() <= touch || (e.lo <= b && b <= e.hi)
            })
        };
        meets_end(bound) || (self.closed && meets_end(bound - TAU))
    }

    /// Whether the feet of a run's low (`at_lo`) or high end `bound` are proved short of every cut
    /// of the extent ([`Self::joined`]). Past one, the search reads the patch as it goes on by its
    /// own polynomial, where the face is the next part's and may bend away: how the curve leaves
    /// the one says nothing of how it leaves the other (row `PF10413`).
    fn this_side_of_cut(&self, run: &[Stretch], bound: f64, at_lo: bool) -> bool {
        let d = self.n.domain();
        let ends = [d.x_interval(), d.y_interval()];
        let short = |k: &[Ivl; 2]| {
            let axes = k.iter().zip(&self.clip).zip(&self.joined).zip(&ends);
            axes.into_iter().all(|(((x, c), joined), e)| {
                let past = [
                    c.lo <= e.min() && x.lo <= c.lo,
                    c.hi >= e.max() && x.hi >= c.hi,
                ];
                joined.is_none() || past == [false; 2]
            })
        };
        run.iter()
            .filter(|s| if at_lo { s.lo <= bound } else { s.hi >= bound })
            .all(|s| {
                let own = match (&s.ends, &s.foot) {
                    (Some([lo, hi]), _) => Some(if at_lo { lo } else { hi }),
                    (None, Some((_, k))) => Some(k),
                    (None, None) => None,
                };
                s.feet == Feet::Inside || own.is_some_and(short)
            })
    }

    /// The proved sign of `delta` (whether it is positive) just past a run's low (`at_lo`) or
    /// high end `bound`: the pieces of [`Search::signs`] that end (or start) where the run
    /// ends, or hold its end. `None` where there is none or they disagree. A closed curve's
    /// run read across its start is also tried a turn back. A run whose feet lie on a side
    /// line has `delta` of one sign past both ends where the curve touches the surface along
    /// the edge line, and of opposite signs where it crosses it there at a small angle
    /// (row PF2048).
    fn sign_past(&self, bound: f64, at_lo: bool) -> Option<bool> {
        let touch = TOUCH_REL * (bound.abs() + 1.0);
        let mut found = None;
        for b in [bound, bound - TAU] {
            if b != bound && !self.closed {
                continue;
            }
            for &(e, positive) in &self.signs {
                let end = if at_lo { e.hi } else { e.lo };
                if (end - b).abs() <= touch || (e.lo <= b && b <= e.hi) {
                    if found.is_some_and(|f| f != positive) {
                        return None;
                    }
                    found = Some(positive);
                }
            }
        }
        found
    }

    /// Whether a run that reaches the curve's ends or the extent's edge on both sides is no
    /// overlap but the stretch within `tol` about one crossing: it has no turning piece (every
    /// piece is monotone in `delta`), and Krawczyk proved one root inside it, unique in its
    /// region ([`Search::take_root`]; one found again on a neighbouring patch is the same
    /// point within `tol`). A curve that starts on a face's edge and crosses the surface there
    /// has such a run: the stretch about the crossing reaches the curve's end on one side
    /// and the edge on the other. It is read as the crossing, as the pin's intersector,
    /// which works by tolerance, gives one point there. A run that lies along the surface has
    /// a turning piece and stays an overlap.
    fn only_a_crossing(
        &self,
        run: &[Stretch],
        roots: &[Root],
        inside: impl Fn(f64) -> bool,
    ) -> bool {
        if run.iter().any(|s| s.turning) {
            return false;
        }
        let mut found = roots
            .iter()
            .filter(|r| inside(r.t))
            .map(|r| self.c.point(r.t));
        let Some(first) = found.next() else {
            return false;
        };
        found.all(|p| p.distance(first) <= self.tol)
    }

    /// The foot of the curve's own end (its low one, `at_lo`) for a run from there to `far` that is
    /// the stretch within `tol` about that end and no overlap, though its feet lie on a side line
    /// of the extent all along (PF12562: a loft's sloping foot against the underside of its mirror
    /// image, whose side the foot's corner lies on). `None` where that is not proved.
    ///
    /// - It is about one sheet and has one direction. For each patch that read a part of it, one box
    ///   holding the feet of all its stretches holds one proved foot for every `t` of the run, and
    ///   `delta'` over that foot keeps one sign, the same for each patch. Stretches of another sheet
    ///   have their feet elsewhere, and a curve that lies in the surface for a while or turns back has
    ///   no such sign. `delta` is proved beyond `tol` at the far end and nowhere before
    ///   ([`Stretch::left`]).
    /// - It leaves across it: `tol` over the run's chord is at least [`LEAST_LEAVING`]. One that
    ///   leaves more slowly on the whole runs along the side line and stays an overlap.
    /// - At its end it is not proved to stand on the side it leaves by. One that is moves away from
    ///   the surface and crosses nothing, however near it starts.
    /// - Within `tol` of its end the curve stands on that side (`delta`'s sign there is proved), so
    ///   the surface is crossed there and, `delta` having one direction, nowhere else.
    /// - The end is proved within `tol` of the face ([`Self::end_hit`]).
    // perf: a chord for such a run, and for one that leaves across the surface one foot over the run
    // and two at places of it for each patch, all but a few one.
    fn only_its_end(
        &self,
        run: &[Stretch],
        (end, far): (f64, f64),
        at_lo: bool,
        budget: &mut Budget,
    ) -> Result<Option<Point2>, Halt> {
        let mut side = None;
        // the patches that read the run, each with a box about all its feet
        let mut feet: Vec<(usize, [Ivl; 2])> = Vec::new();
        for s in run {
            let (Some((j, k)), false) = (
                s.foot,
                s.turning || s.crease.is_some() || s.feet == Feet::Past,
            ) else {
                return Ok(None);
            };
            let ([low, high], t) = (s.left, if at_lo { s.hi } else { s.lo });
            let (inner, outer) = if at_lo { (low, high) } else { (high, low) };
            let last = (t - far).abs() <= TOUCH_REL * (far.abs() + 1.0);
            if inner.is_some() || last != outer.is_some() {
                return Ok(None);
            }
            if last && side.replace(outer).is_some_and(|x| x != outer) {
                return Ok(None);
            }
            match feet.iter_mut().find(|f| f.0 == j) {
                Some((_, [u, v])) => (*u, *v) = (u.hull(k[0]), v.hull(k[1])),
                None => feet.push((j, k)),
            }
        }
        let Some(Some(side)) = side else {
            return Ok(None);
        };
        let chord = self.c.point(end).distance(self.c.point(far));
        if chord * LEAST_LEAVING > self.tol {
            return Ok(None);
        }
        // a place of the run half the tolerance from its end, if it goes on that far
        let near = end + (far - end) * (0.5 * self.tol / chord).min(1.0);
        let of = |t: f64| {
            let p = self.c.point_over(Ivl::from(t));
            [p.x, p.y, p.z]
        };
        let b = self.c.enclose_over(end.min(near), end.max(near));
        if !self.within_tol([b.x, b.y, b.z], of(end)) {
            return Ok(None);
        }
        for (j, y) in feet {
            for _ in 0..3 {
                self.tick(budget)?;
            }
            let crosses = self
                .patches
                .jobs
                .get(j)
                .and_then(|job| self.crosses_once(job, grow(&y), [end, near, far], side));
            if crosses != Some(true) {
                return Ok(None);
            }
        }
        Ok(self.end_hit(run, end, at_lo))
    }

    /// Whether the curve has one foot in a box about `y` on `job`'s patch for every `t` from `end` to
    /// `far`, moves over it to the side `side` of the surface (whether `delta` is positive) all along,
    /// is not proved on that side already at `end`, and is at `near`. `None` where a proof fails.
    fn crosses_once(
        &self,
        job: &Job,
        y: [Ivl; 2],
        [end, near, far]: [f64; 3],
        side: bool,
    ) -> Option<bool> {
        let ts = Ivl::new(end.min(far), end.max(far));
        let (y, k) = self.foot_roomy(job, y, ts)?;
        let o = self.origin(ts.mid());
        let (_, n) = self.normal_over(job, k, o)?;
        let slope = dot(self.curve(ts, o).1, n);
        let to_side = if (end < far) == side { slope } else { -slope };
        let hint = k.map(Ivl::mid);
        // how far off the surface the curve stands, on the side it leaves by
        let off = |t: f64| {
            let d = self.delta_at(job, self.foot_at(job, y, t, hint)?, t)?;
            Some(if side { d } else { -d })
        };
        Some(to_side.lo > 0.0 && off(end)?.lo <= 0.0 && off(near)?.lo > 0.0)
    }

    /// The hit of a run about `(lo, hi)` that reaches a side of the extent and has neither a
    /// turning piece nor a crossing on the face: the curve crosses the surface continued past
    /// the side, and the face it only passes, within `tol` (row PF7063: a line 0.95 tolerances
    /// off a round wall's corner was no hit, though its stretch was found and proved). One
    /// Tangent, at the point nearest the face ([`Self::nearest_in`]), taken only where the
    /// distance there is proved within `tol`; undecided where it is not, for a stretch's feet may
    /// reach past the side by a 64th of `tol` more than its `delta` allows ([`EDGE_PARTS`]).
    // perf: up to `BISECTIONS` feet for such a run.
    fn touch_at_side(
        &self,
        run: &[Stretch],
        (lo, hi): (f64, f64),
        budget: &mut Budget,
    ) -> Result<CurveSurfaceHit, Halt> {
        let undecided = Halt::Undecided(0.5 * (lo + hi));
        let near = run.iter().min_by(|a, b| a.near.total_cmp(&b.near));
        let start = near.map(|s| [s.uv.x, s.uv.y]).ok_or(undecided)?;
        let (t, uv) = self.nearest_in(lo, hi, start, budget)?.ok_or(undecided)?;
        let (uv, gap) = self.gap_at(uv.map(Ivl::from), t);
        if gap.hi > self.tol_squared().lo {
            return Err(undecided);
        }
        self.point_hit(t, uv, Contact::Tangent).ok_or(undecided)
    }

    /// The slope `delta'` of the curve against the surface at `t`, with the foot there from `uv`.
    fn slope_at(&self, t: f64, uv: [f64; 2]) -> Option<(f64, [f64; 2])> {
        let foot = self.float_foot(t, uv)?;
        let (n, _) = self.float_normal(foot)?;
        let d = self.c.jet::<1>(t, Approach::Above);
        let [dc] = d.d;
        Some((n.dot(dc), foot)).filter(|(s, _)| s.is_finite())
    }

    /// Where the curve turns against the surface over `(lo, hi)`: `delta'` bisected by sign, with the foot
    /// there. `None` where the two ends' signs do not differ, or a foot or a slope on the way is not had:
    /// a bisection that stops short places nothing.
    fn turn_in(
        &self,
        (lo, hi): (f64, f64),
        start: [f64; 2],
        budget: &mut Budget,
    ) -> Result<Option<(f64, [f64; 2])>, Halt> {
        self.tick(budget)?;
        let ends = self.slope_at(lo, start).zip(self.slope_at(hi, start));
        let Some(((sa, ua), (sb, _))) = ends else {
            return Ok(None);
        };
        if sa == 0.0 || sb == 0.0 || (sa > 0.0) == (sb > 0.0) {
            return Ok(None);
        }
        let (mut a, mut b, mut uv) = (lo, hi, ua);
        for _ in 0..BISECTIONS {
            let m = 0.5 * (a + b);
            if !(m > a && m < b) {
                break;
            }
            self.tick(budget)?;
            let Some((sm, um)) = self.slope_at(m, uv) else {
                return Ok(None);
            };
            uv = um;
            if (sm > 0.0) == (sa > 0.0) {
                a = m;
            } else {
                b = m;
            }
        }
        let t = 0.5 * (a + b);
        Ok(self.float_foot(t, uv).map(|foot| (t, foot)))
    }

    /// The tangent of a run at its nearest possible turning point: `delta'` bisected by sign
    /// over the stretch where its ends' signs differ, or over it and the turning stretches next
    /// to it ([`with_next`]) where theirs do; else, where an end's foot is clamped to a
    /// side of the extent, the stretch's point nearest its foot ([`Self::nearest_in`]); else
    /// the stretch's end where `delta'` seems to run to nothing ([`TURN_AT_END`], no proof);
    /// else the stretch's middle.
    ///
    /// The turn may stand where two stretches meet, `delta'` 0 there or of one sign with either's
    /// other end by its rounding, and neither stretch alone shows it (row PF12600: a bar's edge
    /// beside a barrel's widest circle, midway along both, was cut into halves there; the middle of
    /// one, 0.0098 from the touch, was taken for it, where the bar's walls leave the edge at 5e-4
    /// rad, and the walk round the wall lost its way).
    ///
    /// Only the stretches next to it are asked. Where the surface leaves the curve at a higher order (a
    /// boss's wall going over into its smooth foot), `delta'` is nothing but rounding far along the
    /// run, and a change of sign out there is no turn: taken for one, it stood 1.2e-5 from the foot's rim,
    /// too far to be one point with it. There `delta'` does not run evenly to nothing either.
    ///
    /// `delta'` keeps one sign over a turning stretch where the curve's nearest approach is at
    /// a side of the extent: past the side the foot is clamped there and `delta'` reads the
    /// clamped foot's normal, not a turn (row PF5330: a disc's rim circle touching an elliptic
    /// wall at the end of its quarter, the stretch from 9.6e-6 past the side to 1.1e-4 inside
    /// it; its middle, 5e-5 inside, 5 zones from the touch, put a second vertex beside the
    /// touch on the rim and the section's loops did not close).
    // perf: PF12600: where the stretch shows no turn, a pass over the run and two feet at the ends of the
    // stretches next to it, then their bisection; one foot more where an end shows next to no slope.
    fn tangent(
        &self,
        run: &[Stretch],
        best: &Stretch,
        budget: &mut Budget,
    ) -> Result<Option<CurveSurfaceHit>, Halt> {
        let wrap = |t: f64| if t > self.range.hi { t - TAU } else { t };
        let (lo, hi) = (wrap(best.lo), wrap(best.hi).max(wrap(best.lo)));
        let start = [best.uv.x, best.uv.y];
        let mut t = wrap(best.at);
        let mut uv = start;
        let mut found = self.turn_in((lo, hi), start, budget)?;
        if found.is_none() {
            budget.charge(run.len() as u64).map_err(Halt::Exhausted)?;
            let (from, to) = with_next(run, best);
            let (from, to) = (wrap(from), wrap(to));
            if from <= lo && hi <= to && (from < lo || hi < to) {
                found = self.turn_in((from, to), start, budget)?;
            }
        }
        if let Some((at, foot)) = found {
            (t, uv) = (at, foot);
        } else if (self.clamped_at(lo, start) || self.clamped_at(hi, start))
            && let Some((tn, un)) = self.nearest_in(lo, hi, start, budget)?
        {
            t = tn;
            uv = un;
        } else if let Some(((sa, _), (sb, _))) =
            self.slope_at(lo, start).zip(self.slope_at(hi, start))
        {
            // `delta'` halfway is half of what it is at the far end, to a quarter of that
            let evenly = |far: f64| {
                self.slope_at(0.5 * (lo + hi), start)
                    .is_some_and(|(m, _)| (2.0 * m - far).abs() < 0.25 * far.abs())
            };
            if sa.abs() < TURN_AT_END * sb.abs() && evenly(sb) {
                t = lo;
            } else if sb.abs() < TURN_AT_END * sa.abs() && evenly(sa) {
                t = hi;
            }
        }
        let foot = self.float_foot(t, uv).unwrap_or(uv);
        Ok(self.point_hit(t, Point2::new(foot[0], foot[1]), Contact::Tangent))
    }

    /// Whether the foot of the curve's point at `t` lies on a side of the extent: the foot
    /// search clamped it there ([`Self::float_foot`]).
    ///
    /// Only there is the nearest approach a touch's place: where the feet lie inside, a stretch
    /// whose `delta'` keeps one sign is a run of the curve within the tolerance of the surface
    /// all along (a sliver 1e-9 thick, `scx-make` `sc_weld_tack`), its gap flat to the
    /// rounding, and its least is noise.
    fn clamped_at(&self, t: f64, uv: [f64; 2]) -> bool {
        let [cu, cv] = self.clip;
        self.float_foot(t, uv)
            .is_some_and(|[u, v]| u == cu.lo || u == cu.hi || v == cv.lo || v == cv.hi)
    }

    /// The `t` of `[lo, hi]` whose point stands nearest its foot on the extent (the foot
    /// clamped to it, [`Self::float_foot`]), with that foot: the least of the distance by
    /// golden section, in floating point, to where the steps no longer shrink the bracket or
    /// [`BISECTIONS`] of them. `None` where a foot is not found.
    // perf: only where `delta'` keeps one sign over a turning stretch and an end's foot is
    // clamped to the extent's side: two feet for that test, then up to `BISECTIONS` feet,
    // each a few Newton steps (PF5330).
    fn nearest_in(
        &self,
        lo: f64,
        hi: f64,
        uv: [f64; 2],
        budget: &mut Budget,
    ) -> Result<Option<(f64, [f64; 2])>, Halt> {
        let gap = |t: f64, uv: [f64; 2]| -> Option<(f64, [f64; 2])> {
            let foot = self.float_foot(t, uv)?;
            let q = self.n.point(foot, [Approach::Above; 2]).ok()?;
            Some(((self.c.point(t) - Point3::from(q)).length(), foot))
        };
        // 1 / golden ratio
        let g = 0.5 * (5.0_f64.sqrt() - 1.0);
        let (mut a, mut b) = (lo, hi);
        let (mut x, mut y) = (b - g * (b - a), a + g * (b - a));
        let Some((mut fx, mut ux)) = gap(x, uv) else {
            return Ok(None);
        };
        let Some((mut fy, mut uy)) = gap(y, uv) else {
            return Ok(None);
        };
        for _ in 0..BISECTIONS {
            if !(a < x && x < y && y < b) {
                break;
            }
            self.tick(budget)?;
            if fx <= fy {
                (b, y, fy, uy) = (y, x, fx, ux);
                x = b - g * (b - a);
                let Some((f, u)) = gap(x, ux) else { break };
                (fx, ux) = (f, u);
            } else {
                (a, x, fx, ux) = (x, y, fy, uy);
                y = a + g * (b - a);
                let Some((f, u)) = gap(y, uy) else { break };
                (fy, uy) = (f, u);
            }
        }
        Ok(Some(if fx <= fy { (x, ux) } else { (y, uy) }))
    }

    /// The surface's normal (unnormalised, then unit) at `uv`, in floating point.
    fn float_normal(&self, uv: [f64; 2]) -> Option<(Vec3, Vec3)> {
        let j = self.n.jet::<1>(uv, [Approach::Above; 2]).ok()?;
        let p = |i, k| j.get(i, k).map(|a: [f64; 3]| Vec3::new(a[0], a[1], a[2]));
        let nn = p(1, 0)?.cross(p(0, 1)?);
        let len = nn.length();
        (len > 0.0 && len.is_finite()).then(|| (nn * (1.0 / len), nn))
    }

    /// The foot of the curve's point at `t` from `uv` on the extent ([`float_foot`]).
    fn float_foot(&self, t: f64, uv: [f64; 2]) -> Option<[f64; 2]> {
        float_foot(self.c, self.n, self.clip, t, uv)
    }

    /// The hit at `t` with its foot `uv`, `None` where the foot is outside the extent past
    /// rounding (else clamped into it); a closed curve's `t` back in its turn.
    fn point_hit(&self, t: f64, uv: Point2, contact: Contact) -> Option<CurveSurfaceHit> {
        let [cu, cv] = self.clip;
        let slack = |i: Ivl| 1e-9 * (1.0 + i.lo.abs().max(i.hi.abs()));
        let (su, sv) = (slack(cu), slack(cv));
        if uv.x < cu.lo - su || uv.x > cu.hi + su || uv.y < cv.lo - sv || uv.y > cv.hi + sv {
            return None;
        }
        let uv = Point2::new(uv.x.clamp(cu.lo, cu.hi), uv.y.clamp(cv.lo, cv.hi));
        let t = if self.closed && t >= self.range.hi {
            t - TAU
        } else {
            t
        };
        let t = t.clamp(self.ce.min(), self.ce.max());
        Some(CurveSurfaceHit::Point {
            t,
            uv,
            point: self.c.point(t),
            contact,
        })
    }
}

/// The enclosure of the square of the distance between a point of the box `a` and one of `b`.
fn distance_squared(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    let (x, y, z) = (ax - bx, ay - by, az - bz);
    x * x + y * y + z * z
}

/// For `u` then `v`, the domain's width where the net closes on itself across that direction:
/// its knots clamped at both ends and its first and last rows (columns for `v`) of control
/// points and weights the same numbers, so the surface along the domain's first side is the
/// one along its last, point for point at the same other parameter. `None` otherwise.
fn seam_periods(n: &NurbsSurface<3>) -> [Option<f64>; 2] {
    let net = n.points();
    let (rows, cols) = (net.nrows(), net.ncols());
    let same = |a: (usize, usize), b: (usize, usize)| {
        net.get(a.0, a.1) == net.get(b.0, b.1)
            && n.weights().map(|w| w.get(a.0, a.1)) == n.weights().map(|w| w.get(b.0, b.1))
    };
    let d = n.domain();
    [
        (ParamAxis::U, d.x_interval()),
        (ParamAxis::V, d.y_interval()),
    ]
    .map(|(axis, span)| {
        let knots = n.knots(axis);
        let degree = n.degree(axis);
        let clamped = clamped_at(knots, degree, false) && clamped_at(knots, degree, true);
        let closed = rows > 1
            && cols > 1
            && match axis {
                ParamAxis::U => (0..cols).all(|j| same((0, j), (rows - 1, j))),
                ParamAxis::V => (0..rows).all(|i| same((i, 0), (i, cols - 1))),
            };
        (clamped && closed).then(|| span.max() - span.min())
    })
}

/// Those of `seams` across which the face goes on: `clip` holds the whole turn, or is a part of a
/// box cut at the seam (`cut`), the surface past it the next part's. Elsewhere no patch reads
/// the surface across the seam, and an extent that ends there has a side as at any other line: a
/// curve past it is read by its distance to the side (PF9162: it was dropped unread, a contact
/// within the tolerance of the seam lost, and an overlap along another side ran on past it).
fn joined_seams(
    n: &NurbsSurface<3>,
    seams: [Option<f64>; 2],
    clip: [Ivl; 2],
    cut: [bool; 2],
) -> [Option<f64>; 2] {
    let d = n.domain();
    let ([su, sv], [cu, cv], [au, av]) = (seams, clip, cut);
    let on = |c: Ivl, e: Extent1d, cut: bool| cut || (c.lo <= e.min() && c.hi >= e.max());
    [
        su.filter(|_| on(cu, d.x_interval(), au)),
        sv.filter(|_| on(cv, d.y_interval(), av)),
    ]
}

impl Search<'_> {
    /// `uv` moved by a period across a seam ([`Self::seams`]) where it lies past one side of
    /// the clip in a closed direction and the move brings it nearer the clip, then clamped
    /// into the clip in that direction: the same point of the surface but for the gap the
    /// clamp makes, which the caller measures. `None` where no direction moves.
    fn across_seam(&self, uv: Point2) -> Option<Point2> {
        let mut out = [uv.x, uv.y];
        let mut moved = false;
        for ((x, clip), period) in out.iter_mut().zip(self.clip).zip(self.seams) {
            let Some(period) = period else { continue };
            if clip.lo <= *x && *x <= clip.hi {
                continue;
            }
            let gap = |y: f64| (clip.lo - y).max(y - clip.hi);
            let best = [*x - period, *x + period]
                .into_iter()
                .filter(|&y| gap(y) < gap(*x))
                .min_by(|a, b| gap(*a).total_cmp(&gap(*b)));
            if let Some(y) = best {
                *x = y.clamp(clip.lo, clip.hi);
                moved = true;
            }
        }
        moved.then(|| Point2::new(out[0], out[1]))
    }
}

/// The sides of `n` that are exactly one point: the axis each is fixed on, its parameter and
/// the point.
fn poles(n: &NurbsSurface<3>) -> Vec<(ParamAxis, f64, Point3)> {
    let d = n.domain();
    Boundary::ALL
        .into_iter()
        .filter(|&side| n.boundary_collapsed(side, 0.0).unwrap_or(false))
        .filter_map(|side| {
            let (axis, at, corner) = match side {
                Boundary::UMin => (ParamAxis::U, d.x_min(), [d.x_min(), d.y_min()]),
                Boundary::UMax => (ParamAxis::U, d.x_max(), [d.x_max(), d.y_min()]),
                Boundary::VMin => (ParamAxis::V, d.y_min(), [d.x_min(), d.y_min()]),
                Boundary::VMax => (ParamAxis::V, d.y_max(), [d.x_min(), d.y_max()]),
            };
            let [x, y, z] = n.point(corner, [Approach::Above; 2]).ok()?;
            Some((axis, at, Point3::new(x, y, z)))
        })
        .collect()
}

/// The hits' order: `t`, then `u`, then `v` (an overlap before a point at its start).
fn order(a: &CurveSurfaceHit, b: &CurveSurfaceHit) -> Ordering {
    let key = |h: &CurveSurfaceHit| match h {
        CurveSurfaceHit::Point { t, uv, .. } => (*t, 1, uv.x, uv.y),
        CurveSurfaceHit::Overlap { t } => (t.min(), 0, f64::NEG_INFINITY, f64::NEG_INFINITY),
    };
    let (ka, kb) = (key(a), key(b));
    ka.0.total_cmp(&kb.0)
        .then(ka.1.cmp(&kb.1))
        .then(ka.2.total_cmp(&kb.2))
        .then(ka.3.total_cmp(&kb.3))
}

/// A balanced tree over the patches' boxes, in their order.
fn tree(boxes: &[Extent3d]) -> Option<SplitTree<Item>> {
    fn build(
        t: &mut SplitTree<Item>,
        boxes: &[Extent3d],
        lo: usize,
        hi: usize,
    ) -> Option<(NodeId, Extent3d)> {
        if hi - lo == 1 {
            let b = *boxes.get(lo)?;
            return Some((t.leaf(b, Item { job: lo })?, b));
        }
        let mid = lo + (hi - lo) / 2;
        let (a, ba) = build(t, boxes, lo, mid)?;
        let (b, bb) = build(t, boxes, mid, hi)?;
        let bbox = ba.union(bb);
        Some((t.split(bbox, Item { job: lo }, [a, b])?, bbox))
    }
    if boxes.is_empty() {
        return None;
    }
    let mut t = SplitTree::with_capacity(2 * boxes.len());
    build(&mut t, boxes, 0, boxes.len())?;
    Some(t)
}

impl BranchSolver<Item, NoObject, 1> for Search<'_> {
    type Error = Halt;

    fn local_solve(
        &mut self,
        branch: &Branch<'_, Item, 1>,
        _found: &mut Accumulator<NoObject>,
        budget: &mut Budget,
    ) -> Result<Next, SolveError<Halt>> {
        let [node] = branch.nodes();
        let job = *self
            .patches
            .jobs
            .get(node.item().job)
            .ok_or(SolveError::Eval(Halt::Defect("a patch is missing")))?;
        self.search(&job, budget).map_err(SolveError::Eval)?;
        Ok(Next::Done)
    }

    fn may_contain(
        &mut self,
        branch: &Branch<'_, Item, 1>,
        _found: &Accumulator<NoObject>,
    ) -> Result<bool, SolveError<Halt>> {
        let [node] = branch.nodes();
        Ok(self.may_meet(node.bbox()))
    }

    fn split_choice(
        &self,
        _branch: &Branch<'_, Item, 1>,
        _found: &Accumulator<NoObject>,
    ) -> Result<Split, SolveError<Halt>> {
        Ok(Split {
            tree: 0,
            order: ChildOrder::Given,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// How many rings [`tall`] has.
    const ROWS: usize = 10_001;

    /// A square tube closed in u, of [`ROWS`] rings a millimetre apart along v.
    #[allow(clippy::unwrap_used)]
    fn tall() -> NurbsSurface<3> {
        let round = [[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0], [0.0, 0.0]];
        let points = (round.iter())
            .flat_map(|&[x, y]| (0..ROWS).map(move |i| [x, y, i as f64]))
            .collect();
        let mut up = vec![0.0];
        up.extend((0..ROWS).map(|i| i as f64 / (ROWS - 1) as f64));
        up.push(1.0);
        let around = vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0];
        let n = NurbsSurface::new(
            scx_nurbs::KnotVector::new(1, around).unwrap(),
            scx_nurbs::KnotVector::new(1, up).unwrap(),
            scx_nurbs_surface::Net::new(5, ROWS, points).unwrap(),
            None,
        );
        n.unwrap().with_period(ParamAxis::U).unwrap()
    }

    /// The bounds over a net's spans, of what a search's parts reach past its box and of a strip past
    /// a cut, are paid for by the spans they are over alone, a few at a time: one cell among
    /// thousands of knots costs one unit, and a stop ends a long range at the block it comes at.
    #[test]
    #[allow(clippy::unwrap_used)]
    fn spans_are_paid_for_as_they_are_read_and_no_others() {
        let n = tall();
        let all = (ROWS - 1) as u64;
        let (rows, blocks) = (ROWS.div_ceil(64) as u64, all.div_ceil(SPANS_AT_ONCE as u64));
        let cell = [(all - 1) as f64 + 0.25, (all - 1) as f64 + 0.75].map(|z| z / all as f64);
        // `last` the call a stop comes at: what came of it, the calls and the units paid
        let asked = |long: bool, strip: bool, last: u64| {
            let [v0, v1] = if long { [0.0, 1.0] } else { cell };
            let (mut calls, mut units) = (0, 0);
            let mut pay = |k: u64| {
                calls += 1;
                if calls == last {
                    return Err(());
                }
                units += k;
                Ok(())
            };
            let told = if strip {
                let se = Extent2d::from_bounds(0.5, v0, 1.0 + f64::EPSILON, v1).unwrap();
                seam_parts(&n, &se, 1e-6, &mut pay).map(|parts| parts.is_none())
            } else {
                let part = Extent2d::from_bounds(0.0, v0, 0.25, v1).unwrap();
                past_little(&n, &[part], [1e-15, 0.0], 1e-6, &mut pay)
            };
            (told, calls, units)
        };
        let never = u64::MAX;
        assert_eq!(asked(false, false, never), (Ok(true), 1, 1));
        assert_eq!(asked(true, false, never), (Ok(true), blocks, all));
        assert_eq!(asked(false, true, never), (Ok(true), rows + 1, rows + 1));
        assert_eq!(
            asked(true, true, never),
            (Ok(true), rows + blocks, rows + all)
        );
        let late = blocks / 2;
        let paid = (late - 1) * SPANS_AT_ONCE as u64;
        assert_eq!(asked(true, false, late), (Err(()), late, paid));
        assert_eq!(
            asked(true, true, rows + late),
            (Err(()), rows + late, rows + paid)
        );
    }

    /// The lengths that hold a run at its touch are paid for by the curve's spans, and end where the budget
    /// or the stop does: 32768 spans over 1.7e-5 mm, about their middle and about one end.
    #[test]
    #[allow(clippy::unwrap_used)]
    fn a_run_of_many_spans_is_measured_at_its_price() {
        const SPANS: usize = 32_768;
        let at = |i: usize| i as f64 / SPANS as f64;
        let mut knots = vec![0.0];
        knots.extend((0..=SPANS).map(at));
        knots.push(1.0);
        let points = (0..=SPANS)
            .map(|i| [0.5 + 1.7e-5 * at(i), 0.5, 0.0])
            .collect();
        let c = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let c = Curve::Nurbs(Arc::new(
            scx_nurbs::NurbsCurve::new(c, points, None).unwrap(),
        ));
        let flat = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]].map(|[x, y]| [x, y, 0.0]);
        let net = scx_nurbs_surface::Net::new(2, 2, points.to_vec()).unwrap();
        let n = NurbsSurface::new(flat(), flat(), net, None).unwrap();
        let (ce, hulls) = (
            Extent1d::new(0.0, 1.0).unwrap(),
            Hulls::of_net(&n, 0.0).unwrap(),
        );
        let asked = |t: f64, budget: &mut Budget, stop: &Stop| {
            let s = Search::new(&c, &ce, &n, &hulls, n.domain(), 1e-5, stop).unwrap();
            s.within_of(t, (0.0, 1.0), budget)
        };
        let free = Stop::new();
        let mut budget = Budget::new(4 * SPANS as u64);
        assert!(matches!(asked(0.5, &mut budget, &free), Ok(true)));
        assert!(budget.used() >= SPANS as u64);
        // the whole run is 1.7e-5 from its end
        assert!(matches!(asked(0.0, &mut budget, &free), Ok(false)));
        let few = &mut Budget::new(1000);
        assert!(matches!(asked(0.5, few, &free), Err(Halt::Exhausted(_))));
        free.set();
        let budget = &mut Budget::unlimited();
        assert!(matches!(asked(0.5, budget, &free), Err(Halt::Stopped)));
    }

    /// A square tube closed along `axis`, `cells` of its spans in the first `2^-42` of it, one span
    /// along the other direction.
    #[allow(clippy::unwrap_used)]
    fn dense_past_the_cut(axis: ParamAxis, cells: usize) -> NurbsSurface<3> {
        let d = 1024.0 * f64::EPSILON;
        let fine = (0..=cells).map(|i| i as f64 * d / cells as f64);
        let mut knots = vec![0.0];
        knots.extend(fine.clone().chain([0.25, 0.5, 0.75, 1.0, 1.0]));
        let round: Vec<[f64; 2]> = fine
            .map(|x| [x, 0.0])
            .chain([[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]])
            .collect();
        let long = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let short = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let (count, ends) = (round.len(), [0.0, 1.0]);
        let (ku, kv, net) = match axis {
            ParamAxis::U => {
                let points = (round.iter()).flat_map(|&[x, z]| ends.map(|y| [x, y, z]));
                let net = scx_nurbs_surface::Net::new(count, 2, points.collect());
                (long, short, net)
            }
            ParamAxis::V => {
                let points =
                    (ends.iter()).flat_map(|&y| round.iter().map(move |&[x, z]| [x, y, z]));
                let net = scx_nurbs_surface::Net::new(2, count, points.collect());
                (short, long, net)
            }
        };
        let n = NurbsSurface::new(ku, kv, net.unwrap(), None).unwrap();
        n.with_period(axis).unwrap()
    }

    /// A strip a few roundings past a cut that holds ten thousand spans is paid for a few at a time,
    /// along either parameter: a short budget ends it at the first block it does not hold, and a stop
    /// at the block it comes at. It is as little as the same strip of one span.
    #[test]
    #[allow(clippy::unwrap_used)]
    fn the_spans_of_a_strip_past_a_cut_are_paid_for_as_they_are_read() {
        let past = 1.0 + 1024.0 * f64::EPSILON;
        for axis in [ParamAxis::U, ParamAxis::V] {
            let se = match axis {
                ParamAxis::U => Extent2d::from_bounds(0.5, 0.0, past, 1.0),
                ParamAxis::V => Extent2d::from_bounds(0.0, 0.5, 1.0, past),
            }
            .unwrap();
            // the two end rows, then the strip
            for (cells, blocks) in [(1, 1), (10_000, 1_250)] {
                let n = dense_past_the_cut(axis, cells);
                let all = 1 + blocks;
                // `last` the call a stop comes at: what came of it, the calls and the units left
                let asked = |grant: u64, last: u64| {
                    let (stop, mut budget, mut calls) = (Stop::new(), Budget::new(grant), 0);
                    let mut pay = |units| {
                        assert!(units <= SPANS_AT_ONCE as u64, "{units} at once");
                        calls += 1;
                        if calls == last {
                            stop.set();
                        }
                        paid(&mut budget, &stop)(units)
                    };
                    let told = seam_parts(&n, &se, 1e-6, &mut pay).map(|parts| parts.is_none());
                    (told, calls)
                };
                let (units, never) = (1 + cells as u64, u64::MAX);
                assert_eq!(asked(units, never), (Ok(true), all), "{axis:?} {cells}");
                let (short, calls) = asked(units - 1, never);
                assert!(
                    matches!(short, Err(SurfaceError::Exhausted(_))),
                    "{short:?}"
                );
                assert_eq!(calls, all, "{axis:?} {cells}");
                for last in [2, 1 + blocks.div_ceil(2), all] {
                    assert_eq!(asked(units, last), (Err(SurfaceError::Stopped), last));
                }
            }
        }
    }

    /// A box that comes to a cut from above alone has the net's two end rows compared, and a search
    /// pays for them as it reads them: it ends at the block a stop comes at, however late, and at the
    /// first one a short budget does not hold. Paid for in full, rows that are the same leave the
    /// one part.
    #[test]
    #[allow(clippy::unwrap_used)]
    fn the_rows_at_a_cut_are_paid_for_as_they_are_read() {
        let n = tall();
        let se = Extent2d::from_bounds(1.0, 0.0, 1.25, 1.0).unwrap();
        let asked = ROWS.div_ceil(64) as u64;
        for last in [1, asked / 2, asked] {
            let (stop, mut budget, mut calls) = (Stop::new(), Budget::unlimited(), 0);
            let mut pay = |units| {
                calls += 1;
                if calls == last {
                    stop.set();
                }
                paid(&mut budget, &stop)(units)
            };
            let got = seam_parts(&n, &se, 1e-6, &mut pay);
            assert!(matches!(got, Err(SurfaceError::Stopped)));
            assert_eq!((calls, budget.used()), (last, last - 1));
        }
        let mut short = Budget::new(asked - 1);
        let got = seam_parts(&n, &se, 1e-6, &mut paid(&mut short, &Stop::new()));
        assert!(matches!(got, Err(SurfaceError::Exhausted(_))));
        let mut room = Budget::new(asked);
        let got = seam_parts(&n, &se, 1e-6, &mut paid(&mut room, &Stop::new()));
        let parts = got.unwrap().unwrap().parts;
        let home = Extent2d::from_bounds(0.0, 0.0, 0.25, 1.0).unwrap();
        assert_eq!((parts, room.used()), (vec![home], asked));
        // the search itself asks for them of its caller's budget, before anything else
        let s = Surface::Nurbs(Arc::new(n.clone()));
        let c = Curve::Line(scx_curve::Line::new(Point3::new(0.5, -1.0, 0.5), Vec3::Y).unwrap());
        let ce = Extent1d::new(0.0, 0.5).unwrap();
        let (mut few, stop) = (Budget::new(20), Stop::new());
        let res = Resolution::DEFAULT;
        let got = intersect(&c, &ce, &s, &n, &se, res, &mut few, &stop);
        assert!(matches!(got, Err(SurfaceError::Exhausted(_))), "{got:?}");
        assert_eq!(few.used(), 21);
    }

    /// `z = -|x| - x^2` over `[-1, 1]` by `y` in `[-1, 1]`, its ridge a knot as many times as the
    /// degree, `x` along u or, turned, along v; `more` knots between -0.9 and -0.5 on the other axis.
    fn ridge(turned: bool, more: usize) -> NurbsSurface<3> {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let across = KnotVector::new(2, vec![-1.0, -1.0, -1.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let mid = (0..more).map(|k| -0.9 + 0.4 * k as f64 / more as f64);
        let mut along = vec![-1.0, -1.0];
        along.extend(mid);
        along.extend([1.0, 1.0]);
        let ys = along[1..along.len() - 1].to_vec();
        let along = KnotVector::new(1, along).unwrap();
        let xz = [
            (-1.0, -2.0),
            (-0.5, -0.5),
            (0.0, 0.0),
            (0.5, -0.5),
            (1.0, -2.0),
        ];
        let at = |(x, z): (f64, f64), y: f64| if turned { [y, x, z] } else { [x, y, z] };
        let (points, rows, cols) = if turned {
            let p = ys.iter().flat_map(|&y| xz.map(|p| at(p, y))).collect();
            (p, ys.len(), 5)
        } else {
            let p = xz
                .iter()
                .flat_map(|&p| ys.iter().map(move |&y| at(p, y)))
                .collect();
            (p, 5, ys.len())
        };
        let net = Net::new(rows, cols, points).unwrap();
        let (u, v) = if turned {
            (along, across)
        } else {
            (across, along)
        };
        NurbsSurface::new(u, v, net, None).unwrap()
    }

    /// [`Search::comes_nearer`] at a ridge under a curve along it: up to the ridge from both sides the
    /// sheet comes nearer, and neither box is dropped; one cut off a side inside its patch is, as the
    /// next holds the nearer points. Either axis (PF11658, 1384F).
    #[test]
    fn no_box_that_ends_at_a_ridge_is_dropped_towards_it() {
        let (stop, i) = (Stop::new(), Ivl::new);
        for turned in [false, true] {
            let n = ridge(turned, 0);
            let hulls = Hulls::of_net(&n, 0.0).unwrap();
            let d = if turned { Vec3::X } else { Vec3::Y };
            let c = Curve::Line(scx_curve::Line::new(Point3::new(0.0, 0.0, 5e-3), d).unwrap());
            let ce = Extent1d::new(-1.0, 1.0).unwrap();
            let s = Search::new(&c, &ce, &n, &hulls, n.domain(), 1e-2, &stop).unwrap();
            let y = i(0.25, 0.375);
            let turn = |x: Ivl| if turned { [y, x] } else { [x, y] };
            let ask = |x: Ivl| {
                let [u, v] = turn(x);
                let held = |j: &&Job| within(&[u, v], &j.clip);
                let job = s.patches.jobs.iter().find(held).unwrap();
                assert!(s.on_its_span(job, [u, v]));
                s.comes_nearer(job, &[u, v, y])
            };
            assert!(!ask(i(-0.0625, 0.0)) && !ask(i(0.0, 0.0625)), "{turned}");
            assert!(ask(i(-0.125, -0.0625)) && ask(i(0.0625, 0.125)), "{turned}");
            assert!(ask(i(-0.0625, -0.03125)), "{turned}");
        }
    }

    /// A clip that ends a rounding past the ridge has one patch there, continued: a box that reaches
    /// over the ridge is off the span it was read on, and neither reading at the floor is asked of it.
    #[test]
    fn a_box_over_the_ridge_in_a_sliver_is_off_its_span() {
        let (stop, i) = (Stop::new(), Ivl::new);
        for turned in [false, true] {
            let n = ridge(turned, 0);
            let hulls = Hulls::of_net(&n, 0.0).unwrap();
            let d = if turned { Vec3::X } else { Vec3::Y };
            let c = Curve::Line(scx_curve::Line::new(Point3::new(0.0, 0.0, 5e-3), d).unwrap());
            let ce = Extent1d::new(-1.0, 1.0).unwrap();
            let over = 1e-15;
            let clip = if turned {
                Extent2d::from_bounds(-1.0, -1.0, 1.0, over)
            } else {
                Extent2d::from_bounds(-1.0, -1.0, over, 1.0)
            };
            let s = Search::new(&c, &ce, &n, &hulls, clip.unwrap(), 1e-2, &stop).unwrap();
            let [job] = s.patches.jobs.as_slice() else {
                panic!("{:?}", s.patches.jobs);
            };
            let y = i(0.25, 0.375);
            let turn = |x: Ivl| if turned { [y, x] } else { [x, y] };
            let [u, v] = turn(i(-0.0625, 0.5 * over));
            // read on the continued piece it comes nearer past the ridge, where the sheet falls away
            assert!(s.comes_nearer(job, &[u, v, y]) && !s.on_its_span(job, [u, v]));
            assert!(s.on_its_span(job, turn(i(-0.0625, 0.0))));
            let [u, v] = turn(i(-0.0625, 0.0));
            assert!(!s.comes_nearer(job, &[u, v, y]));
        }
    }

    /// The knots at a parameter are found among many: at the ends, at a crease, at a simple knot of the
    /// other degree and between knots, on the axis asked alone.
    #[test]
    fn a_crease_is_found_among_a_thousand_knots() {
        let stop = Stop::new();
        for turned in [false, true] {
            let n = ridge(turned, 1000);
            let hulls = Hulls::of_net(&n, 0.0).unwrap();
            let c =
                Curve::Line(scx_curve::Line::new(Point3::new(0.0, 0.0, 5e-3), Vec3::Z).unwrap());
            let ce = Extent1d::new(-1.0, 1.0).unwrap();
            let s = Search::new(&c, &ce, &n, &hulls, n.domain(), 1e-2, &stop).unwrap();
            let [long, short] = if turned {
                [ParamAxis::U, ParamAxis::V]
            } else {
                [ParamAxis::V, ParamAxis::U]
            };
            let last = n.knots(long)[1001];
            assert!(s.creases_at(short, 0.0) && !s.creases_at(short, 1e-300));
            assert!(s.creases_at(short, 1.0) && s.creases_at(short, -1.0));
            assert!(s.creases_at(long, -0.9) && s.creases_at(long, last));
            assert!(!s.creases_at(long, 0.0) && !s.creases_at(long, last.next_up()));
            assert!(!s.creases_at(long, 0.9) && !s.creases_at(long, 2.0));
        }
    }

    /// The boxes read on past the floor are counted over a call's searches, not in each: the second
    /// search of one [`Floor`] has what the first left it, and with nothing left it ends at its first
    /// such box (PF10217's corner, a leg to a wrap's narrow end).
    #[test]
    fn a_calls_searches_share_the_boxes_past_the_floor() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_nurbs_surface::Net;
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let far = [-0.015, 0.0, 5.0];
        let rows = vec![
            [0.0, 0.0, 5.0],
            [-0.0075, -0.0075, 5.0],
            far,
            [0.0, -5.0, 0.0],
            [-5.0, -5.0, 0.0],
            [-5.0, 0.0, 0.0],
        ];
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let weights = Net::new(2, 3, vec![1.0, w, 1.0, 1.0, w, 1.0]).unwrap();
        let n = NurbsSurface::new(u, v, Net::new(2, 3, rows).unwrap(), Some(weights)).unwrap();
        let s = Surface::from(n.clone());
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let leg = vec![[0.0; 3], far];
        let c = Curve::Nurbs(Arc::new(NurbsCurve::new(k, leg, None).unwrap()));
        let ce = Extent1d::new(0.0, 1.0).unwrap();
        let stop = Stop::new();
        let run = |floor: &mut Floor| {
            let mut budget = Budget::new(2_000_000);
            let clip = (n.domain(), [false; 2]);
            let got = searched(&c, &ce, &s, &n, clip, 0.01, floor, None, &mut budget, &stop);
            assert!(matches!(got, Err(SurfaceError::Undecided { .. })));
            budget.used()
        };
        let mut floor = Floor::new(0.01);
        let first = run(&mut floor);
        assert_eq!(floor.left, 0);
        let second = run(&mut floor);
        assert_eq!(floor.left, 0);
        assert!(second < first, "{first} {second}");
        // part of it spent before: only the rest is read
        let mut floor = Floor {
            left: FINE_BOXES / 2,
            ..Floor::new(0.01)
        };
        let half = run(&mut floor);
        assert!(second < half && half < first, "{second} {half} {first}");
    }

    /// A foot box proved over a box wider than `y` answers only inside `y` (rf2 ruling
    /// condition 3, [`Search::foot_at`]'s hull box): met with `y` where it overlaps, refused
    /// where it lies outside.
    #[test]
    fn a_foot_proved_over_a_wider_box_never_answers_outside_y() {
        let y = [Ivl::new(0.0, 1.0), Ivl::new(2.0, 3.0)];
        let inside = [Ivl::new(0.25, 0.5), Ivl::new(2.5, 2.75)];
        assert_eq!(held_in(inside, y), Some(inside));
        let across = [Ivl::new(0.75, 1.5), Ivl::new(1.5, 2.25)];
        assert_eq!(
            held_in(across, y),
            Some([Ivl::new(0.75, 1.0), Ivl::new(2.0, 2.25)])
        );
        let outside = [Ivl::new(1.25, 1.5), Ivl::new(2.5, 2.75)];
        assert_eq!(held_in(outside, y), None);
        let below = [Ivl::new(0.25, 0.5), Ivl::new(1.0, 1.5)];
        assert_eq!(held_in(below, y), None);
    }

    /// A [`Memo`] gives the value it kept for a key without asking again, a new key's value
    /// asked afresh, and keeps no more than [`MEMO_CAP`] values: past it the memo is emptied
    /// and starts again, and what it gives is still the function's (row PF4169).
    #[test]
    fn a_memo_gives_what_it_kept_and_stays_within_its_cap() {
        let memo: Memo<2, f64> = Memo::default();
        let asked = core::sync::atomic::AtomicUsize::new(0);
        let f = |x: f64| {
            asked.fetch_add(1, core::sync::atomic::Ordering::Relaxed);
            x * x
        };
        let key = |x: f64| [x.to_bits(), 7];
        assert_eq!(memo.get_or(key(3.0), || f(3.0)), 9.0);
        assert_eq!(memo.get_or(key(3.0), || f(3.0)), 9.0);
        assert_eq!(
            asked.load(core::sync::atomic::Ordering::Relaxed),
            1,
            "a kept value is not asked again"
        );
        // the bits are the key: -0.0 is another key than 0.0
        assert_eq!(memo.get_or(key(-0.0), || f(-0.0)), 0.0);
        assert_eq!(memo.get_or(key(0.0), || f(0.0)), 0.0);
        assert_eq!(asked.load(core::sync::atomic::Ordering::Relaxed), 3);
        for k in 0..MEMO_CAP + 10 {
            let x = k as f64 + 0.5;
            assert_eq!(memo.get_or(key(x), || f(x)), x * x);
            assert!(memo.kept.lock().unwrap().len() <= MEMO_CAP);
        }
        assert_eq!(
            asked.load(core::sync::atomic::Ordering::Relaxed),
            3 + MEMO_CAP + 10
        );
    }

    /// A closed net about `z`, 10 tall: a square of side 10 about the axis with rounded
    /// corners, as eight quadratic spans in `u` from `(5, 2)` round to it again, the
    /// span `[7, 8]` the right side from `(5, -2)` to the cut at `(5, 2)`; straight in `v`, up
    /// it. Closed across `u`'s ends, so periodic there.
    fn barrel() -> NurbsSurface<3> {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        const SECTION: [[f64; 2]; 16] = [
            [5.0, 2.0],
            [5.0, 5.0],
            [2.0, 5.0],
            [0.0, 5.0],
            [-2.0, 5.0],
            [-5.0, 5.0],
            [-5.0, 2.0],
            [-5.0, 0.0],
            [-5.0, -2.0],
            [-5.0, -5.0],
            [-2.0, -5.0],
            [0.0, -5.0],
            [2.0, -5.0],
            [5.0, -5.0],
            [5.0, -2.0],
            [5.0, 0.0],
        ];
        let inner = (1..8).flat_map(|k| [f64::from(k); 2]);
        let u = [0.0; 3].into_iter().chain(inner).chain([8.0; 3]);
        let u = KnotVector::new(2, u.collect()).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = (0..=16)
            .flat_map(|k| {
                let [x, y] = SECTION[k % 16];
                [[x, y, 0.0], [x, y, 10.0]]
            })
            .collect();
        NurbsSurface::new(u, v, Net::new(17, 2, points).unwrap(), None)
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap()
    }

    /// A tube of flat walls, its first `(u, lean u + v, 0)` from the seam at `u = 0`: a face that ends there,
    /// and a line that comes in over that side and nearer to it, `d` a step. A foot found by Newton and cut
    /// back to the side of the leaning wall is not the nearest point on it, and its distance grows
    /// where the true one still falls: the line's end is proved farther than its nearest place only
    /// where it is (row `PF9162`).
    #[test]
    fn an_end_the_distance_still_falls_to_is_not_farther() {
        use scx_curve::Line;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        const D: f64 = 2.5e-6;
        let ring = [
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 1.0],
            [0.0, 1.0],
            [-1.0, 1.0],
            [-1.0, 0.0],
            [0.0, 0.0],
        ];
        let step = 2.0_f64.sqrt() * D;
        let stop = Stop::new();
        let clip = Extent2d::from_bounds(0.0, 0.0, 0.9, 1.0).unwrap();
        let ce = Extent1d::new(-10.0 * D, 10.0 * D).unwrap();
        // how far the run goes, in steps, and whether its far end is farther than its nearest place
        for (lean, far, farther) in [
            (1.0, 0.5, false),
            (0.0, 0.5, false),
            (1.0, 2.0, true),
            (0.0, 2.0, true),
        ] {
            let points = (ring.iter())
                .flat_map(|&[x, z]| [0.0, 1.0].map(|v| [x, lean * x + v, z]))
                .collect();
            let u = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 6.0];
            let u = KnotVector::new(1, u.to_vec()).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let n = NurbsSurface::new(u, v, Net::new(7, 2, points).unwrap(), None).unwrap();
            let hulls = Hulls::of_net(&n, 0.0).unwrap();
            for back in [1.0, -1.0] {
                let way = Vec3::new(-back, 0.0, -back);
                let c = Curve::Line(Line::new(Point3::new(-D, 0.5, 2.6 * D), way).unwrap());
                let s = Search::new(&c, &ce, &n, &hulls, clip, 4.0 * D, &stop).unwrap();
                let end = back * far * step;
                let budget = &mut Budget::unlimited();
                let (t, uv) = s
                    .nearest_in(end.min(0.0), end.max(0.0), [0.0, 0.5], budget)
                    .unwrap()
                    .unwrap();
                let hit = s
                    .point_hit(t, Point2::new(uv[0], uv[1]), Contact::Tangent)
                    .unwrap();
                let what = format!("{lean} {far} {back}: {hit:?}");
                let used = budget.used();
                assert_eq!(s.farther_at(end, &hit, budget).unwrap(), farther, "{what}");
                assert!(budget.used() > used, "{what}");
                let spent = s.farther_at(end, &hit, &mut Budget::new(0));
                assert!(matches!(spent, Err(Halt::Exhausted(_))), "{what}");
                let halted = Stop::new();
                halted.set();
                let s = Search::new(&c, &ce, &n, &hulls, clip, 4.0 * D, &halted).unwrap();
                let stopped = s.farther_at(end, &hit, &mut Budget::unlimited());
                assert!(matches!(stopped, Err(Halt::Stopped)), "{what}");
            }
        }
    }

    /// Two parts of a face over a seam each told one end of an edge along the seam (row `PF11683`), the
    /// wall a square prism and the seam its corner, or a line down one of its flat sides. Told as one
    /// run where the edge is within `tol` of the face all the way; not where it bows out farther in the
    /// middle, however little, or leaves in one narrow place anywhere between two ends that both lie on
    /// the seam: the ends say nothing of the way between them, and the call stays undecided.
    #[test]
    fn two_ends_along_a_seam_are_a_run_only_where_the_curve_stays() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_nurbs_surface::Net;

        const TOL: f64 = 1e-6;
        let prism = |[a, b]: [[f64; 2]; 2]| {
            let ring = [[1.0, 0.0], a, [-1.0, 0.0], b, [1.0, 0.0]];
            let points = ring.iter().flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 5.0]]);
            let around = vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0];
            let n = NurbsSurface::new(
                KnotVector::new(1, around).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(5, 2, points.collect()).unwrap(),
                None,
            );
            n.unwrap().with_period(ParamAxis::U).unwrap()
        };
        let corner = prism([[0.0, 1.0], [0.0, -1.0]]);
        let flat = prism([[1.0, 1.0], [1.0, -1.0]]);
        let extent = |u0, u1| Extent2d::from_bounds(u0, 0.0, u1, 0.4).unwrap();
        let (face, parts) = (extent(-0.25, 0.25), [extent(0.75, 1.0), extent(0.0, 0.25)]);
        // up the seam from z = 1, off the face's top z = 2 at t = 0.5; out by `out` at `at`, the
        // points `wide` to both sides of it on the seam
        let ask = |n: &NurbsSurface<3>, at: f64, wide: f64, out: f64| {
            let s = Surface::Nurbs(Arc::new(n.clone()));
            let ts = [0.0, at - wide, at, at + wide, 1.0];
            let points = ts.map(|t| [1.0 + if t == at { out } else { 0.0 }, 0.0, 1.0 + 2.0 * t]);
            let knots = [&ts[..1], &ts, &ts[4..]].concat();
            let c = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None);
            let c = Curve::Nurbs(Arc::new(c.unwrap()));
            let touch = |k, t: f64, uv| {
                let (point, contact) = (c.point(t), Contact::Tangent);
                let hit = CurveSurfaceHit::Point {
                    t,
                    uv,
                    point,
                    contact,
                };
                (k, hit, Some(uv))
            };
            let found = vec![
                touch(0, 0.0, Point2::new(1.0, 0.2)),
                touch(1, 0.5, Point2::new(0.0, 0.4)),
            ];
            across_parts(
                &c,
                &Extent1d::new(0.0, 1.0).unwrap(),
                (&s, n),
                (&face, &parts, [true, false]),
                found,
                TOL,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        };
        let run = Extent1d::new(0.0, 0.5).unwrap();
        for (n, down_a_side) in [(&corner, false), (&flat, true)] {
            for (at, wide) in [(0.25, 0.2), (0.25, 1e-3), (0.1, 1e-5), (0.4371, 1e-6)] {
                // near the tolerance the proof may end undecided: at the corner, and where the bow is
                // too narrow for the halvings
                let near = if down_a_side && wide > 1e-6 {
                    0.99
                } else {
                    0.5
                };
                for out in [0.0, 0.5 * TOL, near * TOL] {
                    let told = ask(n, at, wide, out);
                    assert!(
                        matches!(told.as_deref(), Ok([CurveSurfaceHit::Overlap { t }]) if *t == run),
                        "{at} {wide} {out:e}: {told:?}"
                    );
                }
                for out in [1.001 * TOL, 1.01 * TOL, 1.5 * TOL, 3.0 * TOL, 1e-3] {
                    let told = ask(n, at, wide, out);
                    assert!(
                        matches!(told, Err(SurfaceError::Undecided { .. })),
                        "{at} {wide} {out:e}: {told:?}"
                    );
                }
            }
        }
    }

    /// Touches told at the cuts of a net closed both ways are shown only by the parts on both sides of
    /// one cut: not by two on the same side of it, nor by any at the corner where four parts meet.
    /// A crossing told there is the contact, in whatever order it comes.
    #[test]
    fn touches_at_two_cuts_are_shown_by_opposite_sides_alone() {
        use scx_curve::Line;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let tube = [[5.0, 0.0], [4.0, 1.0], [3.0, 0.0], [4.0, -1.0], [5.0, 0.0]];
        let around = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
        let points = (around.iter())
            .flat_map(|&[x, y]| tube.map(|[r, z]| [r * x, r * y, z]))
            .collect();
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let n = NurbsSurface::new(knots(), knots(), Net::new(5, 5, points).unwrap(), None).unwrap();
        let s = Surface::from(n.clone());
        let part = |u: f64, v: f64| Extent2d::from_bounds(u, v, u + 1.0, v + 1.0).unwrap();
        // low and high in `u`, each low and high in `v`
        let parts = [
            part(0.0, 0.0),
            part(0.0, 3.0),
            part(3.0, 0.0),
            part(3.0, 3.0),
        ];
        let ce = Extent1d::new(-1.0, 1.0).unwrap();
        let ask = |told: &[(usize, [f64; 2], Contact)]| {
            let at = told[0].1;
            let q = n.jet::<0>(at, [Approach::Above; 2]).unwrap();
            let q: [f64; 3] = q.get(0, 0).unwrap();
            let point = Point3::new(q[0], q[1], q[2]);
            let c = Curve::Line(Line::new(point, Vec3::new(0.0, 1.0, 0.0)).unwrap());
            let found = (told.iter())
                .map(|&(k, [u, v], contact)| {
                    let uv = Point2::new(u, v);
                    let hit = CurveSurfaceHit::Point {
                        t: 0.0,
                        uv,
                        point,
                        contact,
                    };
                    (k, hit, Some(uv))
                })
                .collect();
            let budget = &mut Budget::unlimited();
            let told = across_parts(
                &c,
                &ce,
                (&s, &n),
                (&n.domain(), &parts, [true; 2]),
                found,
                1e-6,
                budget,
                &Stop::new(),
            );
            told.map(|hits| {
                (hits.iter())
                    .map(|h| match h {
                        CurveSurfaceHit::Point { contact, .. } => *contact,
                        CurveSurfaceHit::Overlap { .. } => panic!("{h:?}"),
                    })
                    .collect::<Vec<_>>()
            })
        };
        let undecided = |told: &[_]| matches!(ask(told), Err(SurfaceError::Undecided { .. }));
        let touch = Contact::Tangent;
        let (low, high) = ((0, [0.0, 0.5], touch), (2, [4.0, 0.5], touch));
        assert_eq!(ask(&[low, high]).unwrap(), [touch]);
        assert_eq!(
            ask(&[(0, [0.5, 0.0], touch), (1, [0.5, 4.0], touch)]).unwrap(),
            [touch]
        );
        assert!(undecided(&[low]));
        // the same side of the cut in `u`, a hair to each side of the one in `v`
        let e = 1e-9;
        assert!(undecided(&[
            (0, [0.0, e], touch),
            (1, [0.0, 4.0 - e], touch)
        ]));
        // opposite sides, but of two strips
        assert!(undecided(&[
            (0, [0.0, e], touch),
            (3, [4.0, 4.0 - e], touch)
        ]));
        let corner = [
            (0, [0.0, 0.0], touch),
            (1, [0.0, 4.0], touch),
            (2, [4.0, 0.0], touch),
            (3, [4.0, 4.0], touch),
        ];
        for k in 1..=4 {
            assert!(undecided(&corner[..k]), "{k}");
        }
        let crossing = (3, [4.0, 4.0 - e], Contact::Crossing);
        for k in 0..=2 {
            let mut told = vec![(0, [0.0, e], touch), (2, [4.0, e], touch)];
            told.insert(k, crossing);
            assert_eq!(ask(&told).unwrap(), [Contact::Crossing], "{k}");
        }
    }

    /// A run that ends at the curve's end without a crossing is hit there only at a foot proved
    /// about that end and measured near it (PF6533). The line stands `1e-9` off the patch
    /// `z = 0` at its end and leaves it at `45` degrees. Its stretch is given by hand, whichever
    /// end it is: with the end's own foot box the hit is that foot, never the stretch's `uv`,
    /// which lies `0.25` along the patch; with no box, or one whose middle is farther than
    /// `tol` from the end (another branch's, or a stalled search's), the search is undecided
    /// at that end.
    #[test]
    fn an_end_with_no_proved_foot_near_it_is_undecided() {
        use scx_curve::Line;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ];
        let n = NurbsSurface::new(k(), k(), Net::new(2, 2, net).unwrap(), None).unwrap();
        let hulls = Hulls::of_net(&n, 0.0).unwrap();
        let clip = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let (tol, stop) = (Resolution::default().zone().mm(), Stop::new());
        let ce = Extent1d::new(0.0, 0.25).unwrap();
        let end = Point3::new(0.5, 0.5, 1e-9);
        let d = Vec3::new(1.0, 0.0, 1.0);
        let from_end = Curve::Line(Line::new(end, d).unwrap());
        let to_end = Curve::Line(Line::new(end + d * 0.25, -d).unwrap());
        let about = |u: f64| [Ivl::new(u - 1e-12, u + 1e-12), Ivl::new(0.5, 0.5)];
        for (c, at, at_lo) in [(&from_end, 0.0, true), (&to_end, 0.25, false)] {
            let read = |foot: Option<f64>| {
                let mut s = Search::new(c, &ce, &n, &hulls, clip, tol, &stop).unwrap();
                let (lo, hi) = if at_lo {
                    (0.0, 1e-5)
                } else {
                    (0.25 - 1e-5, 0.25)
                };
                s.stretches.push(Stretch {
                    lo,
                    hi,
                    turning: false,
                    near: 1e-9,
                    at: 0.5 * (lo + hi),
                    uv: Point2::new(0.75, 0.5),
                    feet: Feet::Inside,
                    crease: None,
                    foot: None,
                    sheet: None,
                    // The other end's box is right: it must not stand in for this one's.
                    ends: foot.map(|u| {
                        let (this, other) = (about(u), about(0.5));
                        if at_lo { [this, other] } else { [other, this] }
                    }),
                    held: [false; 2],
                    left: [None; 2],
                });
                s.answer(&mut Budget::unlimited())
            };
            let hits = read(Some(0.5)).unwrap_or_else(|_| panic!("end {at}: undecided"));
            let [CurveSurfaceHit::Point { t, uv, .. }] = hits.as_slice() else {
                panic!("end {at}: {hits:?}");
            };
            assert_eq!(*t, at);
            assert!((*uv - Point2::new(0.5, 0.5)).length() <= 1e-12, "{hits:?}");
            // 2 tol along the patch is too far; no box at all is no proof
            for foot in [Some(0.75), Some(0.5 + 2.0 * tol), None] {
                let got = read(foot);
                assert!(
                    matches!(got, Err(Halt::Undecided(t)) if t == at),
                    "end {at}, foot {foot:?}: not undecided there"
                );
            }
        }
    }

    /// An overlap's end no `delta` holds is measured where it stands (review of row PF2812): a
    /// line leaving the patch `z = 0`, with a stretch given by hand whose enclosures left its
    /// outer end open, ends there where the line is within a 64th past `tol`, and where it is
    /// farther at the last place that is, not at the stretch's end. Before, it ended at the
    /// stretch's end however far. A stretch near the patch nowhere is undecided.
    #[test]
    fn an_overlap_whose_end_is_not_near_ends_where_it_is() {
        use scx_curve::Line;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ];
        let n = NurbsSurface::new(k(), k(), Net::new(2, 2, net).unwrap(), None).unwrap();
        let hulls = Hulls::of_net(&n, 0.0).unwrap();
        let clip = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let (tol, stop) = (Resolution::default().zone().mm(), Stop::new());
        let ce = Extent1d::new(0.0, 1.0).unwrap();
        let answer = |h: f64, rise: f64, (lo, hi): (f64, f64)| {
            let line = Line::new(Point3::new(0.0, 0.5, h), Vec3::new(1.0, 0.0, rise));
            let c = Curve::Line(line.unwrap());
            let mut s = Search::new(&c, &ce, &n, &hulls, clip, tol, &stop).unwrap();
            s.stretches.push(Stretch {
                lo,
                hi,
                turning: false,
                near: 0.0,
                at: 0.5,
                uv: Point2::new(0.4, 0.5),
                feet: Feet::OnSide,
                crease: None,
                foot: None,
                sheet: None,
                ends: None,
                held: [false; 2],
                left: [None; 2],
            });
            s.answer(&mut Budget::unlimited())
        };
        for (off, moved) in [(1.0, false), (1.015, false), (1.016, true), (600.0, true)] {
            for at_lo in [false, true] {
                // `off` tolerances over the patch at the stretch's outer end, none at the other
                let rise = off * tol / 0.25;
                let got = if at_lo {
                    answer(0.75 * rise, -rise, (0.5, 0.75))
                } else {
                    answer(-0.25 * rise, rise, (0.25, 0.5))
                };
                let Ok([CurveSurfaceHit::Overlap { t }]) = got.as_deref() else {
                    panic!("{off} off, low {at_lo}: {got:?}");
                };
                let (outer, inner, from) = if at_lo {
                    (t.min(), t.max(), 0.75)
                } else {
                    (t.max(), t.min(), 0.25)
                };
                assert_eq!(inner, from, "{off} off, low {at_lo}");
                assert_eq!(outer != 0.5, moved, "{off} off, low {at_lo}");
                let away = (outer - from).abs() * rise / tol;
                assert!(away <= 1.0 + 1.0 / 64.0, "{away} off at {outer}");
                assert!(!moved || away > 1.0, "{away} off at {outer}, moved too far");
            }
        }
        // on the patch at its far side alone, at least 1.1 tolerances over it on the stretch
        let far = answer(2.2 * tol, -2.2 * tol, (0.25, 0.5));
        assert!(matches!(far, Err(Halt::Undecided(_))), "{far:?}");
    }

    /// The flat patch `z = 0` over `[lo, hi]` squared, its parameters `0` to `1`.
    fn flat(lo: f64, hi: f64) -> NurbsSurface<3> {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = [[lo, lo], [lo, hi], [hi, lo], [hi, hi]].map(|[x, y]| [x, y, 0.0]);
        NurbsSurface::new(k(), k(), Net::new(2, 2, net.to_vec()).unwrap(), None).unwrap()
    }

    /// The answer for `c` over `ce` on `n`, a flat patch, from stretches and crossings given by
    /// hand: the overlaps' `t`, then the points' `t`.
    fn read_by_hand(
        c: &Curve,
        ce: Extent1d,
        n: &NurbsSurface<3>,
        stretches: &[(f64, f64)],
        roots: &[(f64, [f64; 2])],
    ) -> (Vec<Extent1d>, Vec<f64>) {
        let hulls = Hulls::of_net(n, 0.0).unwrap();
        let clip = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let (tol, stop) = (Resolution::default().zone().mm(), Stop::new());
        let mut s = Search::new(c, &ce, n, &hulls, clip, tol, &stop).unwrap();
        for &(lo, hi) in stretches {
            s.stretches.push(Stretch {
                lo,
                hi,
                turning: true,
                near: 0.0,
                at: 0.5 * (lo + hi),
                uv: Point2::new(0.5, 0.5),
                feet: Feet::Past,
                crease: None,
                foot: None,
                sheet: None,
                ends: None,
                held: [false; 2],
                left: [None; 2],
            });
        }
        for &(t, [u, v]) in roots {
            let uv = Point2::new(u, v);
            s.roots.push(Root { t, uv });
        }
        let hits = s.answer(&mut Budget::unlimited()).unwrap();
        let (mut overlaps, mut points) = (Vec::new(), Vec::new());
        for h in hits {
            match h {
                CurveSurfaceHit::Overlap { t } => overlaps.push(t),
                CurveSurfaceHit::Point { t, .. } => points.push(t),
            }
        }
        (overlaps, points)
    }

    /// A crossing takes part in an overlap only where it is one of its run's and the overlap
    /// holds it (review of row PF2812): the curve `(t / 8, 0, tol t (7 - t))` with a stretch
    /// `[6, 7]` given by hand ends where it is proved near the patch, and stays there with the
    /// crossing at `t = 0`, which is a hit of its own. A crossing between the stretch's own end
    /// and the one moved in, with no foot near the curve, moves nothing and is a hit too.
    /// Before, the one at `t = 0` was read at `2 pi`, 4.5 tolerances off the patch, and the
    /// overlap began there.
    #[test]
    fn a_crossing_an_overlap_does_not_hold_is_a_hit_of_its_own() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let tol = Resolution::default().zone().mm();
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 7.0, 7.0, 7.0]).unwrap();
        let poles = vec![[0.0; 3], [0.4375, 0.0, 24.5 * tol], [0.875, 0.0, 0.0]];
        let c = Curve::Nurbs(NurbsCurve::new(k, poles, None).unwrap().into());
        let ce = Extent1d::new(0.0, 7.0).unwrap();
        let n = flat(0.0, 1.0);
        let read = |roots: &[(f64, [f64; 2])]| read_by_hand(&c, ce, &n, &[(6.0, 7.0)], roots);
        let (alone, none) = read(&[]);
        let [t] = alone[..] else {
            panic!("{alone:?}");
        };
        assert!(none.is_empty());
        assert_eq!(t.max(), 7.0);
        let off = c.point(t.min()).z / tol;
        assert!(off > 1.0 && off <= 1.0 + 1.0 / 64.0, "{off} off");
        for (at, uv) in [(0.0, [0.0, 0.0]), (6.25, [0.0, 0.0])] {
            assert_eq!(read(&[(at, uv)]), (vec![t], vec![at]), "crossing at {at}");
        }
        // one the overlap holds is part of it
        assert_eq!(read(&[(7.0, [0.875, 0.0])]), (vec![t], vec![]));
    }

    /// A run round the whole of a circle, and one read across the start of its turn, end where
    /// the circle is proved within a 64th past the tolerance at the very `t` given (review of
    /// row PF2812), at radius `1` and `1e6`. In the patch the whole turn stays whole. Leaning, so
    /// that it lies on the patch half a turn from its start and is `1.2` tolerances over it there,
    /// it ends on both sides of the start, not at it. A run over the start is read a turn on, its
    /// crossings with it; a crossing elsewhere on the circle is a hit of its own.
    #[test]
    fn a_turn_s_overlap_ends_where_the_circle_is_near() {
        use scx_curve::Circle;
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        let tol = Resolution::default().zone().mm();
        let ce = Extent1d::new(0.0, TAU).unwrap();
        for r in [1.0, 1e6] {
            let n = flat(-2.0 * r, 2.0 * r);
            // its height over the patch, in tolerances: `up + x cos t + y sin t`
            let circle = |up: f64, x: f64, y: f64| -> Curve {
                let [a, b] = [x, y].map(|h| h * tol / r);
                let (o, z) = (Point3::new(0.0, 0.0, up * tol), Vec3::new(-a, -b, 1.0));
                let f = Frame::new(o, z, Vec3::new(1.0, 0.0, a)).unwrap();
                Circle::new(f, Length::from_mm(r), Sense::Forward)
                    .unwrap()
                    .into()
            };
            let off = |c: &Curve, t: f64| c.point(t).z.abs() / tol;
            let is_edge = |x: f64| x > 0.99 && x <= 1.0 + 1.0 / 64.0 + 1e-6;
            let half = 0.5 * TAU;

            // the stretches stop a rounding short of the start, as the search may leave them
            let turn = [(4e-14, half), (half, TAU - 4e-14)];
            for (top, stays) in [(0.0, true), (1.015, true), (1.2, false)] {
                let c = circle(0.5 * top, 0.5 * top, 0.0);
                let (overlaps, points) = read_by_hand(&c, ce, &n, &turn, &[(half, [0.25, 0.5])]);
                let [t] = overlaps[..] else {
                    panic!("r {r}, {top}: {overlaps:?}");
                };
                assert!(points.is_empty(), "r {r}, {top}: {points:?}");
                if stays {
                    assert_eq!((t.min(), t.max()), (0.0, TAU), "r {r}, {top}");
                } else {
                    assert!(t.min() < 1.0 && t.max() > TAU - 1.0, "r {r}: {t:?}");
                    let ends = [t.min(), t.max()].map(|t| off(&c, t));
                    assert!(ends.into_iter().all(is_edge), "r {r}: {ends:?}");
                }
            }

            let across = [(0.0, 0.5), (6.0, TAU)];
            let foot = |t: f64| [0.5 + 0.25 * fmath::cos(t), 0.5 + 0.25 * fmath::sin(t)];
            let roots = [0.0, 3.0].map(|t| (t, foot(t)));
            for (lean, stays) in [(0.0, true), (6.0, false)] {
                let c = circle(0.0, 0.0, lean);
                let (overlaps, points) = read_by_hand(&c, ce, &n, &across, &roots);
                let [t] = overlaps[..] else {
                    panic!("r {r}, lean {lean}: {overlaps:?}");
                };
                assert_eq!(points, [3.0], "r {r}, lean {lean}");
                if stays {
                    assert_eq!((t.min(), t.max()), (6.0, 0.5 + TAU), "r {r}");
                } else {
                    assert!(t.contains_value(TAU, 0.0), "r {r}: {t:?}");
                    let ends = [t.min(), t.max()].map(|t| off(&c, t));
                    assert!(ends.into_iter().all(is_edge), "r {r}: {ends:?}");
                }
            }
        }
    }

    /// An end is hit where it is proved within the tolerance of the surface at the hit's own
    /// uv, exactly the tolerance included, and never where it is farther (PF6533): the plane
    /// patch `z = h` over the unit square moved by `(h, h)`, and a line whose low or high end
    /// stands over its middle, one tolerance up, then one ulp of its height more. The uv is
    /// the foot itself each time. Moved by 1024 the enclosures of the two points are wider
    /// than the ulp: they leave both heights open, so only the exact comparison tells them
    /// apart.
    #[test]
    fn an_end_is_hit_one_tolerance_off_and_not_an_ulp_more() {
        use scx_curve::Line;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let short = fmath::powi(2.0, -20);
        for (h, tol) in [
            (0.0, Resolution::default().zone().mm()),
            (0.0, short),
            (1024.0, short),
        ] {
            let net = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]]
                .map(|[x, y]| [h + x, h + y, h])
                .to_vec();
            let n = NurbsSurface::new(k(), k(), Net::new(2, 2, net).unwrap(), None).unwrap();
            let hulls = Hulls::of_net(&n, 0.0).unwrap();
            let clip = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            let ce = Extent1d::new(0.0, 0.25).unwrap();
            let stop = Stop::new();
            let up = h + tol;
            assert_eq!(up - h, tol);
            for (z, open, hit) in [
                (up, h > 0.0, true),
                (up.next_up(), h > 0.0, false),
                (h + 2.0 * tol, false, false),
            ] {
                for at_lo in [true, false] {
                    // The end's height is exactly `z`: the line starts at it and goes down
                    // through the patch, or rises to it from the patch at four times the gap
                    // over a quarter (a line clear of the patch has no search at all).
                    let (o, d, at) = if at_lo {
                        (z, -1.0, 0.0)
                    } else {
                        (h, 4.0 * (z - h), 0.25)
                    };
                    let foot = h + 0.5;
                    let c = Curve::Line(
                        Line::new(Point3::new(foot, foot, o), Vec3::new(0.0, 0.0, d)).unwrap(),
                    );
                    let about = [Ivl::new(0.5, 0.5); 2];
                    let mut s = Search::new(&c, &ce, &n, &hulls, clip, tol, &stop).unwrap();
                    let (_, gap) = s.gap_at(about, at);
                    let tol2 = s.tol_squared();
                    let is_open = gap.hi > tol2.lo && gap.lo <= tol2.hi;
                    assert!(is_open || !open, "{h} {z:e} {at_lo}: {gap:?} {tol2:?}");
                    let (lo, hi) = if at_lo {
                        (0.0, 1e-5)
                    } else {
                        (0.25 - 1e-5, 0.25)
                    };
                    s.stretches.push(Stretch {
                        lo,
                        hi,
                        turning: false,
                        near: tol,
                        at: 0.5 * (lo + hi),
                        uv: Point2::new(0.5, 0.5),
                        feet: Feet::Inside,
                        crease: None,
                        foot: None,
                        sheet: None,
                        ends: Some([about; 2]),
                        held: [false; 2],
                        left: [None; 2],
                    });
                    let got = s.answer(&mut Budget::unlimited());
                    if hit {
                        let hits = got.unwrap_or_else(|_| panic!("{h} {z:e} {at_lo}: undecided"));
                        assert!(
                            matches!(
                                hits.as_slice(),
                                [CurveSurfaceHit::Point { t, uv, .. }]
                                    if *t == at && *uv == Point2::new(0.5, 0.5)
                            ),
                            "{h} {z:e} {at_lo}: {hits:?}"
                        );
                    } else {
                        assert!(
                            matches!(got, Err(Halt::Undecided(t)) if t == at),
                            "{h} {z:e} {at_lo}: a hit past the tolerance"
                        );
                    }
                }
            }
        }
    }

    /// A box across a closed net's cut is read on both sides of it (PF3595): a line crossing
    /// the net below the cut, in the box's part past the domain's start, is met there, at its
    /// `uv` in the box; one crossing at the cut itself, met from both parts, is one hit. An
    /// aircraft's fuselage skin, a closed net whose face's box ran across the cut, met no
    /// edge on the part below it, and the cut that edge ended refused `LooseSection`.
    #[test]
    fn a_box_across_a_closed_nets_cut_is_read_on_both_sides() {
        use scx_curve::Line;
        let s = Surface::from(barrel());
        let Surface::Nurbs(n) = &s else {
            unreachable!()
        };
        assert_eq!(n.period(ParamAxis::U), Some(8.0));
        // the face over the right side and the rounded corner past the cut
        let se = Extent2d::from_bounds(-1.0, 0.0, 1.0, 1.0).unwrap();
        let res = Resolution::default();
        let stop = Stop::new();
        let along_x = |y: f64| {
            Curve::Line(Line::new(Point3::new(0.0, y, 4.0), Vec3::new(1.0, 0.0, 0.0)).unwrap())
        };
        let ce = Extent1d::new(0.0, 10.0).unwrap();
        // y = -1: the side at u = 7.25 of the net, -0.75 in the box
        let (hits, _) = intersect_ranged(
            &along_x(-1.0),
            &ce,
            &s,
            n,
            &se,
            res,
            MidFoot::Certified,
            Hunt::Certified,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap();
        let [CurveSurfaceHit::Point { t, uv, contact, .. }] = hits.as_slice() else {
            panic!("{hits:?}");
        };
        assert!((t - 5.0).abs() < 1e-9, "{t}");
        assert!(
            (uv.x + 0.75).abs() < 1e-9 && (uv.y - 0.4).abs() < 1e-9,
            "{uv:?}"
        );
        assert_eq!(*contact, Contact::Crossing);
        // y = 2: at the cut, read from both parts
        let (hits, _) = intersect_ranged(
            &along_x(2.0),
            &ce,
            &s,
            n,
            &se,
            res,
            MidFoot::Certified,
            Hunt::Certified,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap();
        let [CurveSurfaceHit::Point { t, uv, .. }] = hits.as_slice() else {
            panic!("{hits:?}");
        };
        assert!((t - 5.0).abs() < 1e-9 && uv.x.abs() < 1e-9, "{t} {uv:?}");
        // a box inside the domain is read as before: the corner only
        let inside = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let (hits, _) = intersect_ranged(
            &along_x(-1.0),
            &ce,
            &s,
            n,
            &inside,
            res,
            MidFoot::Certified,
            Hunt::Certified,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap();
        assert!(hits.is_empty(), "{hits:?}");
    }

    /// A quarter of the wall of a cylinder of radius 50 about `z`, 200 tall: `u` up it, `v`
    /// round it from `+x` to `+y`.
    fn quarter_wall() -> NurbsSurface<3> {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let (r, h) = (50.0, 200.0);
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let mut points = Vec::new();
        for z in [0.0, h] {
            points.extend([[r, 0.0, z], [r, r, z], [0.0, r, z]]);
        }
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let weights = Net::new(2, 3, vec![1.0, w, 1.0, 1.0, w, 1.0]).unwrap();
        NurbsSurface::new(u, v, Net::new(2, 3, points).unwrap(), Some(weights)).unwrap()
    }

    /// The circle of `radius` about the quarter wall's point `(u, v) = (0.5, 0.5)`, in the
    /// plane of the wall's normal and `z` there, so it rings the wall's `u` line through it.
    fn ring(radius: f64) -> Curve {
        use scx_curve::Circle;
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        let h = 50.0 * core::f64::consts::FRAC_1_SQRT_2;
        let frame = Frame::new(
            Point3::new(h, h, 100.0),
            Vec3::new(-1.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(radius), Sense::Forward).unwrap())
    }

    /// A search reads its clip's patches and their tree from the surface's hulls, kept there
    /// for the clip and tolerance (row PF4799, the pin's one cache a surface hands every
    /// curve-surface call): asked again over a clip, after other clips, it answers as a surface
    /// that never searched does, hits and budget alike, bit for bit (the aircraft cut's 150
    /// subtracts give the same bodies).
    #[test]
    fn a_search_over_kept_patches_answers_as_a_fresh_one() {
        let ce = Extent1d::new(0.0, TAU).unwrap();
        let stop = Stop::new();
        let clips = [
            (0.49, 0.49, 0.51, 0.51),
            (0.0, 0.0, 1.0, 1.0),
            (0.3, 0.45, 0.6, 0.55),
        ]
        .map(|(a, b, c, d)| Extent2d::from_bounds(a, b, c, d).unwrap());
        let run = |s: &Surface, n: &NurbsSurface<3>, c: &Curve, clip: &Extent2d| {
            let mut budget = Budget::new(10_000_000);
            let hits = intersect_fine(c, &ce, s, n, clip, 2e-5, 2e-5, &mut budget, &stop).unwrap();
            (format!("{hits:?}"), budget.used())
        };
        let kept = quarter_wall();
        let ks = Surface::from(kept.clone());
        let mut met = 0;
        for c in [ring(1.5), ring(5.0)] {
            for clip in clips.iter().chain(&clips) {
                let fresh = quarter_wall();
                let fs = Surface::from(fresh.clone());
                let got = run(&ks, &kept, &c, clip);
                assert_eq!(got, run(&fs, &fresh, &c, clip));
                met += usize::from(got.0 != "[]");
            }
        }
        assert!(met >= 2, "{met}");
    }

    /// A patch inside a closed circle and clear of it is dropped whole, for every `t`, by its
    /// distance from the circle (row PF4299): the circle's box over any arc longer than the gap
    /// holds the patch, so `F` and its mean-value form cleared it only arc by arc, and every
    /// such box paid the feet's Krawczyk test first (booleans case 2005, the torus's tube
    /// circle round a twisted sweep inside it: 0.15 s a face, now 2 ms). The patch is the
    /// wall 4 mm tall and about 1.6 mm wide about the ring's centre; a ring of 5 clears it by
    /// over 2 mm and meets nothing, one of 1.5 crosses it twice, at `z = 100 -+ 1.5`, and its
    /// patch is not dropped.
    #[test]
    fn a_patch_inside_a_circle_and_clear_of_it_is_dropped_whole() {
        let n = quarter_wall();
        let s = Surface::from(n.clone());
        let hulls = s.hulls().unwrap();
        let ce = Extent1d::new(0.0, TAU).unwrap();
        let clip = Extent2d::from_bounds(0.49, 0.49, 0.51, 0.51).unwrap();
        let stop = Stop::new();
        let whole = |c: &Curve| {
            let search = Search::new(c, &ce, &n, &hulls, clip, 2e-5, &stop).unwrap();
            let job = *search.patches.jobs.first().unwrap();
            let [u, v] = job.clip;
            let e = search.system(&job, &[u, v, search.range]).unwrap();
            search.off_circle(&e)
        };
        let hits = |c: &Curve| {
            let mut budget = Budget::new(1_000_000);
            let hits =
                intersect_fine(c, &ce, &s, &n, &clip, 2e-5, 2e-5, &mut budget, &stop).unwrap();
            (hits, budget.used())
        };
        let (far, near) = (ring(5.0), ring(1.5));
        assert!(whole(&far));
        let (none, used) = hits(&far);
        assert!(none.is_empty(), "{none:?}");
        assert!(used < 100, "{used}");
        assert!(!whole(&near));
        let (two, _) = hits(&near);
        let mut zs: Vec<f64> = two
            .iter()
            .map(|h| match h {
                CurveSurfaceHit::Point { t, .. } => near.point(*t).z,
                other @ CurveSurfaceHit::Overlap { .. } => panic!("{other:?}"),
            })
            .collect();
        zs.sort_by(f64::total_cmp);
        let [lo, hi] = zs.as_slice() else {
            panic!("{zs:?}");
        };
        assert!(
            (lo - 98.5).abs() < 1e-6 && (hi - 101.5).abs() < 1e-6,
            "{zs:?}"
        );
    }

    /// A root is tightened to the rounding from a start where Newton's second step is longer
    /// than its first (PF2709). From `(0.05, 0.08, 110)` on the quarter wall #15009's rule
    /// stops after one step at `t = 116.8` with `|F| = 0.34`; a ray through the seam of two
    /// bands of booleans case 1140 (top view) stopped so with `|F| = 1e-3`, and its root box
    /// came out microns long in `t`, up to 0.18 mm with a split by image (PF2708).
    #[test]
    fn a_root_is_tightened_from_a_start_whose_second_newton_step_is_longer() {
        use scx_curve::Line;
        let (r, n) = (50.0, quarter_wall());
        let s = Surface::from(n.clone());
        let hulls = s.hulls().unwrap();
        // the root is `(0.25, 0, 100)`
        let c = Curve::Line(
            Line::new(Point3::new(r - 2.0, 0.0, -50.0), Vec3::new(0.02, 0.0, 1.0)).unwrap(),
        );
        let ce = Extent1d::new(0.0, 200.0).unwrap();
        let clip = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let stop = Stop::new();
        let search = Search::new(&c, &ce, &n, &hulls, clip, 2e-5, &stop).unwrap();
        let job = *search.patches.jobs.first().unwrap();
        let point = |p: [f64; 3]| -> Result<Linearised<3>, Infallible> {
            Ok(search
                .system(&job, &p.map(Ivl::from))
                .map(|e| (e.f.map(Ivl::mid), mids(&e.columns))))
        };
        let start = [0.05, 0.08, 110.0];
        let short = newton(start, point).unwrap().unwrap();
        assert!((short[2] - 100.0).abs() > 10.0, "{short:?}");
        let x = [
            Ivl::new(0.0, 0.5),
            Ivl::new(-0.1, 0.2),
            Ivl::new(50.0, 150.0),
        ];
        let [u, v, t] = search.tighten(&job, start, &x).unwrap();
        assert!(t.lo <= 100.0 && 100.0 <= t.hi, "{t:?}");
        assert!(t.hi - t.lo < 1e-9, "{t:?}");
        assert!(u.lo <= 0.25 && 0.25 <= u.hi && u.hi - u.lo < 1e-11, "{u:?}");
        assert!(v.hi - v.lo < 1e-11, "{v:?}");
    }

    /// A root Krawczyk proved in a box that straddles a side of the clip is taken on the
    /// clip, wherever the box's middle falls: a ray up a lofted tube crossing the seam
    /// between two bands (booleans case 1140, top view) got a root box a few `1e-5` wide
    /// about the seam from each band, its middle a rounding past each band's side, and both
    /// bands dropped it, so a hidden seam was drawn visible.
    #[test]
    fn a_root_straddling_a_side_of_the_clip_is_taken_on_it() {
        use scx_curve::Line;
        let (r, n) = (50.0, quarter_wall());
        let s = Surface::from(n.clone());
        let hulls = s.hulls().unwrap();
        // up through the side `v = 0` at height 50, leaning out across the wall: the root
        // is `(0.25, 0, 100)`
        let c = Curve::Line(
            Line::new(Point3::new(r - 2.0, 0.0, -50.0), Vec3::new(0.02, 0.0, 1.0)).unwrap(),
        );
        let ce = Extent1d::new(0.0, 200.0).unwrap();
        let clip = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let stop = Stop::new();
        let mut search = Search::new(&c, &ce, &n, &hulls, clip, 2e-5, &stop).unwrap();
        let job = *search.patches.jobs.first().unwrap();
        let [ju, jv] = job.clip;
        let start = [ju, jv, Ivl::new(0.0, 200.0)];
        // its middle at `v = -1e-6`, past the side
        let root = [
            Ivl::new(0.25 - 1e-5, 0.25 + 1e-5),
            Ivl::new(-3e-5, 2.8e-5),
            Ivl::new(99.9, 100.1),
        ];
        search.take_root(&job, &start, &root, &grow(&root));
        let hits = search.answer(&mut Budget::new(1_000)).unwrap();
        let [CurveSurfaceHit::Point { t, uv, .. }] = hits.as_slice() else {
            panic!("{hits:?}");
        };
        assert!((t - 100.0).abs() < 1e-9, "{t}");
        assert_eq!(uv.y, 0.0);
    }

    /// The box is cut across the side whose image is widest, whatever the sides' widths: a
    /// ray millimetres long in `t` beside a band whose parameter sides are fractions of one
    /// is cut across the band where the band is wider in space (booleans case 1140, top
    /// view; PF2708). Sides of no positive image are weighed by their widths.
    #[test]
    fn a_box_is_cut_across_its_widest_image() {
        let x = [
            Ivl::new(0.0, 0.5),
            Ivl::new(0.0, 0.25),
            Ivl::new(0.0, 100.0),
        ];
        // `u`'s image 300 mm, `t`'s 100: `u` is cut, though `t` is 200 times as wide
        let [lo, hi] = halve(&x, &[300.0, 10.0, 100.0]).unwrap();
        assert_eq!((lo[0], hi[0]), (Ivl::new(0.0, 0.25), Ivl::new(0.25, 0.5)));
        assert_eq!((lo[2], hi[2]), (x[2], x[2]));
        // no image anywhere: the widest side
        let [lo, _] = halve(&x, &[0.0, f64::NAN, 0.0]).unwrap();
        assert_eq!(lo[2], Ivl::new(0.0, 50.0));
    }

    /// A box's side is cut to the image its feet are proved at: the screwed disc's wall at the
    /// ridge in the 23570 case (bottom wall), `|S_v|` 0.041 turning at up to `|S_vv|` 34.5,
    /// turns its `v` tangent by its own length over an image of 4.9e-5, so its feet are proved
    /// below 6.1e-6, under a floor of 1.33e-5 (PF2708); a plane's never turns.
    #[test]
    fn a_turning_side_is_cut_below_the_floor() {
        let g = feet_target(0.041 * 0.041, 34.5);
        assert!(g > 6.0e-6 && g < 6.1e-6, "{g}");
        assert_eq!(feet_target(1.0, 0.0), f64::INFINITY);
        assert_eq!(feet_target(0.0, 0.0), 0.0);
    }

    /// How much finer than its image a box's `v` side is cut, against a cone's quarter from radius
    /// `narrow` at the height 5 to `wide` at 0, by its rational net: at the narrow end, `tol` the
    /// floor, over the range `v`. By the patch's bound on how it turns, as it is cut, and whether
    /// the box's own turning was read.
    fn cut_at_the_narrow_end(narrow: f64, wide: f64, tol: f64, v: Ivl) -> ([f64; 2], bool) {
        use scx_curve::Line;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let row = |r: f64, z: f64| [[-r, 0.0, z], [-r, -r, z], [0.0, -r, z]];
        let w = [1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0];
        let n = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            Net::new(2, 3, [row(narrow, 5.0), row(wide, 0.0)].concat()).unwrap(),
            Some(Net::new(2, 3, [w, w].concat()).unwrap()),
        )
        .unwrap();
        let s = Surface::from(n.clone());
        let hulls = s.hulls().unwrap();
        let c = Curve::Line(
            Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(-narrow, 0.0, 5.0)).unwrap(),
        );
        let ce = Extent1d::new(0.0, 1.0).unwrap();
        let stop = Stop::new();
        let search = Search::new(&c, &ce, &n, &hulls, n.domain(), tol, &stop).unwrap();
        let job = *search.patches.jobs.first().unwrap();
        let x = [Ivl::new(0.0, 1e-4), v, Ivl::new(0.999, 1.0)];
        let bend = search.bend(&job, job.clip, x[2]).unwrap();
        let e = search.system(&job, &x).unwrap();
        let patch = search.floor / feet_target(least_sq(e.columns[1]), bend.most[1]);
        let mut budget = Budget::unlimited();
        let cut = search
            .split_reach(&job, &x, &e, Some(bend), &mut budget)
            .unwrap();
        let read = budget.used() == search.step_cost;
        assert!(read || budget.used() == 0);
        ([patch, cut[1] / e.reach[1]], read)
    }

    /// A side is cut by the patch's bound until it is a [`PATCH_CUT`]th of the floor (PF2708), by
    /// its own turning from there: on a cone from a radius of 0.015 to one of 5, at 0.01, the
    /// bound asks for a cut 1000 times as fine and more at the narrow end, whose own radius asks
    /// for one some 5 times as fine (PF10217).
    #[test]
    fn a_side_cut_far_below_the_floor_is_cut_by_its_own_turning() {
        let ([patch, cut], read) = cut_at_the_narrow_end(0.015, 5.0, 0.01, Ivl::new(0.4, 0.41));
        assert!(patch > 1000.0 && !read, "{patch} {cut}");
        assert!((cut / patch - 1.0).abs() < 1e-12, "{patch} {cut}");
        let ([patch, cut], read) = cut_at_the_narrow_end(0.015, 5.0, 0.01, Ivl::new(0.4, 0.4005));
        assert!(patch > 1000.0 && read, "{patch} {cut}");
        assert!(cut > 1.0 && cut < 20.0, "{patch} {cut}");
    }

    /// A root proved in a box that holds an end of the curve or a side of the clip is taken
    /// there, the lower end first, and elsewhere where its middle falls: the rod run into a
    /// round thread met the screw wall at the rod seam's start, `t = 0`, in a root box
    /// `[-1.45e-12, 1.47e-12]` whose middle fell either side of it by rounding (PF2708).
    #[test]
    fn a_root_holding_an_end_is_taken_on_it() {
        let side = Ivl::new(0.0, 1.0);
        assert_eq!(on_end(Ivl::new(-1.45e-12, 1.47e-12), side), Some(0.0));
        assert_eq!(on_end(Ivl::new(1.0 - 1e-12, 1.0 + 1e-12), side), Some(1.0));
        assert_eq!(on_end(Ivl::new(-0.5, 1.5), side), Some(0.0));
        assert_eq!(on_end(Ivl::new(0.25, 0.5), side), None);
    }

    /// A net is closed across a direction only where its knots are clamped at both ends and
    /// its first and last rows (columns) are the same numbers, weights too (PF1280): a
    /// triangle tube of degree 1 closes across `u`, not across `v`; moving one point of its
    /// last row, or one weight, opens it, and so does an unclamped knot vector under the same
    /// rows.
    #[test]
    fn a_seam_needs_the_same_first_and_last_rows() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let ring = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [1.0, 0.0]];
        let clamped = vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0];
        let tube = |nudge: f64, weight: f64, ku: Vec<f64>| {
            let mut points = Vec::new();
            for (i, [x, y]) in ring.iter().enumerate() {
                for z in [0.0, 1.0] {
                    let x = if i == 3 && z > 0.0 { x + nudge } else { *x };
                    points.push([x, *y, z]);
                }
            }
            let mut weights = vec![1.0; 8];
            weights[7] = weight;
            NurbsSurface::new(
                KnotVector::new(1, ku).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(4, 2, points).unwrap(),
                Some(Net::new(4, 2, weights).unwrap()),
            )
            .unwrap()
        };
        assert_eq!(
            seam_periods(&tube(0.0, 1.0, clamped.clone())),
            [Some(3.0), None]
        );
        // the knots clamped, the rows not the same
        assert_eq!(
            seam_periods(&tube(1e-12, 1.0, clamped.clone())),
            [None, None]
        );
        assert_eq!(seam_periods(&tube(0.0, 2.0, clamped)), [None, None]);
        // the rows the same, the knots not clamped (a uniform, periodic-style vector)
        let uniform = vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0];
        assert_eq!(seam_periods(&tube(0.0, 1.0, uniform)), [None, None]);
    }

    /// A foot box as narrow across the curve as a rounding proves no piece's foot, however short
    /// the piece, and the box with room for the operator's rounding proves it (row `PF6918`): a
    /// flat net off the origin, `(10 + u, 10 + v, 10)`, and a line in it along `u`, whose feet all
    /// have one `v`.
    #[test]
    fn a_foot_box_narrower_than_the_rounding_is_given_room() {
        use scx_curve::Line;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 10.0, 10.0, 10.0]).unwrap();
        let at = [10.0, 15.0, 20.0];
        let points = at.iter().flat_map(|&x| at.map(|y| [x, y, 10.0])).collect();
        let n = NurbsSurface::new(knots(), knots(), Net::new(3, 3, points).unwrap(), None).unwrap();
        let s = Surface::from(n.clone());
        let hulls = s.hulls().unwrap();
        let line = Line::new(Point3::new(10.0, 13.3, 10.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let c = Curve::Line(line);
        let ce = Extent1d::new(1.0, 9.0).unwrap();
        let clip = Extent2d::from_bounds(0.0, 0.0, 10.0, 10.0).unwrap();
        let stop = Stop::new();
        let search = Search::new(&c, &ce, &n, &hulls, clip, 2e-5, &stop).unwrap();
        let job = *search.patches.jobs.first().unwrap();
        // the foot of `t` is `(t, v)`, `v` exact: the difference of two near numbers
        let v = 13.3 - 10.0;
        let y = [Ivl::new(1.0, 9.0), Ivl::new(v - 1e-15, v + 1e-15)];
        for long in [1e-1, 1e-3, 1e-9, 1e-14] {
            let ts = Ivl::new(4.0, 4.0 + long);
            assert_eq!(search.foot_tight(&job, y, ts), None, "{long}");
            assert_eq!(search.foot_known(&job, y, ts), None, "{long}");
            let (room, k) = search.foot_roomy(&job, y, ts).unwrap();
            assert!(within(&y, &room), "{long}: {room:?}");
            assert!(within(&k, &room), "{long}: {k:?}");
            assert!(within(&[ts, Ivl::from(v)], &k), "{long}: {k:?}");
            assert!(width(k[1]) < 1e-12, "{long}: {k:?}");
        }
    }

    /// A round wall whose net has a knot 7e-12 before its end, 1e5 from the origin: the last
    /// patch is thinner than the rounding of its poles, and its second partial, that rounding
    /// over the square of its width, says its side turns at once. A box there is cut by its
    /// images alone: weighed by that turn, a rail beside it was cut to 1e-11 all along and the
    /// search did not end (row PF2812, a notch round between two floor rounds far from the
    /// origin).
    #[test]
    fn a_patch_thinner_than_its_rounding_is_cut_by_its_images() {
        use scx_curve::Line;
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_nurbs_surface::Net;
        let (r, thin) = (20.0, 7.1e-12);
        let turn = r * TAU / 4.0;
        let o = [1e5, -7e4, 3e4];
        let arc = |z: f64| {
            let p = [[r, 0.0], [r, r], [0.0, r]].map(|[x, y]| [o[0] + x, o[1] + y, o[2] + z]);
            let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, turn, turn, turn]).unwrap();
            let w = vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0];
            let c = NurbsCurve::<3>::new(k, p.to_vec(), Some(w)).unwrap();
            c.insert_knot(turn - thin, 1).unwrap()
        };
        let sides = [arc(0.0), arc(50.0)];
        let many = sides[0].points().len();
        let points = (0..many).flat_map(|i| sides.each_ref().map(|c| c.points()[i]));
        let weights = (0..many).flat_map(|i| sides.each_ref().map(|c| c.weights().unwrap()[i]));
        let n = NurbsSurface::new(
            sides[0].knot_vector().clone(),
            KnotVector::new(1, vec![0.0, 0.0, 50.0, 50.0]).unwrap(),
            Net::new(many, 2, points.collect()).unwrap(),
            Some(Net::new(many, 2, weights.collect()).unwrap()),
        )
        .unwrap();
        let s = Surface::from(n.clone());
        let hulls = s.hulls().unwrap();
        // along the wall's tangent at its end, leaning up it
        let at = Point3::new(o[0], o[1] + r, o[2] + 25.0);
        let k = core::f64::consts::FRAC_1_SQRT_2;
        let c = Curve::Line(Line::new(at, Vec3::new(-k, 0.0, k)).unwrap());
        let ce = Extent1d::new(-1.0, 1.0).unwrap();
        let stop = Stop::new();
        let search = Search::new(&c, &ce, &n, &hulls, n.domain(), 1e-5, &stop).unwrap();
        let job = search
            .patches
            .jobs
            .iter()
            .find(|j| width(j.clip[0]) < 1e-11);
        let job = *job.unwrap();
        let t = Ivl::new(-1e-3, 1e-3);
        let bend = search.bend(&job, job.clip, t).unwrap();
        let x = [job.clip[0], Ivl::new(24.9, 25.1), t];
        let e = search.system(&job, &x).unwrap();
        let g = feet_target(least_sq(e.columns[0]), bend.most[0]);
        assert!(g < bend.fine && bend.fine < search.floor, "{g} {bend:?}");
        let mut budget = Budget::unlimited();
        let reach = search.split_reach(&job, &x, &e, Some(bend), &mut budget);
        assert_eq!(reach.unwrap(), e.reach);
    }

    /// A point beside the end of a stretch is the stretch's contact only where the curve stays by the
    /// face up to it (PF9667, [`one_contact`]): over a wall that reaches to 0.31 tolerances past the
    /// stretch's end and, by the other end of its last ruling, from 0.49 on, it is not; a rounding
    /// or a quarter of the tolerance past the end it is, whether or not a foot is known.
    #[test]
    fn a_point_beside_a_stretchs_end_is_its_contact_only_by_the_way_there() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let tol = 1e-6;
        let far = |x: f64, y: f64, z: f64| [10.0 + x * tol, y * tol, z * tol];
        let points = vec![
            [0.0, 0.0, 0.95 * tol],
            far(0.0, 0.0, 0.95),
            [0.0, 10.0, 5.0],
            far(0.4, 40.0, 0.0),
            [0.0, 20.0, 0.0],
            far(0.8, 0.0, -0.95),
        ];
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), None).unwrap();
        let s = Surface::from(n.clone());
        let c =
            Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let ce = Extent1d::new(0.0, 11.0).unwrap();
        let clip = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let ask = |to: f64, known: &[Point2]| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let at = [10.0, 10.0 + to];
            one_contact(
                &c,
                &ce,
                (&s, &n),
                [clip],
                tol,
                at,
                known,
                &mut budget,
                &stop,
            )
            .unwrap()
        };
        for known in [&[][..], &[Point2::new(1.0, 1.0)]] {
            assert!(!ask(0.8 * tol, known));
        }
        for known in [&[][..], &[Point2::new(0.0, 1.0)]] {
            assert!(ask(1e-14, known));
            assert!(ask(0.25 * tol, known));
        }
    }
}
