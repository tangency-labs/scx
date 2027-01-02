// Written for solidcorex. Apache-2.0.
//! Two nets on either side of a plane that holds the edges they share (issue 610).
//!
//! A round cut off along its middle plane, against its mirror image: the two meet along a
//! ridge, and where the ridge dies out in a point the faces close to one tangent plane and the
//! joint runs on smooth. Beside that point no band can be proved (across the smooth joint one
//! face's partial turns through the ridge's direction), and the search refuses the pair there.
//! Or one round parted along one of its arcs, a smooth joint in the arc's own plane, whose bands
//! are not proved where a part is narrow. Yet each face stays on its own side of the plane, and
//! the crease proof ([`super`]) reads only a direction and an enclosure of the heights the faces'
//! common points can have along it.
//!
//! It is asked last, of a pair the search leaves undecided: most pairs of nets the search settles for
//! less. What it may spend is set aside before the search ([`may_part`], [`SHARE`]).
//!
//! **Heights.** Let `n` be the plane's normal (any vector: a choice of method), `A` and `B` the
//! hulls of `n . P` over the two nets' poles `P`. A net is the one it stores: with weights, a pole
//! is the stored product over its weight, enclosed, and not the point the product was rounded from
//! ([`poles`]). The weights are positive, so over the net's domain `n . S(x)` lies in `A` and
//! `n . S'(y)` in `B`; where a face's box runs past the domain, by a rounding say, the poles are
//! widened by what the net can move by on the way. A common point `S(x) = S'(y)` has its height
//! in `R`, the part `A` and `B` share. Two nets on either side of the plane leave an `R` as narrow
//! as the rounding of their control points. Where the one runs past the plane farther on (a part
//! of its net outside its face), `R` still ends at the plane on the other's side.
//!
//! **The proof** is the crease's on the one net, each cell apart from `R`, at an end, outside the
//! face or beside an edge. Five things are read otherwise:
//!
//! - **Aside** is a cell whose image is clear of the hull of the other net's poles, by a
//!   plane between the two ([`clear_of`]): where the shared edge is a part of a side of the net,
//!   the side runs on in the plane, and there no height tells the cells from the other face.
//! - `h(p(t))` is enclosed on the net itself, over the box of the edge's pcurve `p` (along a side
//!   of the net from the poles of that side too, [`beside_a_side`]): the edge's recorded
//!   accuracy says how far the image is from the edge in space, and is far more than the image
//!   leaves the plane by.
//! - What bounds `s (n . J d)`, the crease's `e`. For a common point `x = p(t) + s d` it is
//!   `h(x) - h(p(t))` and lies in `R - h(p)`; and `s` lies in the cell's box less the pcurve's
//!   along `d`, so it lies in that times the climb. `e` is the most in both. Along a side of the
//!   net `s` has one sign: where the heights fall away from the plane into the net, `e` is a
//!   rounding, however far past the plane `R` reaches.
//! - The direction `d` is the chart's own axis across the pcurve, so that a cell in the corner
//!   of the box is bracketed by an edge along the box's side to the last bit.
//! - The range `T` is found by halving, not by widening about the nearest node: the ridge's
//!   pcurve leaves its end with a speed of any size.
//!
//! Either net may take the cells, and the second is tried where the first leaves one undecided. A
//! net that `R` reaches into by the allowance or more both ways from an edge is not tried: no cell
//! beside that edge would be decided.
//!
//! Past either end of `T` a cell may run by the rounding of the box ("Past an end"); the argument
//! there reads only that `l(p(ta))` and `l(p(tb))` bracket the cell but for `m`.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, EdgeShape, Face, FaceId, Use, UseGeom};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{AlongKept, Surface};

use super::{Crease, Kept, MAX_CELLS, cells, held, image_by};

/// How many even points of each shared edge the plane is read from.
const POINTS: u32 = 8;

/// The most steps toward the other net's hull before a cell is left as not aside.
const STEPS: u32 = 16;

/// How many poles are read for one unit of the budget. A unit is a cell elsewhere in this proof: two
/// enclosures of the surface, a box and the face's side, against one dot product a pole.
const READS: usize = 64;

/// The most poles read between two looks at the stop.
const BLOCK: usize = 1024;

/// Poles widened by nothing ([`wider`]).
const STILL: [Ivl; 3] = [Ivl::new(0.0, 0.0); 3];

/// The most units the cells on one of the faces may spend, a limit of the proof's own: past it the
/// pair stays as the search left it, as where a cell cannot be decided. A choice of method: the most any
/// pair it decides was seen to take is 40,176. A budget that ends before it ends the pair
/// ([`HalvesEnd::Exhausted`]).
const WORK: u64 = 1 << 16;

/// The most units of a pair's grant kept for this proof: the cells on either net.
pub(in crate::cross) const SHARE: u64 = 2 * WORK;

/// Why [`halves_clean`] gives no answer: the pair stays open, as the search left it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::cross) enum HalvesEnd {
    /// The caller's budget ran out in the proof, on its last cell too.
    Exhausted,
    /// The stop was set.
    Cancelled,
}

/// How often the edge's range is halved to find the parameters that bracket a cell: past the
/// digits of a parameter, so that the last step is a rounding wide.
const HALVINGS: u32 = 80;

/// How many points of a pcurve are enclosed for one unit of the budget ([`beside`]).
const PLACES: u64 = 16;

/// The units a jet of the surface over a box is charged: about four times what a cell's own reading
/// takes, by the clock, over the pairs of the corpora that try the proof.
const JET: u64 = 4;

/// Whether `faces`, two nets which share the edges `shared`, lie on either side of a plane
/// through those edges and are proved to meet along them alone, within `allowed` (module doc);
/// false for any other pair and wherever a cell is left undecided. `budget` is charged the work
/// whether the pair is decided or not: a unit a cell, and a unit for every [`READS`] poles read, up
/// to [`STEPS`] times a net's poles a cell. Each shared edge is a unit to find, a unit to read and,
/// past the first, a unit for every cell held against it.
///
/// # Errors
///
/// [`HalvesEnd`] where `budget` ran out or `stop` was set before the proof was through, whatever
/// the cells came to.
pub(in crate::cross) fn halves_clean<'a>(
    faces: [Face<'a>; 2],
    shared: &[EdgeId],
    allowed: f64,
    zone: f64,
    kept: &mut BTreeMap<FaceId, Kept<'a>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, HalvesEnd> {
    halves_within(
        WORK, faces, shared, allowed, zone, kept, budget, stop, &mut 0,
    )
}

/// [`halves_clean`] with `work` units at most for the cells on one of the faces. `tests` counts what
/// [`cells`] counts, for a test to see what a spent budget leaves undone.
#[allow(clippy::too_many_arguments)]
fn halves_within<'a>(
    work: u64,
    faces: [Face<'a>; 2],
    shared: &[EdgeId],
    allowed: f64,
    zone: f64,
    kept: &mut BTreeMap<FaceId, Kept<'a>>,
    budget: &mut Budget,
    stop: &Stop,
    tests: &mut usize,
) -> Result<bool, HalvesEnd> {
    if shared.is_empty() || allowed.is_nan() || allowed <= 0.0 {
        return Ok(false);
    }
    let [a, b] = faces;
    let (Some(on_a), Some(on_b)) = (poles(a, budget, stop)?, poles(b, budget, stop)?) else {
        return Ok(false);
    };
    let shared = &index_of(shared.iter().copied(), budget, stop)?;
    for (faces, nets) in [([a, b], [&on_a, &on_b]), ([b, a], [&on_b, &on_a])] {
        let room = budget.remaining();
        let mut own = budget.part(room.min(work));
        let clean = clean_on(
            faces, nets, shared, allowed, zone, kept, &mut own, stop, tests,
        );
        budget.record(own.used().min(room));
        // A scan cut short reads as a cell not aside, which may pass another way: no answer counts
        // before the stop and the spend are looked at.
        stop.check().map_err(|_| HalvesEnd::Cancelled)?;
        let spent = !own.pays(0);
        // the budget's end, where the room or who pays for it has less than the cells may take
        if spent && (room < work || !budget.pays(0)) {
            return Err(HalvesEnd::Exhausted);
        }
        if clean && !spent {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether a plane through the shared edges leaves some cell a chance: [`halves_clean`] up to its first
/// cell, no image measured. False says that the proof would not come out; true says nothing of the
/// pair. For the caller to know whether to keep units for the proof.
///
/// # Errors
///
/// As [`halves_clean`].
pub(in crate::cross) fn may_part(
    [a, b]: [Face<'_>; 2],
    shared: &[EdgeId],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, HalvesEnd> {
    let (Some(on_a), Some(on_b)) = (poles(a, budget, stop)?, poles(b, budget, stop)?) else {
        return Ok(false);
    };
    let shared = &index_of(shared.iter().copied(), budget, stop)?;
    let may = Parted::by([a, b], [&on_a, &on_b], shared, allowed, budget, stop).is_some()
        || Parted::by([b, a], [&on_b, &on_a], shared, allowed, budget, stop).is_some();
    stop.check().map_err(|_| HalvesEnd::Cancelled)?;
    budget.charge(0).map_err(|_| HalvesEnd::Exhausted)?;
    Ok(may)
}

/// The plane two nets may lie on either side of, as the net that takes the cells reads it.
struct Parted<'a> {
    /// That net; a blend is read as the net it is exactly.
    surface: Cow<'a, Surface>,
    /// The use its face has of each shared edge, and an enclosure of what a common point's height
    /// can differ from the pcurve's by.
    edges: Vec<(Use<'a>, Ivl)>,
    /// The plane's normal.
    n: Vec3,
    /// The heights along it that both nets' poles reach.
    r: Ivl,
}

impl<'a> Parted<'a> {
    /// `near` and `far` are the faces' [`poles`]. `None` where the edges give no plane, where the nets
    /// reach no height in common, and where they reach past an edge by the allowance both ways: no
    /// cell beside it is decided then.
    fn by(
        [face, other]: [Face<'a>; 2],
        [near, far]: [&Net<[Ivl; 3]>; 2],
        shared: &BTreeSet<EdgeId>,
        allowed: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Self> {
        let net = face.surface().exact_net()?;
        let uses = uses_of(face, shared, budget, stop)?;
        let n = plane_of([face, other], &uses, budget, stop)?;
        let (a, b) = (heights(near, n, stop)?, heights(far, n, stop)?);
        let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
        if lo.is_nan() || hi.is_nan() || lo > hi {
            return None;
        }
        let r = Ivl::new(lo, hi);
        let surface = match face.surface() {
            Surface::Procedural(p) => Cow::Owned(Surface::Nurbs(p.exact_shared_net()?.clone())),
            s => Cow::Borrowed(s),
        };
        let mut rows = Rows::new(net, near, n);
        let edges: Option<Vec<_>> = uses
            .into_iter()
            .map(|u| {
                stop.check().ok()?;
                budget.charge(1).ok()?;
                let UseGeom::Pcurve { curve, interval } = u.geom() else {
                    return None;
                };
                let p = curve.enclose_over(interval.min(), interval.max());
                let over = Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)?;
                let rise = r - heights_on(&surface, &mut rows, over, budget, stop)?;
                (rise.is_finite() && (-rise.lo).min(rise.hi) < allowed).then_some((u, rise))
            })
            .collect();
        let edges = edges?;
        Some(Self {
            surface,
            edges,
            n,
            r,
        })
    }
}

/// [`halves_clean`] with the cells on the first face; `near` and `far` are the faces' [`poles`].
#[allow(clippy::too_many_arguments)]
fn clean_on<'a>(
    [face, other]: [Face<'a>; 2],
    [near, far]: [&Net<[Ivl; 3]>; 2],
    shared: &BTreeSet<EdgeId>,
    allowed: f64,
    zone: f64,
    kept: &mut BTreeMap<FaceId, Kept<'a>>,
    budget: &mut Budget,
    stop: &Stop,
    tests: &mut usize,
) -> bool {
    let parted = Parted::by([face, other], [near, far], shared, allowed, budget, stop);
    let (
        Some(Parted {
            surface,
            edges,
            n,
            r,
        }),
        Some(uv),
    ) = (parted, face.uv_box())
    else {
        return false;
    };
    let surface = &*surface;
    let creases: Option<Vec<Crease<'_>>> = edges
        .into_iter()
        .map(|(u, rise)| {
            // the image's own searches look at the stop and charge for themselves
            let image = image_by(face, u, zone, kept, budget, stop)?;
            let (t0, t1) = image.span;
            Some(Crease {
                pcurve: image.pcurve,
                span: image.span,
                acc: image.acc,
                rise,
                ends: [t0, t1].map(|t| image.curve.enclose_over(t, t)),
                nodes: Vec::new(),
            })
        })
        .collect();
    let Some(creases) = creases else {
        return false;
    };
    // An open cell is held against every edge, a unit each past the first: where the budget or the
    // stop ends it there, or ended the poles' read, the cells end before the edges are walked.
    let more = creases.len().saturating_sub(1) as u64;
    let mut decide = |along: &mut AlongKept<'_>| {
        cells(
            face,
            surface,
            along,
            uv,
            (n, r),
            |image, budget| {
                let clear = clear_of(far, image, budget, stop);
                if !clear {
                    stop.check().ok()?;
                    budget.charge(more).ok()?;
                }
                Some(clear)
            },
            &creases,
            beside,
            allowed,
            MAX_CELLS,
            budget,
            Some(stop),
            tests,
        )
    };
    if matches!(face.surface(), Surface::Procedural(_)) {
        decide(&mut AlongKept::new(surface))
    } else {
        let kept = kept.entry(face.id());
        decide(&mut kept.or_insert_with(|| Kept::new(face.surface())).along)
    }
}

/// The poles of the net `face` is on, each enclosed: the stored product over the weight where the
/// net has weights. The products are rounded, and on small weights by a great part of themselves,
/// so the point one was made from can lie outside the net's own hull. Where the face's box runs
/// past the net's domain, on which alone the hull holds the net, they are widened by what the
/// net can move by from the domain's side to the box's ([`past_domain`]).
///
/// `None` for a face on no net, a weight that is not positive, a pole that is not finite and a box
/// beside the domain. perf: a unit for every [`READS`] poles.
fn poles(
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Net<[Ivl; 3]>>, HalvesEnd> {
    stop.check().map_err(|_| HalvesEnd::Cancelled)?;
    let Some(net) = face.surface().exact_net() else {
        return Ok(None);
    };
    budget
        .charge(net.points().points().len().div_ceil(READS) as u64)
        .map_err(|_| HalvesEnd::Exhausted)?;
    match wider(face, net) {
        Some(wider) => net_poles(net, wider, stop),
        None => Ok(None),
    }
}

/// What the poles of `face` on `net` are widened by ([`poles`]): [`STILL`] for nothing, `None` where
/// that is not known.
fn wider(face: Face<'_>, net: &NurbsSurface<3>) -> Option<[Ivl; 3]> {
    let uv = face.uv_box()?;
    let past = past_domain(net, uv)?;
    if past == [Ivl::from(0.0); 2] {
        return Some(STILL);
    }
    let axes = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let mut wider = STILL;
    for (w, axis) in wider.iter_mut().zip(axes) {
        let slope = face.surface().along(axis, uv)?;
        *w = past[0] * slope.du + past[1] * slope.dv;
    }
    Some(wider)
}

/// The poles of `net` as it is stored, enclosed ([`poles`]), each `wider` by that much.
fn net_poles(
    net: &NurbsSurface<3>,
    wider: [Ivl; 3],
    stop: &Stop,
) -> Result<Option<Net<[Ivl; 3]>>, HalvesEnd> {
    let (stored, weights) = match (net.weighted_points(), net.weights()) {
        (Some(products), Some(weights)) => (products, Some(weights.points())),
        (None, None) => (net.points(), None),
        _ => return Ok(None),
    };
    let mut own = Vec::with_capacity(stored.points().len());
    for block in stored.points().chunks(BLOCK) {
        stop.check().map_err(|_| HalvesEnd::Cancelled)?;
        for p in block {
            let mut p = p.map(Ivl::from);
            if let Some(weights) = weights {
                let w = weights.get(own.len()).copied().unwrap_or(f64::NAN);
                if w.is_nan() || w <= 0.0 {
                    return Ok(None);
                }
                p = p.map(|x| x / Ivl::from(w));
            }
            if wider != STILL {
                let [x, y, z] = wider;
                p = [p[0] + x, p[1] + y, p[2] + z];
            }
            if !p.iter().all(|x| x.is_finite()) {
                return Ok(None);
            }
            own.push(p);
        }
    }
    Ok(Net::new(
        stored.rows().len(),
        stored.row(0).map_or(0, <[_]>::len),
        own,
    )
    .ok())
}

/// How far `uv` runs past either side of the net's domain, in `u` and in `v`: from the nearest
/// point of the domain to a point of `uv`. Nothing where it lies within; `None` where it lies
/// beside the domain.
fn past_domain(net: &NurbsSurface<3>, uv: Extent2d) -> Option<[Ivl; 2]> {
    let domain = net.domain();
    let past = |[lo, hi]: [f64; 2], [from, to]: [f64; 2]| {
        (lo <= to && hi >= from).then(|| {
            let below = (Ivl::from(lo) - Ivl::from(from)).lo;
            let above = (Ivl::from(hi) - Ivl::from(to)).hi;
            Ivl::new(
                if lo < from { below } else { 0.0 },
                if hi > to { above } else { 0.0 },
            )
        })
    };
    Some([
        past([uv.x_min(), uv.x_max()], [domain.x_min(), domain.x_max()])?,
        past([uv.y_min(), uv.y_max()], [domain.y_min(), domain.y_max()])?,
    ])
}

/// Whether the box `image` is proved clear of the hull of `poles`, which holds the net's face
/// ([`poles`]): some direction reads every pole below the whole box. The direction is the one from
/// the hull's point nearest the box's middle, found by Gilbert's steps (E. G. Gilbert, *SIAM J.
/// Control* 4 (1966): the farthest pole along the direction, then the nearest point of the segment
/// to it). A choice of method, the proof reads any direction; a box left unproved is only not
/// aside, so it ends where the budget is spent, `stop` is set or the hull has a point in the box;
/// the caller asks both before it takes any answer ([`halves_clean`]). perf: a unit for every
/// [`READS`] poles read, over all its steps; the cell's own unit covers fewer.
fn clear_of(poles: &Net<[Ivl; 3]>, image: &[Ivl; 3], budget: &mut Budget, stop: &Stop) -> bool {
    let poles = poles.points();
    let middle = |p: &[Ivl; 3]| Point3::from(p.map(Ivl::mid));
    let mid = middle(image);
    let Some(mut near) = poles.first().map(middle) else {
        return false;
    };
    let mut read = 0;
    for _ in 0..STEPS {
        read += poles.len();
        if budget.charge((read / READS) as u64).is_err() {
            return false;
        }
        read %= READS;
        let a = mid - near;
        let over = |p: &[Ivl; 3]| {
            let [x, y, z] = *p;
            Ivl::from(a.x) * x + Ivl::from(a.y) * y + Ivl::from(a.z) * z
        };
        let (mut most, mut far) = (f64::NEG_INFINITY, near);
        for block in poles.chunks(BLOCK) {
            if stop.check().is_err() {
                return false;
            }
            for p in block {
                let hi = over(p).hi;
                if hi.total_cmp(&most).is_ge() {
                    (most, far) = (hi, middle(p));
                }
            }
        }
        if most < over(image).lo {
            return true;
        }
        // a point of the hull in the box: no direction parts them, and the cell stays undecided
        let held = |x: f64, i: &Ivl| i.lo <= x && x <= i.hi;
        if held(near.x, &image[0]) && held(near.y, &image[1]) && held(near.z, &image[2]) {
            return false;
        }
        let step = far - near;
        let along = a.dot(step) / step.dot(step);
        if along.is_nan() || along <= 0.0 {
            return false;
        }
        near += step * along.min(1.0);
    }
    false
}

/// `n . P` for a pole `P`.
fn height(n: Vec3) -> impl Fn(&[Ivl; 3]) -> Ivl {
    let [x, y, z] = [n.x, n.y, n.z].map(Ivl::from);
    move |p| x * p[0] + y * p[1] + z * p[2]
}

/// Holds `n . S` over `face`'s uv box, read off the poles of its net ([`poles`]); `None` for a face on
/// no net and where the poles do not hold it.
///
/// # Errors
///
/// [`HalvesEnd`] where `budget` ran out or `stop` was set.
pub(in crate::cross) fn heights_of(
    face: Face<'_>,
    n: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Ivl>, HalvesEnd> {
    let Some(poles) = poles(face, budget, stop)? else {
        return Ok(None);
    };
    let held = heights(&poles, n, stop);
    stop.check().map_err(|_| HalvesEnd::Cancelled)?;
    Ok(held)
}

/// The hull of `n . P` over the poles `P`; `None` once `stop` is set.
fn heights(poles: &Net<[Ivl; 3]>, n: Vec3, stop: &Stop) -> Option<Ivl> {
    hull_over(poles.points().iter(), n, stop).filter(|all| all.is_finite())
}

/// The hull of `n . P` over `poles`; `None` for none, and once `stop` is set.
fn hull_over<'a>(poles: impl Iterator<Item = &'a [Ivl; 3]>, n: Vec3, stop: &Stop) -> Option<Ivl> {
    let height = height(n);
    let mut all: Option<Ivl> = None;
    for (k, p) in poles.enumerate() {
        if k.is_multiple_of(BLOCK) {
            stop.check().ok()?;
        }
        let h = height(p);
        all = Some(all.map_or(h, |a| a.hull(h)));
    }
    all
}

/// The poles of a net and their heights along `n`, those of each side of the net read once.
struct Rows<'a> {
    net: &'a NurbsSurface<3>,
    poles: &'a Net<[Ivl; 3]>,
    n: Vec3,
    /// The heights along the sides `u` least and most, `v` least and most, once asked.
    sides: [Option<Ivl>; 4],
}

impl<'a> Rows<'a> {
    fn new(net: &'a NurbsSurface<3>, poles: &'a Net<[Ivl; 3]>, n: Vec3) -> Self {
        Self {
            net,
            poles,
            n,
            sides: [None; 4],
        }
    }

    /// The hull of the heights along the `first` or the last side of the net across `axis`. A unit
    /// for every [`READS`] poles, the first time; `None` where the budget is spent or `stop` set.
    fn side(
        &mut self,
        axis: ParamAxis,
        first: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Ivl> {
        let across_u = matches!(axis, ParamAxis::U);
        let at = usize::from(!across_u) * 2 + usize::from(!first);
        let kept = self.sides.get_mut(at)?;
        if kept.is_none() {
            let (rows, columns) = (self.poles.nrows(), self.poles.ncols());
            let (count, long) = if across_u {
                (rows, columns)
            } else {
                (columns, rows)
            };
            budget.charge((long / READS) as u64).ok()?;
            let k = if first { 0 } else { count.checked_sub(1)? };
            *kept = if across_u {
                hull_over(self.poles.row(k)?.iter(), self.n, stop)
            } else {
                hull_over(self.poles.column(k)?, self.n, stop)
            };
        }
        *kept
    }
}

/// An enclosure of the heights over the box `over` of a pcurve: the surface's own over that box,
/// and the one from the nearest side of the net's domain ([`beside_a_side`]), each of which holds
/// them. `None` where the surface has none.
fn heights_on(
    surface: &Surface,
    rows: &mut Rows<'_>,
    over: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Ivl> {
    let own = surface.along(rows.n, over)?.range;
    Some(
        beside_a_side(surface, rows, over, budget, stop).map_or(own, |side| {
            Ivl::new(own.lo.max(side.lo), own.hi.min(side.hi))
        }),
    )
}

/// An enclosure of the heights over the box `over` of a pcurve, from the side of the net's domain
/// nearest to it: the hull of the heights of the poles along the side, on which the surface is the
/// curve of those poles, and as far again as the heights change over the way from the side. Their
/// slope is read over that whole way, from the side to the far end of the box: over the box alone it
/// says nothing of what lies between. The curve ends with the domain, so where the box runs past
/// an end of the side the way there from the end counts too. `None` for a net that does not end on
/// its poles, for a box beside the domain, and where the budget or the stop ends the read.
///
/// For a pcurve along the side the box itself says little: its image leans across the world's
/// axes, and an enclosure axis by axis is as wide as the edge is long.
fn beside_a_side(
    surface: &Surface,
    rows: &mut Rows<'_>,
    over: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Ivl> {
    let (net, n) = (rows.net, rows.n);
    let domain = net.domain();
    let along_v = over.x_length() < over.y_length();
    let (axis, [lo, hi], [from, to]) = if along_v {
        (
            ParamAxis::U,
            [over.x_min(), over.x_max()],
            [domain.x_min(), domain.x_max()],
        )
    } else {
        (
            ParamAxis::V,
            [over.y_min(), over.y_max()],
            [domain.y_min(), domain.y_max()],
        )
    };
    if !net.knot_vector(axis).is_clamped() {
        return None;
    }
    let first = lo - from < to - hi;
    let side = if first { from } else { to };
    let way = [lo.min(side), hi.max(side)];
    let [past_u, past_v] = past_domain(net, over)?;
    let (slope, on, past) = if along_v {
        let strip = Extent2d::from_bounds(way[0], over.y_min(), way[1], over.y_max())?;
        let a = surface.along(n, strip)?;
        (a.du, a.dv, past_v)
    } else {
        let strip = Extent2d::from_bounds(over.x_min(), way[0], over.x_max(), way[1])?;
        let a = surface.along(n, strip)?;
        (a.dv, a.du, past_u)
    };
    let row = rows.side(axis, first, budget, stop)?;
    Some(row + (Ivl::new(lo, hi) - Ivl::from(side)) * slope + past * on)
}

/// The step `k` of a walk that is a unit for every [`READS`] of its steps: `None` where it ends, the
/// budget spent or `stop` set.
fn step(k: usize, budget: &mut Budget, stop: &Stop) -> Option<()> {
    if k.is_multiple_of(READS) {
        stop.check().ok()?;
        budget.charge(u64::from(k > 0)).ok()?;
    }
    Some(())
}

/// The edges `shared` by their ids, a walk of [`step`]s: its stop is looked at and its units charged
/// before each block is read.
///
/// # Errors
///
/// [`HalvesEnd`] where `budget` ran out or `stop` was set on the way.
fn index_of(
    shared: impl Iterator<Item = EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<EdgeId>, HalvesEnd> {
    let mut all = BTreeSet::new();
    for (k, e) in shared.enumerate() {
        if step(k, budget, stop).is_none() {
            return Err(if stop.is_set() {
                HalvesEnd::Cancelled
            } else {
                HalvesEnd::Exhausted
            });
        }
        all.insert(e);
    }
    Ok(all)
}

/// The use `face` has of each of the edges `shared`, in the face's order, a unit each beside the
/// walk's ([`step`]); `None` where it uses one twice (a seam) or not at all.
fn uses_of<'a>(
    face: Face<'a>,
    shared: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Vec<Use<'a>>> {
    let mut found = BTreeSet::new();
    let mut uses = Vec::new();
    for (k, u) in face.uses().enumerate() {
        step(k, budget, stop)?;
        let e = u.edge().id();
        if shared.contains(&e) {
            budget.charge(1).ok()?;
            if !found.insert(e) {
                return None;
            }
            uses.push(u);
        }
    }
    (uses.len() == shared.len()).then_some(uses)
}

/// A unit normal of the plane through points of the shared edges: one end, the point farthest
/// from it, and the point farthest from the line through both (choices of method). Many planes
/// hold edges that run along one line: of those the one square to the way across it from the
/// corners of the one face to those of the other, on the mean. `None` where that way runs along
/// the line too, and where the budget or the stop ends the read. `shared` are the uses `face` has of
/// the edges ([`uses_of`], which is charged for their points).
fn plane_of(
    [face, other]: [Face<'_>; 2],
    shared: &[Use<'_>],
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Vec3> {
    let mut points: Vec<Point3> = Vec::new();
    for (k, u) in shared.iter().enumerate() {
        if k.is_multiple_of(READS) {
            stop.check().ok()?;
        }
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let (t0, t1) = (interval.min(), interval.max());
        points.extend((0..=POINTS).map(|k| {
            let s = f64::from(k) / f64::from(POINTS);
            curve.point(t0 + (t1 - t0) * s)
        }));
    }
    let farthest = |by: &dyn Fn(Point3) -> f64| {
        let mut most: Option<(f64, Point3)> = None;
        for (k, &p) in points.iter().enumerate() {
            if k.is_multiple_of(BLOCK) {
                stop.check().ok()?;
            }
            let far = by(p);
            if most.is_none_or(|(m, _)| far.total_cmp(&m).is_ge()) {
                most = Some((far, p));
            }
        }
        most.map(|(_, p)| p)
    };
    let from = *points.first()?;
    let line = farthest(&|p| (p - from).length())? - from;
    let unit = |n: Vec3, scale: f64| {
        let len = n.length();
        (len.is_finite() && len > f64::EPSILON.sqrt() * scale).then(|| n / len)
    };
    let off = (farthest(&|p| (p - from).cross(line).length())? - from).cross(line);
    if let Some(n) = unit(off, line.dot(line)) {
        return Some(n);
    }
    let along = unit(line, 0.0)?;
    let way = middle(other, from, budget, stop)? - middle(face, from, budget, stop)?;
    unit(way - along * way.dot(along), way.length())
}

/// The mean of the starts of the face's edges, from `origin`; `None` for a face without edges and
/// where the walk ends ([`step`]).
fn middle(face: Face<'_>, origin: Point3, budget: &mut Budget, stop: &Stop) -> Option<Vec3> {
    let (mut sum, mut count) = (Vec3::new(0.0, 0.0, 0.0), 0.0);
    for (k, u) in face.uses().enumerate() {
        step(k, budget, stop)?;
        sum += u.edge().start().point() - origin;
        count += 1.0;
    }
    (count > 0.0).then(|| sum / count)
}

/// [`super::beside`] with the direction, the range and the rise of the module doc. perf: a unit for
/// every [`PLACES`] points of the pcurve enclosed, and [`JET`] for each jet of the surface; `None` where the
/// budget ends it.
fn beside(
    surface: &Surface,
    c: &Crease<'_>,
    cell: Extent2d,
    n: Vec3,
    allowed: f64,
    budget: &mut Budget,
) -> Option<bool> {
    let (t0, t1) = c.span;
    let whole = c.pcurve.enclose_over(t0, t1);
    let across_u = whole.x.hi - whole.x.lo < whole.y.hi - whole.y.lo;
    let [u, v] = [
        Ivl::new(cell.x_min(), cell.x_max()),
        Ivl::new(cell.y_min(), cell.y_max()),
    ];
    let (d, Ivl { lo, hi }) = if across_u {
        (Vec2::new(1.0, 0.0), v)
    } else {
        (Vec2::new(0.0, 1.0), u)
    };
    let at = |t: f64| {
        let p = c.pcurve.enclose_over(t, t);
        if across_u { p.y } else { p.x }
    };
    let rising = at(t0).mid() <= at(t1).mid();
    // The last parameter from the edge's low side proved at or below `lo`, and the last from its
    // high side proved at or above `hi`; the end itself where none is.
    let (low_end, high_end) = if rising { (t0, t1) } else { (t1, t0) };
    let mut places = 0;
    let mut last = |from: f64, to: f64, holds: &dyn Fn(f64) -> bool| {
        let (mut yes, mut no) = (from, to);
        for _ in 0..HALVINGS {
            let mid = f64::midpoint(yes, no);
            // No number left between the two: every further step would answer the same.
            if mid == yes {
                break;
            }
            places += 1;
            if holds(mid) {
                yes = mid;
            } else if mid == no {
                break;
            } else {
                no = mid;
            }
        }
        yes
    };
    let ta = last(low_end, high_end, &|t| at(t).hi <= lo);
    let tb = last(high_end, low_end, &|t| at(t).lo >= hi);
    let past = (Ivl::from(at(ta).hi) - Ivl::from(lo))
        .hi
        .max((Ivl::from(hi) - Ivl::from(at(tb).lo)).hi)
        .max(0.0);
    let (ta, tb) = (ta.min(tb), ta.max(tb));
    budget.charge(places / PLACES).ok()?;
    if !past.is_finite() || ta >= tb {
        return Some(false);
    }
    let p = c.pcurve.enclose_over(ta, tb);
    let s = if across_u { u - p.x } else { v - p.y };
    let rise = |climb: Ivl, beyond: Option<Ivl>| {
        let room = beyond.map_or(c.rise, |b| c.rise + Ivl::new(-b.hi, b.hi));
        let by = s * climb;
        // None of the heights left: no common point is in the cell.
        let (lo, hi) = (room.lo.max(by.lo), room.hi.min(by.hi));
        Ivl::from(if lo > hi { 0.0 } else { lo.abs().max(hi.abs()) })
    };
    let decided = |known| {
        held(
            surface,
            c,
            cell,
            (ta, tb),
            (n, known),
            (d, past),
            rise,
            allowed,
        )
    };
    budget.charge(JET).ok()?;
    if decided(None) {
        return Some(true);
    }
    // perf: the heights' own form only where the jet's axis by axis leaves the cell undecided
    budget.charge(JET).ok()?;
    let Some(climb) = climb_of(surface, cell, p, n, across_u) else {
        return Some(false);
    };
    budget.charge(JET).ok()?;
    Some(decided(Some(climb)))
}

/// An enclosure of the climb `n . J d` over the hull of `cell` and the edge's range `p`, `d` the
/// chart's axis across the edge, from the Bernstein form of the heights `n . S` themselves.
///
/// The jet's three coordinates, each enclosed for itself, lose what they have in common: in a
/// plane that leans across the world's axes their sum is as wide as the partial turns within the
/// plane, and beside the point where a ridge dies out, where the climb goes to zero with the
/// distance, it then keeps no sign however small the cell. `None` for a surface that is no net.
///
/// Along a side of the net the edge's range is outside the net's domain by a rounding, and the
/// form over a strip that narrow says nothing. The box is taken on past such an end by its own
/// width, where the net's end piece runs on: a larger box holds the smaller one's climbs.
fn climb_of(
    surface: &Surface,
    cell: Extent2d,
    p: Point2<Ivl>,
    n: Vec3,
    across_u: bool,
) -> Option<Ivl> {
    let Surface::Nurbs(net) = surface else {
        return None;
    };
    let domain = net.domain();
    let past = |cell: [f64; 2], p: Ivl, [from, to]: [f64; 2]| {
        let (lo, hi) = (cell[0].min(p.lo), cell[1].max(p.hi));
        let width = hi - lo;
        let narrow = |by: f64| by > 0.0 && by <= f64::EPSILON * width;
        let lo = if narrow(from - lo) { lo - width } else { lo };
        let hi = if narrow(hi - to) { hi + width } else { hi };
        [lo, hi]
    };
    let [u0, u1] = past(
        [cell.x_min(), cell.x_max()],
        p.x,
        [domain.x_min(), domain.x_max()],
    );
    let [v0, v1] = past(
        [cell.y_min(), cell.y_max()],
        p.y,
        [domain.y_min(), domain.y_max()],
    );
    let hull = Extent2d::from_bounds(u0, v0, u1, v1)?;
    let heights = [[n.x, n.y, n.z], [0.0; 3], [0.0; 3]];
    let jet = surface.jet_over_mapped(hull, &heights)?;
    Some(if across_u { jet.su.x } else { jet.sv.x })
}

#[cfg(test)]
mod tests {
    //! Closed forms: the sheet `(10 u, 5 v, -4 u v)`, flat at `u = 0` and ever steeper from there,
    //! and its mirror image in the plane `y = 0`. They meet along the x axis alone, in a ridge that
    //! runs out in a point at the origin, where the two have one tangent plane.
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::sync::Arc;

    use super::*;
    use crate::cross::{keep_for_last, without_the_share};
    use crate::{Finding, Undecided, Why};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{
        Brep, Document, Draft, EdgeGeom, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord,
        UseGeom, VertexRecord,
    };
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::budget::Stop;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_num::vector2d::Point2;
    use scx_nurbs::{Approach, KnotVector};
    use scx_nurbs_surface::Net;

    /// A bilinear sheet's corners at `(u, v)` = `(0, 0)`, `(0, 1)`, `(1, 0)`, `(1, 1)`.
    type Sheet = [[f64; 3]; 4];

    const HALF: Sheet = [
        [0.0; 3],
        [0.0, 5.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 5.0, -4.0],
    ];
    const MIRRORED: Sheet = [
        [0.0; 3],
        [0.0, -5.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, -5.0, -4.0],
    ];

    /// The two sheets joined along their sides `v = 0`, the x axis from 0 to 10. The net of the
    /// second starts at `from`, not above zero, its face at zero.
    fn joined(sheets: [Sheet; 2], from: f64) -> (Brep, EdgeId) {
        joined_in(1, sheets, from)
    }

    /// [`joined`], the second net in `spans` even spans along `u`: the same sheet on more poles.
    fn joined_in(spans: u32, sheets: [Sheet; 2], from: f64) -> (Brep, EdgeId) {
        let (b, shared) = split(1, spans, sheets, from);
        (b, shared[0])
    }

    /// [`joined_in`], the common side in `pieces` even edges.
    fn split(pieces: u32, spans: u32, sheets: [Sheet; 2], from: f64) -> (Brep, Vec<EdgeId>) {
        let doc = Document::default();
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let point = |p: [f64; 3]| Point3::new(p[0], p[1], p[2]);
        let ends = [sheets[0][0], sheets[0][2]].map(point);
        let us = |n: u32| (0..=n).map(move |i| f64::from(i) / f64::from(n));
        let on: Vec<_> = us(pieces)
            .map(|u| {
                let p = ends[0] + (ends[1] - ends[0]) * u;
                (u, p, d.add_vertex(VertexRecord::new(p)).unwrap())
            })
            .collect();
        let v = [on[0].2, on[on.len() - 1].2];
        let line = |d: &mut Draft, [p, q]: [Point3; 2], ends| {
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(p, q - p).unwrap()),
                interval: unit,
            };
            d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
        };
        let shared: Vec<_> = on
            .windows(2)
            .map(|w| line(&mut d, [w[0].1, w[1].1], [w[0].2, w[1].2]))
            .collect();
        for (sheet, (spans, from)) in sheets.into_iter().zip([(1, 0.0), (spans, from)]) {
            let far = [sheet[3], sheet[1]].map(point);
            let w = far.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
            let edges = [
                line(&mut d, [ends[1], far[0]], [v[1], w[0]]),
                line(&mut d, far, w),
                line(&mut d, [far[1], ends[0]], [w[1], v[0]]),
            ];
            let corners = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
            let corners = on
                .iter()
                .map(|&(u, ..)| [u, 0.0])
                .chain(corners.into_iter().skip(1));
            let corners: Vec<_> = corners.collect();
            let edges = shared.iter().copied().chain(edges);
            let uses = edges.zip(corners.windows(2)).map(|(e, c)| {
                let way = Vec2::new(c[1][0] - c[0][0], c[1][1] - c[0][1]);
                let trim = Line2::new(Point2::new(c[0][0], c[0][1]), way).unwrap();
                let geom = UseGeom::Pcurve {
                    curve: Curve2::Line(trim),
                    interval: unit,
                };
                EdgeUse::new(e, Sense::Forward, geom)
            });
            let loops = vec![LoopRecord::new(uses.collect())];
            let start = |a: [f64; 3], b: [f64; 3]| {
                let at = |i: usize| a[i] + (b[i] - a[i]) * from;
                [at(0), at(1), at(2)]
            };
            let sides = [
                [start(sheet[0], sheet[1]), start(sheet[2], sheet[3])],
                [sheet[1], sheet[3]],
            ];
            let us = us(spans);
            let row =
                |u: f64| sides.map(|[a, b]| [0, 1, 2].map(|i: usize| a[i] * (1.0 - u) + b[i] * u));
            let points: Vec<_> = us.clone().flat_map(row).collect();
            let knots = [0.0].into_iter().chain(us).chain([1.0]).collect();
            let net = NurbsSurface::new(
                KnotVector::new(1, knots).unwrap(),
                KnotVector::new(1, vec![from, from, 1.0, 1.0]).unwrap(),
                Net::new(points.len() / 2, 2, points).unwrap(),
                None,
            );
            let surface = Surface::Nurbs(Arc::new(net.unwrap()));
            d.add_face(FaceRecord::new(surface, [shell, shell], loops))
                .unwrap();
        }
        (d.finish(&doc).map_err(|u| u.cause).unwrap().0, shared)
    }

    fn answer(b: &Brep, edge: EdgeId, budget: &mut Budget) -> Result<bool, HalvesEnd> {
        answer_within(WORK, b, &[edge], budget)
    }

    fn answer_within(
        work: u64,
        b: &Brep,
        shared: &[EdgeId],
        budget: &mut Budget,
    ) -> Result<bool, HalvesEnd> {
        counted(work, b, shared, budget, &mut 0)
    }

    fn counted(
        work: u64,
        b: &Brep,
        shared: &[EdgeId],
        budget: &mut Budget,
        tests: &mut usize,
    ) -> Result<bool, HalvesEnd> {
        let faces: Vec<Face<'_>> = b.faces().collect();
        let zone = b.resolution().zone().mm();
        let faces = [faces[0], faces[1]];
        halves_within(
            work,
            faces,
            shared,
            zone,
            zone,
            &mut BTreeMap::new(),
            budget,
            &Stop::new(),
            tests,
        )
    }

    fn decided(b: &Brep, edge: EdgeId, budget: &mut Budget) -> bool {
        answer(b, edge, budget).unwrap()
    }

    fn crossings(b: &Brep) -> crate::Findings {
        crossings_on(b, Settings::new()).unwrap()
    }

    fn crossings_on(b: &Brep, settings: Settings) -> Result<crate::Findings, crate::CheckError> {
        let doc = Document::with_resolution(b.resolution());
        let (mut scratch, stop) = (Scratch::default(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        crate::faces_cross(b, &mut cx)
    }

    /// The sheet `(x, y, 4 x (1 - x))` along `x = 1/2`, its crest: level there, at the height 1,
    /// while both its sides are at 0. The way from a side climbs, whatever the slope at the end.
    #[test]
    fn the_heights_of_a_line_off_the_sides_hold_it() {
        let knots = |degree, ends: usize| {
            let k = [vec![0.0; ends], vec![1.0; ends]].concat();
            KnotVector::new(degree, k).unwrap()
        };
        let points = [0.0, 0.5, 1.0].iter().zip([0.0, 2.0, 0.0]);
        let points = points.flat_map(|(&x, z)| [[x, 0.0, z], [x, 1.0, z]]);
        let points = Net::new(3, 2, points.collect()).unwrap();
        let net = NurbsSurface::new(knots(2, 3), knots(1, 2), points, None).unwrap();
        let surface = Surface::Nurbs(Arc::new(net.clone()));
        let poles = net_poles(&net, STILL, &Stop::new()).unwrap().unwrap();
        let up = Vec3::new(0.0, 0.0, 1.0);
        let mut rows = Rows::new(&net, &poles, up);
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        for (at, height) in [(0.5, 1.0), (0.25, 0.75), (0.75, 0.75), (0.0, 0.0)] {
            let line = Extent2d::from_bounds(at, 0.0, at, 1.0).unwrap();
            let side = beside_a_side(&surface, &mut rows, line, budget, stop).unwrap();
            let both = heights_on(&surface, &mut rows, line, budget, stop).unwrap();
            for h in [side, both] {
                assert!(h.lo <= height && height <= h.hi, "{at}: {h:?}");
            }
            assert!(both.hi - both.lo < 1e-12, "{at}: {both:?}");
        }
    }

    /// The unit square at the height 2e-5, each corner of the weight `w`.
    fn weighted(w: f64) -> NurbsSurface<3> {
        let ends = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let corners = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]];
        let points = corners.map(|[x, y]| [x, y, 2e-5]).to_vec();
        let points = Net::new(2, 2, points).unwrap();
        let weights = Net::new(2, 2, vec![w; 4]).unwrap();
        NurbsSurface::new(ends(), ends(), points, Some(weights)).unwrap()
    }

    /// On weights of 2^-1060 every stored product of the height is zero: the net lies at 0, not at
    /// the 2e-5 it was given, and no poles are told for it. On weights of 3 it lies where it was
    /// given and is read there.
    #[test]
    fn a_net_is_read_as_it_is_stored() {
        let height_of =
            |net: &NurbsSurface<3>| net.point([0.0; 2], [Approach::Above; 2]).unwrap()[2];
        let lost = weighted(f64::from_bits(16_384));
        assert_eq!(height_of(&lost), 0.0);
        assert!(net_poles(&lost, STILL, &Stop::new()).unwrap().is_none());

        let (net, height) = (weighted(3.0), 2e-5);
        assert!((height_of(&net) - height).abs() < 1e-20);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let side = Extent2d::from_bounds(0.0, 0.0, 0.0, 1.0).unwrap();
        let poles = net_poles(&net, STILL, &Stop::new()).unwrap().unwrap();
        let surface = Surface::Nurbs(Arc::new(net.clone()));
        let along = beside_a_side(
            &surface,
            &mut Rows::new(&net, &poles, up),
            side,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        for h in [heights(&poles, up, &Stop::new()).unwrap(), along] {
            assert!(h.lo <= height && height <= h.hi, "{h:?}");
            assert!(h.hi - h.lo < 1e-15, "{h:?}");
        }
        let clear = |z: f64| {
            let at = [0.0, 0.0, z].map(Ivl::from);
            clear_of(&poles, &at, &mut Budget::unlimited(), &Stop::new())
        };
        assert!(!clear(height), "a point of the net");
        assert!(clear(height + 1e-5) && clear(height - 1e-5));
    }

    /// A box past an end of the domain is as far off the poles as the net runs on there, and one
    /// beside the domain is not read.
    #[test]
    fn a_box_past_the_domain_counts_the_way_there() {
        // the height is u v
        let points = vec![[0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [1.0; 3]];
        let ends = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = Net::new(2, 2, points).unwrap();
        let net = NurbsSurface::new(ends(), ends(), points, None).unwrap();
        let poles = net_poles(&net, STILL, &Stop::new()).unwrap().unwrap();
        let surface = Surface::Nurbs(Arc::new(net.clone()));
        let up = Vec3::new(0.0, 0.0, 1.0);
        let on = |v1: f64| {
            let side = Extent2d::from_bounds(1.0, 0.0, 1.0, v1).unwrap();
            beside_a_side(
                &surface,
                &mut Rows::new(&net, &poles, up),
                side,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        assert!(on(1.0).hi < 1.0 + 1e-15 && on(1.25).hi >= 1.25);
        let beside = Extent2d::from_bounds(0.0, 1.5, 1.0, 2.0).unwrap();
        assert_eq!(past_domain(&net, beside), None);
    }

    /// A box with a point of the hull in it is given up at that point, and no box is told clear there.
    #[test]
    fn a_box_on_the_hull_is_left_undecided() {
        let points = (0..100).flat_map(|i| (0..64).map(move |j| [f64::from(i), f64::from(j), 0.0]));
        let poles = Net::new(100, 64, points.map(|p| p.map(Ivl::from)).collect()).unwrap();
        let near = |r: f64| [40.5, 20.5, 0.0].map(|x| Ivl::new(x - r, x + r));
        for r in [1e-3, 1.0, 45.0] {
            assert!(
                !clear_of(&poles, &near(r), &mut Budget::unlimited(), &Stop::new()),
                "{r}"
            );
        }
        // the first pole lies in it: one scan
        let mut budget = Budget::unlimited();
        assert!(!clear_of(&poles, &near(45.0), &mut budget, &Stop::new()));
        assert_eq!(budget.used(), 100);
    }

    /// The reads of a net's poles are charged, and a stop ends the proof.
    #[test]
    fn the_poles_read_are_charged_and_a_stop_ends_it() {
        // 200 poles on the unit square, read once for a point above it
        let points = (0..10)
            .flat_map(|i| (0..20).map(move |j| [f64::from(i) / 9.0, f64::from(j) / 19.0, 0.0]));
        let poles = Net::new(10, 20, points.map(|p| p.map(Ivl::from)).collect()).unwrap();
        let above = [0.5, 0.5, 1.0].map(Ivl::from);
        let mut budget = Budget::new(3);
        assert!(clear_of(&poles, &above, &mut budget, &Stop::new()));
        assert_eq!(budget.used(), 3);
        assert!(!clear_of(&poles, &above, &mut Budget::new(2), &Stop::new()));

        // A unit less is the proof's end, never a word on the pair. On 32 spans from 0 it is the
        // reads of the last cell that are cut, a cell that also passes beside the edge.
        for (spans, from) in [(1, 0.0), (32, 0.0), (32, -0.4)] {
            let (b, edge) = joined_in(spans, [HALF, MIRRORED], from);
            let mut budget = Budget::new(1 << 20);
            assert!(decided(&b, edge, &mut budget));
            let used = budget.used();
            assert_eq!(answer(&b, edge, &mut Budget::new(used)), Ok(true));
            for limit in [0, 1, used / 2, used - 1] {
                let spent = answer(&b, edge, &mut Budget::new(limit));
                assert_eq!(spent, Err(HalvesEnd::Exhausted), "{spans} {from}: {limit}");
            }
        }
        let (b, edge) = joined([HALF, MIRRORED], 0.0);
        let faces: Vec<Face<'_>> = b.faces().collect();
        let (zone, stop) = (b.resolution().zone().mm(), Stop::new());
        stop.set();
        let faces = [faces[0], faces[1]];
        let mut budget = Budget::unlimited();
        let kept = &mut BTreeMap::new();
        let stopped = halves_clean(faces, &[edge], zone, zone, kept, &mut budget, &stop);
        assert_eq!(stopped, Err(HalvesEnd::Cancelled));
        assert_eq!(budget.used(), 0);
        // and none of the scans goes on past it
        let up = Vec3::new(0.0, 0.0, 1.0);
        assert!(!clear_of(&poles, &above, &mut Budget::unlimited(), &stop));
        assert_eq!(heights(&poles, up, &stop), None);
        let net = faces[0].surface().exact_net().unwrap();
        assert!(matches!(
            net_poles(net, STILL, &stop),
            Err(HalvesEnd::Cancelled)
        ));
    }

    /// A common side in many edges: what is read before the cells grows with the edges and not with
    /// their square, a spent budget ends it before it has begun, and so does a stop.
    #[test]
    fn a_joint_in_many_pieces_is_found_and_read_once() {
        let mut spent = Vec::new();
        for pieces in [128, 512] {
            let (b, shared) = split(pieces, 1, [HALF, MIRRORED], 0.0);
            // the two units of the poles, and none for the edges
            let mut budget = Budget::new(2);
            let ended = answer_within(WORK, &b, &shared, &mut budget);
            assert_eq!(ended, Err(HalvesEnd::Exhausted), "{pieces}");

            let faces: Vec<Face<'_>> = b.faces().collect();
            let all = shared.iter().copied().collect();
            let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
            let uses = uses_of(faces[0], &all, budget, &stop).unwrap();
            assert_eq!(uses.len(), shared.len());
            let faces = [faces[0], faces[1]];
            assert!(plane_of(faces, &uses, budget, &stop).is_some());
            spent.push(budget.used());

            let none = &mut Budget::new(0);
            assert!(uses_of(faces[0], &all, none, &stop).is_none());
            assert_eq!(none.used(), 1, "ends at the first edge");
            stop.set();
            let budget = &mut Budget::unlimited();
            assert!(uses_of(faces[0], &all, budget, &stop).is_none());
            assert!(plane_of(faces, &uses, budget, &stop).is_none());
            assert_eq!(budget.used(), 0);
        }
        assert!(spent[0] >= 128 && spent[1] <= 4 * spent[0], "{spent:?}");
        let (b, shared) = split(8, 1, [HALF, MIRRORED], 0.0);
        let whole = answer_within(WORK, &b, &shared, &mut Budget::unlimited());
        assert_eq!(whole, Ok(true));
    }

    /// The pair's edges are read in blocks of 64, the stop looked at and a unit charged before each past
    /// the first: a budget that ends or a stop set on the way leaves the rest of a large joint unread,
    /// whether the pair is asked to keep units for the proof or the proof itself.
    #[test]
    fn a_large_joint_is_read_in_blocks() {
        let (b, shared) = split(512, 1, [HALF, MIRRORED], 0.0);
        let run = |limit, stop_at: usize| {
            let (mut budget, stop, mut read) = (Budget::new(limit), Stop::new(), 0);
            let edges = shared.iter().copied().inspect(|_| {
                read += 1;
                if read == stop_at {
                    stop.set();
                }
            });
            let all = index_of(edges, &mut budget, &stop).map(|all| all.len());
            (all, budget.used(), read)
        };
        // the edge whose turn it is has been taken from the list when its block is refused
        assert_eq!(run(7, 0), (Ok(512), 7, 512));
        assert_eq!(run(6, 0), (Err(HalvesEnd::Exhausted), 7, 449));
        assert_eq!(run(0, 0), (Err(HalvesEnd::Exhausted), 1, 65));
        assert_eq!(run(7, 2), (Err(HalvesEnd::Cancelled), 0, 65));
        assert_eq!(run(7, 200), (Err(HalvesEnd::Cancelled), 3, 257));

        // two units for the poles, and three of the seven for the edges
        let faces: Vec<Face<'_>> = b.faces().collect();
        let (faces, zone) = ([faces[0], faces[1]], b.resolution().zone().mm());
        let mut asked = crate::gaps::PairAsked {
            allowed: zone,
            ..Default::default()
        };
        let shared = Arc::new(shared);
        let mut ask = |left: u64, stop: &Stop| {
            let mut budget = Budget::new(1 << 12);
            budget.record((1 << 12) - left);
            let ended = keep_for_last(faces, &shared, &mut budget, stop, &mut asked);
            (ended, without_the_share(&budget, &asked).1)
        };
        let stop = Stop::new();
        assert_eq!(ask(5, &stop), (Err(HalvesEnd::Exhausted), 0));
        let mut proof = Budget::new(5);
        let ended = answer_within(WORK, &b, &shared, &mut proof);
        assert_eq!((ended, proof.used()), (Err(HalvesEnd::Exhausted), 6));
        stop.set();
        assert_eq!(ask(5, &stop), (Err(HalvesEnd::Cancelled), 5));
        assert!(asked.last.is_none());
        assert_eq!(Arc::strong_count(&shared), 1);
    }

    /// What is set aside for the proof is taken from what is left once it is known that a plane may part
    /// the nets, on a grant partly used too: nothing is set aside that was spent, and the proof is
    /// handed all the pair has not spent.
    #[test]
    fn the_share_is_taken_from_what_the_poles_leave() {
        let (b, edge) = joined([HALF, MIRRORED], 0.0);
        let faces: Vec<Face<'_>> = b.faces().collect();
        let (faces, zone) = ([faces[0], faces[1]], b.resolution().zone().mm());
        let (shared, stop) = (Arc::new(vec![edge]), Stop::new());
        let mut read = Budget::new(16);
        assert_eq!(may_part(faces, &shared, zone, &mut read, &stop), Ok(true));
        let read = read.used();
        assert_eq!(read, 4);
        for (grant, left) in [(8, 4), (8, 5), (8, 6), (64, 4), (64, 5), (64, 7), (64, 64)] {
            let mut budget = Budget::new(grant);
            budget.record(grant - left);
            let mut out = crate::gaps::Found::default();
            out.asked.allowed = zone;
            let kept = keep_for_last(faces, &shared, &mut budget, &stop, &mut out.asked);
            assert_eq!(kept, Ok(()), "{left} of {grant}");
            let (share, list) = out.asked.last.as_ref().unwrap();
            assert!(Arc::ptr_eq(list, &shared));
            let unspent = left - read;
            assert_eq!(*share, (unspent / 2).min(grant / 4), "{left} of {grant}");
            assert_eq!(budget.used(), grant - unspent + share);
            // the search ends here: what it spent and the proof is handed make the grant
            let (spent, handed) = without_the_share(&budget, &out.asked);
            assert_eq!((spent, handed), (grant - unspent, unspent));
            // and with the search run out, the proof is handed the share and no more
            budget.record(grant);
            assert_eq!(
                without_the_share(&budget, &out.asked),
                (grant - share, *share)
            );
        }
        let mut budget = Budget::new(8);
        budget.record(5);
        let asked = &mut crate::gaps::PairAsked {
            allowed: zone,
            ..Default::default()
        };
        let short = keep_for_last(faces, &shared, &mut budget, &stop, asked);
        assert_eq!(short, Err(HalvesEnd::Exhausted));
        assert_eq!(without_the_share(&budget, asked), (8, 0));
    }

    /// The first open cell of a joint in 128 pieces asks 127 units to be held against them. A budget
    /// that lacks one of them walks none of their ends and does not ask the face; the last one
    /// buys the walk.
    #[test]
    fn a_spent_budget_buys_no_walk_over_the_edges() {
        let (b, shared) = split(128, 1, [HALF, MIRRORED], 0.0);
        let run = |limit| {
            let (mut budget, mut tests) = (Budget::new(limit), 0);
            let ended = counted(WORK, &b, &shared, &mut budget, &mut tests);
            assert_eq!(ended, Err(HalvesEnd::Exhausted), "{limit}");
            tests
        };
        assert_eq!([run(394), run(520)], [0, 0]);
        assert!(run(521) > 0);
    }

    /// A stop ends the search for an edge's image, and the allowance it falls back to is not read.
    #[test]
    fn a_stop_ends_an_image_with_no_bound() {
        let (b, _) = joined([HALF, MIRRORED], 0.0);
        let face = b.faces().next().unwrap();
        let u = face.uses().next().unwrap();
        let (zone, stop) = (b.resolution().zone().mm(), Stop::new());
        let bound = |stop: &Stop| {
            let budget = &mut Budget::unlimited();
            crate::gaps::trim_bound_until(u, [], zone, budget, stop).unwrap()
        };
        let image = |stop: &Stop| {
            let image = image_by(
                face,
                u,
                zone,
                &mut BTreeMap::new(),
                &mut Budget::unlimited(),
                stop,
            )?;
            Some(image.acc)
        };
        let found = bound(&stop);
        assert_eq!(image(&stop), Some(found));
        stop.set();
        assert!(bound(&stop) > found, "the search did not run");
        assert_eq!(image(&stop), None);
    }

    /// An image whose search the payer cut short is not kept: the next to ask, with enough, gets the
    /// measured one and not the allowance the first was left with.
    #[test]
    fn an_image_cut_short_by_the_payer_is_not_kept() {
        let (b, _) = joined([HALF, MIRRORED], 0.0);
        let face = b.faces().next().unwrap();
        let u = face.uses().next().unwrap();
        let (zone, stop) = (b.resolution().zone().mm(), Stop::new());
        let ask = |kept: &mut _, budget: &mut Budget| {
            image_by(face, u, zone, kept, budget, &stop).map(|image| image.acc)
        };
        let mut whole = Budget::new(1 << 20);
        let found = ask(&mut BTreeMap::new(), &mut whole);
        let need = whole.charged();
        assert!(found.is_some() && need > 0, "{need}");
        for left in 0..need {
            let mut kept = BTreeMap::new();
            let mut short = Budget::within(1 << 20, left);
            assert_eq!(ask(&mut kept, &mut short), None, "{left} of {need}");
            assert!(!short.pays(0), "{left} of {need}");
            let mut enough = Budget::within(1 << 20, need);
            assert_eq!(ask(&mut kept, &mut enough), found, "{left} of {need}");
        }
    }

    /// An image one proof of the pair measured is handed to the next for a unit; a stop or a spent
    /// budget hands out none.
    #[test]
    fn an_image_is_measured_once() {
        let (b, _) = joined([HALF, MIRRORED], 0.0);
        let face = b.faces().next().unwrap();
        let u = face.uses().next().unwrap();
        let (zone, stop) = (b.resolution().zone().mm(), Stop::new());
        let kept = &mut BTreeMap::new();
        let budget = &mut Budget::unlimited();
        let first = image_by(face, u, zone, kept, budget, &stop).unwrap().acc;
        let known = kept.get_mut(&face.id()).unwrap();
        let (edge, other) = (u.edge().id(), 0.25);
        assert_eq!(known.images.insert(edge, other), Some(first));
        // told apart from a second measuring by the number put in its place
        let mut again = |limit, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let acc = image_by(face, u, zone, kept, &mut budget, stop).map(|i| i.acc);
            (acc, budget.used())
        };
        assert_eq!(again(1, &stop), (Some(other), 1));
        assert_eq!(again(0, &stop).0, None);
        stop.set();
        assert_eq!(again(1, &stop), (None, 0));
    }

    /// Units are kept for the proof where a plane may part the nets, and not where the two sheets
    /// twist through each other about their edge, which leaves no plane to try.
    #[test]
    fn units_are_kept_only_where_a_plane_may_part_the_nets() {
        let twisted = |z: f64| [[0.0; 3], [0.0, 5.0, z], [10.0, 0.0, 0.0], [10.0, 5.0, -z]];
        for (sheets, may) in [
            ([HALF, MIRRORED], true),
            ([twisted(3.0), twisted(-3.0)], false),
        ] {
            let (b, edge) = joined(sheets, 0.0);
            let faces: Vec<Face<'_>> = b.faces().collect();
            let (faces, zone) = ([faces[0], faces[1]], b.resolution().zone().mm());
            let ask = |limit| {
                let mut budget = Budget::new(limit);
                let may = may_part(faces, &[edge], zone, &mut budget, &Stop::new());
                (may, budget.used())
            };
            let (told, spent) = ask(1 << 20);
            assert_eq!(told, Ok(may));
            assert!(spent < 16, "{spent}");
            assert_eq!(ask(spent - 1).0, Err(HalvesEnd::Exhausted));
            let mut short = Budget::within(1 << 20, spent - 1);
            let may = may_part(faces, &[edge], zone, &mut short, &Stop::new());
            assert_eq!(may, Err(HalvesEnd::Exhausted));
        }
    }

    /// Where the budget's payer has less than its limit ([`Budget::within`]) the proof ends at the first
    /// charge past what the payer has, and says so; with just enough it is the proof without a limit.
    #[test]
    fn the_proof_ends_where_its_payer_has_no_more() {
        let across = [
            [0.0; 3],
            [4.0, 5.0, -0.8],
            [10.0, 0.0, 0.0],
            [14.0, 5.0, -4.8],
        ];
        for other in [MIRRORED, across] {
            let (b, edge) = joined([HALF, other], 0.0);
            let on = |mut budget: Budget| (answer(&b, edge, &mut budget), budget.charged());
            let free = on(Budget::unlimited());
            let work = free.1;
            for payer in (0..work.min(64)).chain([work / 2, work - 1]) {
                let got = on(Budget::within(1 << 30, payer));
                assert_eq!(got.0, Err(HalvesEnd::Exhausted), "{payer} of {work}");
                // by one refused charge: a payer a unit short of what was charged ends it there too
                assert!(got.1 > payer, "{payer} of {work}");
                assert_eq!(
                    on(Budget::within(1 << 30, got.1 - 1)),
                    got,
                    "{payer} of {work}"
                );
            }
            assert_eq!(on(Budget::within(1 << 30, work)), free);
        }
    }

    /// A pair that is left open because who pays for the budget has no more is open for that
    /// ([`Why::Exhausted`]), however much its grant holds: not for a limit of the search's own, past
    /// which more would not help, nor for what its last question said. With enough to pay from it is
    /// the pair asked without a limit.
    #[test]
    fn a_pair_cut_short_by_its_payer_is_open_for_the_budget() {
        let chamfer = scx_record::read_text(
            include_str!("../../../../tests/data/tilted_chamfer.scx.txt"),
            &Document::default(),
            scx_record::Limits::default(),
        );
        for b in [joined([HALF, MIRRORED], 0.0).0, chamfer.unwrap()] {
            let pair: Vec<FaceId> = b.faces().map(Face::id).take(2).collect();
            let run = |mut budget: Budget| {
                let (touch, stop) = (crate::cross::Touching::Unasked, Stop::new());
                let pairs = [(pair[0], pair[1])];
                let f = crate::cross::run_pairs(&b, &pairs, touch, &mut budget, &stop).unwrap();
                assert!(f.list.is_empty(), "{:?}", f.list);
                (f.undecided, budget.charged())
            };
            let free = run(Budget::unlimited());
            assert!(free.0.is_empty(), "{:?}", free.0);
            let work = free.1;
            for payer in [0, 1, 2, 3, 10, 100, work / 2, work - 1] {
                // a grant at the most a pair may have, and one below it
                for limit in [1 << 30, 1 << 20] {
                    let (open, _) = run(Budget::within(limit, payer));
                    let spent = |u: &Undecided| {
                        matches!(
                            u,
                            Undecided::FacesCross {
                                why: Why::Exhausted,
                                ..
                            }
                        )
                    };
                    assert!(!open.is_empty(), "{payer} of {work}");
                    assert!(open.iter().all(spent), "{payer} of {work}: {open:?}");
                }
            }
            assert_eq!(run(Budget::within(1 << 30, work)), free);
        }
    }

    /// Two faces of the loft to a tangent tip, a pair whose search runs out: from one budget on, a unit
    /// under which the pair is open for the budget, the proof is asked after the search, on units set
    /// aside from it, and settles the pair.
    #[test]
    fn the_proof_settles_a_pair_whose_search_runs_out() {
        let text = include_str!("../../../../tests/data/loft_tangent_tip.scx.txt");
        let limits = scx_record::Limits::default();
        let b = scx_record::read_text(text, &Document::default(), limits).unwrap();
        let pair: Vec<FaceId> = b.faces().map(Face::id).take(2).collect();
        let run = |limit| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let touch = crate::cross::Touching::Unasked;
            let f = crate::cross::run_pairs(&b, &[(pair[0], pair[1])], touch, &mut budget, &stop);
            let f = f.unwrap();
            assert!(f.list.is_empty(), "{limit}: {:?}", f.list);
            assert!(budget.used() <= limit, "{limit}: {}", budget.used());
            f
        };
        let (mut short, mut enough) = (6000, 7500);
        while enough - short > 1 {
            let mid = u64::midpoint(short, enough);
            if run(mid).undecided.is_empty() {
                enough = mid;
            } else {
                short = mid;
            }
        }
        let (open, clean) = (run(short), run(enough));
        assert!(!open.undecided.is_empty() && clean.undecided.is_empty());
        // a unit less in the grant is at most one less for the proof, which then lacks its last
        let [Some((lacks, false)), Some((has, true))] = [open, clean].map(|f| {
            let spent = |u: &Undecided| {
                matches!(
                    u,
                    Undecided::FacesCross {
                        why: Why::Exhausted,
                        ..
                    }
                )
            };
            assert!(f.undecided.iter().all(spent), "{:?}", f.undecided);
            f.asked.settled
        }) else {
            panic!("the proof is asked on both, and settles the pair on the larger alone");
        };
        assert!(lacks < has && has < enough / 4, "{lacks} {has} of {enough}");
    }

    /// Between the search and the proof: a pair the search left open for its budget is settled by the
    /// proof; with the whole budget spent by then it stays open for it, and a stop set by then ends the
    /// check.
    #[test]
    fn a_budget_or_a_stop_that_ends_before_the_proof_is_named() {
        let (b, edge) = joined([HALF, MIRRORED], 0.0);
        let faces: Vec<Face<'_>> = b.faces().collect();
        let zone = b.resolution().zone().mm();
        let left_open = Undecided::FacesCross {
            a: faces[0].id(),
            b: faces[1].id(),
            depth: crate::cross::whole(),
            allowed: scx_num::units::Length::from_mm(zone),
            why: Why::Exhausted,
        };
        let ask = |mut budget: Budget, stop: &Stop| {
            let mut out = crate::gaps::Found::default();
            out.asked.allowed = zone;
            out.undecided.push(left_open);
            let (faces, kept) = ([faces[0], faces[1]], &mut BTreeMap::new());
            let ended = crate::cross::settled_last(
                faces,
                &[edge],
                zone,
                kept,
                (0, 0),
                &mut budget,
                stop,
                &mut out,
            );
            (ended.ok(), out.undecided.len())
        };
        let stop = Stop::new();
        assert_eq!(ask(Budget::new(1 << 20), &stop), (Some(true), 0));
        let mut spent = Budget::new(100);
        spent.record(100);
        assert_eq!(ask(spent, &stop), (Some(false), 1));
        stop.set();
        assert_eq!(ask(Budget::new(1 << 20), &stop), (None, 1));
    }

    /// Two sheets that pass through each other are proved apart on no budget, and no check of them
    /// is clean on any.
    #[test]
    fn sheets_that_cross_are_clean_on_no_budget() {
        let up = [
            [0.0; 3],
            [4.0, 5.0, -0.8],
            [10.0, 0.0, 0.0],
            [14.0, 5.0, -4.8],
        ];
        let down = [
            [0.0; 3],
            [0.0, -5.0, -3.0],
            [10.0, 0.0, 0.0],
            [10.0, 5.0, 0.0],
        ];
        for through in [up, down] {
            let (b, edge) = joined([HALF, through], 0.0);
            let whole = crossings(&b).spent.work;
            let doubled = (6..63).map(|k| 1 << k).take_while(|&l| l < whole / 4);
            for limit in (1..=64)
                .chain(doubled)
                .chain((1..=5).map(|k| whole * k / 4))
            {
                let proved = answer(&b, edge, &mut Budget::new(limit));
                assert!(!matches!(proved, Ok(true)), "{limit}");
                match crossings_on(&b, Settings::new().with_budget(limit)) {
                    Ok(f) => assert!(!f.is_clean(), "{limit} of {whole}"),
                    Err(e) => assert!(matches!(e, crate::CheckError::Exhausted { .. }), "{e:?}"),
                }
            }
        }
    }

    /// The four sides' heights are read once each, a unit for every 64 poles.
    #[test]
    fn a_side_of_the_net_is_read_once() {
        let (b, _) = joined_in(640, [HALF, MIRRORED], 0.0);
        let face = b.faces().nth(1).unwrap();
        let net = face.surface().exact_net().unwrap();
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let poles = net_poles(net, STILL, &stop).unwrap().unwrap();
        let mut rows = Rows::new(net, &poles, Vec3::new(0.0, 1.0, 0.0));
        for (axis, first, least, used) in [
            (ParamAxis::V, true, 0.0, 10),
            (ParamAxis::V, true, 0.0, 10),
            (ParamAxis::V, false, -5.0, 20),
            (ParamAxis::U, true, -5.0, 20),
            (ParamAxis::U, false, -5.0, 20),
        ] {
            let side = rows.side(axis, first, budget, &stop).unwrap();
            assert!(
                (side.lo - least).abs() < 1e-12,
                "{axis:?} {first}: {side:?}"
            );
            assert_eq!(budget.used(), used, "{axis:?} {first}");
        }
        let mut rows = Rows::new(net, &poles, Vec3::new(0.0, 1.0, 0.0));
        let short = &mut Budget::new(9);
        assert_eq!(rows.side(ParamAxis::V, true, short, &stop), None);
        stop.set();
        assert_eq!(rows.side(ParamAxis::V, true, budget, &stop), None);
    }

    /// The proof's own limit, here a small one: a direction that ends past it is declined, its last
    /// cell passed or not, and the caller's budget is not spent for it.
    #[test]
    fn past_its_own_limit_the_proof_declines() {
        let (b, edge) = joined_in(32, [HALF, MIRRORED], 0.0);
        let run = |work| {
            let mut budget = Budget::new(1 << 20);
            (answer_within(work, &b, &[edge], &mut budget), budget.used())
        };
        // the poles are read on the caller's budget
        let need = run(WORK).1 - 3;
        assert_eq!(run(need), (Ok(true), need + 3));
        assert_eq!(run(need - 1).0, Ok(false));
        assert_eq!(run(0).0, Ok(false));
    }

    #[test]
    fn a_ridge_that_runs_out_in_a_point_is_proved() {
        let (b, edge) = joined([HALF, MIRRORED], 0.0);
        assert!(decided(&b, edge, &mut Budget::new(1 << 20)));
        let f = crossings(&b);
        assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
    }

    /// The second sheet's net runs on 2 mm past the plane, outside its face: the first sheet's
    /// cells are told from it by the side their heights lie on.
    #[test]
    fn a_net_that_runs_past_the_plane_outside_its_face_is_proved() {
        let (b, edge) = joined([HALF, MIRRORED], -0.4);
        assert!(decided(&b, edge, &mut Budget::new(1 << 20)));
        let f = crossings(&b);
        assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
    }

    /// `(10 u + 4 v, 5 v, -v (0.8 + 4 u))` leaves the axis below the first sheet and comes up
    /// through it at `v = 1/2`: they cross in the line `(x, 5/2, -x/5)`, at a slope of 0.16.
    #[test]
    fn a_sheet_that_comes_up_through_the_other_is_found() {
        let through = [
            [0.0; 3],
            [4.0, 5.0, -0.8],
            [10.0, 0.0, 0.0],
            [14.0, 5.0, -4.8],
        ];
        let (b, edge) = joined([HALF, through], 0.0);
        assert!(!decided(&b, edge, &mut Budget::new(1 << 20)));
        let f = crossings(&b);
        let cross = |x: &Finding| matches!(x, Finding::FacesCross { .. });
        assert!(f.list.iter().any(cross), "{f:?}");
    }

    /// `(10 u, 5 v (2 u - 1), -3 v (1 - u))` hangs steeply through the plane at its middle and
    /// lies above the first sheet at `u = 1`: it crosses it on the way, where `8 u^2 = u + 3`, in
    /// a line up from the axis. At its foot the two have one tangent plane, and the walk along the
    /// axis may stall there: the crossing is found or the pair is left open, never clean.
    #[test]
    fn a_sheet_that_crosses_the_other_is_not_proved() {
        let through = [
            [0.0; 3],
            [0.0, -5.0, -3.0],
            [10.0, 0.0, 0.0],
            [10.0, 5.0, 0.0],
        ];
        let (b, edge) = joined([HALF, through], 0.0);
        assert!(!decided(&b, edge, &mut Budget::new(1 << 20)));
        let f = crossings(&b);
        assert!(!f.list.is_empty() || !f.undecided.is_empty(), "{f:?}");
    }
}
