// Written for solidcorex. Apache-2.0.
//! [`trim_by_dropped_curves`]: a body cut along curves dropped square onto its faces, keeping
//! the regions picked by points (`BO16b`; 75 §7; the pin's `trim_by_dropped_curves`,
//! `O/trim.rs:438`).
//!
//! The pieces are the ones already built, composed:
//!
//! 1. **Drop** (SF1). Each curve of each chain is dropped onto each face's surface by
//!    [`scx_surface::drop_curve`], in closed form. A piece whose box (grown by the zone) misses
//!    the face's box is not on the face. On a cylinder the foot keeps the point's height along
//!    the axis, so a curve whose height range misses the face's is not on it either, however
//!    its image is shaped.
//! 2. **Imprint** (`BO13b`). The pieces on one face are imprinted together by
//!    [`imprint_curves`], so a chain that ends on another chain's line cuts with it, whatever
//!    the order of the chains. A chain with an end hanging inside the face on its own
//!    ([`CutRefusal::Dangles`]) is taken from that face and the rest tried again; so is a
//!    chain that folds back on itself there ([`CutRefusal::Overlap`] of two of its own
//!    curves, a loop seen edge-on), and a piece that cuts nothing of the face
//!    ([`CutRefusal::Misses`]). On a face that is not a plane, a piece that is open, alone of
//!    its chain on the face, and whose box is clear of every edge of the face and of every
//!    other piece's box is one of the last two, so it is taken before the imprint fits its
//!    pcurve, by the boxes alone. Two chains sharing a stretch are refused. A face no chain
//!    bounds anything on stays as it is. Every chain must cut some face, and every curve must
//!    come near some face.
//! 3. **Regions and picks.** The cut lines are the edges the cut made (from faces alone, not
//!    the body's own edges or their pieces) whose two sides are pieces of one original face: a
//!    closed face's seam is not one, so a region across it stays one region. Faces that share
//!    an edge that is not a cut line are one region, and each point picks the region of the
//!    face nearest it, as [`trim`](crate::trim) does
//!    ([`TrimRefusal::AmbiguousPick`] for a point on a cut). The faces of the other regions go,
//!    with the edges and vertices only they used; what is left is a sheet.
//!
//! On a face that is not a plane a drop is imprinted by the uv route of
//! [`imprint_curves`](crate::imprint_curves). A curve with no closed drop onto it
//! ([`ProjectError::NeedsFitter`]) is dropped by [`fit_drop`] onto a cylinder, a sphere or a
//! ring torus (PF2963; the pin drops every curve by its `DropAndTrimCurve` march): the fit is
//! proved within the approximation tolerance of the exact drop, or the curve is
//! [`DroppedUnsupported::Unproven`]; onto a cone, a NURBS or another parametric face it is
//! still [`DroppedUnsupported::NeedsFitter`]. The kind decides the route: the closed form
//! where the pair has one, else the fit; nothing is tried twice.
//!
//! The body is operand 0 of the result's lineage. It is read only.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, FaceId, Operand, Origin};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::{round_down, round_up};
use scx_num::vector3d::Point3;
use scx_nurbs::fit::FitError;
use scx_surface::{
    CurveKind, DropFitError, ProjectError, Surface, SurfaceKind, drop_curve, fit_drop,
};

use crate::boolean::{NoItems, same_document};
use crate::error::{BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::imprint_curves::{Cut, CutRefusal, Imprinted, imprint_curves};
use crate::trim::{TrimRefusal, defect, picked_regions, regions, without};

/// One curve of the input: chain `chain`, curve `curve` of it, both by index.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Source {
    /// The chain.
    pub chain: usize,
    /// The curve in the chain.
    pub curve: usize,
}

/// Why dropped curves are refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum DroppedRefusal {
    /// No chain was given.
    NoChains,
    /// Chain `i` has no curve.
    EmptyChain(usize),
    /// A line was given with no interval: a dropped line must say which part of it counts.
    Unbounded(Source),
    /// The curve comes near no face of the body: its drop misses every face's box.
    LandsNowhere(Source),
    /// The chain (by index) lands on faces but bounds nothing on any of them: every face it
    /// reaches has an end of it hanging inside, or none of it inside.
    DoesNotCut(usize),
    /// Two curves share a stretch on a face.
    Overlap([Source; 2]),
    /// The curve is a line along the axis of a cylinder or cone face: every point of a circle
    /// of the surface is a foot. Also a curve that meets, within the zone, the points of a
    /// cylinder, sphere or torus face with no single foot (its axis, centre or centre circle),
    /// where its drop is not a curve.
    OnAxis(Source),
    /// The curve's drop onto a face cannot be built as a curve (an overflow).
    Unrepresentable(Source),
}

/// What dropped curves do not answer yet.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum DroppedUnsupported {
    /// The drop of the curve onto a face has no closed form: the fitter of step 5 answers it.
    /// The curve's kind and the surface's.
    NeedsFitter {
        /// The curve.
        source: Source,
        /// The face.
        face: FaceId,
        /// The curve's kind.
        curve: CurveKind,
        /// The surface's kind.
        surface: SurfaceKind,
    },
    /// The drop of the curve onto a face was fitted ([`fit_drop`]) but not proved within the
    /// approximation tolerance: a curve passing close to the surface's axis or centre.
    Unproven {
        /// The curve.
        source: Source,
        /// The face.
        face: FaceId,
        /// The fit's bound, past the aim (infinite where the fitter refused its source).
        bound: f64,
    },
}

const fn refused(c: DroppedRefusal) -> BooleanError {
    BooleanError::Refused(BooleanRefusal::Dropped(c))
}

/// [`fit_drop`]'s refusal of `source` on `face`, as the entry's.
fn not_fitted(e: DropFitError, source: Source, face: FaceId) -> BooleanError {
    let unsupported = |c| BooleanError::Unsupported(BooleanUnsupported::Dropped(c));
    match e {
        DropFitError::NoFitter { curve, surface } => unsupported(DroppedUnsupported::NeedsFitter {
            source,
            face,
            curve,
            surface,
        }),
        DropFitError::NoSingleFoot => refused(DroppedRefusal::OnAxis(source)),
        DropFitError::Fit(FitError::Exhausted(x)) => BooleanError::of_budget(x),
        DropFitError::Fit(FitError::Stopped(_)) => BooleanError::Cancelled,
        DropFitError::Unproven { bound, .. } => unsupported(DroppedUnsupported::Unproven {
            source,
            face,
            bound,
        }),
        // The fitter's own refusals of the source: not proved either.
        _ => unsupported(DroppedUnsupported::Unproven {
            source,
            face,
            bound: f64::INFINITY,
        }),
    }
}

/// A piece of a drop to imprint on the face being cut.
struct Piece {
    source: Source,
    cut: Cut,
    /// A box holding the piece, grown by the zone.
    reach: Extent3d,
    /// On a curved face, its two ends are more than twice the zone apart; `false` on a plane.
    open: bool,
}

/// `body` cut along `chains` dropped square onto its faces, keeping the regions the points in
/// `keep` pick (module docs). A chain is the curves that together bound something (a closed
/// loop, or a run that ends on the faces' edges or on another chain); each curve is its
/// [`Cut`], a line with its interval and a circle whole or over an arc.
///
/// Built in `body.edit()`. Where no region is dropped the cut body is returned whole; the
/// cut lines are the edges whose origins are faces of the body alone.
///
/// # Errors
///
/// - [`DroppedRefusal`] (as [`BooleanRefusal::Dropped`]): no chain or an empty one, a line with
///   no interval, a curve near no face, a chain that bounds nothing, curves that share a
///   stretch, a line along the axis of a cylinder or cone;
/// - [`TrimRefusal`] (as [`BooleanRefusal::Trim`]): no point, a point not finite, a point on a
///   cut ([`TrimRefusal::AmbiguousPick`]);
/// - [`DroppedUnsupported`] (as [`BooleanUnsupported::Dropped`]): a drop with no closed form;
/// - [`BooleanUnsupported::Cut`]: as [`imprint_curves`] (on a plane a drop that is not a line
///   or a circle, an ellipse for one);
/// - [`BooleanRefusal::OtherDocument`], the budget, the stop flag and defects as the other
///   entries.
pub fn trim_by_dropped_curves<C: AsRef<[Cut]>>(
    body: &Brep,
    chains: &[C],
    keep: &[Point3],
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    same_document(body, Operand::from_raw(0), cx)?;
    if chains.is_empty() {
        return Err(refused(DroppedRefusal::NoChains));
    }
    if let Some(i) = chains.iter().position(|c| c.as_ref().is_empty()) {
        return Err(refused(DroppedRefusal::EmptyChain(i)));
    }
    if keep.is_empty() {
        return Err(BooleanError::Refused(BooleanRefusal::Trim(
            TrimRefusal::NoPicks,
        )));
    }
    if let Some(i) = keep.iter().position(|p| !p.is_finite()) {
        return Err(BooleanError::Refused(BooleanRefusal::Trim(
            TrimRefusal::NotFinite(i),
        )));
    }
    // Each curve with the extent that counts.
    let mut sources: Vec<(Source, &Curve, Extent1d)> = Vec::new();
    for (chain, cuts) in chains.iter().enumerate() {
        for (curve, cut) in cuts.as_ref().iter().enumerate() {
            let source = Source { chain, curve };
            let extent = match (cut.curve(), cut.interval()) {
                (_, Some(e)) => e,
                (Curve::Circle(_), None) => {
                    Extent1d::new(0.0, core::f64::consts::TAU).ok_or_else(defect)?
                }
                _ => return Err(refused(DroppedRefusal::Unbounded(source))),
            };
            sources.push((source, cut.curve(), extent));
        }
    }
    let res = cx.doc.resolution();
    let zone = res.zone().mm();
    let mut budget = cx.budget();
    let originals: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let mut now: Option<Brep> = None;
    let mut changes: Option<Changes> = None;
    let mut landed: BTreeSet<Source> = BTreeSet::new();
    let mut cut_chains: BTreeSet<usize> = BTreeSet::new();
    // Each face of the cut body that is a piece of an original face, with that face.
    let mut origin: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    // 1. and 2.: face by face.
    for f in originals {
        cx.stop.check()?;
        let cur = now.as_ref().unwrap_or(body);
        let view = cur.face(f).ok_or_else(defect)?;
        let face_box = view.bounding_box().ok_or_else(defect)?;
        let surface = view.surface().clone();
        let curved = !matches!(surface, Surface::Plane(_));
        let mut pieces: Vec<Piece> = Vec::new();
        for &(source, curve, extent) in &sources {
            let drop = |e: ProjectError| match e {
                ProjectError::OnAxis => Err(refused(DroppedRefusal::OnAxis(source))),
                ProjectError::Image(_) => Err(refused(DroppedRefusal::Unrepresentable(source))),
                ProjectError::NeedsFitter {
                    curve: ck,
                    surface: sk,
                } => Err(BooleanError::Unsupported(BooleanUnsupported::Dropped(
                    DroppedUnsupported::NeedsFitter {
                        source,
                        face: f,
                        curve: ck,
                        surface: sk,
                    },
                ))),
                // seen edge-on: no curve on this face
                _ => Ok(Vec::new()),
            };
            // A cylinder's foot keeps the height along its axis: a curve at other heights
            // than the face's is not on it, whatever the shape of its drop.
            if let Surface::Cylinder(cy) = &surface {
                let b = curve_box(curve, extent, 0.0).ok_or_else(defect)?;
                let axis = *cy.frame().z();
                let o = cy.frame().origin();
                let [lo, hi] = b.span_along(o, axis);
                let [flo, fhi] = face_box.span_along(o, axis);
                if lo > fhi + zone || hi < flo - zone {
                    continue;
                }
            }
            // No closed drop: the fitted one, where the kind has a closed foot (PF2963).
            let found = match drop_curve(curve, extent, &surface, res) {
                Ok(p) => p,
                Err(ProjectError::NeedsFitter { .. }) => {
                    match fit_drop(curve, extent, &surface, res, &mut budget, cx.stop) {
                        Ok(p) => vec![p],
                        Err(e) => return Err(not_fitted(e, source, f)),
                    }
                }
                Err(e) => drop(e)?,
            };
            for p in found {
                let b = curve_box(&p.curve, p.extent, zone).ok_or_else(defect)?;
                if b.are_disjoint(&face_box, 0.0) {
                    continue;
                }
                landed.insert(source);
                // Read on a curved face only, where the imprint fits pcurves before it refuses.
                let open = curved && is_open(&p.curve, p.extent, zone).ok_or_else(defect)?;
                pieces.push(Piece {
                    source,
                    cut: Cut::over(p.curve, p.extent),
                    reach: b,
                    open,
                });
            }
        }
        // On a curved face, a piece alone of its chain here, open, and clear of the face's
        // edges and of every other piece meets nothing: it hangs inside the face or misses
        // it, and leaves either way, before the imprint fits its pcurve. (On a plane the
        // imprint's own refusal costs no more than these boxes.)
        let mut clear = Vec::new();
        for (i, p) in pieces.iter().enumerate() {
            if !p.open {
                continue;
            }
            let alone = pieces.iter().enumerate().all(|(j, q)| {
                j == i || (q.source.chain != p.source.chain && p.reach.are_disjoint(&q.reach, 0.0))
            });
            if !alone {
                continue;
            }
            let mut apart = true;
            for u in view.uses() {
                let e = edge_reach(u.edge(), zone).ok_or_else(defect)?;
                if !p.reach.are_disjoint(&e, 0.0) {
                    apart = false;
                    break;
                }
            }
            if apart {
                clear.push(i);
            }
        }
        if !clear.is_empty() {
            let mut i = 0;
            pieces.retain(|_| {
                i += 1;
                !clear.contains(&(i - 1))
            });
        }
        // Imprinted together; a chain left hanging, or a piece that cuts nothing, leaves.
        let done = loop {
            if pieces.is_empty() {
                break None;
            }
            let cuts: Vec<Cut> = pieces.iter().map(|p| p.cut.clone()).collect();
            match imprint_curves(cur, f, &cuts, cx) {
                Ok(imprinted) => break Some(imprinted),
                Err(BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Dangles(i)))) => {
                    let chain = pieces.get(i).ok_or_else(defect)?.source.chain;
                    pieces.retain(|p| p.source.chain != chain);
                }
                Err(BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Misses(i)))) => {
                    if i >= pieces.len() {
                        return Err(defect());
                    }
                    pieces.remove(i);
                }
                Err(BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Overlap([i, j])))) => {
                    let at = |k: usize| pieces.get(k).map(|p| p.source).ok_or_else(defect);
                    let (p, q) = (at(i)?, at(j)?);
                    if p.chain != q.chain {
                        return Err(refused(DroppedRefusal::Overlap([p, q])));
                    }
                    // A chain that folds back on itself on this face (seen edge-on, a loop
                    // drops onto a segment run twice) bounds nothing here.
                    pieces.retain(|c| c.source.chain != p.chain);
                }
                Err(e) => return Err(e),
            }
        };
        let Some(imprinted) = done else { continue };
        budget.charge(imprinted.done.report.work)?;
        for p in &pieces {
            cut_chains.insert(p.source.chain);
        }
        for r in &imprinted.regions {
            origin.insert(r.face, f);
        }
        let Imprinted {
            done:
                Done {
                    body: out,
                    changes: step,
                    ..
                },
            ..
        } = imprinted;
        changes = Some(match changes.take() {
            None => step,
            Some(c) => c.then(step, &out, |o| o),
        });
        now = Some(out);
    }
    if let Some((s, _, _)) = sources.iter().find(|(s, _, _)| !landed.contains(s)) {
        return Err(refused(DroppedRefusal::LandsNowhere(*s)));
    }
    if let Some(chain) = (0..chains.len()).find(|c| !cut_chains.contains(c)) {
        return Err(refused(DroppedRefusal::DoesNotCut(chain)));
    }
    let (Some(cut), Some(changes)) = (now, changes) else {
        return Err(defect());
    };
    // 3. Regions: faces joined across an edge that is not a cut line.
    for face in origin.keys() {
        cut.face(*face).ok_or_else(defect)?;
    }
    // A cut line is an edge the cut made, from faces alone: the body's own edges and their
    // pieces are not, though a closed face's seam has that face on both sides (PF2978: a
    // region across the seam stays one region, as the pin's untagged edges give).
    let made = |e: EdgeId| {
        changes
            .edges
            .origins(e)
            .is_some_and(|o| o.iter().all(|x| matches!(x, Origin::Face(_))))
    };
    let lines: BTreeSet<EdgeId> = cut
        .edges()
        .filter(|e| {
            let sides: Vec<Option<&FaceId>> = e.fins().map(|fin| origin.get(&fin.face)).collect();
            made(e.id()) && matches!(sides.as_slice(), [Some(a), Some(b)] if a == b)
        })
        .map(Edge::id)
        .collect();
    let region = regions(&cut, &lines);
    let kept = picked_regions(&cut, &region, keep, &mut budget, cx)?;
    let removed: BTreeSet<FaceId> = region
        .iter()
        .filter(|(_, r)| !kept.contains(r))
        .map(|(&f, _)| f)
        .collect();
    cx.stop.check()?;
    if removed.is_empty() {
        return Ok(Done::new(cut, changes, Report::empty(budget.used())));
    }
    let (out, then) = without(&cut, &removed, cx)?;
    let changes = changes.then(then, &out, |o| o);
    Ok(Done::new(out, changes, Report::empty(budget.used())))
}

/// Whether the ends of `curve` over `extent` are more than twice `zone` apart along some axis.
/// A line's are `(b - a) |d_i|` apart on axis `i`, bounded below in floats; any other curve's
/// are told by their boxes grown by `zone`.
fn is_open(curve: &Curve, extent: Extent1d, zone: f64) -> Option<bool> {
    if let Curve::Line(l) = curve {
        let d = l.direction();
        let run = round_down(extent.max() - extent.min());
        let apart = [d.x, d.y, d.z]
            .into_iter()
            .map(|c| round_down(run * c.abs()))
            .fold(0.0, f64::max);
        return Some(apart > 2.0 * zone);
    }
    let end = |t: f64| Extent1d::point(t).and_then(|e| curve_box(curve, e, zone));
    Some(end(extent.min())?.are_disjoint(&end(extent.max())?, 0.0))
}

/// A box holding edge `e`, grown by its accuracy and the zone as [`Edge::bounding_box`] is,
/// in closed form for a line or a circle. A line's is the hull of its two ends, each
/// `o + t d` bounded outward in floats; a circle's is its whole circle's, within
/// `r (|x_i| + |y_i|)` of its centre on each axis (`r sqrt(x_i² + y_i²)` at most), which reads
/// no angle. Any other edge's is its bounding box, filled on first read.
fn edge_reach(e: Edge<'_>, zone: f64) -> Option<Extent3d> {
    let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
        return e.bounding_box();
    };
    let grow = round_up(e.accuracy().map_or(0.0, |r| r.acc.length().mm()) + zone);
    // Each axis's least and greatest, before the growth.
    let axes: [(f64, f64); 3] = match curve {
        Curve::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            let (a, b) = (interval.min(), interval.max());
            [(o.x, d.x), (o.y, d.y), (o.z, d.z)].map(|(o, d)| {
                let (lo_a, lo_b) = (
                    round_down(o + round_down(a * d)),
                    round_down(o + round_down(b * d)),
                );
                let (hi_a, hi_b) = (round_up(o + round_up(a * d)), round_up(o + round_up(b * d)));
                (lo_a.min(lo_b), hi_a.max(hi_b))
            })
        }
        Curve::Circle(c) => {
            let f = c.frame();
            let (o, x, y) = (f.origin(), f.x().as_vec(), f.y().as_vec());
            let r = c.radius().mm();
            [(o.x, x.x, y.x), (o.y, x.y, y.y), (o.z, x.z, y.z)].map(|(o, a, b)| {
                let h = round_up(r * round_up(a.abs() + b.abs()));
                (round_down(o - h), round_up(o + h))
            })
        }
        _ => return e.bounding_box(),
    };
    let [(xl, xh), (yl, yh), (zl, zh)] =
        axes.map(|(l, h)| (round_down(l - grow), round_up(h + grow)));
    Extent3d::from_bounds(xl, yl, zl, xh, yh, zh)
}

/// A box holding `curve` over `extent`, grown by `by`.
fn curve_box(curve: &Curve, extent: Extent1d, by: f64) -> Option<Extent3d> {
    let p = curve.enclose_over(extent.min(), extent.max());
    Extent3d::from_bounds(p.x.lo, p.y.lo, p.z.lo, p.x.hi, p.y.hi, p.z.hi)?.expanded(by)
}
