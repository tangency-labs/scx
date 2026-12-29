// Written for solidcorex. Apache-2.0.
//! A face rebuilt as a one-face sheet whose surface has a control net to edit (the pin's
//! kernel `topology::brep::sheet::editable_sheet`, with its `face_spline_sheet`,
//! `exact_form_sheet` and `coons_patch_of_loop`). The body read is unchanged.
//!
//! - **A NURBS surface** has a net already: `None`.
//! - **A plane**: the Coons patch of its edges ([`coons`]), a NURBS surface whose box is the
//!   whole face. The face has one loop of three or four edges; each edge is a side, taken
//!   in the loop's order so the patch's `v = 0` side is the loop's first edge and the patch
//!   faces the face's way. With three, the fourth side is the point where the third meets
//!   the first (a three-sided patch). Every point of the patch is an affine combination of
//!   points of the edges, so it lies in their plane. A patch that folds is refused
//!   ([`EditableUnsupported::Folds`]): decided from its net where that decides (a net
//!   facing the face's way on every span, or a corner of the net facing away by more than
//!   the zone, as at a dart-shaped outline's reflex corner); otherwise by the pin's test
//!   (its normal not the face's at a point of a 5 by 5 grid inside its box), which is
//!   sampled, so the sheet is [`Basis::Sampled`] owing [`Owed::CoonsFold`]. The pin builds a
//!   dart whose fold its grid misses; a folded patch is refused here (truth over the pin,
//!   `bug:coons-spline-fold-missed-by-grid`).
//! - **Any other surface** with an exact NURBS form ([`Surface::to_nurbs`]: a cylinder, a
//!   cone, a sphere, a torus, a revolved or extruded surface): that form over the face's
//!   box, on a sheet over the whole of it ([`nurbs_sheet`]), exact. Only for a face that is
//!   its box in uv: one loop, each use's pcurve an axis line on a side of the box (a line, a
//!   spline that is a segment, or an angle line along the arc parameter at one height) or a point (a pole). The pin asks for the surface's whole natural box; a face that is a part of
//!   it but still a box of its own is made here too, as nothing of its boundary is lost.
//!   A face trimmed inside its box would lose its trims ([`EditableUnsupported::NotBox`]),
//!   and a surface with no exact form (an offset, a sweep) is
//!   [`EditableUnsupported::NoForm`].

use core::fmt;

use core::cmp::Ordering;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, FaceId, UseGeom};
use scx_curve::{AngleAxis, Curve, Curve2};
use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::predicates::orient3d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{ProceduralError, Surface, SurfaceError};
use std::sync::Arc;

use crate::face_nurbs::nurbs_sheet;
use crate::patch::{PatchError, PatchSide, coons};
use crate::{Made, MakeError};

/// The sheet [`editable_sheet`] makes: its one face and how far it is proved.
#[derive(Debug, Clone, PartialEq)]
pub struct Editable {
    /// The face.
    pub face: FaceId,
    /// `Some(Basis::Sampled { owed: Owed::CoonsFold })` for a plane's Coons patch (its
    /// no-fold verdict is sampled); `None` for an exact form, which owes nothing.
    pub basis: Option<Basis>,
}

/// A face [`editable_sheet`] does not rebuild, by name.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum EditableUnsupported {
    /// A planar face with more than one loop (holes).
    Holes,
    /// A planar face of other than three or four edges.
    Sides {
        /// How many it has.
        count: usize,
    },
    /// A planar face with a collapsed edge.
    Collapsed,
    /// A planar face whose Coons patch folds: its normal is not the face's at a point of the
    /// grid inside its box (an outline that is not convex enough).
    Folds,
    /// A planar face whose edges the Coons patch does not take ([`EditableError::Patch`] says why
    /// to a caller of [`editable_sheet`]).
    NoPatch,
    /// A face that is not its box in uv: more than one loop, or a use whose pcurve is not an
    /// axis line on a side of the box.
    NotBox,
    /// A surface with no exact NURBS form (an offset, a sweep).
    NoForm,
}

impl fmt::Display for EditableUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Holes => f.write_str("a planar face with holes"),
            Self::Sides { count } => write!(f, "a planar face of {count} edges, not three or four"),
            Self::Collapsed => f.write_str("a planar face with a collapsed edge"),
            Self::Folds => f.write_str("the Coons patch of the plane's edges folds"),
            Self::NoPatch => f.write_str("the plane's edges make no Coons patch"),
            Self::NotBox => f.write_str("the face is not its box in uv"),
            Self::NoForm => f.write_str("the surface has no exact NURBS form"),
        }
    }
}

/// Why [`editable_sheet`] made no sheet.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum EditableError {
    /// The body has no such face.
    NoFace(FaceId),
    /// The face is valid but not rebuilt here.
    Unsupported(EditableUnsupported),
    /// The Coons patch of a plane's edges was not made.
    Patch(PatchError),
    /// The exact form's sheet was not made.
    Make(MakeError),
    /// The exact form was not made.
    Surface(SurfaceError),
}

impl EditableError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoFace(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Patch(e) => e.kind(),
            Self::Make(e) => e.kind(),
            Self::Surface(e) => e.kind(),
        }
    }
}

impl fmt::Display for EditableError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoFace(_) => f.write_str("no such face in the body"),
            Self::Unsupported(u) => write!(f, "no editable sheet of the face: {u}"),
            Self::Patch(e) => write!(f, "the Coons patch of a plane's edges: {e}"),
            Self::Make(e) => write!(f, "the sheet of an exact form: {e}"),
            Self::Surface(e) => write!(f, "an exact form: {e}"),
        }
    }
}

impl std::error::Error for EditableError {}

impl From<EditableUnsupported> for EditableError {
    fn from(u: EditableUnsupported) -> Self {
        Self::Unsupported(u)
    }
}

/// Face `face` of `body` as a one-face sheet whose surface has a control net to edit, its
/// whole box the face (module docs); `None` for a face on a NURBS surface, which has one.
///
/// # Errors
///
/// [`EditableError::NoFace`] for a face `body` does not hold; [`EditableError::Unsupported`]
/// by name (module docs); [`EditableError::Patch`] from the Coons patch,
/// [`EditableError::Surface`] from the exact form and [`EditableError::Make`] from its
/// sheet.
pub fn editable_sheet(
    body: &Brep,
    face: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Option<Made<Editable>>, EditableError> {
    let f = body.face(face).ok_or(EditableError::NoFace(face))?;
    match f.surface() {
        Surface::Nurbs(_) => Ok(None),
        Surface::Plane(_) => spline_sheet(body, face, cx).map(Some),
        surface => {
            let bx = face_box(body, face)?;
            let form = surface.to_nurbs(&bx).map_err(|e| match e {
                SurfaceError::Procedural(ProceduralError::Inexact { .. }) => {
                    EditableError::Unsupported(EditableUnsupported::NoForm)
                }
                e => EditableError::Surface(e),
            })?;
            let made = nurbs_sheet(form, None, cx).map_err(EditableError::Make)?;
            Ok(Some(Made {
                body: made.body,
                faces: Editable {
                    face: made.faces,
                    basis: None,
                },
            }))
        }
    }
}

/// The box in uv that face `face` of `body` is: its one loop's uses each an axis line on a
/// side of the box, or a point on a side (a pole). The box's sides are where the axis lines
/// lie, so they are read, not computed; a direction with no axis line along it (a sphere's
/// `v`, its ends poles) takes the uses' extent.
fn face_box(body: &Brep, face: FaceId) -> Result<Extent2d, EditableError> {
    let f = body.face(face).ok_or(EditableError::NoFace(face))?;
    let mut loops = f.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return Err(EditableUnsupported::NotBox.into());
    };
    // Across u: a line with `d.x == 0` lies at `u = o.x`; across v likewise.
    let (mut at_u, mut at_v) = (Vec::new(), Vec::new());
    let mut ends: Vec<Point2> = Vec::new();
    for u in lp.uses() {
        match u.geom() {
            UseGeom::Pcurve {
                curve: Curve2::Line(l),
                interval,
            } => {
                let (o, d) = (l.origin(), l.direction());
                for t in [interval.min(), interval.max()] {
                    ends.push(Point2::new(o.x + t * d.x, o.y + t * d.y));
                }
                if d.x == 0.0 {
                    at_u.push(o.x);
                } else if d.y == 0.0 {
                    at_v.push(o.y);
                } else {
                    return Err(EditableUnsupported::NotBox.into());
                }
            }
            UseGeom::Pcurve {
                curve: Curve2::AngleLine(l),
                interval,
            } if l.rate() == 0.0 => {
                // An iso line in the arc parameter: its other coordinate is `other`.
                for t in [interval.min(), interval.max()] {
                    ends.push(l.point(t));
                }
                match l.axis() {
                    AngleAxis::U => at_v.push(l.other()),
                    AngleAxis::V => at_u.push(l.other()),
                }
            }
            // A segment written as a spline, as solidcore's records hold a straight pcurve
            // (PF11328): the line its two points lie on.
            UseGeom::Pcurve {
                curve: curve @ Curve2::Nurbs(n),
                interval,
            } => {
                let Some([a, b]) = n.segment() else {
                    return Err(EditableUnsupported::NotBox.into());
                };
                let d = n.domain();
                for t in [interval.min(), interval.max()] {
                    ends.push(if t == d.min() {
                        Point2::from(a)
                    } else if t == d.max() {
                        Point2::from(b)
                    } else {
                        curve.point(t)
                    });
                }
                match (a[0] == b[0], a[1] == b[1]) {
                    (true, false) => at_u.push(a[0]),
                    (false, true) => at_v.push(a[1]),
                    _ => return Err(EditableUnsupported::NotBox.into()),
                }
            }
            UseGeom::Point(p) => ends.push(*p),
            UseGeom::Pcurve { .. } => return Err(EditableUnsupported::NotBox.into()),
        }
    }
    let span = |sides: &[f64], of: fn(&Point2) -> f64| {
        let values: Vec<f64> = if sides.is_empty() {
            ends.iter().map(of).collect()
        } else {
            sides.to_vec()
        };
        values
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], &x| {
                [a.min(x), b.max(x)]
            })
    };
    let [u0, u1] = span(&at_u, |p| p.x);
    let [v0, v1] = span(&at_v, |p| p.y);
    let on_side = |x: f64, [a, b]: [f64; 2]| x == a || x == b;
    let sides_held =
        at_u.iter().all(|&x| on_side(x, [u0, u1])) && at_v.iter().all(|&y| on_side(y, [v0, v1]));
    // A pole lies on a side too. The loop is closed, so with every piece of it on the box's
    // sides it is the box's outline.
    let poles_held = lp.uses().all(|u| match u.geom() {
        UseGeom::Point(p) => on_side(p.x, [u0, u1]) || on_side(p.y, [v0, v1]),
        UseGeom::Pcurve { .. } => true,
    });
    if !(sides_held && poles_held) {
        return Err(EditableUnsupported::NotBox.into());
    }
    Extent2d::from_bounds(u0, v0, u1, v1).ok_or_else(|| EditableUnsupported::NotBox.into())
}

/// The plane face `face` of `body` rebuilt as the Coons patch of its edges (module docs; the
/// pin's `face_spline_sheet`).
fn spline_sheet(
    body: &Brep,
    face: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Made<Editable>, EditableError> {
    let f = body.face(face).ok_or(EditableError::NoFace(face))?;
    let mut loops = f.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return Err(EditableUnsupported::Holes.into());
    };
    let count = lp.uses().len();
    if !(3..=4).contains(&count) {
        return Err(EditableUnsupported::Sides { count }.into());
    }
    let mut sides = Vec::with_capacity(4);
    for u in lp.uses() {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return Err(EditableUnsupported::Collapsed.into());
        };
        sides.push(PatchSide::new(curve.clone(), *interval));
    }
    if count == 3 {
        // The fourth side stays where the loop starts (where the third edge meets the first).
        let defect = |why| EditableError::Patch(PatchError::Defect { why });
        let p = lp
            .uses()
            .next()
            .map(|u| u.start().point().to_array())
            .ok_or_else(|| defect("a first edge"))?;
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])
            .map_err(|_| defect("a point side's knots"))?;
        let at = NurbsCurve::new(knots, vec![p, p], None).map_err(|_| defect("a point side"))?;
        let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| defect("the unit interval"))?;
        sides.push(PatchSide::new(Curve::Nurbs(Arc::new(at)), unit));
    }
    let sides: [PatchSide; 4] = sides
        .try_into()
        .map_err(|_| EditableError::Patch(PatchError::Defect { why: "four sides" }))?;
    let mut budget = cx.budget();
    let made = cx
        .metered(&mut budget, |cx| coons(&sides, cx))
        .map_err(EditableError::Patch)?;
    let patch = made
        .body
        .face(made.faces.face)
        .ok_or(EditableError::Patch(PatchError::Defect {
            why: "the patch's face",
        }))?
        .surface();
    // No fold: the patch faces the face's way inside its box. Decided from its net where
    // that decides; otherwise the pin's 5 by 5 grid, sampled.
    let Surface::Plane(plane) = f.surface() else {
        return Err(EditableError::Patch(PatchError::Defect {
            why: "a plane face",
        }));
    };
    let Surface::Nurbs(net) = patch else {
        return Err(EditableError::Patch(PatchError::Defect {
            why: "a NURBS patch",
        }));
    };
    // The fold's reading grows with the net's spans and degrees, on what the patch left.
    let work = fold_work(net);
    cx.scratch.note_charged(work);
    cx.stop
        .check()
        .map_err(|_| EditableError::Patch(PatchError::Stopped))?;
    budget
        .charge(work)
        .map_err(|e| EditableError::Patch(PatchError::Exhausted(e)))?;
    let front = f
        .surface()
        .normal(Point2::new(0.0, 0.0), [Approach::Above; 2])
        .ok_or(EditableError::Patch(PatchError::Defect {
            why: "the plane's normal",
        }))?;
    let basis = match net_faces_front(net, plane.frame(), *front) {
        Some(true) => None,
        Some(false) => return Err(EditableUnsupported::Folds.into()),
        None if corner_faces_away(net, plane.frame(), *front, body.resolution().zone().mm()) => {
            return Err(EditableUnsupported::Folds.into());
        }
        None => {
            sampled_faces_front(patch, net.domain(), *front)?;
            Some(Basis::Sampled {
                owed: Owed::CoonsFold,
            })
        }
    };
    Ok(Made {
        body: made.body,
        faces: Editable {
            face: made.faces.face,
            basis,
        },
    })
}

/// The units the fold's reading of `net` costs: one per 32 determinants [`net_faces_front`] takes
/// of each span, and the points [`sampled_faces_front`] reads.
fn fold_work(net: &NurbsSurface<3>) -> u64 {
    let count = |axis| {
        let k = net.knot_vector(axis);
        let p = k.degree() as u64;
        (p, (k.point_count() as u64).saturating_sub(p))
    };
    let ((p, us), (q, vs)) = (count(ParamAxis::U), count(ParamAxis::V));
    let triples = [(p + 1) * (q + 1), p * (q + 1), (p + 1) * q]
        .into_iter()
        .fold(1_u64, u64::saturating_mul);
    let spans = us.saturating_mul(vs);
    spans
        .saturating_mul(triples.div_ceil(32))
        .saturating_add(29)
}

/// How far in from each corner of a Coons patch's box (a fraction of each side) its normal is
/// read for a fold: the pin's `CORNER_IN` (`topology::brep::sheet`, #33814).
const CORNER_IN: f64 = 1e-4;

/// The pin's fold test (`face_spline_sheet`): the patch's normal faces `front` at every point
/// of a 5 by 5 grid inside its box `bx` and next to each of its corners ([`CORNER_IN`] in from
/// each side: a dart's patch folds only near its reflex corner, which the grid misses; a corner
/// itself, where a three-sided patch collapses, has no normal to read), else
/// [`EditableUnsupported::Folds`].
fn sampled_faces_front(patch: &Surface, bx: Extent2d, front: Vec3) -> Result<(), EditableError> {
    let (lo, hi) = (bx.min(), bx.max());
    let steps = (1..=5).map(|i| f64::from(i) / 6.0);
    let grid = steps
        .clone()
        .flat_map(|fu| steps.clone().map(move |fv| (fu, fv)));
    let corners = [
        (CORNER_IN, CORNER_IN),
        (1.0 - CORNER_IN, CORNER_IN),
        (CORNER_IN, 1.0 - CORNER_IN),
        (1.0 - CORNER_IN, 1.0 - CORNER_IN),
    ];
    for (fu, fv) in grid.chain(corners) {
        let uv = Point2::new(lo.x + (hi.x - lo.x) * fu, lo.y + (hi.y - lo.y) * fv);
        let faces = patch
            .normal(uv, [Approach::Above; 2])
            .is_some_and(|n| n.dot(front) > 0.0);
        if !faces {
            return Err(EditableUnsupported::Folds.into());
        }
    }
    Ok(())
}

/// Whether the planar patch `net` (in `frame`'s plane) faces `front` everywhere, decided from
/// its control net; `None` where the net does not decide.
///
/// In plane coordinates `(x, y)` with `x × y` along `front`, the patch is `X = (w x, w y, w)`
/// and the sign of its Jacobian is that of `D = det[X, X_u, X_v]` (over `w^3`, `w > 0`). On a
/// span, `X`, `X_u` and `X_v` are non-negative combinations of the span's homogeneous points,
/// of their differences along `u` and of those along `v` (each derivative's control point a
/// difference times a positive factor), so `D` is a non-negative combination of the
/// determinants of every triple of them, each weighted by a product of basis functions that
/// is positive inside the span. Every determinant `>= 0`, with one `> 0` on each span: `D > 0`
/// inside every span and `>= 0` on the box, so no point faces away (`Some(true)`). Every one
/// `< 0`: it faces away everywhere (`Some(false)`). The signs are exact (`orient3d`) on the
/// plane coordinates of the net as stored. A weight that is not positive, or mixed signs,
/// does not decide ([`corner_faces_away`] then decides a fold at a corner).
fn net_faces_front(net: &NurbsSurface<3>, frame: &Frame, front: Vec3) -> Option<bool> {
    let (mut ex, mut ey) = (*frame.x(), *frame.y());
    if ex.cross(ey).dot(front) < 0.0 {
        core::mem::swap(&mut ex, &mut ey);
    }
    let o = frame.origin();
    let points = net.points();
    let weights = net.weights();
    let (rows, cols) = (points.nrows(), points.ncols());
    let mut x = Vec::with_capacity(rows * cols);
    for i in 0..rows {
        for j in 0..cols {
            let p = Point3::from_array(*points.get(i, j)?);
            let w = weights.map_or(Some(1.0), |n| n.get(i, j).copied())?;
            if w.partial_cmp(&0.0) != Some(Ordering::Greater) {
                return None;
            }
            let d = p - o;
            x.push(Point3::new(w * d.dot(ex), w * d.dot(ey), w));
        }
    }
    let at = |i: usize, j: usize| x.get(i * cols + j).copied();
    let spans = |kv: &KnotVector| {
        let k = kv.knots();
        let p = kv.degree();
        (p..kv.point_count())
            .filter(|&s| k.get(s) < k.get(s + 1))
            .map(move |s| (s - p, s))
            .collect::<Vec<_>>()
    };
    let (su, sv) = (
        spans(net.knot_vector(ParamAxis::U)),
        spans(net.knot_vector(ParamAxis::V)),
    );
    let origin = Point3::new(0.0, 0.0, 0.0);
    // Every span has a positive determinant; some determinant is negative; every one is.
    let (mut each_span_pos, mut any_neg, mut all_neg) = (true, false, true);
    for &(i0, i1) in &su {
        for &(j0, j1) in &sv {
            let mut a = Vec::new();
            let (mut bu, mut bv) = (Vec::new(), Vec::new());
            for i in i0..=i1 {
                for j in j0..=j1 {
                    let here = at(i, j)?;
                    a.push(here);
                    if i > i0 {
                        bu.push((here - at(i - 1, j)?).to_point());
                    }
                    if j > j0 {
                        bv.push((here - at(i, j - 1)?).to_point());
                    }
                }
            }
            let mut span_pos = false;
            for &p in &a {
                for &b in &bu {
                    for &c in &bv {
                        match orient3d(p, b, c, origin) {
                            Ordering::Greater => {
                                span_pos = true;
                                all_neg = false;
                            }
                            Ordering::Less => any_neg = true,
                            Ordering::Equal => all_neg = false,
                        }
                    }
                }
            }
            each_span_pos &= span_pos;
        }
    }
    if all_neg {
        Some(false)
    } else if each_span_pos && !any_neg {
        Some(true)
    } else {
        None
    }
}

/// Whether the planar patch `net` (in `frame`'s plane) faces away from `front` at a corner of
/// its net by more than `zone`: a fold for certain (a dart's reflex corner, which the pin's
/// sampled grid may miss). At a corner of a clamped net the patch is the corner point `p`
/// and its derivatives are the differences to its neighbours along u and v (`du`, `dv`, each
/// times a positive factor, a weight ratio for a rational net), so its normal there faces
/// `front` as `du x dv` does. A corner counts only where each neighbour stands more than
/// `zone` beyond the line through `p` along the other (`du x dv < -zone max(|du|, |dv|)`):
/// a corner between two edges in line (a tangent join, where the stored net may lean
/// either way by a rounding) is left to the grid.
fn corner_faces_away(net: &NurbsSurface<3>, frame: &Frame, front: Vec3, zone: f64) -> bool {
    let (mut ex, mut ey) = (*frame.x(), *frame.y());
    if ex.cross(ey).dot(front) < 0.0 {
        core::mem::swap(&mut ex, &mut ey);
    }
    let clamped = [ParamAxis::U, ParamAxis::V]
        .iter()
        .all(|&a| net.knot_vector(a).is_clamped());
    let points = net.points();
    let (rows, cols) = (points.nrows(), points.ncols());
    let (Some(n), Some(m), true) = (rows.checked_sub(1), cols.checked_sub(1), clamped) else {
        return false;
    };
    if n == 0 || m == 0 {
        return false;
    }
    let at = |i: usize, j: usize| {
        points.get(i, j).map(|&q| {
            let d = Point3::from_array(q) - frame.origin();
            (d.dot(ex), d.dot(ey))
        })
    };
    // each corner (i, j) with its neighbours along u (`ni`) and along v (`nj`)
    let corners = [
        (0, 0, 1, 1),
        (n, 0, n - 1, 1),
        (0, m, 1, m - 1),
        (n, m, n - 1, m - 1),
    ];
    corners.into_iter().any(|(i, j, ni, nj)| {
        let (Some(p), Some(pu), Some(pv)) = (at(i, j), at(ni, j), at(i, nj)) else {
            return false;
        };
        // the differences forward along u and along v
        let sign = |toward_far: bool| if toward_far { 1.0 } else { -1.0 };
        let du = ((pu.0 - p.0) * sign(i == 0), (pu.1 - p.1) * sign(i == 0));
        let dv = ((pv.0 - p.0) * sign(j == 0), (pv.1 - p.1) * sign(j == 0));
        let cross = du.0 * dv.1 - du.1 * dv.0;
        let reach = fmath::hypot(du.0, du.1).max(fmath::hypot(dv.0, dv.1));
        cross < -zone * reach
    })
}

impl scx_brep::Located for EditableError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoFace(c0) => c0.loci(),
            Self::Patch(c0) => c0.loci(),
            Self::Make(c0) => c0.loci(),
            Self::Unsupported(..) | Self::Surface(..) => Vec::new(),
        }
    }
}
