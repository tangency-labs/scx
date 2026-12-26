// Written for solidcorex. Apache-2.0.
//! A curve projected onto a body along a direction (row `IN4`, the pin's
//! `topology::api_projection::project_curve_onto_brep`): each face's surface takes the
//! curve's image ([`scx_surface::project_curve`], exact for the kinds it answers), and the
//! image is cut to the face.
//!
//! | pin | here |
//! |---|---|
//! | `project_curve_onto_brep(k, brep, curve, dir, out)` | [`project_curve_onto_body`]; a missing body or curve cannot be written |
//! | `NoProjectedCurves` when nothing lands | an empty answer |
//! | `brep::create_parallel_projection_curves(subset_faces)` | the face loop over all faces or `faces` |
//! | `surface.create_parallel_projection_curves` over the face's uv domain | [`scx_surface::project_curve`] onto the face's surface |
//! | `surface.create_parallel_projection_curves` with no closed form: `create_linear_sweep` both ways, `do_intersection` with the surface | the fitter below, Sampled [`Owed::ProjectFit`] |
//! | `face2::create_curves_by_trimming`: `classify_curve` at 20 steps, keep `Face`/`Edge` runs, skip degenerate ones | the exact cut where it has a closed form, else the sampled trim, Sampled [`Owed::ProjectTrim`] |
//!
//! One path is chosen per face and piece (research 86 `IN4b`):
//!
//! - **Exact cut.** When the image's uv curve on the face's surface
//!   ([`pcurve_of`]) is a line, circle or ellipse, and every boundary pcurve of the face is a
//!   line, circle, ellipse or a straight angle line (a circle about a surface's axis, at one
//!   height), the cuts are the certified crossings of the image with each boundary curve in
//!   uv ([`scx_planar::crossings`], conics as rational quadratic pieces of at most a quarter
//!   turn), each placed at the middle of its proved bracket. Between two cuts the image does
//!   not cross the boundary, so one point in the middle of each run says whether it is on
//!   the face. The runs are Certified under [`Claim::CutAtBoundary`], bounded by the widest
//!   bracket's chord. A crossing the certified arithmetic leaves undecided, or a pair it
//!   does not take yet, falls back to the sampled trim for that piece.
//! - **Sampled trim.** Otherwise the image is read at [`STEPS`] even steps of each piece,
//!   each point placed against the face (its foot on the surface within coincidence and
//!   inside or near its loops, as [`face_uv`](crate::face_uv) reads it), each change of side
//!   bisected until the two points are within coincidence, and the runs whose middle is on
//!   the face kept. A run shorter than a step that enters and leaves between two samples is
//!   not seen: that is the proof owed.
//! - **Fitter.** A face whose surface has no closed form for the curve takes the pin's
//!   fallback: the curve as a NURBS curve, swept both ways along the direction
//!   ([`scx_ssi::views::both_ways`], twice the pin's `4 * max_distance` reach about the
//!   curve), meets the surface over the face's uv extent in the general intersector
//!   ([`scx_ssi::general::intersect`]); each branch is cut by the sampled trim and owes
//!   [`Owed::ProjectFit`]. Touch points and coincident regions of the sweep and the surface
//!   give no run.

use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use scx_brep::{Brep, Entity, Face, FaceId, UseGeom, UvSide};
use scx_curve::nurbs_form::FormMap;
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{CrossError, Curve2 as Uv, crossings};
use scx_ssi::SsiError;
use scx_ssi::analytic::Contact;
use scx_surface::{ProjectError, Surface, pcurve_of, project_curve};

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::geom::{coincidence, face_foot};

/// The even steps each image piece is read at before its changes of side are bisected: the
/// pin's `create_curves_by_trimming` classifies at 20.
pub const STEPS: usize = 20;

/// The bisection's last step: a change of side is placed within coincidence well before
/// this many halvings of a step.
const HALVINGS: usize = 64;

/// One run of a curve's image on one face.
#[derive(Debug, Clone, PartialEq)]
pub struct OnFace {
    /// The face the run lies on.
    pub face: FaceId,
    /// The image's curve on the face's surface.
    pub curve: Curve,
    /// The run, on [`Self::curve`]'s parameter.
    pub extent: Extent1d,
    /// The part of the source curve's extent this run is the image of; `None` where the
    /// surface keeps only the ends of the whole image (a cylinder's arc,
    /// [`Projected::kept`]).
    pub from: Option<Extent1d>,
    /// Certified ([`Claim::CutAtBoundary`]) where the image and the face's boundary have
    /// closed forms in uv; Sampled ([`Owed::ProjectTrim`]) where the cut is sampled, and
    /// ([`Owed::ProjectFit`]) where the image itself is the fitter's traced branch.
    pub basis: Basis,
    /// What a result built from this run owes for the fitter's intersector, empty where it owes
    /// nothing ([`scx_ssi::general::Traced::debts`]: [`Owed::ScxRetry`] where a crossing run was
    /// written by the dense cubic after the march's proof of it refused, row PF1216;
    /// [`Owed::NodeArmRead`] where a branch was found by reading a node's arm). The query holds no
    /// `cx`: a caller that holds one notes it there.
    pub owes: Vec<Owed>,
}

/// `curve` over `extent` projected along `along` onto the body's faces, or onto `faces` only,
/// and cut to each face: the runs of the image on the faces, by face and then along the
/// image. Nothing lands when the answer is empty. Faces whose surface the direction runs
/// along, whose image is a point or a segment, or whose axis the curve lies on take no image
/// and give no run ([`ProjectError::Along`], [`Flattened`](ProjectError::Flattened),
/// [`OnAxis`](ProjectError::OnAxis)). Each run's basis says which path cut it (module docs).
///
/// `fit_within` is how near the fitter's curves keep to the true image: the pin's
/// `approx_tol_3d` (`ParallelProjectionOptions`; SolidCraft's projection asks a millionth of the
/// body's size). The fitter's traced branch is re-traced to it by the pin's Hermite cubic
/// spans ([`scx_ssi::general::refit`]), as the pin's marcher emits its curves (row PF4627).
///
/// Work is one unit for each point placed against a face, plus the crossings' and the
/// intersector's own; `stop` is checked before each face and each piece.
///
/// # Errors
///
/// - Refused: a face in `faces` the body does not have.
/// - Unsupported: a face with no closed form for a curve whose exact NURBS form is refused
///   ([`BodyqUnsupported::NeedsFitter`]), the fitter's intersector not answering
///   ([`BodyqUnsupported::Fitter`]), or a NURBS face the inversion does not take.
/// - Defect: an image the curve kinds could not build, or a face whose loops cannot place a
///   point of it.
/// - Exhausted or Cancelled.
pub fn project_curve_onto_body(
    body: &Brep,
    faces: Option<&[FaceId]>,
    curve: &Curve,
    extent: Extent1d,
    along: UnitVec3,
    fit_within: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<OnFace>, BodyqError> {
    let ids: Vec<FaceId> = match faces {
        Some(ids) => {
            let mut ids = ids.to_vec();
            ids.sort_unstable();
            ids.dedup();
            ids
        }
        None => body.faces().map(Face::id).collect(),
    };
    let mut out = Vec::new();
    for id in ids {
        stop.check()?;
        let face = body
            .face(id)
            .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Face(id),
            }))?;
        let pieces = match project_curve(curve, extent, face.surface(), along, body.resolution()) {
            Ok(p) => p,
            Err(ProjectError::Along | ProjectError::Flattened | ProjectError::OnAxis) => continue,
            Err(ProjectError::NeedsFitter {
                curve: kind,
                surface,
            }) => {
                let Some((nurbs, back)) = nurbs_of(curve, extent) else {
                    return Err(BodyqError::Unsupported(BodyqUnsupported::NeedsFitter {
                        face: id,
                        curve: kind,
                        surface,
                    }));
                };
                fit(
                    body, face, &nurbs, back, along, fit_within, budget, stop, &mut out,
                )?;
                continue;
            }
            Err(_) => return Err(BodyqError::Defect(BodyqDefect::Surface { face: id })),
        };
        // An exact image lies on the face's surface: the face's own accuracy, as a cut at its
        // boundary is placed by the pcurves, whose bounds it holds; an edge's or vertex's own
        // record does not loosen it (research 98, PF2329 S3).
        let near = coincidence(body, face.accuracy());
        for piece in pieces {
            stop.check()?;
            let back = piece.kept.map(|k| move |t: f64| t * k.stretch() - k.by());
            let back = |t: f64| back.map(|b| b(t));
            let (cuts, basis) =
                match exact_cuts(body, face, &piece.curve, piece.extent, budget, stop)? {
                    Some((cuts, bound)) => (
                        cuts,
                        Basis::Certified(Cert {
                            claim: Claim::CutAtBoundary,
                            bound: Length::from_mm(bound),
                            method: Method::Bernstein,
                            reads: Reads::NONE,
                        }),
                    ),
                    None => (
                        sampled_cuts(near, face, &piece.curve, piece.extent, budget, stop)?,
                        Basis::Sampled {
                            owed: Owed::ProjectTrim,
                        },
                    ),
                };
            keep(
                near,
                face,
                &piece.curve,
                &cuts,
                &back,
                basis,
                budget,
                stop,
                &mut out,
            )?;
        }
    }
    Ok(out)
}

/// Whether the image's point at `t` lies on `face`: its foot on the surface within
/// coincidence, and inside or near the face's loops.
fn on(
    face: Face<'_>,
    near: f64,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let foot = face_foot(face, p, budget, stop)?;
    if foot.distance > near {
        return Ok(false);
    }
    match foot.side {
        Some(UvSide::Inside | UvSide::Near) => Ok(true),
        Some(UvSide::Outside) => Ok(false),
        None => Err(BodyqError::Defect(BodyqDefect::NoUvSide {
            face: face.id(),
        })),
    }
}

/// The sampled cuts of `curve` over `extent` by `face`: the ends and each change of side
/// among [`STEPS`] even steps, bisected to `near`, the distance from the face's surface
/// within which the image counts as on it ([`project_curve_onto_body`] and [`fit`] say why).
fn sampled_cuts(
    near: f64,
    face: Face<'_>,
    curve: &Curve,
    extent: Extent1d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, BodyqError> {
    let (lo, hi) = (extent.min(), extent.max());
    #[allow(clippy::cast_precision_loss)] // STEPS is 20.
    let at = |i: usize| -> f64 {
        if i == STEPS {
            hi
        } else {
            lo + (hi - lo) * (i as f64 / STEPS as f64)
        }
    };
    let mut cuts = vec![lo];
    let mut was = on(face, near, curve.point(lo), budget, stop)?;
    for i in 1..=STEPS {
        let t = at(i);
        let now = on(face, near, curve.point(t), budget, stop)?;
        if now != was {
            let (mut a, mut b) = (at(i - 1), t);
            for _ in 0..HALVINGS {
                if curve.point(a).distance(curve.point(b)) <= near {
                    break;
                }
                let m = 0.5 * (a + b);
                if on(face, near, curve.point(m), budget, stop)? == was {
                    a = m;
                } else {
                    b = m;
                }
            }
            cuts.push(0.5 * (a + b));
        }
        was = now;
    }
    cuts.push(hi);
    Ok(cuts)
}

/// The runs between `cuts` (sorted, the ends included) whose middle is on `face` (within
/// `near` of its surface, as [`sampled_cuts`]), merged where they meet and pushed to `out`; a
/// degenerate run (ends and middle within `near`: a closed image's ends meet, so its middle
/// is read too) is skipped.
#[allow(clippy::too_many_arguments)]
fn keep(
    near: f64,
    face: Face<'_>,
    curve: &Curve,
    cuts: &[f64],
    back: &dyn Fn(f64) -> Option<f64>,
    basis: Basis,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Vec<OnFace>,
) -> Result<(), BodyqError> {
    let mut runs: Vec<(f64, f64)> = Vec::new();
    for w in cuts.windows(2) {
        let &[a, b] = w else { continue };
        let (pa, pm, pb) = (curve.point(a), curve.point(0.5 * (a + b)), curve.point(b));
        if b <= a || (pa.distance(pb) <= near && pa.distance(pm) <= near) {
            continue;
        }
        if !on(face, near, pm, budget, stop)? {
            continue;
        }
        match runs.last_mut() {
            Some(last) if last.1 == a => last.1 = b,
            _ => runs.push((a, b)),
        }
    }
    for (a, b) in runs {
        let Some(extent) = Extent1d::new(a, b) else {
            continue;
        };
        let from = match (back(a), back(b)) {
            (Some(x), Some(y)) => Extent1d::new(x.min(y), x.max(y)),
            _ => None,
        };
        out.push(OnFace {
            face: face.id(),
            curve: curve.clone(),
            extent,
            from,
            basis,
            owes: Vec::new(),
        });
    }
    Ok(())
}

/// How a piece's own parameter `s` in `[0, 1]` maps back to its curve's.
#[derive(Clone, Copy)]
enum Map {
    /// A line: `t0 + s (t1 - t0)`.
    Linear(f64, f64),
    /// A conic's piece of half-span `h` about the angle `m`, as a rational quadratic of
    /// middle weight `cos h`: `m + 2 atan((2s - 1) tan(h / 2))`.
    Arc(f64, f64),
}

impl Map {
    fn at(self, s: f64) -> f64 {
        match self {
            Self::Linear(t0, t1) => t0 + s * (t1 - t0),
            Self::Arc(m, h) => m + 2.0 * fmath::atan((2.0 * s - 1.0) * fmath::tan(0.5 * h)),
        }
    }
}

/// `n` equal pieces of `[lo, hi]`, each at most a quarter turn.
fn quarters(lo: f64, hi: f64) -> impl Iterator<Item = (f64, f64)> {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // a few, finite.
    let n = (((hi - lo) / FRAC_PI_2) - 1e-9).ceil().clamp(1.0, 64.0) as usize;
    #[allow(clippy::cast_precision_loss)]
    let d = (hi - lo) / n as f64;
    #[allow(clippy::cast_precision_loss)]
    (0..n).map(move |i| (lo + d * i as f64, lo + d * (i + 1) as f64))
}

/// A uv curve over `over` as the crossings' pieces, each with its parameter map: a line as
/// one segment, a circle or ellipse (`t` its angle) as rational quadratic pieces of at most
/// a quarter turn, and an angle line at one height (straight in uv, though not in its
/// parameter) as one segment with no map. `None` for any other kind.
fn uv_pieces(c: &Curve2, over: Extent1d) -> Option<Vec<(Uv, Option<Map>)>> {
    let (lo, hi) = (over.min(), over.max());
    if !(lo.is_finite() && hi.is_finite() && lo < hi) {
        return None;
    }
    let conic = |p: &dyn Fn(f64) -> Point2| -> Vec<(Uv, Option<Map>)> {
        quarters(lo, hi)
            .map(|(a, b)| {
                let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
                let (pm, po) = (p(m), p(m + PI));
                let c = Point2::new(0.5 * (pm.x + po.x), 0.5 * (pm.y + po.y));
                let w = fmath::cos(h);
                let apex = Point2::new(c.x + (pm.x - c.x) / w, c.y + (pm.y - c.y) / w);
                (
                    Uv::Conic {
                        start: p(a),
                        apex,
                        end: p(b),
                        weight: w,
                    },
                    Some(Map::Arc(m, h)),
                )
            })
            .collect()
    };
    match c {
        Curve2::Line(l) => Some(vec![(
            Uv::Line {
                start: l.point(lo),
                end: l.point(hi),
            },
            Some(Map::Linear(lo, hi)),
        )]),
        Curve2::Circle(k) => Some(conic(&|t| k.point(t))),
        Curve2::Ellipse(k) => Some(conic(&|t| k.point(t))),
        #[allow(clippy::float_cmp)] // exactly one height
        Curve2::AngleLine(k) if k.rate() == 0.0 => Some(vec![(
            Uv::Line {
                start: k.point(lo),
                end: k.point(hi),
            },
            None,
        )]),
        _ => None,
    }
}

/// The box of a piece's control points, low and high corners.
fn hull(c: &Uv) -> (Point2, Point2) {
    let pts: &[Point2] = match c {
        Uv::Line { start, end } => &[*start, *end],
        Uv::Conic {
            start, apex, end, ..
        } => &[*start, *apex, *end],
        Uv::Bezier { points, .. } => points,
        // A kind this crate does not know: a box that keeps every wall.
        _ => &[],
    };
    if pts.is_empty() {
        let inf = f64::INFINITY;
        return (Point2::new(-inf, -inf), Point2::new(inf, inf));
    }
    let inf = Point2::new(f64::INFINITY, f64::INFINITY);
    let (mut lo, mut hi) = (inf, Point2::new(-inf.x, -inf.y));
    for p in pts {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    (lo, hi)
}

/// The exact cuts of `curve` over `extent` by `face`, sorted with the ends, and the widest
/// bracket's chord in mm; `None` when the image or a boundary curve has no closed form in
/// uv, or the crossings leave a pair undecided or pending (the caller samples instead).
fn exact_cuts(
    body: &Brep,
    face: Face<'_>,
    curve: &Curve,
    extent: Extent1d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Vec<f64>, f64)>, BodyqError> {
    let res = body.resolution();
    let Ok(image) = pcurve_of(curve, face.surface(), extent, res) else {
        return Ok(None);
    };
    let Some(pieces) = uv_pieces(&image, extent) else {
        return Ok(None);
    };
    let mut walls = Vec::new();
    for u in face.uses() {
        match u.geom() {
            UseGeom::Point(_) => {}
            UseGeom::Pcurve { curve, interval } => match uv_pieces(curve, *interval) {
                Some(p) => walls.extend(p.into_iter().filter_map(|(w, _)| match w {
                    // A segment of no length bounds nothing.
                    Uv::Line { start, end } if start == end => None,
                    w => Some(w),
                })),
                None => return Ok(None),
            },
        }
    }
    // The ends and the crossings: the image's pieces join on the image itself, so their
    // joints cut nothing and cost no placement.
    let mut cuts = vec![extent.min(), extent.max()];
    let mut bound = 0.0_f64;
    for (piece, map) in &pieces {
        let Some(map) = *map else { return Ok(None) };
        let pb = hull(piece);
        for wall in &walls {
            // The pieces lie in their control points' hull (weights are positive): a wall whose
            // box is apart from the piece's by more than the resolution meets it nowhere.
            let (wb, r) = (hull(wall), res.zone().mm());
            if wb.0.x > pb.1.x + r
                || pb.0.x > wb.1.x + r
                || wb.0.y > pb.1.y + r
                || pb.0.y > wb.1.y + r
            {
                continue;
            }
            let x = match crossings(piece, wall, res, budget, stop) {
                Ok(x) => x,
                Err(CrossError::Exhausted(e)) => return Err(e.into()),
                Err(CrossError::Stopped(e)) => return Err(e.into()),
                Err(_) => return Ok(None),
            };
            for m in &x.meets {
                let (a, b) = (map.at(m.a[0]), map.at(m.a[1]));
                cuts.push(0.5 * (a + b));
                bound = bound.max(curve.point(a).distance(curve.point(b)));
            }
            for o in &x.overlaps {
                cuts.push(map.at(o.a[0]));
                cuts.push(map.at(o.a[1]));
            }
        }
    }
    let (lo, hi) = (extent.min(), extent.max());
    let mut cuts: Vec<f64> = cuts.into_iter().map(|t| t.clamp(lo, hi)).collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    Ok(Some((cuts, bound)))
}

/// How the fitter's sweep `u` (the parameter of [`nurbs_of`]'s form) maps back to the source
/// curve's parameter.
#[derive(Debug, Clone, Copy)]
enum Back {
    /// Quarter-turn pieces of width `d` from `lo` (a circle or ellipse), mapped back to the
    /// angle.
    Quarters { lo: f64, d: f64 },
    /// The form's own map ([`FormMap`]): the curve's parameter for a line, a parabola or a
    /// NURBS curve, a hyperbola's boost.
    Form(FormMap),
}

impl Back {
    fn to_source(self, u: f64) -> f64 {
        match self {
            Self::Form(map) => map.from_form(u),
            Self::Quarters { lo, d } => {
                #[allow(
                    clippy::cast_possible_truncation,
                    clippy::cast_sign_loss,
                    clippy::cast_precision_loss
                )]
                let k = (((u - lo) / d).floor().max(0.0) as usize).min(63) as f64;
                let a = lo + d * k;
                Map::Arc(a + 0.5 * d, 0.5 * d).at(((u - a) / d).clamp(0.0, 1.0))
            }
        }
    }
}

/// `curve` over `extent` as a NURBS curve with the map back: a NURBS curve itself, a circle
/// or ellipse as quarter-turn rational pieces knotted at their angles, and a line, a parabola
/// or a hyperbola as its exact form ([`Curve::nurbs_form`]: degree 1, the parabola's quadratic
/// Bezier, the hyperbola's rational quadratic arc; the pin's `make_nurb`, row PF2962). `None`
/// where a form is refused.
fn nurbs_of(curve: &Curve, extent: Extent1d) -> Option<(NurbsCurve<3>, Back)> {
    let (lo, hi) = (extent.min(), extent.max());
    let xyz = |p: Point3| [p.x, p.y, p.z];
    let conic = || -> Option<(NurbsCurve<3>, Back)> {
        let mut knots = vec![lo; 3];
        let (mut pts, mut ws) = (vec![xyz(curve.point(lo))], vec![1.0]);
        let mut d = 0.0;
        for (a, b) in quarters(lo, hi) {
            let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
            d = b - a;
            let (pm, po) = (curve.point(m), curve.point(m + PI));
            let c = Point3::new(
                0.5 * (pm.x + po.x),
                0.5 * (pm.y + po.y),
                0.5 * (pm.z + po.z),
            );
            let w = fmath::cos(h);
            pts.push([
                c.x + (pm.x - c.x) / w,
                c.y + (pm.y - c.y) / w,
                c.z + (pm.z - c.z) / w,
            ]);
            ws.push(w);
            pts.push(xyz(curve.point(b)));
            ws.push(1.0);
            if b < hi {
                knots.extend([b, b]);
            }
        }
        knots.extend([hi; 3]);
        let n = NurbsCurve::new(KnotVector::new(2, knots).ok()?, pts, Some(ws)).ok()?;
        Some((n, Back::Quarters { lo, d }))
    };
    match curve {
        Curve::Circle(_) | Curve::Ellipse(_) => conic(),
        Curve::Nurbs(n) => Some(((**n).clone(), Back::Form(FormMap::Same))),
        // a line, a parabola, a hyperbola; a parabola onto its own cylinder fits at about 2.3
        // times the pin's work (row SD352)
        _ => {
            let form = curve.nurbs_form(extent).ok()?;
            Some((Arc::unwrap_or_clone(form.curve), Back::Form(form.map)))
        }
    }
}

/// The pin's fallback for a face with no closed form: `nurbs` swept both ways along `along`
/// meets the face's surface over its uv extent, each branch is re-traced by Hermite cubic
/// spans within `fit_within` (the pin's marcher's spans, [`scx_ssi::general::refit`]), and cut
/// by the sampled trim. `back` maps the sweep's u (the form's parameter) back to the curve's.
#[allow(clippy::too_many_arguments)]
fn fit(
    body: &Brep,
    face: Face<'_>,
    nurbs: &NurbsCurve<3>,
    back: Back,
    along: UnitVec3,
    fit_within: Length,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Vec<OnFace>,
) -> Result<(), BodyqError> {
    let id = face.id();
    let fail =
        |cause: &'static str| BodyqError::Unsupported(BodyqUnsupported::Fitter { face: id, cause });
    let uv = face
        .uv_extent()
        .ok_or(BodyqError::Defect(BodyqDefect::NoUvBox { face: id }))?;
    let fbox = face
        .bounding_box()
        .ok_or(BodyqError::Defect(BodyqDefect::NoFaceBox { face: id }))?;
    let cbox = Extent3d::hull(nurbs.points().iter().map(|&[x, y, z]| Point3::new(x, y, z)))
        .ok_or(BodyqError::Defect(BodyqDefect::Surface { face: id }))?;
    // The pin sweeps `4 * max_distance` and moves it back by half: `2 *` each way.
    let reach = 2.0 * cbox.max_distance(&fbox);
    if !(reach.is_finite() && reach > 0.0) {
        return Err(fail("no_size"));
    }
    let sweep =
        scx_ssi::views::both_ways(nurbs, along.as_vec(), reach).map_err(|_| fail("sweep"))?;
    let d = nurbs.domain();
    let se = Extent2d::from_bounds(d.min(), 0.0, d.max(), 1.0)
        .ok_or(BodyqError::Defect(BodyqDefect::Surface { face: id }))?;
    let res = body.resolution();
    let sweep = Surface::Nurbs(Arc::new(sweep));
    let traced = scx_ssi::general::intersect(
        face.surface(),
        &uv,
        &sweep,
        &se,
        // The face's surface is as accurate as the face: its edges' and vertices' records
        // are about where its boundary ends, not about the surface (research 98, PF2329 S3).
        [face.accuracy().unwrap_or(Accuracy::ZERO), Accuracy::ZERO],
        res,
        res.approx(),
        budget,
        stop,
    )
    .map_err(|e| match e {
        SsiError::Budget(x) => x.into(),
        SsiError::Stopped => BodyqError::Cancelled,
        e => fail(e.name()),
    })?;
    // A fitted image keeps within `fit_within` of the face's surface, not within its
    // accuracy: it is on the face to the larger of the two, as the pin's trimming of its
    // projected curves reads them (`face::create_curves_by_trimming`, the 3D distance allowed
    // is the face's tolerance or the curves' approximation tolerance, whichever is larger).
    // Judged at the face's accuracy alone, a line dropped onto a sphere (its spans' middles
    // 1.5e-5 inside the sphere of 20, within the 6.9e-5 fit) was cut into a piece per span
    // (PF5142).
    let near = coincidence(body, face.accuracy()).max(fit_within.mm());
    let start = out.len();
    let owes: Vec<Owed> = traced.debts().collect();
    for branch in traced.branches {
        stop.check()?;
        // The pin's marcher emits Hermite cubic spans within the caller's tolerance, where the
        // certified march's chords keep within half the zone (over a thousand spans for a line
        // dropped onto a sphere, PF4627): the branch is re-traced so, judged by the pin's
        // sampled span test and its point solve beside a touch, both owed under the fitter's
        // `Owed::ProjectFit` (the pin method they are part of).
        // perf: the re-trace about doubles the fitter (a line onto a sphere, 139.9M to 277.4M
        // instructions; the pin's projection is 359.1M), paid for a path of a few spans
        let refit = if branch.contact() == Contact::Transversal {
            scx_ssi::general::refit(
                &branch.curve,
                &branch.pcurves,
                branch.contact(),
                [face.surface(), &sweep],
                fit_within.mm(),
                budget,
                stop,
            )
            .map_err(|e| match e {
                SsiError::Budget(x) => x.into(),
                SsiError::Stopped => BodyqError::Cancelled,
                e => fail(e.name()),
            })?
        } else {
            None
        };
        // fallback (declared, PF4627): where the spans do not pass the test, or the surfaces
        // touch on the branch, the traced branch itself, within half the zone
        let (curve, pcurves) = match refit {
            Some((c, p, _)) => (Arc::new(c), p),
            None => (branch.curve.clone(), branch.pcurves.clone()),
        };
        let image = Curve::Nurbs(curve.clone());
        let extent = curve.domain();
        let cuts = sampled_cuts(near, face, &image, extent, budget, stop)?;
        let on_sweep = &pcurves[1];
        let back = |t: f64| {
            let u = on_sweep.point(t).x;
            u.is_finite().then(|| back.to_source(u))
        };
        let basis = Basis::Sampled {
            owed: Owed::ProjectFit,
        };
        keep(near, face, &image, &cuts, &back, basis, budget, stop, out)?;
    }
    // the tracing's own debts (PF1216, PF8202), owed by every run cut from its branches
    for run in out.iter_mut().skip(start) {
        run.owes.clone_from(&owes);
    }
    Ok(())
}
