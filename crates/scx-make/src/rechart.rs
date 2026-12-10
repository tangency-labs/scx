// Written for solidcorex. Apache-2.0.
// Ported from SolidCraft's kernel crate `fill.rs` (`rechart_tensor`, `rechart_tensor_at_depth`,
// `partition_tensor`), `fill/rechart.rs` (`pole_atlas`, `pole_triangle`, `restricted`, `fit`) and
// `tspline.rs` (`fitted_nurbs_sheet`, `fitted_nurbs_region_sheet`, `recharted`), at pin
// ba1011fe0d, which have no upstream (row PF2543, survey row KS-49).
// Changes: the pin checks each exact cell's sheet with SMLib (`checked_rechart`) and recharts a
// cell that fails; here the route is decided from the net before building: a cell whose corner
// is singular ([`singular_corner`]) takes the pole charts, every other cell its exact sheet (ops
// don't self-check; tests hold the sheets Full-clean). So the pin's fallback from a failed fit
// to a partition is never reached here: a rectangular trim never fits. The fitted chart is
// `iso_fill`'s sheet on the trim's exact sides (the pin's `quilt_body` on the body's own edges),
// and the atlas is stitched by `scx_stitch::stitch` (the pin's SMLib stitch at 1e-7) at the
// document's coincidence.
//! The body-level rechart of a singular tensor chart (a subdivision patch whose corner
//! tangents are parallel): a sheet on the same exact rim whose charts are regular.
//!
//! - **Rectangular trim, singular corner**: the pole atlas. The trim is cut at the net's knots
//!   into Bézier cells ([`atlas_domains`]); a cell with a singular corner becomes two exact
//!   Duffy triangles about it ([`triangle`]), each a face with its pole side collapsed, every
//!   other cell its exact restriction. The surface is kept exactly ([`Chart::Exact`]).
//! - **Rectangular trim, no singular corner** (a corner flagged by the caller's own test, a
//!   pole): the trim in [`quarters`], each the exact restriction, or its pole atlas where its
//!   corner is singular.
//! - **Any other trim** (3 to 16 points): one fitted chart, the isoparametric fill
//!   ([`iso_fill`]) on the trim's exact sides, G1 to the source along them, through guide points
//!   of the source added round by round ([`Source::fit`]) until the sampled two-way distance is
//!   within the caller's tolerance ([`Chart::Fitted`], Sampled under [`Owed::GuidedFit`](scx_num::cert::Owed::GuidedFit)).
//!
//! | SolidCraft kernel crate | here |
//! |---|---|
//! | `fill::rechart_tensor`, `rechart_tensor_at_depth` | [`rechart`] |
//! | `fill::partition_tensor` | private `quartered` |
//! | `fill::checked_rechart` | not needed: the route is decided from the net; tests check Full |
//! | `fill/rechart::pole_atlas` | private `pole_atlas` |
//! | `fill/rechart::pole_triangle` | [`nurbs_sheet`] on [`triangle`] (its pole side collapsed) |
//! | `fill/rechart::restricted` | `NurbsSurface::restrict_direct` |
//! | `fill/rechart::fit`, `fill::quilt_body`, `loop_pieces`, `iso_edge` | private `fitted` ([`Source::fit`], [`iso_fill`] on the trim's sides) |
//! | `tspline::fitted_nurbs_sheet`, `fitted_nurbs_region_sheet`, `recharted` | [`nurbs_sheet_recharted`] |

use core::fmt;
use std::sync::Arc;

use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_curve::Curve;
use scx_forms::FormsError;
use scx_forms::curves::transverse_sine;
use scx_forms::fill::rechart::chart::{
    FitError, Source, atlas_domains, quarters, singular_corner, trim,
};
use scx_forms::fill::rechart::triangle;
use scx_num::cert::Basis;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis, parameter_line};
use scx_planar::Segment;
use scx_stitch::{StitchError, Want, stitch};
use scx_surface::Surface;

use crate::error::MakeError;
use crate::face::Bound;
use crate::face_nurbs::planar_sheet;
use crate::patch::{
    IsoSpec, MAX_FILL_POINTS, MatchedAcross, MatchedStation, PatchError, PatchSide, iso_fill,
};
use crate::{Made, nurbs_sheet, nurbs_sheet_on_plane};

/// How far (degrees) the fitted chart's normal may turn from the source's along the trim (the
/// pin's `fill::PATCH_ANGLE_TOL_DEG`).
const ANGLE_TOL_DEG: f64 = 0.05;
/// How far (degrees) the trim may turn at a vertex for it not to be a corner (the pin's
/// `corner_turn` in `fill/rechart::fit`).
const CORNER_TURN_DEG: f64 = 1.0;
/// The share of the caller's tolerance the fill is held to at its points (the pin's
/// `tolerance * 0.2`).
const FILL_SHARE: f64 = 0.2;

/// How the recharted sheet stands to the source.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Chart {
    /// Every face is an exact restriction or exact Duffy composition of the source: the
    /// surface is the source's.
    Exact,
    /// One fitted chart on the source's exact rim, its interior within `distance` of the
    /// source at the stations read.
    Fitted {
        /// The sampled two-way distance between the source over the trim and the chart.
        distance: f64,
        /// [`Basis::Sampled`] with [`Owed::GuidedFit`](scx_num::cert::Owed::GuidedFit): the distance is read at stations.
        basis: Basis,
    },
}

impl Chart {
    /// The distance from the source: 0 for [`Chart::Exact`], else the sampled distance.
    #[must_use]
    pub const fn distance(&self) -> f64 {
        match self {
            Self::Exact => 0.0,
            Self::Fitted { distance, .. } => *distance,
        }
    }
}

/// Why [`rechart`] gave no sheet.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum RechartError {
    /// The tolerance is not finite and in `[0, 1]` mm, or is 0 for a trim that is fitted.
    Tolerance,
    /// The trim is not one simple wire of 3 or more points (more than 16 for a trim that is
    /// not a rectangle), or the chart is outside the pin's bounds.
    Forms(FormsError),
    /// No guide round brought the fitted chart within the tolerance: the last sampled
    /// distance.
    Distance {
        /// The last round's sampled distance.
        distance: f64,
        /// The caller's tolerance.
        tolerance: f64,
    },
    /// A face could not be made.
    Make(MakeError),
    /// The fitted chart could not be made.
    Patch(PatchError),
    /// The atlas's sheets could not be stitched.
    Stitch(StitchError),
    /// The stitch left an edge between two of the atlas's sheets open.
    Unjoined,
}

impl RechartError {
    /// The error's kind.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Tolerance | Self::Unjoined => ErrorKind::Refused,
            Self::Distance { .. } => ErrorKind::Unsupported,
            Self::Forms(e) => e.kind(),
            Self::Make(e) => e.kind(),
            Self::Patch(e) => e.kind(),
            Self::Stitch(e) => e.kind(),
        }
    }
}

impl fmt::Display for RechartError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Tolerance => write!(
                f,
                "the rechart's error budget is not finite and in [0, 1] mm (above 0 for a fitted trim)"
            ),
            Self::Forms(e) => write!(f, "the chart or its trim: {e}"),
            Self::Distance {
                distance,
                tolerance,
            } => write!(
                f,
                "sampled atlas distance {distance:e} mm exceeds its {tolerance:e} mm error budget"
            ),
            Self::Make(e) => write!(f, "a recharted face: {e}"),
            Self::Patch(e) => write!(f, "the fitted chart: {e}"),
            Self::Stitch(e) => write!(f, "stitching the atlas: {e}"),
            Self::Unjoined => write!(f, "the stitch left an edge of the atlas open"),
        }
    }
}

impl core::error::Error for RechartError {}

impl From<FormsError> for RechartError {
    fn from(e: FormsError) -> Self {
        Self::Forms(e)
    }
}

impl From<MakeError> for RechartError {
    fn from(e: MakeError) -> Self {
        Self::Make(e)
    }
}

impl From<StitchError> for RechartError {
    fn from(e: StitchError) -> Self {
        Self::Stitch(e)
    }
}

/// The source's sheet over the simple trim `wire` (in its parameters), on regular charts
/// ([module](self)): the pole atlas or quarters of a rectangle, kept exact; a fitted chart
/// within `tolerance` (in `[0, 1]` mm, above 0 where a chart is fitted) of any other trim. The
/// exact routes take no share of the tolerance.
///
/// # Errors
///
/// [`RechartError::Tolerance`]; [`RechartError::Forms`] for a trim that is not simple, a
/// fitted trim past 16 points, a chart outside the pin's bounds or a failed nearest point;
/// [`RechartError::Distance`] when no guide round fits within the tolerance; the faces',
/// fill's and stitch's own errors.
pub fn rechart(
    source: &NurbsSurface<3>,
    wire: &[[f64; 2]],
    tolerance: f64,
    cx: &mut Cx<'_>,
) -> Result<Made<Chart>, RechartError> {
    if !(tolerance.is_finite() && (0.0..=1.0).contains(&tolerance)) {
        return Err(RechartError::Tolerance);
    }
    cx.stop.check().map_err(MakeError::from)?;
    let trimmed = trim(wire)?;
    let (domain, rectangular) = (trimmed.domain, trimmed.rectangular);
    if !rectangular {
        return fitted(source, wire, tolerance, cx);
    }
    let body = if singular_corner(source)?.is_some() {
        pole_atlas(source, domain, cx)?
    } else {
        quartered(source, domain, cx)?
    };
    Ok(Made {
        body,
        faces: Chart::Exact,
    })
}

/// The sheet of one face on `surface` over its whole domain or inside `trim`, on regular charts
/// where a corner of its domain is singular (SolidCraft's `fitted_nurbs_sheet`,
/// `fitted_nurbs_region_sheet`, `recharted`): the sheet on the net's plane where the net is
/// proved planar ([`nurbs_sheet_on_plane`]); else, where a corner of the net's domain has a
/// partial with no direction or its two partials within half a degree of parallel, the
/// [`rechart`] of the trim; else the net's own sheet. Decided from the net before building:
/// the pin builds the net's sheet first and hands it to the rechart; here a recharted trim
/// builds only its charts (the plane test, `planar_sheet`, builds nothing unless planar).
///
/// # Errors
///
/// [`RechartError::Tolerance`] for a tolerance not finite and in `[0, 1]` mm;
/// [`RechartError::Forms`] for a recharted trim with holes or an arc; as
/// [`nurbs_sheet_on_plane`] and [`rechart`].
pub fn nurbs_sheet_recharted(
    surface: NurbsSurface<3>,
    trim: Option<&Bound>,
    tolerance: f64,
    cx: &mut Cx<'_>,
) -> Result<Made<Chart>, RechartError> {
    if !(tolerance.is_finite() && (0.0..=1.0).contains(&tolerance)) {
        return Err(RechartError::Tolerance);
    }
    if regular_corners(&surface) {
        let sheet = nurbs_sheet_on_plane(surface, trim, cx)?;
        return Ok(Made {
            body: sheet.body,
            faces: Chart::Exact,
        });
    }
    if let Some(sheet) = planar_sheet(&surface, trim, cx)? {
        return Ok(Made {
            body: sheet.body,
            faces: Chart::Exact,
        });
    }
    let wire = match trim {
        None => {
            let [[u0, u1], [v0, v1]] = corners_of(&surface.domain());
            vec![[u0, v0], [u1, v0], [u1, v1], [u0, v1]]
        }
        Some(bound) => one_wire(bound)?,
    };
    rechart(&surface, &wire, tolerance, cx)
}

/// Whether every corner of the net's domain is regular for the rechart (SolidCraft's test in
/// `recharted`): both first partials have a direction and are more than half a degree from
/// parallel (`scx_forms::curves::transverse_sine`). A pole's corner, whose partial along the
/// collapsed side vanishes, is not regular.
fn regular_corners(surface: &NurbsSurface<3>) -> bool {
    let [[u0, u1], [v0, v1]] = corners_of(&surface.domain());
    let limit = scx_num::fmath::sin(SINGULAR_DEGREES.to_radians());
    [(u0, v0), (u1, v0), (u1, v1), (u0, v1)]
        .into_iter()
        .all(|(u, v)| {
            let side = |t: f64, lo: f64| {
                if t == lo {
                    Approach::Above
                } else {
                    Approach::Below
                }
            };
            surface
                .jet::<1>([u, v], [side(u, u0), side(v, v0)])
                .ok()
                .and_then(|jet| {
                    Some((
                        Vec3::from_array(jet.get(1, 0)?),
                        Vec3::from_array(jet.get(0, 1)?),
                    ))
                })
                .and_then(|(du, dv)| transverse_sine(du, dv))
                .is_some_and(|sine| sine >= limit)
        })
}

/// The one wire of `bound`: a box's corners, or a region with no holes whose segments are all
/// lines, its segments' starts in turn.
fn one_wire(bound: &Bound) -> Result<Vec<[f64; 2]>, RechartError> {
    let refuse = |why| RechartError::Forms(FormsError::Invalid { op: OP, why });
    match bound {
        Bound::Box(b) => {
            let [[u0, u1], [v0, v1]] = corners_of(b);
            Ok(vec![[u0, v0], [u1, v0], [u1, v1], [u0, v1]])
        }
        Bound::Region(r) => {
            if !r.holes().is_empty() {
                return Err(refuse("a recharted trim with holes"));
            }
            r.outer()
                .segments()
                .iter()
                .map(|s| match *s {
                    Segment::Line { start, .. } => Ok([start.x, start.y]),
                    _ => Err(refuse("a recharted trim with an arc")),
                })
                .collect()
        }
    }
}

/// `[[u0, u1], [v0, v1]]` of `e`.
fn corners_of(e: &Extent2d) -> [[f64; 2]; 2] {
    let (lo, hi) = (e.min(), e.max());
    [[lo.x, hi.x], [lo.y, hi.y]]
}

/// How far (degrees) a domain corner's two partials may be from parallel before the fitted
/// makers recharted it (the pin's `recharted`; [`singular_corner`]'s own bound).
const SINGULAR_DEGREES: f64 = 0.5;

/// The pin's `partition_tensor`: `domain` in quarters, each the exact restriction, or its pole
/// atlas where its corner is singular.
fn quartered(
    source: &NurbsSurface<3>,
    domain: [[f64; 2]; 2],
    cx: &mut Cx<'_>,
) -> Result<Brep, RechartError> {
    let mut sheets = Vec::with_capacity(4);
    for cell in quarters(domain)? {
        let crop = restricted(source, cell)?;
        let sheet = if singular_corner(&crop)?.is_some() {
            pole_atlas(&crop, cell, cx)?
        } else {
            nurbs_sheet(crop, None, cx)?.body
        };
        sheets.push(sheet);
    }
    stitched(&sheets, cx)
}

/// The pin's `pole_atlas`: `domain` cut at the net's knots into Bézier cells, each its exact
/// restriction, or two exact Duffy triangles about its singular corner.
fn pole_atlas(
    source: &NurbsSurface<3>,
    domain: [[f64; 2]; 2],
    cx: &mut Cx<'_>,
) -> Result<Brep, RechartError> {
    let knots = [source.knots(ParamAxis::U), source.knots(ParamAxis::V)];
    let mut sheets = Vec::new();
    for cell in atlas_domains(knots, domain)? {
        let crop = restricted(source, cell)?;
        let Some(corner) = singular_corner(&crop)? else {
            sheets.push(nurbs_sheet(crop, None, cx)?.body);
            continue;
        };
        for corners in [
            [corner, (corner + 1) % 4, (corner + 3) % 4],
            [(corner + 2) % 4, (corner + 3) % 4, (corner + 1) % 4],
        ] {
            sheets.push(nurbs_sheet(triangle(&crop, corners)?, None, cx)?.body);
        }
    }
    stitched(&sheets, cx)
}

/// The exact restriction of `source` to `domain`, keeping its parameters (the pin's
/// `restricted`).
fn restricted(
    source: &NurbsSurface<3>,
    domain: [[f64; 2]; 2],
) -> Result<NurbsSurface<3>, RechartError> {
    let [[u0, u1], [v0, v1]] = domain;
    let uv = Extent2d::from_bounds(u0, v0, u1, v1).ok_or(FormsError::Invalid {
        op: OP,
        why: "atlas cell",
    })?;
    source
        .restrict_direct(&uv)
        .map_err(|e| RechartError::Forms(e.into()))
}

const OP: &str = "make::rechart";

/// The sheets joined into one: one sheet as it is.
fn stitched(sheets: &[Brep], cx: &mut Cx<'_>) -> Result<Brep, RechartError> {
    if let [one] = sheets {
        return Ok(one.clone());
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    let out = stitch(&refs, Want::Sheets, cx)?;
    if !out.report.left.is_empty() {
        return Err(RechartError::Unjoined);
    }
    Ok(out.done.body)
}

/// One side of the trim: its exact curve on the source and the segment it runs.
struct Side {
    patch: PatchSide,
    /// The segment's ends in the source's parameters, the trim's way.
    ends: [[f64; 2]; 2],
    /// The curve's parameter at the segment's start and end.
    at: [f64; 2],
}

impl Side {
    /// The exact restriction of `source` to the segment `a` to `b`: an iso-curve over the
    /// range it runs, else the surface on the oblique line on `[0, 1]` (as the region sheet's
    /// edges are, [`scx_brep::iso_face`]).
    fn new(
        source: &NurbsSurface<3>,
        a: [f64; 2],
        b: [f64; 2],
        cx: &Cx<'_>,
    ) -> Result<Self, RechartError> {
        let unit = || {
            Extent1d::new(0.0, 1.0).ok_or(FormsError::Invalid {
                op: OP,
                why: "side interval",
            })
        };
        if a[0] != b[0] && a[1] != b[1] {
            let curve = parameter_line::extract(source, a, b, &mut cx.budget()).map_err(|e| {
                RechartError::Make(MakeError::Unsupported(
                    crate::error::Unsupported::ObliqueTrim(e),
                ))
            })?;
            return Ok(Self {
                patch: PatchSide::new(Curve::Nurbs(Arc::new(curve)), unit()?),
                ends: [a, b],
                at: [0.0, 1.0],
            });
        }
        // Along u on a fixed v (the varying parameters `a[0]`, `b[0]`), or along v.
        let (axis, fixed, [ta, tb]) = if a[1] == b[1] {
            (ParamAxis::V, a[1], [a[0], b[0]])
        } else {
            (ParamAxis::U, a[0], [a[1], b[1]])
        };
        let curve = source
            .iso(axis, fixed)
            .map_err(|e| RechartError::Forms(e.into()))?;
        let interval = Extent1d::new(ta.min(tb), ta.max(tb)).ok_or(FormsError::Invalid {
            op: OP,
            why: "side interval",
        })?;
        Ok(Self {
            patch: PatchSide::new(Curve::Nurbs(Arc::new(curve)), interval),
            ends: [a, b],
            at: [ta, tb],
        })
    }

    /// The station at fraction `t` of the side, the trim's way: its point and the source's
    /// frame across it.
    fn station(&self, source: &Source, t: f64) -> MatchedStation {
        let s = self.at[0] + (self.at[1] - self.at[0]) * t;
        let [a, b] = self.ends;
        let uv = [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
        let point = self.patch.curve.point(s);
        let side = if t < 1.0 {
            Approach::Above
        } else {
            Approach::Below
        };
        let across = self
            .patch
            .curve
            .tangent_dir(s, side)
            .map(|d| {
                if self.at[1] < self.at[0] {
                    -d.as_vec()
                } else {
                    d.as_vec()
                }
            })
            .and_then(|tangent| source.frame(uv, tangent))
            .map(|[leave, normal]| MatchedAcross {
                leave,
                normal,
                bend: None,
                jet: None,
            });
        MatchedStation {
            point,
            across,
            corner: false,
            clash: false,
        }
    }
}

/// The pin's `fit` and `quilt_body`: one isoparametric fill on the trim's exact sides, G1 to
/// the source, through guide points of the source, until the sampled distance is within
/// `tolerance`.
fn fitted(
    source: &NurbsSurface<3>,
    wire: &[[f64; 2]],
    tolerance: f64,
    cx: &mut Cx<'_>,
) -> Result<Made<Chart>, RechartError> {
    if tolerance <= 0.0 {
        return Err(RechartError::Tolerance);
    }
    let chart = Source::new(source.clone())?;
    let sides = (0..wire.len())
        .map(|i| {
            let (a, b) = (wire.get(i), wire.get((i + 1) % wire.len()));
            match (a, b) {
                (Some(a), Some(b)) => Side::new(source, *a, *b, cx),
                _ => Err(RechartError::Forms(FormsError::Invalid {
                    op: OP,
                    why: "trim side",
                })),
            }
        })
        .collect::<Result<Vec<_>, _>>()?;
    let patch_sides: Vec<PatchSide> = sides.iter().map(|s| s.patch.clone()).collect();
    let mut budget = cx.budget();
    let stop = cx.stop;
    let fit = chart.fit(
        wire,
        tolerance,
        MAX_FILL_POINTS,
        &mut budget,
        stop,
        |guides: &[Point3]| {
            let mut stations = |k: usize, ts: &[f64]| -> Result<Vec<MatchedStation>, PatchError> {
                let side = sides.get(k).ok_or(PatchError::Refused(
                    crate::patch::PatchRefusal::Neighbour(k),
                ))?;
                Ok(ts.iter().map(|&t| side.station(&chart, t)).collect())
            };
            let spec = IsoSpec {
                tol: tolerance * FILL_SHARE,
                angle_tol: ANGLE_TOL_DEG.to_radians(),
                corner_turn: CORNER_TURN_DEG.to_radians(),
                points: guides,
                crown: 0.0,
            };
            let made =
                iso_fill(&patch_sides, &mut stations, &spec, cx).map_err(RechartError::Patch)?;
            let charts = made
                .faces
                .faces
                .iter()
                .map(|&f| match made.body.face(f).map(scx_brep::Face::surface) {
                    Some(Surface::Nurbs(n)) => {
                        Source::new(NurbsSurface::clone(n)).map_err(RechartError::from)
                    }
                    _ => Err(RechartError::Forms(FormsError::Invalid {
                        op: OP,
                        why: "fitted face not a net",
                    })),
                })
                .collect::<Result<Vec<_>, _>>()?;
            Ok((made.body, charts))
        },
    );
    match fit {
        Ok(f) => Ok(Made {
            body: f.candidate,
            faces: Chart::Fitted {
                distance: f.distance,
                basis: f.basis,
            },
        }),
        Err(FitError::Build(e)) => Err(e),
        Err(FitError::Forms(e)) => Err(RechartError::Forms(e)),
        Err(FitError::Invalid) => Err(RechartError::Forms(FormsError::Invalid {
            op: OP,
            why: "fitted trim size",
        })),
        Err(FitError::Distance(distance)) => Err(RechartError::Distance {
            distance,
            tolerance,
        }),
    }
}
