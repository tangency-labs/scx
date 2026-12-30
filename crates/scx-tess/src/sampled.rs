// Written for solidcorex. Apache-2.0.
//! The sampled display mesh ([`display_mesh`], row PF2598): a mesh for drawing on screen whose
//! chord error is measured at sample points, not proved, as the pin's display mesher measures
//! it (`solidcore-tess` `mesher`). It is opt-in and its own type, [`DisplayMesh`], which is
//! never a [`Mesh`]: export, mass and the checks take a `Mesh`, so they keep the proved one.
//!
//! **What is sampled.** The curved faces. The NURBS and procedural ones, which [`crate::grid`]
//! otherwise holds to bounds enclosed over cells of their nets (the costly part: the
//! enclosures per cell and per failing triangle, rows SD12 and SD146), and the analytic ones
//! (PF4407, `curved::sampled_bound`): their closed-form bound reads a torus's tube radius every
//! way, so it cut rim sides the pin keeps whole. Not a torus whose hole is narrower than its
//! tube, which keeps its closed-form bound (PF8585). Every other face is held as the pin's
//! `mesher::sag::refine` holds it, by the sag measured, and no boundary side is cut from a
//! face: the edges' samples are shared by both their faces, so the mesh is closed as
//! [`crate::plan`]'s is. Planes keep their exact triangles.
//!
//! **Size.** A NURBS face's lattice side is read from its bends at the pin's 9 by 9 sample
//! points over its box (cell centres, clear of the box's edges, where poles and seams are), the
//! largest of each ([`bends`]): one side per face, as the pin's one size per face
//! (`mesher::size::face_size`, `SAMPLES`). A face whose net lies in one plane gets none: any
//! triangulation of its boundary is exact (the pin's `planar`, which samples only 3 by 3 for
//! its speeds; scx reads the speeds from the face's scale).
//!
//! **Sag.** Each triangle is measured against the surface at its middle and at its sides'
//! middles, along the surface normal at the same parameters (the pin's `mesher::sag`
//! `triangle_sag`, [`sag`]); one farther than the chord fails, and the refinement puts a point
//! inside it as for a proved bound ([`crate::curved`]). The surface between those points is
//! not looked at: the error owed is [`Owed::SampledDisplayMesh`].

use core::convert::Infallible;

use std::collections::HashMap;

use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Owed, Proofs, Unproved};
use scx_num::fmath::hypot;
use scx_num::jet::SurfaceJet;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_tess_model::{EdgePolyline, FaceIndex, RefineCap};

use crate::cap::to_segment;
use crate::curved::{Corners, middle};
use crate::error::TessError;
use crate::face::{Capture, plan_run};
use crate::memo::WordState;
use crate::{Mesh, PlanStats, TessSpec};

/// How a mesh's NURBS and procedural faces are held to the chord.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Quality {
    /// By bounds enclosed over the face's net ([`crate::grid`]).
    Proved,
    /// By the sag measured at sample points: a display mesh only ([`display_mesh`]).
    Sampled,
}

/// Curvature samples per parameter direction (the pin's `mesher::size::SAMPLES`).
const SAMPLES: u32 = 9;

/// How far from one plane, in parts of the net's size, a control point of a flat net may lie
/// (the pin's `mesher::size::planar`).
const FLAT: f64 = 1e-9;

/// A display mesh of a body: [`crate::plan`]'s, but its NURBS and procedural faces held to the
/// chord by the sag measured at sample points, not proved ([`Owed::SampledDisplayMesh`]).
///
/// Only for drawing on screen. It is not a [`Mesh`] and never becomes one, so it cannot reach
/// an export, a mass or a check: those take the proved mesh ([`crate::plan`],
/// [`crate::tessellate`]).
#[derive(Clone, Debug, PartialEq)]
pub struct DisplayMesh {
    mesh: Mesh,
}

impl DisplayMesh {
    /// What its sampled faces owe: their chord error is measured, not proved.
    pub const OWED: Owed = Owed::SampledDisplayMesh;

    /// The points, as [`Mesh::positions`].
    #[must_use]
    pub fn positions(&self) -> &[Point3] {
        &self.mesh.positions
    }

    /// The triangles, as [`Mesh::triangles`].
    #[must_use]
    pub fn triangles(&self) -> &[[u32; 3]] {
        &self.mesh.triangles
    }

    /// Each triangle's corner normals, as [`Mesh::normals`].
    #[must_use]
    pub fn normals(&self) -> &[[Vec3; 3]] {
        &self.mesh.normals
    }

    /// Each triangle's face, as [`Mesh::face_of`].
    #[must_use]
    pub fn face_of(&self) -> &[FaceIndex] {
        &self.mesh.face_of
    }

    /// Each edge's polyline, as [`Mesh::edges`]: these are proved, as a mesh's.
    #[must_use]
    pub fn edges(&self) -> &[EdgePolyline] {
        &self.mesh.edges
    }

    /// Each meshed face's largest distance from its surface: proved for a plane and an
    /// analytic face, the largest measured at its triangles' sample points for a NURBS or
    /// procedural one.
    #[must_use]
    pub fn sag(&self) -> &[(FaceIndex, Length)] {
        &self.mesh.chord_bound
    }
}

/// The sampled display mesh of `body` under `spec` ([`DisplayMesh`]) and how each face was
/// meshed or why not: [`crate::plan`], with every NURBS or procedural face held to the chord
/// by the sag measured at its triangles' middles and sides' middles, and its lattice spaced by
/// its bends read at sample points, so no enclosure is read for it. Such a face that
/// [`crate::plan`] leaves out for want of a bound (second partials that cannot be enclosed) is
/// meshed here.
///
/// # Errors
///
/// As [`crate::plan`].
pub fn display_mesh(
    body: &Brep,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(DisplayMesh, PlanStats), TessError> {
    let (mesh, stats, _) = plan_run(
        body,
        spec,
        &[],
        &[],
        Capture::default(),
        Quality::Sampled,
        Proofs::Prove,
        None,
        budget,
        stop,
    )?;
    Ok((DisplayMesh { mesh }, stats))
}

/// As [`display_mesh`], with an optional previous display in `cache`.
/// Reuses first-round parts only when the surface, orientation, trimming
/// geometry, edge samples and refinement decisions still agree. A flat
/// fill or structured curved face may survive a change of chord when its
/// comparison thresholds and chart reproduce the same triangulation.
/// Unchanged spline domains can also retain curvature and lattice data
/// when their boundaries or requested quality require a new triangulation.
/// Reuses interior edge points when the curve and sample parameters agree.
/// Edge planning, trimming, meeting checks and repairs run on the new body.
/// The budget includes the same first-round charges as a fresh display.
/// The cache is replaced only on success.
///
/// # Errors
///
/// As [`display_mesh`].
pub fn display_mesh_cached(
    body: &Brep,
    spec: &TessSpec,
    cache: &mut crate::DisplayCache,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(DisplayMesh, PlanStats), TessError> {
    let mut next = cache.clone();
    let (mesh, stats, _) = plan_run(
        body,
        spec,
        &[],
        &[],
        Capture::default(),
        Quality::Sampled,
        Proofs::Prove,
        Some(&mut next),
        budget,
        stop,
    )?;
    *cache = next;
    Ok((DisplayMesh { mesh }, stats))
}

/// As [`display_mesh_cached`], distributing independent meshing work through
/// the caller's executor. The executor does not determine the order in which
/// results enter the mesh or how much of the caller's budget is charged.
/// The cache is updated only after the entire display operation succeeds.
///
/// # Errors
///
/// As [`display_mesh_cached`].
pub fn display_mesh_parallel(
    executor: &dyn scx_algo::executor::Executor,
    body: &Brep,
    spec: &TessSpec,
    cache: &mut crate::DisplayCache,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(DisplayMesh, PlanStats), TessError> {
    let mut next = cache.clone();
    let (mesh, stats, _) = crate::face::plan_using(
        body,
        spec,
        &[],
        &[],
        Capture::default(),
        Quality::Sampled,
        Proofs::Prove,
        Some(&mut next),
        budget,
        stop,
        Some(executor),
    )?;
    *cache = next;
    Ok((DisplayMesh { mesh }, stats))
}

/// A face's bends in its scaled `uv` read at sample points ([`bends`]): the largest of each,
/// as [`crate::grid`]'s bound them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Bends {
    /// The largest eigenvalue of `[[q_0, q_1], [q_1, q_2]]`: `|N · D²S[d, d]| / |d|²`.
    pub(crate) m: f64,
    /// `|dN| / |d|`.
    pub(crate) turn: f64,
    /// `|N · S_uu|`, `|N · S_uv|`, `|N · S_vv|`, `N` the unit normal: the parts of the second
    /// partials off the surface, the only parts a chord sags by to second order (a part along
    /// the surface moves the point along it, PF2902).
    pub(crate) q: [f64; 3],
    /// `|∂N/∂u|`, `|∂N/∂v|`.
    pub(crate) r: [f64; 2],
    /// The normal's turn per mm along `u` and along `v`, the larger: `|∂N/∂u| / |S_u|` and
    /// `|∂N/∂v| / |S_v|`, the same in any scale of `uv` (the pin's `k_max`, which it reads
    /// by differences a thousandth of the box apart; here the partials' own).
    pub(crate) k: f64,
}

impl Bends {
    pub(crate) const ZERO: Self = Self {
        m: 0.0,
        turn: 0.0,
        q: [0.0; 3],
        r: [0.0; 2],
        k: 0.0,
    };
}

/// The bends of `surface` over the box `[lo, hi]` in the `uv` scaled by `(su, sv)`, the
/// largest read at the centres of [`SAMPLES`] by [`SAMPLES`] cells of the box (the pin's
/// `face_size`, which reads the normal's turn by differences; here the partials' own). A
/// sample where the surface has no normal (a pole) is skipped. The caller asks [`flat`]
/// first: a flat net has none.
pub(crate) fn bends(surface: &Surface, lo: Point2, hi: Point2, (su, sv): (f64, f64)) -> Bends {
    // Nine by nine tensor grid: every basis row is used in each
    // direction. The cached reader preserves Surface::jet bitwise.
    let mut tensor = crate::fast_jet::Tensor::new(surface, SAMPLES as usize);
    let mut jets = surface.jets::<2>();
    let mut out = Bends::ZERO;
    let n = f64::from(SAMPLES);
    for i in 0..SAMPLES {
        for j in 0..SAMPLES {
            let uv = Point2::new(
                lo.x + (hi.x - lo.x) * (f64::from(i) + 0.5) / n,
                lo.y + (hi.y - lo.y) * (f64::from(j) + 0.5) / n,
            );
            let jet = tensor
                .as_mut()
                .and_then(|f| f.sample(uv, j as usize))
                .unwrap_or_else(|| jets.jet(uv, [Approach::Above; 2]));
            let (Some(s_u), Some(s_v), Some(s_uu), Some(s_uv), Some(s_vv)) = (
                jet.get(1, 0),
                jet.get(0, 1),
                jet.get(2, 0),
                jet.get(1, 1),
                jet.get(0, 2),
            ) else {
                continue;
            };
            let (a, b) = (s_u / su, s_v / sv);
            let (aa, ab, bb) = (s_uu / (su * su), s_uv / (su * sv), s_vv / (sv * sv));
            let nn = a.cross(b);
            let len = nn.length();
            if !(len.is_finite() && len > 0.0) {
                continue;
            }
            let unit = nn / len;
            let q = [aa, ab, bb].map(|d| unit.dot(d).abs());
            if !q.iter().all(|x| x.is_finite()) {
                continue;
            }
            for (o, x) in out.q.iter_mut().zip(q) {
                *o = o.max(x);
            }
            // The unit normal's partials: the normal's, less their part along it, over its
            // length.
            let across = |d: Vec3| (d - unit * unit.dot(d)).length() / len;
            let r = [
                across(aa.cross(b) + a.cross(ab)),
                across(ab.cross(b) + a.cross(bb)),
            ];
            if !r.iter().all(|x| x.is_finite()) {
                continue;
            }
            for (o, x) in out.r.iter_mut().zip(r) {
                *o = o.max(x);
            }
            out.turn = out.turn.max(hypot(r[0], r[1]));
            let k = (r[0] / a.length()).max(r[1] / b.length());
            if k.is_finite() {
                out.k = out.k.max(k);
            }
        }
    }
    let [q0, q1, q2] = out.q;
    let half = 0.5 * (q0 - q2);
    out.m = 0.5 * (q0 + q2) + sqrt(half * half + q1 * q1);
    out
}

/// The longest side of a sampled face's lattice, as a part of the body's extent (the pin's
/// `mesher::size::MAX_LEN_FRACTION`).
const MAX_LEN_FRACTION: f64 = 1.0 / 5.0;

/// How many times longer than the side its bend asks across a sampled face's lattice side may
/// be along a direction the face hardly bends (the pin's `mesher::size::ASPECT`): cells close
/// to square without doubling the rows along every straight direction. A sampled lattice's side
/// is this many times the side its bend asks across, the measured sag refining it, as the pin's
/// (`face_size`; PF2912).
pub(crate) const ASPECT: f64 = 2.0;

/// The least share of a triangle's greatest sag that [`sag`]'s points read, where the surface
/// over the triangle is its second-order form (PF2912). There the gap between the triangle and
/// the surface at barycentric `w` is `e(x) = 1/2 Σ w_i Q(p_i - x)`. Along a side `a`→`b` this is
/// `t (1 - t) Q(b - a) / 2`, at its most (either sign) at the middle, which is read. `e` peaks
/// inside only where its Hessian `-Q` is definite and the peak, the triangle's circumcentre in
/// `Q`'s metric, lies inside. On a saddle or a cylinder (`Q` indefinite or semidefinite), every
/// extreme of `e` lies on a side and is read whole. Inside a definite form, the four points read
/// at least 15/16 of it. That figure was found by search over triangles (0.93750 the least) and
/// is not proved. What the third and higher derivatives add over a triangle is not looked at:
/// [`Owed::SampledDisplayMesh`], as the pin's `mesher::sag`, which reads the same points and
/// holds them to the whole chord. A side on the face's boundary is not read; its sag is the
/// edge's, held to the chord by the edge's own sampling.
pub(crate) const SEEN: f64 = 15.0 / 16.0;

/// The least [`ASPECT`] may cut the longest side to, as a part of the body's ([`longest`]),
/// so a tiny bend (a hem) does not tie the whole length of its straight sides to its radius
/// (the pin's `mesher::size::MIN_LEN_FRACTION`). The chord and the turn still divide across it.
const MIN_LEN_FRACTION: f64 = 1.0 / 4.0;

/// The longest side any sampled face's lattice takes in a body of extent `extent`
/// ([`crate::extent`]) at chord `chord`: [`MAX_LEN_FRACTION`] of it, no less than the chord,
/// none for an extent not finite and positive (the pin's `mesher::size::Rules::new`).
pub(crate) fn longest(extent: f64, chord: f64) -> f64 {
    let most = if extent.is_finite() && extent > 0.0 {
        extent * MAX_LEN_FRACTION
    } else {
        f64::INFINITY
    };
    most.max(chord)
}

/// The longest side a sampled face's lattice takes for its bends `b` ([`bends`]) under `spec`,
/// the body's [`longest`] being `most` (the pin's `mesher::size::Rules::for_curvature`): across
/// the bend, the chord that sags the chord tolerance at the radius `1 / b.k`, or the length
/// over which the normal turns the angle bound where that turn binds
/// ([`TessSpec::angle_at`]); [`ASPECT`] times that, kept between [`MIN_LEN_FRACTION`] of
/// `most` and `most`, and no less than the chord. `most` where the face has no bend.
pub(crate) fn side_cap(b: &Bends, spec: &TessSpec, most: f64) -> f64 {
    if !b.k.is_finite() {
        return most;
    }
    cap_at(b.k, spec.chord().mm(), |r| spec.angle_at(r), most)
}

/// [`side_cap`] of a face whose normal turns at most `k` per mm under the chord `chord` and
/// the turning bound `turn` at a radius ([`TessSpec::angle_at`]): `most` where it does not
/// turn, `most`'s [`MIN_LEN_FRACTION`] (at least the chord) where `k` is not finite (an apex).
pub(crate) fn cap_at(k: f64, chord: f64, turn: impl Fn(f64) -> Option<f64>, most: f64) -> f64 {
    bend_side(k, chord, turn).map_or(most, |across| {
        most.min((ASPECT * across).max(most * MIN_LEN_FRACTION))
            .max(chord)
    })
}

/// [`cap_at`]'s side across the bend: the chord that sags `chord` at the radius `1 / k`, or
/// turns the angle bound there, before [`ASPECT`] stretches it along a straight direction and
/// the body's size floors it. `None` where the face does not turn.
pub(crate) fn bend_side(k: f64, chord: f64, turn: impl Fn(f64) -> Option<f64>) -> Option<f64> {
    if k.is_nan() || k <= 0.0 {
        return None;
    }
    let r = 1.0 / k;
    let mut across = sqrt(8.0 * r * chord);
    if let Some(a) = turn(r) {
        across = across.min(r * a);
    }
    Some(across)
}

/// Whether `surface` is a NURBS surface whose control points lie in one plane, its weights
/// positive: it lies in that plane, inside their hull (the pin's `mesher::size::planar`).
pub(crate) fn flat(surface: &Surface) -> bool {
    let Surface::Nurbs(net) = surface else {
        return false;
    };
    if net
        .weights()
        .is_some_and(|w| !w.points().iter().all(|&x| x > 0.0))
    {
        return false;
    }
    let pts: Vec<Vec3> = net
        .points()
        .points()
        .iter()
        .map(|&p| Vec3::from(p))
        .collect();
    let Some(&a) = pts.first() else {
        return false;
    };
    let size = pts.iter().map(|p| (*p - a).length()).fold(0.0, f64::max);
    // The two points that span the widest triangle with the first give the plane.
    let Some(&b) = pts
        .iter()
        .max_by(|p, q| (**p - a).length().total_cmp(&(**q - a).length()))
    else {
        return false;
    };
    let Some(normal) = pts
        .iter()
        .map(|p| (b - a).cross(*p - a))
        .max_by(|x, y| x.length().total_cmp(&y.length()))
    else {
        return false;
    };
    let len = normal.length();
    if !(size > 0.0 && len > 0.0) {
        return false;
    }
    let unit = normal / len;
    pts.iter().all(|p| (*p - a).dot(unit).abs() <= FLAT * size)
}

/// Most lines [`divide`] lays across one direction of a face, ends included (the pin's
/// `mesher::MAX_LINES`).
pub(crate) const MAX_LINES: usize = 8192;

/// Most points a sampled lattice's lines cross at, ends included: past it [`thin`] keeps evenly
/// spaced lines (the pin's `mesher::grid::MAX_FACE_GRID`).
pub(crate) const MAX_GRID: usize = 150_000;

/// How many iso-lines across a direction [`divide`] reads it along (the pin's
/// `mesher::uv::limits` `ACROSS`).
const ACROSS: u32 = 5;

/// The most times [`divide`] halves one interval (the pin's `mesher::uv::split` depth).
const DIVIDE_DEPTH: u32 = 20;

/// An iso-line's extent below which it is a point, in parts of the chord (the pin's
/// `mesher::uv::POINT`): its directions there are rounding, so it turns no amount.
const POINT: f64 = 1e-6;

/// How far into an interval, in parts of it, [`divide`] reads the normal where an end has none
/// (a pole; the pin's `mesher::uv::limits`, 1e-4).
const NUDGE: f64 = 1e-4;

/// The most of its turn one interval between [`divide`]'s lines may span along an iso-line: a
/// quarter turn, with the pin's rounding room (`mesher::edges::QUARTER_TURN`), so a closed
/// iso-line is never read as a flat one.
const QUARTER_TURN: f64 = core::f64::consts::FRAC_PI_2 * (1.0 + 1e-9);

/// What [`divide`] holds each interval between two lines to, along every iso-line it reads.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Lines {
    /// The chord: the farthest the iso-line may lie from its chord in space.
    pub(crate) chord: f64,
    /// The longest a chord may be (the face's lattice side, [`side_cap`], and the spec's edge
    /// length); infinite for none.
    pub(crate) longest: f64,
    /// The turning bound, radians, and the sag below which it does not bind
    /// ([`TessSpec::angle_floor`]).
    pub(crate) angle: Option<f64>,
    pub(crate) floor: f64,
}

/// [`Reads::divide`] over `across`, for tests.
#[cfg(test)]
pub(crate) fn divide(
    surface: &Surface,
    axis: ParamAxis,
    range: (f64, f64),
    across: (f64, f64),
    lines: &Lines,
) -> Vec<f64> {
    Reads::new(surface, axis, across).divide(range, lines)
}

/// Limits preserving all observed comparisons, including failed ones.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Limits {
    pub(crate) passed: f64,
    pub(crate) failed: f64,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            passed: 0.,
            failed: f64::INFINITY,
        }
    }
}
impl Limits {
    pub(crate) fn test(&mut self, value: f64, limit: f64) -> bool {
        if value <= limit {
            self.passed = self.passed.max(value);
            true
        } else {
            self.failed = self.failed.min(value);
            false
        }
    }
    pub(crate) fn accepts(self, limit: f64) -> bool {
        self.passed <= limit && limit < self.failed
    }
    fn combine(&mut self, other: Self) {
        self.passed = self.passed.max(other.passed);
        self.failed = self.failed.min(other.failed);
    }
}

/// All comparisons in structured division without an angle constraint.
/// The same decisions also reproduce the order at the line cap.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Spacing {
    length: Limits,
    sag: Limits,
    span: Limits,
}
impl Spacing {
    pub(crate) fn accepts(self, spacing: f64) -> bool {
        self.length.accepts(spacing * (1.0 + 1e-9))
    }
    pub(crate) fn accepts_chord(self, chord: f64) -> bool {
        self.sag.accepts(chord) && self.span.accepts(POINT * chord)
    }
    pub(crate) fn combine(&mut self, other: Self) {
        self.length.combine(other.length);
        self.sag.combine(other.sag);
        self.span.combine(other.span);
    }
    pub(crate) const fn longest(self) -> f64 {
        self.length.passed
    }
}

/// Decisions for one interval of the depth-first walk. Reuse requires
/// a bitwise-identical support and parameter rectangle. The current
/// limits must reproduce all comparisons up to the first rejection.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Division {
    a: f64,
    b: f64,
    spacing: Spacing,
    passed: bool,
    mean: f64,
}

/// One direction's reads of a face's surface for [`divide`]: its points along [`ACROSS`]
/// iso-lines evenly over `across`, each read once (a halved interval's ends and middle are its
/// parent's), and kept for the lines' lengths ([`Reads::lengths`]).
pub(crate) struct Reads<'a> {
    pub(crate) spacing: Spacing,
    mean: f64,
    saved: Vec<Division>,
    basis: crate::fast_jet::Reader<'a>,
    axis: ParamAxis,
    ys: [f64; ACROSS as usize],
    /// The points read, by the parameter's bits and the iso-line.
    ids: HashMap<u64, usize, WordState>,
    points: Vec<[Option<Point3>; ACROSS as usize]>,
}

impl<'a> Reads<'a> {
    pub(crate) fn new(surface: &'a Surface, axis: ParamAxis, across: (f64, f64)) -> Self {
        let n = f64::from(ACROSS - 1);
        let ys = core::array::from_fn(|k| {
            across.0 + (across.1 - across.0) * f64::from(u32::try_from(k).unwrap_or(0)) / n
        });
        Self {
            basis: crate::fast_jet::Reader::new(surface),
            axis,
            ys,
            spacing: Spacing::default(),
            mean: 0.,
            saved: Vec::new(),
            ids: HashMap::default(),
            points: Vec::new(),
        }
    }

    fn uv(&self, x: f64, k: usize) -> Point2 {
        let y = self.ys.get(k).copied().unwrap_or(f64::NAN);
        match self.axis {
            ParamAxis::U => Point2::new(x, y),
            ParamAxis::V => Point2::new(y, x),
        }
    }

    /// The surface at `x` on the `k`th iso-line.
    fn at(&mut self, x: f64, k: usize) -> Point3 {
        let id = self.station(x);
        self.at_id(id, k)
    }

    /// Reuse station addresses across all iso-lines but only read the
    /// requested coordinates. Signed zero shares one station as before.
    fn station(&mut self, x: f64) -> (f64, usize) {
        let i = self.ids.entry((x + 0.0).to_bits()).or_insert_with(|| {
            let i = self.points.len();
            self.points.push([None; ACROSS as usize]);
            i
        });
        (x, *i)
    }

    #[inline]
    fn at_id(&mut self, (x, i): (f64, usize), k: usize) -> Point3 {
        let uv = self.uv(x, k);
        let Some(slot) = self.points.get_mut(i).and_then(|r| r.get_mut(k)) else {
            return self.basis.point(uv);
        };
        *slot.get_or_insert_with(|| self.basis.point(uv))
    }

    /// The unit normal at `x` on the `k`th iso-line; `None` where it has none (a pole).
    fn normal(&mut self, x: f64, k: usize) -> Option<Vec3> {
        let jet = self.basis.jet(self.uv(x, k), [Approach::Above; 2]);
        let n = jet.get(1, 0)?.cross(jet.get(0, 1)?);
        let len = n.length();
        (len.is_finite() && len > 0.0).then(|| n / len)
    }

    /// Whether the line at `x` is one point in space (a collapsed side, a pole) to within a
    /// millionth of `chord`.
    fn collapsed(&mut self, x: f64, chord: f64) -> bool {
        let first = self.at(x, 0);
        (1..ACROSS as usize).all(|k| self.at(x, k).distance(first) <= POINT * chord)
    }

    /// Whether the interval `[a, b]` holds to `lines` along every iso-line ([`divide`]).
    fn fine(&mut self, a: f64, b: f64, lines: &Lines) -> bool {
        // Whether the turning bound was met on an iso-line, read once the rest hold.
        let z0 = self.station(a);
        let z1 = self.station(b);
        let z2 = self.station(a + (b - a) * 0.5);
        let z3 = self.station(a + (b - a) * 0.25);
        let z4 = self.station(a + (b - a) * 0.75);
        self.mean = 0.;
        let mut turned = false;
        for k in 0..ACROSS as usize {
            let (pa, pb) = (self.at_id(z0, k), self.at_id(z1, k));
            let length = pa.distance(pb);
            self.mean += length / f64::from(ACROSS);
            if !length.is_nan()
                && !self
                    .spacing
                    .length
                    .test(length, lines.longest * (1.0 + 1e-9))
            {
                return false;
            }
            let pm = self.at_id(z2, k);
            let sag = [self.at_id(z3, k), pm, self.at_id(z4, k)]
                .into_iter()
                .map(|q| to_segment(q, pa, pb))
                .fold(0.0, f64::max);
            // A sag that does not evaluate fails, as one past the chord.
            if !self.spacing.sag.test(sag, lines.chord) {
                return false;
            }
            // The two half chords of an arc turning θ differ by θ/2; a closed iso-line's by π.
            let span = pa.distance(pm).max(pm.distance(pb));
            if !span.is_nan()
                && !self.spacing.span.test(span, POINT * lines.chord)
                && 2.0 * (pm - pa).angle_between(pb - pm).unwrap_or(0.0) > QUARTER_TURN
            {
                return false;
            }
            // The normal is read only where the sag passes the floor: below it the turning
            // bound does not bind.
            let Some(angle) = lines.angle else { continue };
            if sag <= lines.floor {
                continue;
            }
            // At a pole the normal is read just inside the interval (the pin's).
            let na = self
                .normal(a, k)
                .or_else(|| self.normal(a + NUDGE * (b - a), k));
            let nb = self
                .normal(b, k)
                .or_else(|| self.normal(b - NUDGE * (b - a), k));
            if let (Some(na), Some(nb)) = (na, nb)
                && na.angle_between(nb).unwrap_or(0.0) > angle
            {
                turned = true;
            }
        }
        // An interval ending on a collapsed side (a pole) is not split for its turn: the
        // normal there is any of the pole's, and read just inside it the turn only meets the
        // pole's own spread, which the pin's structured grid fans and a triangulation crowds
        // into slivers it cannot refine (PF3816).
        !turned || self.collapsed(a, lines.chord) || self.collapsed(b, lines.chord)
    }

    /// The lines of a sampled lattice along this direction over `range` (the pin's
    /// `mesher::uv::divide`): both ends exactly, and every interval halved, depth first,
    /// until along each iso-line its chord is no longer than `lines.longest`, its iso-line's
    /// points at its quarters and middle lie within `lines.chord` of the chord **in space**
    /// (so an iso-line that bends within a flat face, in its plane, divides as one that bends
    /// out of it), it spans at most a quarter turn of the iso-line, and the surface's normal
    /// turns no more than the angle bound between its ends where the sag passes the floor.
    /// Past [`DIVIDE_DEPTH`] halvings or `MAX_LINES` lines an interval is kept as it is (the
    /// pin's caps).
    ///
    /// Each direction is divided on its own, so a face whose speed along one parameter varies
    /// along it, or whose iso-lines bend in its plane, gets lines as close as its surface
    /// needs there and no closer elsewhere: one scale per face cannot (PF3816). What is read
    /// is sampled: [`Owed::SampledDisplayMesh`].
    pub(crate) fn divide(&mut self, (a0, a1): (f64, f64), lines: &Lines) -> Vec<f64> {
        self.replay((a0, a1), lines, &[], 0)
    }

    pub(crate) fn take_saved(&mut self) -> Vec<Division> {
        std::mem::take(&mut self.saved)
    }

    pub(crate) fn replay(
        &mut self,
        (a0, a1): (f64, f64),
        lines: &Lines,
        old: &[Division],
        capacity: usize,
    ) -> Vec<f64> {
        self.saved.clear();
        let mut next = old.iter().peekable();
        // The whole range first: both ends exactly, the face's own box, which its boundary
        // lies on.
        if a1.partial_cmp(&a0) != Some(core::cmp::Ordering::Greater) {
            return vec![a0, a1];
        }
        let mut out = vec![a0];
        let mut stack: Vec<(f64, f64, u32)> = vec![(a0, a1, 0)];
        while let Some((a, b, depth)) = stack.pop() {
            if out.len() + stack.len() >= MAX_LINES {
                // perf: a direction asking more than `MAX_LINES` is divided again, level by
                // level, its reads kept.
                return self.levels((a0, a1), lines);
            }
            let accept = if depth >= DIVIDE_DEPTH {
                true
            } else if self.saved.len() >= capacity || lines.angle.is_some() {
                self.fine(a, b, lines)
            } else {
                // DFS visits equal lower endpoints in decreasing order
                // of the upper endpoint. Rounding ties are checked by bits.
                while next
                    .peek()
                    .is_some_and(|x| x.a < a || (x.a == a && x.b > b))
                {
                    next.next();
                }
                let row = if let Some(&row) = next.next_if(|x| {
                    x.a.to_bits() == a.to_bits()
                        && x.b.to_bits() == b.to_bits()
                        && x.spacing.accepts(lines.longest)
                        && x.spacing.accepts_chord(lines.chord)
                }) {
                    row
                } else {
                    let overall = std::mem::take(&mut self.spacing);
                    let passed = self.fine(a, b, lines);
                    let spacing = std::mem::replace(&mut self.spacing, overall);
                    Division {
                        a,
                        b,
                        spacing,
                        passed,
                        mean: self.mean,
                    }
                };
                self.spacing.combine(row.spacing);
                self.saved.push(row);
                row.passed
            };
            if accept {
                out.push(b);
            } else {
                let m = 0.5 * (a + b);
                stack.push((m, b, depth + 1));
                stack.push((a, m, depth + 1));
            }
        }
        out
    }

    /// `starts` (ascending, the box's ends included) with every interval between neighbours
    /// that fails `lines` halved, depth first, as [`Reads::divide`] halves its one interval
    /// (the pin's `mesher::uv::refine`, its `split` from the edges' own lines): lines taken
    /// from a face's edge nodes meet the edges node for node, and this checks how far the
    /// surface turns between them inside the face. Past [`DIVIDE_DEPTH`] halvings, or once
    /// the lines with those still to come reach [`MAX_LINES`], an interval is kept as it is
    /// (the pin's caps, as it counts them).
    pub(crate) fn refine(&mut self, starts: &[f64], lines: &Lines) -> Vec<f64> {
        let Some((&first, ends)) = starts.split_first() else {
            return Vec::new();
        };
        let mut out = vec![first];
        let mut a = first;
        // `later`: the intervals between `starts` after this one.
        for (later, &end) in (0..ends.len()).rev().zip(ends) {
            let mut stack: Vec<(f64, u32)> = vec![(end, 0)];
            while let Some((b, depth)) = stack.pop() {
                if depth >= DIVIDE_DEPTH
                    || out.len() + stack.len() + later >= MAX_LINES
                    || self.fine(a, b, lines)
                {
                    out.push(b);
                    a = b;
                } else {
                    stack.push((b, depth + 1));
                    stack.push((0.5 * (a + b), depth + 1));
                }
            }
        }
        out
    }

    /// [`Reads::divide`] for a direction that asks more than [`MAX_LINES`] lines: every
    /// interval failing is halved a level at a time, and at the level that would pass
    /// `MAX_LINES` the room left goes to failing intervals evenly spaced over the range. Depth
    /// first, the pin's division (`mesher::uv::split`) gives the cap's lines to the range's
    /// start and keeps the rest as one interval: half of a twenty-turn helical pipe's wall
    /// with no line across it, triangles across it a centimetre off the surface (PF4324;
    /// docs/12 `divide-cap-starves-the-range-end`).
    fn levels(&mut self, (a0, a1): (f64, f64), lines: &Lines) -> Vec<f64> {
        // Each line, and whether the interval it starts holds.
        let mut out: Vec<(f64, bool)> = vec![(a0, false), (a1, true)];
        for _ in 0..DIVIDE_DEPTH {
            let mut split = Vec::new();
            for i in 0..out.len().saturating_sub(1) {
                if let (Some(&(a, false)), Some(&(b, _))) = (out.get(i), out.get(i + 1)) {
                    if self.fine(a, b, lines) {
                        if let Some(l) = out.get_mut(i) {
                            l.1 = true;
                        }
                    } else {
                        split.push(i);
                    }
                }
            }
            if split.is_empty() {
                break;
            }
            let room = MAX_LINES.saturating_sub(out.len());
            let take: Vec<usize> = if split.len() <= room {
                split
            } else {
                (0..room)
                    .filter_map(|k| split.get(k * split.len() / room.max(1)).copied())
                    .collect()
            };
            if take.is_empty() {
                break;
            }
            let mut next = Vec::with_capacity(out.len() + take.len());
            let mut t = take.iter().peekable();
            for (i, &l) in out.iter().enumerate() {
                next.push(l);
                if t.peek() == Some(&&i)
                    && let Some(&(b, _)) = out.get(i + 1)
                {
                    t.next();
                    next.push((0.5 * (l.0 + b), false));
                }
            }
            out = next;
            if out.len() >= MAX_LINES {
                break;
            }
        }
        out.into_iter().map(|l| l.0).collect()
    }

    /// The length of each interval between neighbouring `lines`: the mean of its chords in
    /// space along the iso-lines [`Reads::divide`] reads, for the plane the lattice is
    /// triangulated in ([`crate::chart::Warp`]). Not finite where a chord does not evaluate.
    pub(crate) fn lengths(&mut self, lines: &[f64]) -> Vec<f64> {
        let n = f64::from(ACROSS);
        let mut out = Vec::with_capacity(lines.len().saturating_sub(1));
        let mut next = 0;
        for w in lines.windows(2) {
            let [a, b] = *w else { continue };
            while self
                .saved
                .get(next)
                .is_some_and(|x| x.a < a || (x.a == a && x.b > b))
            {
                next += 1;
            }
            if let Some(x) = self.saved.get(next).filter(|x| {
                x.passed && x.a.to_bits() == a.to_bits() && x.b.to_bits() == b.to_bits()
            }) {
                out.push(x.mean);
                continue;
            }
            let mut length = 0.;
            for k in 0..ACROSS as usize {
                length += self.at(a, k).distance(self.at(b, k)) / n;
            }
            out.push(length);
        }
        out
    }
}

/// Keeps at most [`MAX_GRID`] crossings of `us` and `vs` (ends included) by taking evenly
/// spaced lines of each, the ends kept, the longer direction giving up what rounding leaves
/// over (the pin's `mesher::grid::thin`). The bound, where it thinned (the pin's
/// `mesher::division::Division::thin`, its `Cap::GridThinned`).
pub(crate) fn thin(us: &mut Vec<f64>, vs: &mut Vec<f64>) -> Option<RefineCap> {
    let total = us.len().saturating_mul(vs.len());
    if total <= MAX_GRID {
        return None;
    }
    let asked = [us.len(), vs.len()];
    let f = sqrt(total as f64 / MAX_GRID as f64);
    let keep = |len: usize| ((len as f64 / f).floor() as usize).max(2).min(len);
    let (mut nu, mut nv) = (keep(us.len()), keep(vs.len()));
    while nu.saturating_mul(nv) > MAX_GRID {
        if nu >= nv && nu > 2 {
            nu -= 1;
        } else if nv > 2 {
            nv -= 1;
        } else {
            break;
        }
    }
    *us = evenly(us, nu);
    *vs = evenly(vs, nv);
    let kept = [us.len(), vs.len()];
    (kept != asked).then_some(RefineCap::GridThinned { asked, kept })
}

/// The shortest side inside a face a sampled refinement splits, as a fraction of the chord: the
/// pin's `mesher::sag::refine` (`shortest = tol * 1e-3`), under the refinement cap (PF4476).
pub(crate) const SHORTEST: f64 = 1e-3;

/// Most points the refinement of a sampled face adds to it beyond its lattice and boundary
/// under the refinement cap's bound site (the pin's `mesher::MAX_REFINE`).
pub(crate) const MAX_REFINE: usize = 20_000;

/// The Sample arm of the refinement cap's bound site (rows PF4324, PF4476,
/// [`Owed::ThinnedGrid`](scx_num::cert::Owed::ThinnedGrid)): a sampled face is refined by at
/// most [`MAX_REFINE`] points in at most `curved::ROUNDS` rounds, then kept as it is, a
/// triangle past the chord or folded included, and named (the pin's `mesher::sag::refine`,
/// `Cap::Refine`, which refuses no face). Its `Result` is the fork's arm shape.
#[allow(clippy::unnecessary_wraps)]
pub(crate) fn capped(lic: &Licence<'_>) -> Result<Unproved<Option<usize>>, Infallible> {
    Ok(lic.unproved(Some(MAX_REFINE)))
}

/// The Sample arm of the display fold's decision site (row PF4501,
/// [`Owed::SampledDisplayFold`](scx_num::cert::Owed::SampledDisplayFold)): a sampled analytic
/// face's triangle facing away from the surface is held by its sag alone, as the pin's
/// `mesher::sag::refine` holds every triangle by `|(p - c) . n| <= tol` with no facing check.
/// Its `Result` is the fork's arm shape.
#[allow(clippy::unnecessary_wraps)]
pub(crate) fn holds_folds(lic: &Licence<'_>) -> Result<Unproved<bool>, Infallible> {
    Ok(lic.unproved(true))
}

/// `n` of `xs`, evenly spaced by index, its first and last kept.
fn evenly(xs: &[f64], n: usize) -> Vec<f64> {
    if n >= xs.len() || n < 2 {
        return xs.to_vec();
    }
    let last = xs.len() - 1;
    (0..n)
        .filter_map(|k| xs.get(k * last / (n - 1)).copied())
        .collect()
}

/// A side's two ends, of a triangle's three corners.
type Ends = fn([Point3; 3]) -> (Point3, Point3);

/// A triangle's sag as [`sag`] reads it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Sag {
    /// Read from the surface's own points at its corners' `uv`: how far the surface bends
    /// away from the triangle, which a point put inside it mends. It decides whether the
    /// triangle holds.
    pub(crate) bend: f64,
    /// Read from its corners where the mesh has them: `bend`, with the gap of a boundary
    /// corner whose edge point lies off the surface carried in. The sag the mesh shows inside.
    pub(crate) shown: f64,
    /// Where the mesh's boundary lies off the surface (PF4015): the farthest a boundary
    /// corner's edge point lies from the surface's own point at its `uv`, and a boundary side's
    /// middle where an end stands off. Held by the edges (their gap and sampling), not by the
    /// triangle, and read whole: no share of it lies between the points read.
    pub(crate) edge: f64,
}

/// The farthest the triangle `t` lies from `surface` at its middle and at its sides' middles,
/// each measured along the surface normal at the mean of its corners' `uv` (in `u` the mean of
/// those off a pole, as [`middle`]), the whole distance where there is no normal (the pin's
/// `mesher::sag::triangle_sag`). `None` where one does not evaluate.
///
/// A side on the face's boundary ([`Corners::rim`]) is not measured: it is an edge's segment,
/// which the edge's own samples hold to the chord and the face beside shares, and no point put
/// inside the triangle moves it (the pin's `mesher::sag::refine` splits and measures only the
/// sides inside the face). The triangle's middle still is, as every inner side's.
///
/// **A boundary corner off the surface** ([`Corners::on`]). An edge's point lies within the
/// edge's gap of the surface, not on it, and no point put inside the triangle moves it. Read
/// from it, a side to it or the middle carries that gap in, which no refinement mends: where
/// the gap is past the chord, the triangles at the edge failed however small they were cut,
/// round after round, till the face was refused `Refinement` (PF3956: Z Chain Lower Mount's
/// face 100, an edge 2.85e-3 off the surface, at chords under about 2e-3). So the bend is read
/// from the surface's own point at each corner's `uv` where it evaluates to a finite point,
/// the edge point where it does not (the pin's `mesher::sag::refine`, `surface_corner`,
/// #18432). The edge point still gives the triangle's shape and the sag shown. Each point is
/// read once for both: a triangle whose corners all lie on the surface reads the same for each.
///
/// **Where the boundary lies** (PF4015). The mesh is off the surface by a boundary corner's
/// whole gap at the corner, and at the middle of a boundary side between such corners by about
/// the mean of its ends' gaps plus the edge's own chord sag; read only inside, the sag shown was
/// 0.81 to 0.99 of the gap on a face whose edges stand off it. So [`Sag::edge`] holds the
/// corners' own gaps (each the distance from the edge point to the surface's point, already
/// read for the bend) and the middle of each boundary side with an end off the surface, as the
/// pin's `mesher::sag::worst` reads every side's middle. Neither is read for the bend: no point
/// put inside the triangle moves them. A boundary side's middle that does not evaluate is left
/// unread (its ends' gaps are read).
#[cfg(test)]
pub(crate) fn sag(surface: &Surface, t: &Corners) -> Option<Sag> {
    sag_read(surface, t, None, None, None, &SIDE_AT)
}

/// The readings of the sides inside a face, each by its ends ([`side_key`]): a side is read
/// once for the two triangles on it, and again by none while its ends stay (PF4133).
// Only the two parameter pairs are required to distribute lookups.
// Always compare every bit of both endpoints, including world positions.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) struct SideKey([u64; 10]);
impl core::hash::Hash for SideKey {
    fn hash<H: core::hash::Hasher>(&self, state: &mut H) {
        let k = &self.0;
        state.write_u64(k[0] ^ k[1].rotate_left(23));
        state.write_u64(k[5] ^ k[6].rotate_left(23));
    }
}
pub(crate) type Sides = std::sync::Mutex<HashMap<SideKey, Option<(f64, f64, f64)>, WordState>>;

/// A face's jets read through one [`scx_surface::SurfaceJets`]: a NURBS face's basis in each direction is
/// computed once per parameter, and every jet is [`Surface::jet`]'s bit for bit (PF4162: a
/// sampled grid's sides lie along its lattice lines, so most of its readings share their `u` or
/// their `v` with others).
pub(crate) type Jets<'s> = std::sync::Mutex<crate::fast_jet::Reader<'s>>;

/// `surface`'s jet at `q` from above, through `jets` where given.
pub(crate) fn jet_at(surface: &Surface, jets: Option<&Jets<'_>>, q: Point2) -> SurfaceJet<Vec3, 1> {
    match jets {
        Some(j) => j
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .jet(q, [Approach::Above; 2]),
        None => surface.jet::<1>(q, [Approach::Above; 2]),
    }
}

/// [`sag`], with the surface's jet at the triangle's middle where the caller has read it
/// (`middle`, at [`middle`] of its corners from both sides above), and each inner side's
/// readings kept in `kept`, each jet read through `jets` where given ([`jet_at`]), each inner
/// side read at the parts `side_at` along it ([`SIDE_AT`], or [`MIDDLE`] under the side
/// middle's bound site, [`side_middle`]).
///
/// **A side read once** (the pin's `mesher::sag::refine` keeps each side's sag, `sag_of`). A
/// side's readings are its ends' alone (their `uv`, poles, the surface's points and the mesh's
/// there), so the two triangles on it read the same points: each side is read from the end
/// whose key is the lesser ([`side_key`]), so both triangles see the same bits, and kept. Read
/// from its triangles' own ends, it took half a display mesh's jets on a degree 10 corner patch
/// (PF4133).
pub(crate) fn sag_read(
    surface: &Surface,
    t: &Corners,
    middle_jet: Option<&SurfaceJet<Vec3, 1>>,
    kept: Option<&Sides>,
    jets: Option<&Jets<'_>>,
    side_at: &[f64],
) -> Option<Sag> {
    let on = t.on.unwrap_or(t.at);
    let moved = on != t.at;
    let mut most = Sag {
        bend: 0.0,
        shown: 0.0,
        edge: 0.0,
    };
    if moved {
        for (a, o) in t.at.iter().zip(on) {
            most.edge = most.edge.max(a.distance(o));
        }
    }
    // `x` of the corners `on` (the bend) and of the corners `at` (shown), read at the middle.
    let x = |[a, b, c]: [Point3; 3]| a + ((b - a) + (c - a)) / 3.0;
    let mut side_sum = 0.;
    let (bend, shown) = match middle_jet {
        Some(jet) => off_jet(jet, x(on), moved.then(|| x(t.at)))?,
        None => off_both(
            surface,
            jets,
            middle(t.uv, t.pole),
            x(on),
            moved.then(|| x(t.at)),
        )?,
    };
    most.bend = most.bend.max(bend);
    most.shown = most.shown.max(shown.unwrap_or(bend));
    let [qa, qb, qc] = t.uv;
    let [pa, pb, pc] = t.pole;
    let [ra, rb, rc] = t.rim;
    let ends: [Ends; 3] = [|[a, b, _]| (a, b), |[_, b, c]| (b, c), |[a, _, c]| (c, a)];
    // The boundary sides' middles, read for [`Sag::edge`] alone.
    let mut rims = 0.0_f64;
    let sides = [
        (ra, qa, qb, pa, pb),
        (rb, qb, qc, pb, pc),
        (rc, qc, qa, pc, pa),
    ];
    for ((rim, p, q, on_x, on_y), ends) in sides.into_iter().zip(ends) {
        if rim {
            let (x, y) = ends(t.at);
            let (ox, oy) = ends(on);
            if moved && (x != ox || y != oy) {
                let q = along(p, q, on_x, on_y, 0.5);
                if let Some((d, _)) = off_both(surface, jets, q, x + (y - x) * 0.5, None) {
                    rims = rims.max(d);
                }
            }
            continue;
        }
        let (x, y) = ends(on);
        let (ax, ay) = ends(t.at);
        let a = End {
            uv: p,
            pole: on_x,
            on: x,
            at: ax,
        };
        let b = End {
            uv: q,
            pole: on_y,
            on: y,
            at: ay,
        };
        let (bend, shown, middle_bend) = match kept {
            Some(kept) => {
                let key = SideKey(side_key(&a, &b));
                // The table belongs to a single face. Computing a
                // missing sample never re-enters it. Use one hash and
                // one lookup for both a hit and the initial evaluation.
                *kept
                    .lock()
                    .unwrap_or_else(std::sync::PoisonError::into_inner)
                    .entry(key)
                    .or_insert_with(|| side_sag(surface, jets, a, b, side_at))
            }
            None => side_sag(surface, jets, a, b, side_at),
        }?;
        side_sum += middle_bend;
        most.bend = most.bend.max(bend);
        most.shown = most.shown.max(shown);
    }
    // For a quadratic with zero residual at the vertices, the signed
    // residual at the centroid equals four ninths of the sum at the
    // three midpoints. A larger absolute value, even after allowing
    // all midpoint signs, indicates an unresolved interior bend.
    // Probe the three half-medians before accepting that estimate.
    // This remains a sampled display estimate. No proof is inferred.
    if !t.pole.contains(&true)
        && !t.rim.contains(&true)
        && bend * 9. > side_sum * 4.
        && matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_))
    {
        for i in 0..3 {
            let j = (i + 1) % 3;
            let k = (i + 2) % 3;
            let mid = |p: [Point3; 3]| {
                let [a, b, c] = [*p.get(i)?, *p.get(j)?, *p.get(k)?];
                Some(a + ((b - a) + (c - a)) * 0.25)
            };
            let [a, b, c] = [*t.uv.get(i)?, *t.uv.get(j)?, *t.uv.get(k)?];
            let q = a + ((b - a) + (c - a)) * 0.25;
            let (inside, visible) = off_both(
                surface,
                jets,
                q,
                mid(on)?,
                if moved { Some(mid(t.at)?) } else { None },
            )?;
            most.bend = most.bend.max(inside);
            most.shown = most.shown.max(visible.unwrap_or(inside));
        }
    }
    most.edge = most.edge.max(rims);
    Some(most)
}

/// The side of `t` to split, by the pin's `mesher::sag::refine` test, or `None` where it keeps
/// the triangle as it is: of the sides inside the face (not [`Corners::rim`]) longer than its
/// `shortest` ([`SHORTEST`] of `tol`, `len` the sides' lengths, side `k` from corner `k`), the one
/// whose middle lies farthest from the surface (its `sag_of`: along the normal at the side's
/// `uv` middle, in `u` the end's off a pole, from the middle of the chord between the surface's
/// own points at the corners, [`Corners::on`]). Split where that is past `tol`; kept where it is
/// at most a quarter of `tol`; between, split only where the centroid of those points is past
/// `tol` from the surface at the triangle's `uv` middle. A side that does not evaluate is passed
/// over.
pub(crate) fn pin_split(
    surface: &Surface,
    jets: Option<&Jets<'_>>,
    t: &Corners,
    tol: f64,
    len: [f64; 3],
) -> Option<usize> {
    let shortest = tol * SHORTEST;
    let on = t.on.unwrap_or(t.at);
    let [qa, qb, qc] = t.uv;
    let [pa, pb, pc] = t.pole;
    let [a, b, c] = on;
    let sides = [
        (qa, qb, pa, pb, a, b),
        (qb, qc, pb, pc, b, c),
        (qc, qa, pc, pa, c, a),
    ];
    let mut worst: Option<(usize, f64)> = None;
    for (k, ((rim, l), (p, q, on_p, on_q, x, y))) in t.rim.iter().zip(len).zip(sides).enumerate() {
        if *rim || l <= shortest {
            continue;
        }
        // Not a side whose middle so is an end (one along a pole's line): it is not split.
        let m = along(p, q, on_p, on_q, 0.5);
        if m == p || m == q {
            continue;
        }
        let Some((d, _)) = off_both(surface, jets, m, x + (y - x) * 0.5, None) else {
            continue;
        };
        if worst.is_none_or(|(_, w)| d > w) {
            worst = Some((k, d));
        }
    }
    let (k, worst) = worst?;
    if worst > tol {
        return Some(k);
    }
    if worst <= 0.25 * tol {
        return None;
    }
    let x = (a + (b - a) / 3.0) + (c - a) / 3.0;
    let (d, _) = off_both(surface, jets, middle(t.uv, t.pole), x, None)?;
    (d > tol).then_some(k)
}

/// A side's end as [`side_sag`] reads it: its `uv`, whether it is on a pole, the surface's
/// point there (the bend's) and the mesh's (the sag shown).
#[derive(Clone, Copy)]
struct End {
    uv: Point2,
    pole: bool,
    on: Point3,
    at: Point3,
}

impl End {
    /// Its `uv` and mesh point, bit for bit.
    fn bits(&self) -> [u64; 5] {
        [self.uv.x, self.uv.y, self.at.x, self.at.y, self.at.z].map(f64::to_bits)
    }
}

/// The key of the side between `a` and `b`, either way round: its ends' `uv` and mesh points,
/// the lesser end's first. With the face's surface, they give every reading [`side_sag`] makes.
fn side_key(a: &End, b: &End) -> [u64; 10] {
    let (ka, kb) = (a.bits(), b.bits());
    let (lo, hi) = if ka <= kb { (ka, kb) } else { (kb, ka) };
    let mut key = [0; 10];
    for (k, v) in key.iter_mut().zip(lo.into_iter().chain(hi)) {
        *k = v;
    }
    key
}

/// The most the surface bends from the side between `a` and `b` and the most the mesh shows
/// there, read at the parts `side_at` along it ([`SIDE_AT`] or [`MIDDLE`]) from the end of the
/// lesser key ([`side_key`]), so the side reads the same whichever triangle asks. The sag
/// shown is the bend's reading where neither end's mesh point is off the surface's.
fn side_sag(
    surface: &Surface,
    jets: Option<&Jets<'_>>,
    a: End,
    b: End,
    side_at: &[f64],
) -> Option<(f64, f64, f64)> {
    let (a, b) = if a.bits() <= b.bits() { (a, b) } else { (b, a) };
    let off = a.on != a.at || b.on != b.at;
    let (mut bend, mut shown) = (0.0_f64, 0.0_f64);
    let mut middle_bend = 0.;
    let read = |f: f64| {
        let q = along(a.uv, b.uv, a.pole, b.pole, f);
        let x = a.on + (b.on - a.on) * f;
        signed_off_jet(
            &jet_at(surface, jets, q),
            x,
            off.then(|| a.at + (b.at - a.at) * f),
        )
    };
    let mut signed = [0.; 3];
    for (i, &f) in side_at.iter().enumerate() {
        let (d, s) = read(f)?;
        if let Some(slot) = signed.get_mut(i) {
            *slot = d;
        }
        if f == 0.5 {
            middle_bend = d.abs();
        }
        bend = bend.max(d.abs());
        shown = shown.max(s.unwrap_or(d).abs());
    }
    if side_at == SIDE_AT
        && !a.pole
        && !b.pole
        && matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_))
    {
        // The signed normal deviation of the chord vanishes at its
        // on-surface ends. Evaluate the quartic through these ends and
        // the three measured values at each remaining eighth. Use it only
        // to request additional measurements, never as an error bound.
        let [l, m, r] = signed;
        let estimated = [
            70. * l - 35. * m + 14. * r,
            30. * l + 45. * m - 10. * r,
            30. * r + 45. * m - 10. * l,
            70. * r - 35. * m + 14. * l,
        ];
        let peak = 64. * bend;
        for (f, guess) in [0.125, 0.375, 0.625, 0.875].into_iter().zip(estimated) {
            if guess.abs() > peak {
                let (d, s) = read(f)?;
                bend = bend.max(d.abs());
                shown = shown.max(s.unwrap_or(d).abs());
            }
        }
    }
    Some((bend, shown, middle_bend))
}

/// Where along each side [`sag`] reads, as parts of it: the middle, which sees the whole of a
/// side's sag where the surface is its second-order form along it, and the quarters, which see
/// most of it where the bend gathers toward one end (PF2912: on #813's face 84 a side whose
/// middle reads 0.095 rises to 0.129 at seven tenths of its length, 0.127 at three quarters).
pub(crate) const SIDE_AT: [f64; 3] = [0.25, 0.5, 0.75];

/// Where along each side the side middle's bound site's sampled arm reads ([`side_middle`]):
/// its middle alone, as the pin's `mesher::sag::refine` (`sag_of`).
pub(crate) const MIDDLE: [f64; 1] = [0.5];

/// The Sample arm of the side middle's bound site (row PF4310 (b),
/// [`Owed::SampledSideMiddle`](scx_num::cert::Owed::SampledSideMiddle)): each inner side of a
/// sampled grid's triangles is read at its middle alone ([`MIDDLE`]), as the pin's
/// `mesher::sag::refine` reads it (`off(mean(ua, ub), (corner a + corner b) / 2)`, one read a
/// side, kept in `sag_of`), not at the quarters too ([`SIDE_AT`], the Prove arm). The middle
/// sees the whole of a side's sag where the surface is its second-order form along it; the
/// quarters see more only where the bend gathers toward one end (PF2912). A third of the
/// reads a side. Its `Result` is the fork's arm shape.
#[allow(clippy::unnecessary_wraps)]
pub(crate) fn side_middle(lic: &Licence<'_>) -> Result<Unproved<&'static [f64]>, Infallible> {
    Ok(lic.unproved(&MIDDLE))
}

/// The point `f` of the way from `p` to `q`, in `u` the end's off a pole where one is on one.
fn along(p: Point2, q: Point2, on_p: bool, on_q: bool, f: f64) -> Point2 {
    let y = p.y + (q.y - p.y) * f;
    match (on_p, on_q) {
        (true, false) => Point2::new(q.x, y),
        (false, true) => Point2::new(p.x, y),
        _ => Point2::new(p.x + (q.x - p.x) * f, y),
    }
}

/// How far `x` lies from `surface`'s point at `q`, along its normal there, or the whole
/// distance where it has none.
#[cfg(test)]
fn off(surface: &Surface, q: Point2, x: Point3) -> Option<f64> {
    off_both(surface, None, q, x, None).map(|(d, _)| d)
}

/// [`off`] of `x` and of `y`, the surface read once at `q` (through `jets` where given).
fn off_both(
    surface: &Surface,
    jets: Option<&Jets<'_>>,
    q: Point2,
    x: Point3,
    y: Option<Point3>,
) -> Option<(f64, Option<f64>)> {
    off_jet(&jet_at(surface, jets, q), x, y)
}

/// [`off_both`] at the point whose jet is `jet`.
fn off_jet(jet: &SurfaceJet<Vec3, 1>, x: Point3, y: Option<Point3>) -> Option<(f64, Option<f64>)> {
    let (a, b) = signed_off_jet(jet, x, y)?;
    Some((a.abs(), b.map(f64::abs)))
}

fn signed_off_jet(
    jet: &SurfaceJet<Vec3, 1>,
    x: Point3,
    y: Option<Point3>,
) -> Option<(f64, Option<f64>)> {
    let unit = match (jet.get(1, 0), jet.get(0, 1)) {
        (Some(su), Some(sv)) => {
            let n = su.cross(sv);
            let len = n.length();
            (len > 0.0).then_some((n, len))
        }
        _ => None,
    };
    let gap = |x: Point3| {
        let d = jet.point() - x.to_vec();
        let along = unit.map_or_else(|| d.length(), |(n, len)| d.dot(n) / len);
        along.is_finite().then_some(along)
    };
    Some((
        gap(x)?,
        match y {
            Some(y) => Some(gap(y)?),
            None => None,
        },
    ))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// A quartic whose chord height peaks between the half and third
    /// quarter. All three original samples lie below the safety factor.
    #[test]
    fn asymmetric_quartic_checks_its_shifted_peak() {
        let u = KnotVector::new(4, vec![0., 0., 0., 0., 0., 1., 1., 1., 1., 1.]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let heights = [0., 0.225, 1.36, 1.44, 0.];
        let mut pts = vec![];
        for (i, z) in heights.into_iter().enumerate() {
            for y in [0., 1.] {
                pts.push([25. * i as f64, y, z]);
            }
        }
        let net = Net::new(5, 2, pts).unwrap();
        let s = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
        let uv = |f| Point2::new(f, 0.5);
        let at = |f| Point3::new(100. * f, 0.5, 0.);
        let end = |f| End {
            uv: uv(f),
            at: at(f),
            on: at(f),
            pole: false,
        };
        for f in SIDE_AT {
            assert!(off(&s, uv(f), at(f)).unwrap() < SEEN);
        }
        let target = off(&s, uv(0.625), at(0.625)).unwrap();
        assert!(target > 1.);
        for (a, b) in [(0., 1.), (1., 0.)] {
            let (bend, shown, middle) = side_sag(&s, None, end(a), end(b), &SIDE_AT).unwrap();
            assert!(bend >= target && shown >= target);
            assert!(middle < SEEN);
        }
    }

    /// The bilinear patch over the unit square with corners `(0, 0, 0)`, `(4, 0, 0)`,
    /// `(0, 3, 0)` and `(4, 3, z)`: `S(u, v) = (4u, 3v, z u v)`.
    fn patch(z: f64) -> Surface {
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(
            2,
            2,
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 3.0, 0.0],
                [4.0, 0.0, 0.0],
                [4.0, 3.0, z],
            ],
        )
        .unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
    }

    /// The pin's `a_flat_spline_is_planar_and_a_bent_one_is_not`: a flat patch has no bend;
    /// the twisted one (a hyperbolic paraboloid) has its closed form, `S_uv = (0, 0, z)` and no
    /// other second partial, so `m = |N · S_uv|` in `uv` scaled by 1: `z N_z`, `N_z = 12 /
    /// |n|` with `n = (-3zv, -4zu, 12)` at the sample `(u, v)`, largest at the sample nearest
    /// the origin.
    #[test]
    fn a_flat_spline_has_no_bend_and_a_twisted_one_its_own() {
        assert!(flat(&patch(0.0)));
        assert!(!flat(&patch(0.5)));
        let (lo, hi) = (Point2::new(0.0, 0.0), Point2::new(1.0, 1.0));
        assert_eq!(bends(&patch(0.0), lo, hi, (1.0, 1.0)), Bends::ZERO);
        let b = bends(&patch(0.5), lo, hi, (1.0, 1.0));
        assert!(b.q[0] <= 1e-15 && b.q[2] <= 1e-15, "{b:?}");
        let near = 0.5 * 12.0 / hypot(hypot(1.5 * 0.5 / 9.0, 2.0 * 0.5 / 9.0), 12.0);
        assert!((b.q[1] - near).abs() <= 1e-14, "{b:?} {near}");
        assert!((b.m - near).abs() <= 1e-14, "{b:?}");
        // The normal turns: `n_u = S_u x S_uv = (0, -4z, 0)`, `n_v = S_uv x S_v = (-3z, 0, 0)`,
        // so `|N_u| <= 4z / |n|` and `|N_v| <= 3z / |n|`, `|n| >= 12`.
        assert!(b.r[0] > 0.0 && b.r[0] <= 0.5 * 4.0 / 12.0, "{b:?}");
        assert!(b.r[1] > 0.0 && b.r[1] <= 0.5 * 3.0 / 12.0, "{b:?}");
        // Scaled `uv`: each partial over its axes' scales.
        let s = bends(&patch(0.5), lo, hi, (2.0, 4.0));
        assert!((s.q[1] - near / 8.0).abs() <= 1e-14, "{s:?}");
    }

    /// A quarter of a cylinder of radius `r` and height 40 about z, the exact rational net:
    /// `u` round the quarter, `v` along the axis.
    fn quarter_cylinder(r: f64) -> Surface {
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(
            3,
            2,
            vec![
                [r, 0.0, 0.0],
                [r, 0.0, 40.0],
                [r, r, 0.0],
                [r, r, 40.0],
                [0.0, r, 0.0],
                [0.0, r, 40.0],
            ],
        )
        .unwrap();
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let weights = Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(ku, kv, net, Some(weights)).unwrap(),
        ))
    }

    fn spec(chord: f64, angle: Option<f64>, floor: Option<f64>) -> TessSpec {
        let mut s = TessSpec::new(
            Length::from_mm(chord),
            scx_num::units::Resolution::default(),
        )
        .unwrap();
        if let Some(a) = angle {
            s = s.with_angle(a).unwrap();
        }
        if let Some(f) = floor {
            s = s.with_angle_floor(Length::from_mm(f)).unwrap();
        }
        s
    }

    /// The pin's `a_cylinder_is_sized_by_its_radius`: a cylinder's normal turns `1 / r` per mm
    /// round it and not at all along it, so its lattice side is [`ASPECT`] times the side its
    /// radius asks (the sag chord `sqrt(8 r tol)` or, where the angle binds, `r a`), kept
    /// between a quarter of the body's longest side and the longest side.
    #[test]
    fn a_cylinders_lattice_side_is_sized_by_its_radius() {
        let r = 3.0;
        let b = bends(
            &quarter_cylinder(r),
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 1.0),
            (1.0, 1.0),
        );
        assert!((b.k - 1.0 / r).abs() <= 1e-12, "{b:?}");
        let thirty = Some(core::f64::consts::PI / 6.0);
        // A 20 mm body: sides from 1 mm (a quarter of the longest) to 4 mm. The 0.01 mm sag
        // chord is sqrt(8 * 3 * 0.01) = 0.49 mm, twice that under the 1 mm floor.
        let most = longest(20.0, 0.01);
        assert_eq!(most, 4.0);
        let h = side_cap(&b, &spec(0.01, thirty, None), most);
        assert!((h - 1.0).abs() <= 1e-12, "{h}");
        // Coarser: 30 degrees of turn is 1.57 mm, under the 3.46 mm sag chord; twice that is
        // under a quarter of a 100 mm body's longest side, 5 mm.
        let most = longest(100.0, 0.5);
        let h = side_cap(&b, &spec(0.5, thirty, None), most);
        assert!((h - 5.0).abs() <= 1e-12, "{h}");
        // Without an angle the sag alone: twice sqrt(8 * 3 * 0.5) = 6.93 mm.
        let sag = 2.0 * sqrt(8.0 * r * 0.5);
        let h = side_cap(&b, &spec(0.5, None, None), most);
        assert!((h - sag).abs() <= 1e-9 * sag, "{h}");
        // A turn that sags below its floor (3 (1 - cos 15 deg) = 0.10 under 1) does not divide.
        let h = side_cap(&b, &spec(0.5, thirty, Some(1.0)), most);
        assert!((h - sag).abs() <= 1e-9 * sag, "{h}");
        // A body of no extent sets no longest side.
        assert_eq!(longest(0.0, 0.5), f64::INFINITY);
        assert_eq!(longest(1.0, 0.5), 0.5);
    }

    /// The pin's `a_tiny_radius_does_not_shrink_the_side_below_the_floor`: a 0.05 mm radius in
    /// a 100 mm body keeps a quarter of the longest side along its straight direction.
    #[test]
    fn a_tiny_radius_does_not_shrink_the_side_below_a_quarter_of_the_longest() {
        let b = bends(
            &quarter_cylinder(0.05),
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 1.0),
            (1.0, 1.0),
        );
        let most = longest(100.0, 0.1);
        let h = side_cap(
            &b,
            &spec(0.1, Some(core::f64::consts::PI / 6.0), None),
            most,
        );
        assert!((h - most * MIN_LEN_FRACTION).abs() <= 1e-12, "{h}");
    }

    /// A triangle of the twisted patch's points measures its sag at its middle and its sides'
    /// middles: on the diagonal side `(0, 0)`-`(1, 1)` the surface is `z/4` above the chord's
    /// middle, along a normal that leans from it.
    #[test]
    fn a_triangles_sag_is_read_at_its_middles() {
        let s = patch(0.5);
        let uv = [
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 1.0),
        ];
        let t = Corners {
            uv,
            at: uv.map(|q| s.point(q)),
            pole: [false; 3],
            rim: [false; 3],
            on: None,
        };
        // At the diagonal's middle `(1/2, 1/2)`: the surface point is `(2, 1.5, z/4)`, the
        // chord's `(2, 1.5, z/2)`, apart `z/4` in z, along the unit normal `n/|n|` with
        // `n = (-3z/2, -2z, 12)`.
        let z: f64 = 0.5;
        let n = Vec3::new(-1.5 * z, -2.0 * z, 12.0);
        let diag = 0.25 * z * 12.0 / n.length();
        // The middle `(2/3, 1/3)`: surface z `z * 2/9`, flat `z/3`.
        let g = Point2::new(2.0 / 3.0, 1.0 / 3.0);
        let ng = Vec3::new(-3.0 * z * g.y, -4.0 * z * g.x, 12.0);
        let centre = (z / 3.0 - z * 2.0 / 9.0) * 12.0 / ng.length();
        let got = sag(&s, &t).unwrap().bend;
        assert!(
            (got - diag.max(centre)).abs() <= 1e-14,
            "{got} {diag} {centre}"
        );
        // The diagonal on the face's boundary (an edge's segment) is not measured: the middle
        // is, and the other two sides lie on the surface.
        let rim = Corners {
            rim: [false, false, true],
            ..t
        };
        let got = sag(&s, &rim).unwrap().bend;
        assert!((got - centre).abs() <= 1e-14, "{got} {centre}");
        assert!(centre < diag);
    }

    /// PF4133: an inner side is read once for the two triangles on it, from the same end
    /// whichever asks, so both see the same bits; the bends are those read without the memo
    /// (to the rounding of reading the side from its other end), and the middle's jet given
    /// reads as the jet read there.
    #[test]
    fn a_side_is_read_once_for_both_its_triangles() {
        let s = patch(0.5);
        let corners = |uv: [Point2; 3]| Corners {
            uv,
            at: uv.map(|q| s.point(q)),
            pole: [false; 3],
            rim: [false; 3],
            on: None,
        };
        // The diagonal (0, 0)-(1, 1) is the side of both, read one way by each.
        let a = corners([
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 1.0),
        ]);
        let b = corners([
            Point2::new(1.0, 1.0),
            Point2::new(0.0, 1.0),
            Point2::new(0.0, 0.0),
        ]);
        let kept: Sides = std::sync::Mutex::default();
        let with_a = sag_read(&s, &a, None, Some(&kept), None, &SIDE_AT).unwrap();
        let sides = kept
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .len();
        assert_eq!(sides, 3);
        let with_b = sag_read(&s, &b, None, Some(&kept), None, &SIDE_AT).unwrap();
        // Two sides new, the diagonal kept.
        assert_eq!(
            kept.lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
                .len(),
            5
        );
        for (with, t) in [(with_a, &a), (with_b, &b)] {
            let without = sag(&s, t).unwrap();
            assert!(
                (with.bend - without.bend).abs() <= 1e-15,
                "{with:?} {without:?}"
            );
            assert!(
                (with.shown - without.shown).abs() <= 1e-15,
                "{with:?} {without:?}"
            );
            assert_eq!(with.edge, without.edge);
        }
        // The diagonal read from either end: the same bits.
        let end = |q: Point2| End {
            uv: q,
            pole: false,
            on: s.point(q),
            at: s.point(q),
        };
        let (p, q) = (end(Point2::new(0.0, 0.0)), end(Point2::new(1.0, 1.0)));
        let (pq, qp) = (
            side_sag(&s, None, p, q, &SIDE_AT).unwrap(),
            side_sag(&s, None, q, p, &SIDE_AT).unwrap(),
        );
        assert_eq!(
            (pq.0.to_bits(), pq.1.to_bits()),
            (qp.0.to_bits(), qp.1.to_bits())
        );
        assert!(pq.0 > 0.0);
        // The middle's jet given reads as the jet read at the middle.
        let jet = s.jet::<1>(middle(a.uv, a.pole), [Approach::Above; 2]);
        let given = sag_read(&s, &a, Some(&jet), None, None, &SIDE_AT).unwrap();
        let read = sag(&s, &a).unwrap();
        assert_eq!(given.bend.to_bits(), read.bend.to_bits());
        assert_eq!(given.shown.to_bits(), read.shown.to_bits());
    }

    /// PF3956: a boundary corner off the surface (an edge's point, within the edge's gap of
    /// it) is read at the surface's own point at its `uv` for the bend (the pin's #18432): on
    /// the flat patch the bend is nil, and the sag shown carries the gap, three quarters of it
    /// at the quarter of each side to the corner. An inner corner is read where it is.
    #[test]
    fn a_boundary_corners_gap_is_shown_but_not_bent() {
        let s = patch(0.0);
        let uv = [
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(0.0, 1.0),
        ];
        let gap = 0.01;
        let mut at = uv.map(|q| s.point(q));
        at[0] += Vec3::new(0.0, 0.0, gap);
        let t = Corners {
            uv,
            at,
            pole: [false; 3],
            rim: [false; 3],
            on: Some([s.point(uv[0]), at[1], at[2]]),
        };
        let got = sag(&s, &t).unwrap();
        assert!(got.bend <= 1e-15, "{got:?}");
        assert!((got.shown - 0.75 * gap).abs() <= 1e-15, "{got:?}");
        assert!((got.edge - gap).abs() <= 1e-15, "{got:?}");
        let inner = sag(&s, &Corners { on: None, ..t }).unwrap();
        assert_eq!(inner.bend, got.shown);
        assert_eq!(inner.shown, got.shown);
        assert_eq!(inner.edge, 0.0);
    }

    /// PF4015: a boundary side whose ends stand off the surface is read at its middle for the
    /// boundary's place ([`Sag::edge`]; the pin's `mesher::sag::worst` reads every side's
    /// middle), not for the bend. On a cylinder of radius `r` with both ends `g` inside it, the
    /// side's middle is `r - (r - g) cos a` off (its half angle `a`): the gap and the side's own
    /// chord sag, more than either corner's gap. Read only inside, the sag shown misses it.
    #[test]
    fn a_boundary_side_off_the_surface_is_read_at_its_middle() {
        let r = 10.0;
        let s = quarter_cylinder(r);
        let uv = [
            Point2::new(0.4, 0.2),
            Point2::new(0.6, 0.2),
            Point2::new(0.5, 0.3),
        ];
        let g = 0.01;
        let on = uv.map(|q| s.point(q));
        let inside = |p: Point3| Point3::new(p.x * (r - g) / r, p.y * (r - g) / r, p.z);
        let at = [inside(on[0]), inside(on[1]), on[2]];
        let t = Corners {
            uv,
            at,
            pole: [false; 3],
            rim: [true, false, false],
            on: Some(on),
        };
        let got = sag(&s, &t).unwrap();
        let want = r - hypot(at[0].x + at[1].x, at[0].y + at[1].y) / 2.0;
        assert!(want > 1.5 * g, "{want}");
        assert!((got.edge - want).abs() <= 1e-12, "{got:?} {want}");
        assert!(got.shown < want && got.bend < want, "{got:?} {want}");
        // Its ends on the surface: the side is the edge's, its sag the edge's own, unread.
        let exact = sag(&s, &Corners { at: on, ..t }).unwrap();
        assert_eq!(exact.edge, 0.0);
    }

    /// PF2912: on a paraboloid (a definite second form) the points [`sag`] reads see at least
    /// [`SEEN`] of each triangle's greatest sag, here read finely, over random triangles.
    #[test]
    fn the_points_read_see_fifteen_sixteenths_of_the_sag_on_a_bowl() {
        // `z = h (u² + v²)` over the unit square, `x = u`, `y = v`: the degree-2 net.
        let h = 0.01;
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let a = [0.0, 0.0, 1.0];
        let mut pts = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                pts.push([0.5 * i as f64, 0.5 * j as f64, h * (a[i] + a[j])]);
            }
        }
        let s = Surface::Nurbs(Arc::new(
            NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap(),
        ));
        let mut rng = scx_base::hash::Rng::new(2912);
        let mut least = f64::INFINITY;
        for _ in 0..400 {
            let uv = [(); 3].map(|()| Point2::new(rng.next_f64(), rng.next_f64()));
            let at = uv.map(|q| s.point(q));
            let t = Corners {
                uv,
                at,
                pole: [false; 3],
                rim: [false; 3],
                on: None,
            };
            let read = sag(&s, &t).unwrap().bend;
            let n = 48;
            let mut most: f64 = 0.0;
            for i in 0..=n {
                for j in 0..=n - i {
                    let (wb, wc) = (f64::from(i) / f64::from(n), f64::from(j) / f64::from(n));
                    let q = uv[0] + (uv[1] - uv[0]) * wb + (uv[2] - uv[0]) * wc;
                    let x = at[0] + (at[1] - at[0]) * wb + (at[2] - at[0]) * wc;
                    most = most.max(off(&s, q, x).unwrap());
                }
            }
            if most > 1e-9 {
                least = least.min(read / most);
            }
        }
        assert!(least >= SEEN * (1.0 - 1e-3), "{least}");
        assert!(least < 0.99, "{least}");
    }

    /// PF2912: on a saddle `z = h (u² - v²)` every extreme of a triangle's gap to the surface
    /// lies on a side, so the points [`sag`] reads see all of it (to the fine reading's step),
    /// over random triangles.
    #[test]
    fn the_points_read_see_all_of_the_sag_on_a_saddle() {
        let h = 0.01;
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let a = [0.0, 0.0, 1.0];
        let mut pts = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                pts.push([0.5 * i as f64, 0.5 * j as f64, h * (a[i] - a[j])]);
            }
        }
        let s = Surface::Nurbs(Arc::new(
            NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap(),
        ));
        let mut rng = scx_base::hash::Rng::new(2912);
        let mut least = f64::INFINITY;
        for _ in 0..400 {
            let uv = [(); 3].map(|()| Point2::new(rng.next_f64(), rng.next_f64()));
            let at = uv.map(|q| s.point(q));
            let t = Corners {
                uv,
                at,
                pole: [false; 3],
                rim: [false; 3],
                on: None,
            };
            let read = sag(&s, &t).unwrap().bend;
            let n = 48;
            let mut most: f64 = 0.0;
            for i in 0..=n {
                for j in 0..=n - i {
                    let (wb, wc) = (f64::from(i) / f64::from(n), f64::from(j) / f64::from(n));
                    let q = uv[0] + (uv[1] - uv[0]) * wb + (uv[2] - uv[0]) * wc;
                    let x = at[0] + (at[1] - at[0]) * wb + (at[2] - at[0]) * wc;
                    most = most.max(off(&s, q, x).unwrap());
                }
            }
            if most > 1e-9 {
                least = least.min(read / most);
            }
        }
        assert!(least >= 1.0 - 1e-3, "{least}");
    }

    fn lines(chord: f64, longest: f64) -> Lines {
        Lines {
            chord,
            longest,
            angle: None,
            floor: 0.0,
        }
    }

    #[test]
    fn rehearing_each_interval_reproduces_cold_cuts_and_lengths() {
        let surface = quarter_cylinder(3.0);
        let domain = (0.101_048_531_768_987_7, 0.983_909_784_703_316);
        for axis in [ParamAxis::U, ParamAxis::V] {
            for size in [0, 1, 7, 128, 384] {
                let mut old = Vec::new();
                for k in 0..48 {
                    let mut limits = lines(
                        [0.001, 0.003, 0.01, 0.002, 0.05][k % 5],
                        [1., 0.4, 0.7, 1.3, 1.4, 5., f64::INFINITY][k % 7],
                    );
                    if k % 13 == 12 {
                        limits.angle = Some(0.25);
                    }
                    let mut fresh = Reads::new(&surface, axis, (0., 1.));
                    let mut warm = Reads::new(&surface, axis, (0., 1.));
                    let target = fresh.divide(domain, &limits);
                    let actual = warm.replay(domain, &limits, &old, size);
                    let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
                    assert_eq!(bits(&actual), bits(&target));
                    assert_eq!(bits(&warm.lengths(&actual)), bits(&fresh.lengths(&target)));
                    // Every previously tested comparison yields identical
                    // limits, including failures before later iso-lines.
                    let tests = |s: Spacing| {
                        [s.length, s.sag, s.span].map(|l| [l.passed, l.failed].map(f64::to_bits))
                    };
                    assert_eq!(tests(warm.spacing), tests(fresh.spacing));
                    old = warm.take_saved();
                    assert!(old.len() <= size);
                }
            }
        }
    }

    /// The pin's `divides_the_turn_but_not_the_straight_direction`: round a quarter cylinder
    /// of radius 3 the chord's sag `r (1 - cos(θ / 2)) <= 0.01` needs `θ <= 0.163`, ten
    /// intervals at least over the quarter turn; along its straight 40 mm the ends alone, or
    /// eight intervals with a longest side of 5.
    #[test]
    fn divide_splits_the_turn_but_not_the_straight_direction() {
        let s = quarter_cylinder(3.0);
        let round = divide(
            &s,
            ParamAxis::U,
            (0.0, 1.0),
            (0.0, 1.0),
            &lines(0.01, f64::INFINITY),
        );
        assert!(round.len() >= 11 && round.len() <= 33, "{}", round.len());
        let along = divide(
            &s,
            ParamAxis::V,
            (0.0, 1.0),
            (0.0, 1.0),
            &lines(0.01, f64::INFINITY),
        );
        assert_eq!(along, vec![0.0, 1.0]);
        let along = divide(&s, ParamAxis::V, (0.0, 1.0), (0.0, 1.0), &lines(0.01, 5.0));
        assert_eq!(along.len(), 9, "{along:?}");
        // Under the angle bound, 10 degrees, the turn divides past the chord: nine at least.
        let angle = Lines {
            angle: Some(10f64.to_radians()),
            ..lines(10.0, f64::INFINITY)
        };
        let round = divide(&s, ParamAxis::U, (0.0, 1.0), (0.0, 1.0), &angle);
        assert!(round.len() >= 10, "{round:?}");
    }

    /// The pin's `a_quarter_turn_is_read_from_the_surface_not_the_parameter` and
    /// `divides_with_the_ends_exactly`: at a chord above its sag a quarter turn is one interval,
    /// a half turn is two however coarse the chord, and the ends are the range's to the bit.
    #[test]
    fn divide_keeps_quarter_turns_and_its_ends_exactly() {
        let s = quarter_cylinder(1.0);
        let coarse = lines(3.0, f64::INFINITY);
        let (a0, a1) = (-6.7e-13, 1.0);
        assert_eq!(
            divide(&s, ParamAxis::U, (a0, a1), (0.0, 1.0), &coarse),
            vec![a0, a1]
        );
        let (a0, a1) = (0.101_048_531_768_987_7, 0.983_909_784_703_316);
        let fine = divide(
            &s,
            ParamAxis::U,
            (a0, a1),
            (0.0, 1.0),
            &lines(0.001, f64::INFINITY),
        );
        assert_eq!(fine.first().copied(), Some(a0));
        assert_eq!(fine.last().copied(), Some(a1));
        assert!(fine.windows(2).all(|w| w[0] < w[1]), "{fine:?}");
    }

    /// PF4324: a direction past `MAX_LINES` (the quarter cylinder's straight 40 mm at a
    /// longest side of 0.0015, which asks 32 768 intervals) has its lines spread over all of
    /// it, each interval an 8192nd or a 4096th of it. The pin's division, depth first, laid the
    /// cap's lines over the range's first half and kept the second as one interval (docs/12
    /// `divide-cap-starves-the-range-end`).
    #[test]
    fn divide_past_its_cap_spreads_its_lines_over_the_range() {
        let s = quarter_cylinder(3.0);
        let along = divide(
            &s,
            ParamAxis::V,
            (0.0, 1.0),
            (0.0, 1.0),
            &lines(0.01, 0.0015),
        );
        assert!(
            (MAX_LINES / 2..=MAX_LINES).contains(&along.len()),
            "{}",
            along.len()
        );
        assert_eq!(along.first().copied(), Some(0.0));
        assert_eq!(along.last().copied(), Some(1.0));
        let most = along.windows(2).map(|w| w[1] - w[0]).fold(0.0, f64::max);
        assert!(most <= 1.0 / 4096.0 * (1.0 + 1e-9), "{most}");
    }

    /// PF4372, the pin's `uv::refine`: the lines start at the given ones (a quad's aligned
    /// lines) and each span is bisected until it is fine, so every start is kept and every
    /// span of the quarter turn holds the chord.
    #[test]
    fn refine_keeps_its_starts_and_splits_each_span_until_fine() {
        let s = quarter_cylinder(3.0);
        let starts = [0.0, 0.3, 0.35, 1.0];
        let got =
            Reads::new(&s, ParamAxis::U, (0.0, 1.0)).refine(&starts, &lines(0.01, f64::INFINITY));
        assert!(got.windows(2).all(|w| w[0] < w[1]), "{got:?}");
        assert!(starts.iter().all(|a| got.contains(a)), "{got:?}");
        // A span of the quarter turn holds the chord at `θ <= 0.163` (as in
        // `divide_splits_the_turn_but_not_the_straight_direction`), `0.163 / (π / 2)` in `u`.
        let widest = got.windows(2).map(|w| w[1] - w[0]).fold(0.0, f64::max);
        assert!(widest <= 0.163 / core::f64::consts::FRAC_PI_2, "{got:?}");
        let along = Reads::new(&s, ParamAxis::V, (0.0, 1.0))
            .refine(&[0.0, 0.5, 1.0], &lines(0.01, f64::INFINITY));
        assert_eq!(along, vec![0.0, 0.5, 1.0]);
    }

    /// PF3816: a flat band 0.2 mm wide whose `u` lines run round a 10 mm arc in its plane (an
    /// annulus's quarter, the exact rational net) has no bend off its plane, so one side per
    /// face from its bends would lay a lattice whose columns bend in the plane more than the
    /// band is wide. Its lines are divided by the sag in space: round the arc as a chord of
    /// radius 10 asks (`θ <= 2 acos(1 - 0.01 / 10)`, 18 intervals at least over the quarter),
    /// across the straight 0.2 mm its ends alone, so the band has no inner row (the pin's strip).
    #[test]
    fn a_flat_bands_lines_follow_its_bend_in_the_plane() {
        let (r0, r1) = (10.0, 10.2);
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(
            3,
            2,
            vec![
                [r0, 0.0, 0.0],
                [r1, 0.0, 0.0],
                [r0, r0, 0.0],
                [r1, r1, 0.0],
                [0.0, r0, 0.0],
                [0.0, r1, 0.0],
            ],
        )
        .unwrap();
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let weights = Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap();
        let s = Surface::Nurbs(Arc::new(
            NurbsSurface::new(ku, kv, net, Some(weights)).unwrap(),
        ));
        assert!(flat(&s));
        let l = lines(0.01, f64::INFINITY);
        let round = divide(&s, ParamAxis::U, (0.0, 1.0), (0.0, 1.0), &l);
        // Each chord of the arc of radius `r1` sagging 0.01 spans about `2 sqrt(2 tol / r1)`.
        let least = (core::f64::consts::FRAC_PI_2 / (2.0 * (2.0 * 0.01 / r1).sqrt())).ceil();
        assert!(round.len() as f64 > least, "{} {least}", round.len());
        assert!(round.len() <= 4 * least as usize, "{}", round.len());
        assert_eq!(
            divide(&s, ParamAxis::V, (0.0, 1.0), (0.0, 1.0), &l),
            vec![0.0, 1.0]
        );
    }

    /// The pin's `thin`: past [`MAX_GRID`] crossings each direction keeps evenly spaced lines,
    /// its ends kept, the product within the cap.
    #[test]
    fn thin_keeps_the_ends_and_the_cap() {
        let mut us: Vec<f64> = (0..=1000).map(f64::from).collect();
        let mut vs: Vec<f64> = (0..=600).map(f64::from).collect();
        let cap = thin(&mut us, &mut vs);
        assert_eq!(
            cap,
            Some(RefineCap::GridThinned {
                asked: [1001, 601],
                kept: [us.len(), vs.len()],
            })
        );
        assert!(us.len() * vs.len() <= MAX_GRID, "{} {}", us.len(), vs.len());
        assert_eq!((us.first(), us.last()), (Some(&0.0), Some(&1000.0)));
        assert_eq!((vs.first(), vs.last()), (Some(&0.0), Some(&600.0)));
        let mut few = vec![0.0, 1.0];
        let mut many: Vec<f64> = (0..=1000).map(f64::from).collect();
        assert_eq!(thin(&mut few, &mut many), None);
        assert_eq!(few.len() * many.len(), 2 * 1001);
    }
}
