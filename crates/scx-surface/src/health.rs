// Written for solidcorex. Apache-2.0.
//! The health check of a NURBS surface (row `PT35`; the pin's `SmBSplineSurface::AssertValid`
//! in `surface::surface::assert_valid`, with the degenerate point and curve tests of the base
//! `SmSurface::AssertValid`): what makes a surface's net unfit to carry a face, each named.
//!
//! [`nurbs_health`] runs the pin's tests in the pin's order and gating:
//!
//! | flaw | test | when run |
//! |---|---|---|
//! | [`Flaw::Point`] | the net's box is point sized (base test 2) | always |
//! | [`Flaw::Curve`] | `Su` and `Sv` parallel, or one of them zero, at 13 points (base test 3) | not a point |
//! | [`Flaw::FlatCorner`] | at a corner both partials are longer than the section tolerance and parallel within half a degree (base test 1) | neither of the above |
//! | [`Flaw::Crease`] | across an interior knot of full multiplicity the one-sided tangents turn by more than half a degree and the normals by more than one (base test 4) | neither of the above |
//! | [`Flaw::NearlySingular`] | a side is point sized within half the zone but not to rounding (base test 5) | neither of the above |
//! | [`Flaw::SidesOverlap`] | the two sides of an open direction run together over a stretch within the section tolerance, proved (base test 6) | neither of the above |
//! | [`Flaw::InternalPole`] | the active control points of a patch side at an interior knot coincide (test 2) | not a point or curve |
//! | [`Flaw::DegenerateRow`] | an interior control row or column is point sized (test 3), and [`NurbsSurface::certify_regular`] does not prove the normal vanishes nowhere | no pole |
//! | [`Flaw::Folds`] | a control line turns back by more than 170 degrees, and neither knot refinement shows the net monotone nor [`NurbsSurface::certify_unfolded`] proves the surface turns back nowhere (test 5, "a planar control net that doubles back on itself") | no pole or row |
//!
//! Test 1 of the pin (a knot repeated more than the degree) is the constructor's refusal
//! here: [`NurbsSurface::new`] takes no such knots, so the test cannot fail. Base test 0
//! (the owner's type) has nothing to test: a surface here has no owner pointer.
//! [`procedural_health`] runs the generator tests of revolutions and extrusions (row `PT44b`)
//! and the wrapped surfaces' tests (the pin's `SmOffsetSurface::AssertValid` and
//! `SmSrfInVolume::AssertValid`): an offset takes the base tests on its net and test 2,
//! whether it crosses itself ([`Flaw::SelfIntersecting`], by a quadtree of one-to-one and
//! distance proofs whose first pass is the whole domain); a surface in a volume takes its
//! base surface's tests; a blend takes the B-spline tests on its net. The volume's own
//! checks are the constructors' refusals (`BSplineVolume::new`, the volume maps').
//!
//! The verdict is the pin's: tolerance and turn-angle tests on the control net and on
//! samples, with no proof that a flagged surface does cross itself or that a passing one
//! does not. [`Health::basis`] is [`Basis::Sampled`], owed [`Owed::SurfaceHealth`].
//!
//! One step goes past the pin (PF1532): a net that test 5 reads as folding is cleared where
//! the surface is proved to turn back nowhere ([`NurbsSurface::certify_unfolded`]: its
//! normal vanishes nowhere and it does not reverse across a `C0` line or a seam). A control
//! net is not its surface: the off-surface corner rows of a rational circle swept round a
//! bend tighter than their reach (`r sqrt 2`) turn back while the wall, short of the bend
//! by its radius `r`, does not. The pin keeps the flag on any closed net and on interior
//! zigzags its refinement does not straighten; a surface that does fold has a cusp, where
//! the normal vanishes, or reverses across a line, so the proof fails there and the flag
//! stays. The verdict as a whole stays [`Basis::Sampled`]: the other tests are the pin's.
//!
//! A second step past it (PF2123): a point-sized interior row that test 3 reads is cleared
//! where the surface is proved regular ([`NurbsSurface::certify_regular`]: its normal
//! vanishes nowhere). A row the surface does not pass through is an off-surface control
//! point: a smooth loft through circles of radii 20, 10, 20 puts its middle row at the axis
//! (`2 * 10 - (20 + 20) / 2 = 0`) while every section of the surface is a circle of radius
//! at least 10. A row that does pinch the surface makes its normal vanish on the pinch, so
//! the proof fails there and the flag stays. Cleared, the net goes on to test 5, as the
//! pin's gating runs it on a net without a degenerate row.

use scx_num::cert::{Basis, Owed};
use scx_num::certified::{UNIT, gamma};
use scx_num::consts::ZONE_DEFAULT;
use scx_num::extent3d::Extent3d;
use scx_num::math::{EFF_ZERO, EFF_ZERO_DEG};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::closure::{Tol, closes};
use scx_nurbs_surface::{NurbsSurface, ParamAxis, Regularity};

/// The pin's tolerance for the net tests, `SM_ZONE_TOL_3D / 10` (upstream: "need a real
/// tolerance here - this one is just made up").
pub(crate) const NET_TOL: f64 = ZONE_DEFAULT / 10.0;

/// The pin's section tolerance of the default zone, `2 SM_ZONE_TOL_3D` (the zones of two
/// boundaries summed): two sides of an open direction that run together within it overlap
/// ([`Flaw::SidesOverlap`], base test 6), and a vector shorter than it is zero (base test 1).
/// A surface whose opposite sides lie this close or closer all along carries no face the
/// health check passes (`scx_offset::thicken`'s ruled rim walls, row `PF2769`).
pub const SECTION_TOL: f64 = 2.0 * ZONE_DEFAULT;

/// The turn between successive steps of a control line, in degrees, above which the line
/// turns back (test 5).
const TURN_BACK_DEG: f64 = 170.0;

/// The most control points the refinement of [`certify_monotone`] may make.
const MAX_REFINED_POINTS: usize = 32_768;

/// What makes a surface unfit, as [`nurbs_health`] finds it.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Flaw {
    /// The whole surface is one point: its net's box is point sized.
    Point,
    /// The surface is a curve: its partials are parallel, or one of them zero, everywhere
    /// sampled.
    Curve,
    /// The iso line at the interior knot `knot` of `axis` collapses to a point over a span:
    /// the control points that carry that span coincide.
    InternalPole {
        /// The direction whose knot it is.
        axis: ParamAxis,
        /// The knot.
        knot: f64,
    },
    /// The interior control row (`axis` U: net row `index`) or column (V: net column
    /// `index`) is point sized, and the surface is not proved regular there (PF2123).
    DegenerateRow {
        /// U for a row of the net, V for a column.
        axis: ParamAxis,
        /// Its index.
        index: usize,
    },
    /// The control net doubles back on itself: a control line turns by more than 170
    /// degrees, and refining the knots does not show the net monotone. The pin's proxy for a
    /// surface that crosses itself.
    Folds,
    /// Base test 1: at the corner (`u_max`: at the high end of U, else the low; `v_max`
    /// likewise) `Su` and `Sv` are both non-zero and parallel within half a degree, so the
    /// surface has no normal there.
    FlatCorner {
        /// At the high end of U.
        u_max: bool,
        /// At the high end of V.
        v_max: bool,
    },
    /// Base test 4: across the knot `knot` of `axis` (repeated at least the degree) the
    /// surface is not G1: the iso line kinks there and the normals on the two sides differ
    /// by more than one degree.
    Crease {
        /// The direction whose knot it is.
        axis: ParamAxis,
        /// The knot.
        knot: f64,
    },
    /// Base test 5: the side where `axis` is constant (at its high end if `at_max`) is
    /// nearly singular, within the approximation tolerance of a point, but not a pole.
    NearlySingular {
        /// The direction constant along the side.
        axis: ParamAxis,
        /// At the high end of `axis`.
        at_max: bool,
    },
    /// Base test 6: `axis` is not closed, yet its two opposite sides partly coincide (a
    /// closure that is not a seam).
    SidesOverlap {
        /// The direction whose ends' sides overlap.
        axis: ParamAxis,
    },
    /// Revolution test 15: the generator is point sized, so the surface of revolution is a
    /// circle at most.
    DegenerateGenerator,
    /// Extrusion tests 21 and 23: at `u` the generator's tangent runs along the extrusion,
    /// so the sweep folds onto itself there.
    TangentAlong {
        /// The generator's parameter.
        u: f64,
    },
    /// Offset test 2: the surface crosses itself, `S(at[0]) = S(at[1])` at two parameters
    /// apart (the pin's self-intersection of the offset).
    SelfIntersecting {
        /// The two parameters that meet.
        at: [[f64; 2]; 2],
    },
}

/// [`nurbs_health`]'s verdict.
#[derive(Clone, Debug, PartialEq)]
pub struct Health {
    /// The flaws found, in the order the tests ran; empty for a healthy surface.
    pub flaws: Vec<Flaw>,
    /// How far the verdict is proved: [`Basis::Sampled`], owed [`Owed::SurfaceHealth`].
    pub basis: Basis,
}

impl Health {
    /// Whether no flaw was found.
    #[must_use]
    pub fn is_healthy(&self) -> bool {
        self.flaws.is_empty()
    }
}

/// The health of `s` (see the module docs): its flaws in the pin's test order, run with the
/// pin's gating.
#[must_use]
pub fn nurbs_health(s: &NurbsSurface<3>) -> Health {
    let mut flaws = Vec::new();
    let net = net_points(s);
    if !base_health(s, &net, &mut flaws) {
        return sampled(flaws);
    }
    let base_flaws = flaws.len();
    // The B-spline tests skip a net within the tighter point tolerance; the base test above
    // already reported every such net.
    if let Some(pole) = internal_pole(s, &net, NET_TOL) {
        flaws.push(pole);
    } else if let Some(row) = degenerate_row(&net, NET_TOL)
        && !proved_regular(s)
    {
        flaws.push(row);
    }
    if flaws.len() == base_flaws {
        let closed_u = closes(s, ParamAxis::U, Tol::Within(NET_TOL));
        let closed_v = closes(s, ParamAxis::V, Tol::Within(NET_TOL));
        let folds = grid_folds(&net, closed_v, closed_u)
            && (closed_u || closed_v || !certify_monotone(s, &net))
            && !certify_unfolded(s, closed_u, closed_v);
        if folds {
            flaws.push(Flaw::Folds);
        }
    }
    sampled(flaws)
}

/// The verdict on `flaws`: [`Basis::Sampled`], owed [`Owed::SurfaceHealth`].
const fn sampled(flaws: Vec<Flaw>) -> Health {
    Health {
        flaws,
        basis: Basis::Sampled {
            owed: Owed::SurfaceHealth,
        },
    }
}

/// The pin's base surface tests (`SmSurface::AssertValid`) on the surface `s` with control
/// points `net`: a point or a curve stops them (`false`, the flaw pushed); else tests 1, 4,
/// 5 and 6 push what they find and the caller's own tests follow (`true`).
fn base_health(s: &NurbsSurface<3>, net: &[Vec<Point3>], flaws: &mut Vec<Flaw>) -> bool {
    if is_point(net, EFF_ZERO_DEG) {
        flaws.push(Flaw::Point);
        return false;
    }
    if is_curve(s, NET_TOL) {
        flaws.push(Flaw::Curve);
        return false;
    }
    flaws.extend(base::flat_corner(s));
    flaws.extend(crease(s));
    flaws.extend(base::nearly_singular(s));
    flaws.extend(base::sides_overlap(s));
    true
}

/// The Euclidean control points of `s`, row by row (`rows[i][j]`, U index `i`).
fn net_points(s: &NurbsSurface<3>) -> Vec<Vec<Point3>> {
    s.points()
        .rows()
        .map(|r| r.iter().copied().map(Point3::from_array).collect())
        .collect()
}

/// `sm_IsNSrfDegenerate`: the net's box is point sized within
/// `max(tol, 1000 EFF_ZERO, EFF_ZERO (1 + max |coord|))`.
fn is_point(net: &[Vec<Point3>], tol: f64) -> bool {
    let Some(b) = Extent3d::hull(net.iter().flatten().copied()) else {
        return false;
    };
    let scaled_zero = (1000.0 * EFF_ZERO).max(EFF_ZERO * (1.0 + b.max_dimension()));
    b.is_point_sized(tol.max(scaled_zero))
}

/// The partials `[Su, Sv]` at `uv`, or `None` where the surface cannot be evaluated.
fn partials(s: &NurbsSurface<3>, uv: [f64; 2]) -> Option<[Vec3; 2]> {
    let jet = s.jet::<1>(uv, [Approach::Above; 2]).ok()?;
    Some([
        Vec3::from_array(jet.get(1, 0)?),
        Vec3::from_array(jet.get(0, 1)?),
    ])
}

/// `SmSurface::IsDegenerateCurve` (the base body, which the B-spline surface keeps): at the
/// corners, four interior points, four diagonal points and the centre of the domain, in
/// that order, the partials are all parallel within `EFF_ZERO_DEG`, or all `Su` (or all
/// `Sv`) are zero within `tol` (or within the scaled zero of the corners when the length
/// they span across the domain is too). A surface that cannot be evaluated is not shown a
/// curve.
fn is_curve(s: &NurbsSurface<3>, tol: f64) -> bool {
    let (u0, u1) = s.knot_vector(ParamAxis::U).ends();
    let (v0, v1) = s.knot_vector(ParamAxis::V).ends();
    let at = |a: f64, b: f64| [u0 + a * (u1 - u0), v0 + b * (v1 - v0)];
    let points = [
        // corners
        at(0.0, 0.0),
        at(1.0, 1.0),
        at(0.0, 1.0),
        at(1.0, 0.0),
        // samples
        at(0.5, 0.333),
        at(0.5, 0.666),
        at(0.333, 0.5),
        at(0.666, 0.5),
        // diagonals
        at(0.333, 0.333),
        at(0.666, 0.666),
        at(0.333, 0.666),
        at(0.666, 0.333),
        // centre
        at(0.5, 0.5),
    ];
    let Some(d) = points
        .iter()
        .map(|&uv| partials(s, uv))
        .collect::<Option<Vec<_>>>()
    else {
        return false;
    };
    let angle = EFF_ZERO_DEG.to_radians();
    if d.iter().all(|[su, sv]| su.is_parallel_to(*sv, angle)) {
        return true;
    }
    let tol = tol.max(EFF_ZERO);
    // the scaled zero of the corners (0, 0) and (0, 1), as the pin's `d0[0]` and `d0[2]`
    let size = |uv| {
        s.point(uv, [Approach::Above; 2])
            .map_or(0.0, |p| Point3::from_array(p).max_dimension())
    };
    let scaled_zero = EFF_ZERO * (1.0 + size(at(0.0, 0.0)).max(size(at(0.0, 1.0))));
    [(0, u1 - u0), (1, v1 - v0)].into_iter().any(|(k, side)| {
        d.iter().all(|pair| {
            let speed_sq = pair.get(k).map_or(0.0, |v| v.length_squared());
            speed_sq <= tol * tol
                || (speed_sq <= scaled_zero * scaled_zero
                    && speed_sq * side * side <= scaled_zero * scaled_zero)
        })
    })
}

/// The internal pole of `s` as [`nurbs_health`] finds it (its test 2, `HasInternalPole`, at
/// the net's tolerance), `None` where it has none: an exact comparison of control points, no
/// sampling. For a caller that makes a surface (a patch continued past a side collapsed to a
/// point makes that side an inner knot line) and keeps it only where it has none.
#[must_use]
pub fn internal_pole_of(s: &NurbsSurface<3>) -> Option<Flaw> {
    internal_pole(s, &net_points(s), NET_TOL)
}

/// `SmBSplineSurface::HasInternalPole`: at some interior knot of one direction, a span of
/// the other direction whose control points active at the knot all lie within `tol` of the
/// first of them (the iso line at the knot is then one point over the span). U knots first,
/// then V, each knot's spans in order; the first pole found.
///
/// The control points active at a knot of multiplicity `m` are the `p - m + 1` rows from the
/// one through the knot (the pin's `WR-505` row; every point of each row compared, its
/// `#17056` fix). A knot repeated `p + 1` times, where the pin compares the two pieces' end
/// rows, is refused by [`NurbsSurface::new`].
fn internal_pole(s: &NurbsSurface<3>, net: &[Vec<Point3>], tol: f64) -> Option<Flaw> {
    let at = |i: usize, j: usize, axis: ParamAxis| match axis {
        ParamAxis::U => net.get(i).and_then(|r| r.get(j)).copied(),
        ParamAxis::V => net.get(j).and_then(|r| r.get(i)).copied(),
    };
    for (axis, other) in [(ParamAxis::U, ParamAxis::V), (ParamAxis::V, ParamAxis::U)] {
        let p = s.degree(axis);
        let q = s.degree(other);
        let knots = s.knot_vector(axis).knots();
        let across: Vec<(f64, usize)> = s
            .knot_vector(other)
            .knots()
            .chunk_by(|a, b| a == b)
            .filter_map(|c| c.first().map(|&k| (k, c.len())))
            .collect();
        let along: Vec<(f64, usize)> = knots
            .chunk_by(|a, b| a == b)
            .filter_map(|c| c.first().map(|&k| (k, c.len())))
            .collect();
        let mut count = along.first().map_or(0, |k| k.1);
        for &(knot, mult) in along.iter().take(along.len().saturating_sub(1)).skip(1) {
            count += mult;
            let Some(rows) = (p + 1).checked_sub(mult) else {
                continue;
            };
            let Some(row) = (count - 1).checked_sub(p) else {
                continue;
            };
            let mut count_across = 0;
            for &(_, m) in across.iter().take(across.len().saturating_sub(1)) {
                count_across += m;
                let Some(col) = (count_across - 1).checked_sub(q) else {
                    continue;
                };
                let Some(first) = at(row, col, axis) else {
                    continue;
                };
                let collapsed = (0..rows).all(|k| {
                    (0..=q).all(|l| {
                        at(row + k, col + l, axis).is_some_and(|x| first.closer_than(tol, x))
                    })
                });
                if collapsed {
                    return Some(Flaw::InternalPole { axis, knot });
                }
            }
        }
    }
    None
}

/// `SmBSplineSurface::HasDegenerateControlPointRow`: the first interior row of the net, then
/// the first interior column, that is point sized within `tol`.
///
/// The pin compares the largest absolute coordinate of the row's box with `tol`
/// (`GetMaxDimension`), which flags a row near the origin and misses a collapsed row away
/// from it (`bug:degenerate-row-test-depends-on-position`); the row's own extent is taken here.
fn degenerate_row(net: &[Vec<Point3>], tol: f64) -> Option<Flaw> {
    let rows = net.len();
    let cols = net.first().map_or(0, Vec::len);
    let point_sized = |pts: &mut dyn Iterator<Item = Point3>| {
        Extent3d::hull(pts).is_some_and(|b| b.is_point_sized(tol))
    };
    for (i, row) in net.iter().enumerate().take(rows.saturating_sub(1)).skip(1) {
        if point_sized(&mut row.iter().copied()) {
            return Some(Flaw::DegenerateRow {
                axis: ParamAxis::U,
                index: i,
            });
        }
    }
    for j in 1..cols.saturating_sub(1) {
        if point_sized(&mut net.iter().filter_map(|r| r.get(j).copied())) {
            return Some(Flaw::DegenerateRow {
                axis: ParamAxis::V,
                index: j,
            });
        }
    }
    None
}

/// A bound on the rounding of the step from `p0` to `p1`, two Euclidean control points read
/// off a net: within it the step is no step. Each point carries `2 u |P|` from its division
/// by the weight and the subtraction `gamma_3 (|P0| + |P1|)` (the pin's
/// `step_within_rounding`, as its pole classifier certifies).
fn step_within_rounding(p0: Point3, p1: Point3) -> f64 {
    let (l0, l1) = (p0.to_vec().length(), p1.to_vec().length());
    2.0 * UNIT * (l0 + l1) + gamma(3) * (l0 + l1)
}

/// Whether the turn from `v0` to `v1` is above [`TURN_BACK_DEG`].
fn turns_back(v1: Vec3, v0: Vec3) -> bool {
    v1.angle_between(v0)
        .is_ok_and(|a| a.to_degrees() > TURN_BACK_DEG)
}

/// Whether the control-line step `step`, after the step `before`, turns back on it by more
/// than test 5's [`TURN_BACK_DEG`]: the turn at which [`nurbs_health`] reads a fold. A
/// reader that takes such a turn out of a file's net judges it by this same test.
#[must_use]
pub fn step_turns_back(before: Vec3, step: Vec3) -> bool {
    turns_back(step, before)
}

/// Whether the step from `p` to `q`, two Euclidean control points, has a direction: it is
/// longer than its rounding ([`step_within_rounding`]), as test 5 takes a step.
#[must_use]
pub fn step_has_direction(p: Point3, q: Point3) -> bool {
    (q - p).length() > step_within_rounding(p, q)
}

/// The rounding bound of the step from `p` to `q`, two Euclidean control points, within which
/// test 5 takes the step as no step ([`step_has_direction`]). A reader that compares a run of
/// steps against rounding scales this one.
#[must_use]
pub fn step_rounding(p: Point3, q: Point3) -> f64 {
    step_within_rounding(p, q)
}

/// Whether the polyline `line` turns back (`closed`: also across its closing step, from its
/// last step to its first). A step within the rounding of its two points carries no
/// direction and is passed over; the last step that had one is compared with the next.
fn line_folds(line: &[Point3], closed: bool) -> bool {
    let n = line.len();
    if n < 2 {
        return false;
    }
    let step = |(&p, &q): (&Point3, &Point3)| step_has_direction(p, q).then(|| q - p);
    let mut steps: Vec<Vec3> = Vec::with_capacity(n);
    if closed {
        steps.extend(line.last().zip(line.first()).and_then(step));
    }
    steps.extend(line.iter().zip(line.iter().skip(1)).filter_map(step));
    if steps
        .iter()
        .zip(steps.iter().skip(1))
        .any(|(&a, &b)| turns_back(b, a))
    {
        return true;
    }
    closed
        && match (steps.first(), steps.last()) {
            (Some(&first), Some(&last)) if steps.len() > 1 => turns_back(first, last),
            _ => false,
        }
}

/// Whether the control net of the open surface `s` turns back along a row or a column, beyond
/// the rounding of its steps: the pin's `net_turns_back`, which refuses such a patch to a
/// blend's fill because its check reads a fold there.
#[must_use]
pub fn net_turns_back(s: &NurbsSurface<3>) -> bool {
    grid_folds(&net_points(s), false, false)
}

/// `SmPointGrid::HasNonMonotonicPoints` over the rounding-aware zero step: some row (along
/// V, closed when `closed_rows`) or column (along U, closed when `closed_cols`) turns back.
fn grid_folds(net: &[Vec<Point3>], closed_rows: bool, closed_cols: bool) -> bool {
    let cols = net.first().map_or(0, Vec::len);
    net.iter().any(|row| line_folds(row, closed_rows))
        || (0..cols).any(|j| {
            let col: Vec<Point3> = net.iter().filter_map(|r| r.get(j).copied()).collect();
            line_folds(&col, closed_cols)
        })
}

/// With positive weights, a control line whose every step advances along its chord, by more
/// than the rounding of the step, of the chord and of their dot product, has a monotone
/// projection. `interior`: the lines strictly inside the net only, which must also pass the
/// turn test.
fn advancing_lines(net: &[Vec<Point3>], interior: bool) -> bool {
    let rows = net.len();
    let cols = net.first().map_or(0, Vec::len);
    if rows < 2 || cols < 2 {
        return false;
    }
    let advances = |line: &[Point3]| {
        let (Some(&a), Some(&b)) = (line.first(), line.last()) else {
            return false;
        };
        let chord = b - a;
        let length = chord.length();
        let mut previous: Option<Vec3> = None;
        line.iter().zip(line.iter().skip(1)).all(|(&p, &q)| {
            let step = q - p;
            if interior
                && previous
                    .replace(step)
                    .is_some_and(|last| turns_back(step, last))
            {
                return false;
            }
            step.dot(chord)
                > step_within_rounding(p, q) * length
                    + step.length() * step_within_rounding(a, b)
                    + gamma(5) * step.length() * length
        })
    };
    let skip = usize::from(interior);
    net.iter().take(rows - skip).skip(skip).all(|r| advances(r))
        && (skip..cols - skip).all(|j| {
            let col: Vec<Point3> = net.iter().filter_map(|r| r.get(j).copied()).collect();
            advances(&col)
        })
}

/// Whether the normal of `s` is proved to vanish nowhere ([`NurbsSurface::certify_regular`]),
/// which clears a degenerate interior row (PF2123): the row pinches nothing.
// perf: runs only on a net test 3 flags (one in the rig, the r20-r10-r20 loft); the
// per-patch `X'^4` forms of `certify_regular`, as test 5's clearing (PF1532).
fn proved_regular(s: &NurbsSurface<3>) -> bool {
    s.certify_regular().is_ok_and(|r| r == Regularity::Regular)
}

/// Whether `s` is proved to turn back nowhere ([`NurbsSurface::certify_unfolded`]), the
/// seams of the directions it closes in (`closed_u`, `closed_v`) included. Not proved,
/// including where the proof cannot form a patch (an error), the net's verdict stands: this
/// only clears a flag test 5 raised, never raises one.
// perf: runs only on a net test 5 flags; the twisted-cubic pipe wall (9 x 1131 net, 4512
// patches) costs 4,754M instructions more than main's flag (check 1,373M -> 6,127M), mostly
// the per-patch `X'^4` forms of `certify_regular` (PF1532, declared slow-down).
fn certify_unfolded(s: &NurbsSurface<3>, closed_u: bool, closed_v: bool) -> bool {
    let seams: Vec<ParamAxis> = [(ParamAxis::U, closed_u), (ParamAxis::V, closed_v)]
        .into_iter()
        .filter_map(|(a, closed)| closed.then_some(a))
        .collect();
    s.certify_unfolded(&seams)
        .is_ok_and(|r| r == Regularity::Regular)
}

/// Whether knot refinement shows the net of `s` monotone after all: a high-degree control
/// polygon may zigzag where the surface it controls does not. Only for a clamped open net
/// whose interior lines advance along their chords; then, for each direction of degree 3 or
/// more (V first), up to three rounds of inserting every span's midpoint `degree` times,
/// while the net stays within [`MAX_REFINED_POINTS`], until every line of the refined net
/// advances and none turns back.
fn certify_monotone(s: &NurbsSurface<3>, net: &[Vec<Point3>]) -> bool {
    if net.iter().map(Vec::len).sum::<usize>() > MAX_REFINED_POINTS
        || !advancing_lines(net, true)
        || ![ParamAxis::U, ParamAxis::V]
            .iter()
            .all(|&a| s.knot_vector(a).is_clamped())
    {
        return false;
    }
    let mut refined = s.clone();
    for (axis, across) in [(ParamAxis::V, ParamAxis::U), (ParamAxis::U, ParamAxis::V)] {
        let degree = refined.degree(axis);
        if degree < 3 {
            continue;
        }
        for _ in 0..3 {
            let distinct: Vec<f64> = refined
                .knot_vector(axis)
                .breakpoints()
                .map(|(k, _)| k)
                .collect();
            let along = refined.knot_vector(axis).point_count();
            let others = refined.knot_vector(across).point_count();
            let extra = distinct.len().saturating_sub(1).saturating_mul(degree);
            if along.saturating_add(extra).saturating_mul(others) > MAX_REFINED_POINTS {
                break;
            }
            let mids: Vec<f64> = distinct
                .iter()
                .zip(distinct.iter().skip(1))
                .map(|(&lo, &hi)| (lo, lo + (hi - lo) * 0.5, hi))
                .filter(|&(lo, m, hi)| lo < m && m < hi)
                .map(|(_, m, _)| m)
                .collect();
            if mids.is_empty() {
                break;
            }
            for m in mids {
                match refined.insert_knot(axis, m, degree) {
                    Ok(r) => refined = r,
                    Err(_) => return false,
                }
            }
            let net = net_points(&refined);
            if refined
                .weights()
                .is_some_and(|w| w.points().iter().any(|w| !w.is_finite() || *w <= 0.0))
            {
                return false;
            }
            if advancing_lines(&net, false) && !grid_folds(&net, false, false) {
                return true;
            }
        }
    }
    false
}

#[path = "health/base.rs"]
mod base;
#[path = "health/crossing.rs"]
mod crossing;
#[path = "health/procedural.rs"]
mod procedural;
#[cfg(test)]
#[path = "health/tests.rs"]
mod tests;

pub use base::{crease, creased_at, flat_corners, partials_flat};
pub use procedural::procedural_health;
