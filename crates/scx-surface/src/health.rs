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
//! | [`Flaw::Curve`] | `Su` and `Sv` parallel at 13 points, or the net within [`NET_TOL`] of its first control curve along `u` or `v` (base test 3) | not a point |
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
//! stays. A net planar to the zone is asked [`NurbsSurface::planar_fold`] instead (PF7028): its
//! normal has one direction, and one that only touches zero is no fold. The verdict as a whole stays [`Basis::Sampled`]: the other tests are the pin's.
//!
//! A round that runs out to a point has no normal there, folded or not. Its zero is divided out
//! and the rest asked, the point included ([`NurbsSurface::certify_unfolded_to_points`], PF8632):
//! where the round's speed along its edge dips, its control points may turn back though it never
//! does.
//!
//! A second step past it (PF2123): a point-sized interior row that test 3 reads is cleared
//! where the surface is proved regular ([`NurbsSurface::certify_regular`]: its normal
//! vanishes nowhere). A row the surface does not pass through is an off-surface control
//! point: a smooth loft through circles of radii 20, 10, 20 puts its middle row at the axis
//! (`2 * 10 - (20 + 20) / 2 = 0`) while every section of the surface is a circle of radius
//! at least 10. A row that does pinch the surface makes its normal vanish on the pinch, so
//! the proof fails there and the flag stays. Cleared, the net goes on to test 5, as the
//! pin's gating runs it on a net without a degenerate row.
//!
//! A third (PF3286): rows beside a side that is a point are that side's pole, of a higher
//! order, where each is one control point exactly and the first span's only other row is not
//! a point ([`pole_rows`]). The surface is then a point nowhere in the span but on the side. A loft between two circles touching
//! at a point, cut there, ends so: both circles leave the touch along one tangent, so their
//! next control points are one point too. The normal does vanish on the side, as on any pole,
//! so the regularity proof cannot clear it. The span may keep more rows that are not points
//! where they all run the same way across (PF8076): a chamfer between two faces that turn
//! tangent narrows to its end as the square of the way left, so of a cubic span's four rows
//! two are the end's point and two are not. A rational row's points are its stored numerators
//! divided by its weights, so an inner one may stand a rounding off the row's ends (PF9975).
//! An analytic surface's image has such rows to a rounding only (PF9678), so they are the pole too
//! where the whole net is proved to stand so near one turned about an axis through the pole that its normal keeps to that one's side ([`turned_from_pole`]): no
//! pinch and no fold, farther than the zone from the pole. Whether the surface crosses itself
//! is not asked there. The pin flags no such row.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::certified::{UNIT, gamma};
use scx_num::consts::ZONE_DEFAULT;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::math::{EFF_ZERO, EFF_ZERO_DEG};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::closure::{Tol, closes};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis, PlanarFold, Regularity, TrimSide};

/// The pin's tolerance for the net tests, `SM_ZONE_TOL_3D / 10` (upstream: "need a real
/// tolerance here - this one is just made up").
pub const NET_TOL: f64 = ZONE_DEFAULT / 10.0;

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
    /// The surface is a curve: its partials are parallel at the 13 points sampled, or its net
    /// shows it within [`NET_TOL`] of its first control curve, the one its first row or its
    /// first column of control points makes. Two rows on opposite sides of that curve may
    /// stand up to twice as far from each other.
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
    } else if let Some(row) = degenerate_row(s, &net, NET_TOL)
        && !proved_regular(s)
    {
        flaws.push(row);
    }
    if flaws.len() == base_flaws {
        let closed_u = closes(s, ParamAxis::U, Tol::Within(NET_TOL));
        let closed_v = closes(s, ParamAxis::V, Tol::Within(NET_TOL));
        let folds = grid_folds(&net, closed_v, closed_u)
            && (closed_u || closed_v || !certify_monotone(s, &net))
            && !turns_back_nowhere(s, closed_u, closed_v);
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
    // Point size measures the net in model units, `NET_TOL` as in the curve test below (the
    // pin's #32401: an angle tolerance here read a tapered extrusion's 0.00005 mm square cap
    // as a point).
    if is_point(net, NET_TOL) {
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
/// that order, the partials are all parallel within `EFF_ZERO_DEG`; or the surface is within
/// `tol` of its first control curve, along `u` or along `v` ([`is_thin`]). That is read off the
/// net, not off the partials at those points (row `PF7499`): the pin holds the partials to
/// `tol`, and calls a 20 mm round a curve where its edge runs `2e-7` mm to a unit of parameter;
/// and what they span across the domain misses a short span that runs fast between the points.
/// Nor does `tol` grow with the distance from the origin, as the pin's scaled zero of the
/// corners does: that called a sound strip `2^-14` mm wide a curve at `x = 2^26`. A surface that
/// cannot be evaluated is not shown a curve.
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
    [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .any(|axis| is_thin(s, axis, tol))
}

/// Whether the net shows that `s` stays within `tol` of one curve, the one its first control
/// line across `axis` makes: a bound over every span, on any knots. Where it is not shown the
/// surface may still be that thin, by the factor its net stands wider than itself.
///
/// With `P_ij = P_0j + e_ij` and `w_ij = c_i d_j (1 + r_ij)`, `i` along `axis`, a point of `s`
/// is a mean of the `P_ij` whose weights stand within `(1 + r) / (1 - r)` of those of a point
/// of the curve of the `P_0j` and `d_j`, so within `e + 2 r reach / (1 - r)` of it.
///
/// Rounding is charged to that measure, never added to `tol`: where it alone passes `tol` (a
/// rational net some `1e9` mm from the origin) nothing is shown. The difference of two stored
/// points rounds by a share of itself, wherever they stand. A rational surface is evaluated from
/// `w P`, stored beside `P`, and the two agree only to a rounding of the coordinates, so there
/// the points' own size counts.
fn is_thin(s: &NurbsSurface<3>, axis: ParamAxis, tol: f64) -> bool {
    fn get<P: Copy>(net: &Net<P>, axis: ParamAxis, i: usize, j: usize) -> Option<P> {
        match axis {
            ParamAxis::U => net.get(i, j).copied(),
            ParamAxis::V => net.get(j, i).copied(),
        }
    }
    let net = s.points();
    let (along, across) = match axis {
        ParamAxis::U => (net.nrows(), net.ncols()),
        ParamAxis::V => (net.ncols(), net.nrows()),
    };
    let point = |i, j| get(net, axis, i, j).map(Point3::from_array);
    let Some(origin) = point(0, 0) else {
        return false;
    };
    let (mut e, mut reach, mut size) = (0.0_f64, 0.0_f64, 0.0_f64);
    for j in 0..across {
        let Some(first) = point(0, j) else {
            return false;
        };
        reach = reach.max(first.distance(origin));
        size = size.max(first.max_dimension());
        for i in 1..along {
            let Some(p) = point(i, j) else {
                return false;
            };
            e = e.max(p.distance(first));
            // perf: a surface of any width stops at its first control points
            if e > tol {
                return false;
            }
            size = size.max(p.max_dimension());
        }
    }
    // a distance: three differences, their squares' sum and its root
    let up = 1.0 + gamma(8);
    let Some(weights) = s.weights() else {
        return e * up <= tol;
    };
    let weight = |i, j| get(weights, axis, i, j).unwrap_or(f64::NAN);
    // how each weight of a control line stands to the line's first; NaN where a weight or the
    // quotient is too small to round by a share of itself
    let share = |i, j| {
        let (w, first) = (weight(i, j), weight(i, 0));
        let q = w / first;
        if w.is_normal() && first.is_normal() && q.is_normal() {
            q
        } else {
            f64::NAN
        }
    };
    let mut r = 0.0_f64;
    for (i, j) in (1..along).flat_map(|i| (1..across).map(move |j| (i, j))) {
        let off = (share(i, j) / share(0, j) - 1.0).abs();
        if off.is_nan() || off >= 0.5 {
            return false;
        }
        // three quotients, the ratio they make below 1.5
        r = r.max(off + gamma(8));
    }
    // two points, each off its `w P` by a rounding of every coordinate (the 1: where that
    // product is too small to round by a share of itself)
    let slip = gamma(8) * (1.0 + size);
    let (e, reach) = (e * up + slip, reach * up + slip);
    (e + 2.0 * r * reach / (1.0 - r)) * up <= tol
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
/// The rows of a pole on a side ([`pole_rows`]) are not interior rows that pinch.
fn degenerate_row(s: &NurbsSurface<3>, net: &[Vec<Point3>], tol: f64) -> Option<Flaw> {
    let rows = net.len();
    let cols = net.first().map_or(0, Vec::len);
    let point_sized = |pts: &mut dyn Iterator<Item = Point3>| {
        Extent3d::hull(pts).is_some_and(|b| b.is_point_sized(tol))
    };
    let us: Vec<bool> = net
        .iter()
        .map(|row| point_sized(&mut row.iter().copied()))
        .collect();
    let vs: Vec<bool> = (0..cols)
        .map(|j| point_sized(&mut net.iter().filter_map(|r| r.get(j).copied())))
        .collect();
    for (axis, points, count) in [(ParamAxis::U, us, rows), (ParamAxis::V, vs, cols)] {
        if !points
            .iter()
            .take(count.saturating_sub(1))
            .skip(1)
            .any(|&p| p)
        {
            continue;
        }
        let [low, high] = pole_rows(s, axis, &points);
        let inner = low.max(1)..count.saturating_sub(high.max(1));
        if let Some(index) = inner.into_iter().find(|&i| points.get(i) == Some(&true)) {
            return Some(Flaw::DegenerateRow { axis, index });
        }
    }
    None
}

/// How many rows of the net along `axis` at its low and its high end make a pole of that side (0
/// for a side that is no such pole), `points` saying which rows are point sized: in the end's whole
/// Bezier span the rows from the side on are points, two at least, where each of them is one
/// control point throughout, its inner ones to the rounding of their division
/// ([`step_within_rounding`]), the span ends in a knot of full multiplicity (or is the only one)
/// and the rows left, one at least, are not points. On the span `S(t, .) = (point sum + sum B_k(t)
/// w_k Q_k(.)) / W(t, .)`, its numerator the stored homogeneous points, with `B_k` the basis
/// functions of the rows `Q_k` left, which are 0 on the side only. The point sum has no width where
/// the point rows' stored homogeneous points are equal (their quotients are rounded, and two that
/// round alike may differ), so that is asked of them: throughout in the first case below, of each
/// row's first and last on every span across in the second. Where one row is left, each row has one
/// weight and the point rows' quotients are equal too, every other iso line is a copy of it, still
/// where it stands still (not looked for). Rows whose quotients differ by their rounding are not
/// let by so, but asked as the second case. In that case every knot across is full, so the
/// net falls into Bezier spans across ([`bezier_ends`]), each proved by itself: where the rows left all
/// run one way over it ([`one_way`]) and each row's weights at its two ends are one, the iso line's
/// points there share `W`, and each `Q_k` takes them apart by a positive way along one direction, so
/// their positive sum does too. No span of another iso line is a point then, whatever its inner
/// control points are; the line's outer ends alone say nothing of a span between them. A row whose first and last differ at all, however little, is no such row:
/// near the side it outweighs the rows left, and can cancel them there. A way whose sign its
/// enclosure does not decide is none.
///
/// Spans proved one by one, each along its own direction, say nothing of a line that comes round again
/// and lies on itself. So the second case also asks the whole run: that every iso line goes on along one
/// direction all the way, or is no wider than the zone ([`advances`]). Only rows whose points are
/// equal as stored, and whose lines'
/// outer ends part, pass without it, as they did before rows apart by a rounding were let by; that
/// such a net may lie on itself is row `PF9888`.
///
/// Where the rows' points do differ, the rows are a pole still if each is one point to a rounding and
/// the whole net is proved to stand so near one turned about an axis through the pole that its normal
/// keeps to that one's side, farther than the zone from the pole ([`turned_from_pole`]).
fn pole_rows(s: &NurbsSurface<3>, axis: ParamAxis, points: &[bool]) -> [usize; 2] {
    /// Row `i` along `axis` of `net`, no entries past its end.
    fn along<T: Copy>(net: &Net<T>, axis: ParamAxis, i: usize) -> Vec<T> {
        match axis {
            ParamAxis::U => net.row(i).map_or_default(<[T]>::to_vec),
            ParamAxis::V => net.rows().filter_map(|r| r.get(i).copied()).collect(),
        }
    }
    let p = s.degree(axis);
    let across = match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    let ends = bezier_ends(s.knot_vector(across));
    let runs: Vec<usize> = s
        .knot_vector(axis)
        .knots()
        .chunk_by(|a, b| a == b)
        .map(<[f64]>::len)
        .collect();
    let count = points.len();
    let one_weight = |i: usize| {
        s.weights()
            .is_none_or(|w| along(w, axis, i).windows(2).all(|w| w.first() == w.last()))
    };
    // the homogeneous points, a surface without weights its own points at weight 1
    let homogeneous = |i: usize| -> Vec<([f64; 3], f64)> {
        match s.weighted_points().zip(s.weights()) {
            Some((q, w)) => along(q, axis, i)
                .into_iter()
                .zip(along(w, axis, i))
                .collect(),
            None => along(s.points(), axis, i)
                .into_iter()
                .map(|p| (p, 1.0))
                .collect(),
        }
    };
    let alike = |i: usize| homogeneous(i).windows(2).all(|w| w.first() == w.last());
    let same = |i: usize| {
        along(s.points(), axis, i)
            .windows(2)
            .all(|w| w.first() == w.last())
    };
    let one_point = |i: usize| {
        let row = along(s.points(), axis, i);
        row.first().is_some_and(|&a| {
            let a = Point3::from_array(a);
            row.iter().all(|&b| {
                let b = Point3::from_array(b);
                (b - a).length() <= step_within_rounding(a, b)
            })
        })
    };
    let last = runs.len().saturating_sub(1);
    [false, true].map(|high| {
        let row = |k: usize| {
            if high {
                count.checked_sub(k + 1)
            } else {
                Some(k)
            }
        };
        let run = |k: usize| {
            runs.get(if high { last.saturating_sub(k) } else { k })
                .copied()
        };
        let span = run(0) == Some(p + 1) && run(1).is_some_and(|m| m >= p);
        let m = (0..=p)
            .take_while(|&k| row(k).and_then(|i| points.get(i)) == Some(&true))
            .count();
        let span_rows = || -> Vec<_> {
            (0..=p)
                .map(|k| row(k).map_or_default(homogeneous))
                .collect()
        };
        // from the first iso line across to the last, however often it goes round between them
        let whole_run_parts = || {
            let rows = span_rows();
            one_way(rows.iter().map(|r| Some([*r.first()?, *r.last()?])), m)
        };
        let every_span_runs = || {
            let rows = span_rows();
            ends.as_ref().is_some_and(|ends| {
                ends.windows(2).all(|e| match *e {
                    [a, b] => one_way(rows.iter().map(|r| Some([*r.get(a)?, *r.get(b)?])), m),
                    _ => false,
                })
            })
        };
        let shape = span
            && (2..=p).contains(&m)
            && (m..=p).all(|k| row(k).and_then(|i| points.get(i)) == Some(&false));
        let exact = shape
            && (0..m).all(|k| row(k).is_some_and(one_point))
            && (m == p
                && (0..m).all(|k| row(k).is_some_and(|i| same(i) && alike(i)))
                && (0..=p).all(|k| row(k).is_some_and(one_weight))
                || every_span_runs()
                    && ((0..m).all(|k| row(k).is_some_and(same)) && whole_run_parts()
                        || advances(&span_rows(), m)));
        let pole = exact
            || shape && ends.is_some() && bezier_ends(s.knot_vector(axis)).is_some() && {
                let mut rows: Vec<_> = (0..count).map(homogeneous).collect();
                if high {
                    rows.reverse();
                }
                turned_from_pole(&rows, p, s.degree(across), m)
            };
        if pole { m } else { 0 }
    })
}

/// The control points at the ends of the Bezier spans of a net's rows with the knots `k` along them,
/// in order; `None` where an end or a knot between is not full, so a span's end is no control point.
fn bezier_ends(k: &KnotVector) -> Option<Vec<usize>> {
    let p = k.degree();
    let runs: Vec<usize> = k
        .knots()
        .chunk_by(|a, b| a == b)
        .map(<[f64]>::len)
        .collect();
    let [first, inner @ .., last] = runs.as_slice() else {
        return None;
    };
    (*first == p + 1 && *last == p + 1 && inner.iter().all(|&m| m == p))
        .then(|| (0..=inner.len() + 1).map(|i| i * p).collect())
}

/// Whether on one Bezier span across, `rows` its rows' two end control points, homogeneous, each of the
/// first `m` ends in the very point it begins with, and every other one, its two ends of one weight,
/// goes from the first to the last by more than [`NET_TOL`] along one direction, the last row's own
/// way: proved, each way enclosed from the stored numerators.
fn one_way(
    rows: impl DoubleEndedIterator<Item = Option<[([f64; 3], f64); 2]>> + Clone,
    m: usize,
) -> bool {
    let Some(Some([(a, _), (b, _)])) = rows.clone().next_back() else {
        return false;
    };
    let d: [f64; 3] = core::array::from_fn(|i| part(&b, i) - part(&a, i));
    let length = Vec3::new(d[0], d[1], d[2]).length();
    rows.enumerate().all(|(i, row)| match row {
        Some([a, b]) if i < m => a == b,
        Some([(a, w), (b, v)]) if w == v => {
            let way = (0..3).fold(Ivl::from(0.0), |s, i| {
                s + (Ivl::from(part(&b, i)) - Ivl::from(part(&a, i))) * Ivl::from(part(&d, i))
            });
            way.lo > NET_TOL * w * length
        }
        _ => false,
    })
}

/// Whether every iso line that leaves the ball of radius [`ZONE_DEFAULT`] about its first point goes on
/// along one direction from its first point to its last, over the span that `rows` make, homogeneous,
/// the side's own row first and the first `m` of them a point each to a rounding: proved, from
/// enclosures of the stored numbers. Such a line meets itself nowhere.
///
/// With `N` the homogeneous points taken from the side's own point and `h` their way along the
/// direction, the iso line at `t` has the control points `sum B_k N_kj / sum B_k w_kj`. The step from
/// `j` to the next has the sign of `sum B_k B_l (h_k(j+1) w_lj - h_kj w_l(j+1))`, `k` and `l` over all
/// rows. A pair of rows is taken together, both ways round. Each pair with a row left in it is at
/// least `step`, each pair of point rows at most `error` in size. With `G` the sum of `B_k` over the rows
/// left, pairs of the first kind weigh between `G` and `2 G`. So the control points climb where
/// `G > error / step`, and a curve with positive weights climbs with them (it crosses a level no
/// more often than they do). Where `G` is no more, every control point of the line is within
/// `(2 G wide + narrow) / weight^2` of its first, `wide` and `narrow` the sizes of the same terms
/// between column 0 and `j` for `N`. That has to be within the zone: the whole line stays in the ball of that
/// radius about its first point, and counts as a point there.
fn advances(rows: &[Vec<([f64; 3], f64)>], m: usize) -> bool {
    let ends = rows.last().and_then(|r| Some((r.first()?, r.last()?)));
    let (Some((&(a, v), &(b, w))), Some(&(side, unit))) =
        (ends, rows.first().and_then(|r| r.first()))
    else {
        return false;
    };
    let sound =
        |&(n, w): &([f64; 3], f64)| w > 0.0 && w.is_finite() && n.iter().all(|x| x.is_finite());
    if !rows.iter().flatten().all(sound) {
        return false;
    }
    // any direction and any point serve, if they prove themselves
    let along: [f64; 3] = core::array::from_fn(|i| part(&b, i) / w - part(&a, i) / v);
    let side = side.map(|x| x / unit);
    // each control point from the side's, its way along the direction and its weight
    let read = |(n, w): &([f64; 3], f64)| {
        let w = Ivl::from(*w);
        let off: [Ivl; 3] =
            core::array::from_fn(|i| Ivl::from(part(n, i)) - w * Ivl::from(part(&side, i)));
        let way = (off.iter().zip(along)).fold(Ivl::from(0.0), |s, (&x, d)| s + x * Ivl::from(d));
        (off, way, w)
    };
    let net: Vec<Vec<_>> = rows.iter().map(|r| r.iter().map(read).collect()).collect();
    let least = (rows.iter().flatten()).fold(f64::INFINITY, |s, &(_, w)| s.min(w));
    let (mut step, mut error) = (f64::INFINITY, 0.0_f64);
    let (mut wide, mut narrow) = (0.0_f64, 0.0_f64);
    let half = Ivl::from(0.5);
    for (l, y) in net.iter().enumerate() {
        for x in net.iter().take(l + 1) {
            for (x, y) in x.windows(2).zip(y.windows(2)) {
                let ([(_, h0, w0), (_, h1, w1)], [(_, g0, v0), (_, g1, v1)]) = (x, y) else {
                    return false;
                };
                let term = (*h1 * *v0 - *h0 * *v1 + *g1 * *w0 - *g0 * *w1) * half;
                if l < m {
                    error = error.max(term.mag());
                } else if term.lo > 0.0 {
                    step = step.min(term.lo);
                } else {
                    return false;
                }
            }
            let (Some((n0, _, w0)), Some((o0, _, v0))) = (x.first(), y.first()) else {
                return false;
            };
            for ((n, _, w), (o, _, v)) in x.iter().zip(y) {
                let size = (n.iter().zip(n0).zip(o.iter().zip(o0)))
                    .fold(Ivl::from(0.0), |s, ((&n, &n0), (&o, &o0))| {
                        s + ((n * *v0 - n0 * *v + o * *w0 - o0 * *w) * half).square()
                    })
                    .sqrt();
                let most = if l < m { &mut narrow } else { &mut wide };
                *most = most.max(size.hi);
            }
        }
    }
    let spread =
        Ivl::from(2.0) * Ivl::from(error) / Ivl::from(step) * Ivl::from(wide) + Ivl::from(narrow);
    // a step or a size that is not finite leaves no bound
    [step, error, wide, narrow].iter().all(|x| x.is_finite())
        && (spread / Ivl::from(least).square()).hi <= ZONE_DEFAULT
}

fn part(p: &[f64; 3], i: usize) -> f64 {
    p.get(i).copied().unwrap_or(f64::NAN)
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

/// Whether the polyline `line` turns back (`closed`: also across its seam, from its last step to
/// its first). A step within the rounding of its two points carries no direction and is passed
/// over; the last step that had one is compared with the next.
///
/// The step that closes a closed line, from its last point to its first, carries none either
/// where it is within [`NET_TOL`], the tolerance the direction was found closed at: it is the gap
/// the closure allows, whatever made it. Every step between two points of the line is kept as it
/// is, so a line and its reverse answer alike. The pin's `seam_turns_back` also wants a reversal
/// read through the gap, so there a corner passes or not by the side its last point lies on
/// (`sharp-seam-read-through-its-gap`).
fn line_folds(line: &[Point3], closed: bool) -> bool {
    let n = line.len();
    if n < 2 {
        return false;
    }
    let step = |(&p, &q): (&Point3, &Point3)| step_has_direction(p, q).then(|| q - p);
    let mut steps: Vec<Vec3> = Vec::with_capacity(n);
    if closed {
        let closing = line.last().zip(line.first());
        steps.extend(
            closing
                .filter(|&(&p, &q)| (q - p).length() > NET_TOL)
                .and_then(step),
        );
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

/// How closely a net stands for its shape in the two proofs that clear a flag (row PF7028): half
/// the zone, so a sheet folded back on itself within the zone is not cleared, whatever the
/// rounding of its net makes of its normal there.
const HALF_ZONE: f64 = 0.5 * ZONE_DEFAULT;

/// Whether the normal of `s` is proved to vanish nowhere ([`NurbsSurface::certify_regular`]),
/// which clears a degenerate interior row (PF2123): the row pinches nothing.
// perf: runs only on a net test 3 flags (one in the rig, the r20-r10-r20 loft); the
// per-patch `X'^4` forms of `certify_regular`, as test 5's clearing (PF1532).
// The surface health check takes no stop (as before PF4625): the proof runs to its patch cap
// under a stop never set.
fn proved_regular(s: &NurbsSurface<3>) -> bool {
    s.certify_regular(HALF_ZONE, &Stop::new())
        .is_ok_and(|r| r == Regularity::Regular)
}

/// Whether `s` is proved to turn back nowhere, which clears test 5's flag. A net planar to the
/// zone is asked whether it folds by more than the zone ([`NurbsSurface::planar_fold`]): there a
/// normal that only touches zero, or turns back by less, is no fold. Any other is asked of its
/// normal ([`certify_unfolded`]).
fn turns_back_nowhere(s: &NurbsSurface<3>, closed_u: bool, closed_v: bool) -> bool {
    // no stop and no budget here, as in `proved_regular`: the search has its own cap
    let whole = &mut |_| TrimSide::Inside;
    match s.planar_fold(ZONE_DEFAULT, whole, &Stop::new(), &mut Budget::unlimited()) {
        Ok(PlanarFold::NotPlanar) => certify_unfolded(s, closed_u, closed_v),
        Ok(fold) => fold == PlanarFold::Unfolded,
        Err(_) => false,
    }
}

/// Whether `s` is proved to turn back nowhere ([`NurbsSurface::certify_unfolded`]), the
/// seams of the directions it closes in (`closed_u`, `closed_v`) included. Not proved,
/// including where the proof cannot form a patch (an error), the net's verdict stands: this
/// only clears a flag test 5 raised, never raises one.
///
/// Beside a side that is one point ([`sides_at_a_point`]) the normal vanishes, folded or not, and
/// is asked with that zero divided out (row `PF8632`).
// perf: runs only on a net test 5 flags; the twisted-cubic pipe wall (9 x 1131 net, 4512
// patches) costs 4,754M instructions more than main's flag (check 1,373M -> 6,127M), mostly
// the per-patch `X'^4` forms of `certify_regular` (PF1532, declared slow-down).
fn certify_unfolded(s: &NurbsSurface<3>, closed_u: bool, closed_v: bool) -> bool {
    let seams: Vec<ParamAxis> = [(ParamAxis::U, closed_u), (ParamAxis::V, closed_v)]
        .into_iter()
        .filter_map(|(a, closed)| closed.then_some(a))
        .collect();
    // No stop here either, as in `proved_regular`.
    let points = sides_at_a_point(s, closed_u, closed_v);
    s.certify_unfolded_to_points(&seams, &points, HALF_ZONE, &Stop::new())
        .is_ok_and(|r| r == Regularity::Regular)
}

/// The sides of `s` that are one point, as numbers ([`NurbsSurface::one_point_exactly`]): a
/// direction and its low end or, where true, its high one. A round runs out so where its edge
/// fades, its two rails meeting in a point. None in a direction that closes. A side a rounding off
/// one point is none, and a flag on it stays. Whether the surface leaves the point in one plane, a
/// smooth pole's factor, is not asked: a round's tip does so but for rounding, and of four rounds
/// alike one read as a pole and was not proved by its factor (row `PF8632`).
fn sides_at_a_point(s: &NurbsSurface<3>, closed_u: bool, closed_v: bool) -> Vec<(ParamAxis, bool)> {
    let mut out = Vec::new();
    for (axis, along, closed) in [
        (ParamAxis::U, ParamAxis::V, closed_u),
        (ParamAxis::V, ParamAxis::U, closed_v),
    ] {
        let ends = s.knot_vector(axis).domain();
        for (high, end) in [(false, ends.min()), (true, ends.max())] {
            if !closed && s.one_point_exactly(along, end) {
                out.push((axis, high));
            }
        }
    }
    out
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
#[path = "health/pole.rs"]
mod pole;
#[path = "health/procedural.rs"]
mod procedural;
#[path = "health/seam.rs"]
mod seam;
#[path = "health/turned.rs"]
mod turned;

#[cfg(test)]
#[path = "health/tests.rs"]
mod tests;

use turned::turned_from_pole;

pub use base::{
    CreasePlace, crease, creased_at, flat_corner_params, flat_corners, partials_flat,
    sharpest_crease,
};
pub use procedural::{crossings_beside, procedural_health};
