// Written for solidcorex. Apache-2.0.
//! [`rechart`], the body-level rechart of a singular tensor chart (row PF2543, SolidCraft's
//! kernel crate `fill.rs` `rechart_tensor` and its tests in `tspline.rs`):
//!
//! - a bicubic Bézier patch whose corner tangents are parallel takes two exact Duffy pole
//!   charts: Full-clean, its area the source's, each chart's pole a collapsed edge;
//! - a diamond trim of the same patch takes one fitted chart on its exact rim, within the
//!   tolerance at the sampled stations (Sampled, [`Owed::GuidedFit`]), every rim edge on the
//!   source and on the trim's lines;
//! - an error budget out of `[0, 1]`, 0 for a fitted trim, and a trim of two points are
//!   refused by name;
//! - the singular patches SolidCraft fits from its cages (recorded from the pin's
//!   `fit_patches`, `tests/data/rechart`) take exact pole charts on their own rims, and one
//!   patch's half and diamond trims keep its curves; no finding (a dissolved-cube patch's one
//!   known `DegenerateRow`, accepted for parity, aside), though the Full check leaves the pole
//!   charts' meetings with their neighbours undecided.
//!
//! [`Owed::GuidedFit`]: scx_num::cert::Owed::GuidedFit

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Finding, Scope, Undecided};
use scx_forms::fill::rechart::chart::singular_corner;
use scx_make::{Chart, RechartError, nurbs_sheet, rechart};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Flaw;

fn doc() -> Document {
    Document::default()
}

fn area_of(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .area
}

/// Clean under the Full check, of class `class`.
#[track_caller]
fn full_clean(body: &Brep, class: Class) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
    assert_eq!(found.class, class);
}

/// Flawless under the Full check, of class `class`, where the check leaves some face pairs
/// undecided: no finding, and every undecided item an unresolved face-pair search
/// (`SsiRefused`) at a pole chart's meeting with its neighbour cell. The recorded subdivision
/// sheets stop here: the pin's SMLib check passes them, scx's leaves these pairs open (coord
/// test gap, forms-rechart-1).
#[track_caller]
fn flawless(body: &Brep, class: Class) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert!(
        found
            .undecided
            .iter()
            .all(|u| matches!(u, Undecided::SsiRefused { .. })),
        "{found:?}"
    );
    assert_eq!(found.class, class);
}

fn collapsed(b: &Brep) -> usize {
    b.edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
        .count()
}

/// The pin test's bicubic Bézier (`planar_support_never_flattens…`): a 4 x 4 grid, its middle
/// four points raised 1, and the control beside corner `00` along `v` moved onto the line along
/// `u`, so the corner's two tangents are parallel while the interior is not planar. The pin
/// moves it onto the `u` control itself; the two tangents then match in length too, the Duffy
/// chart's first row is point sized and the Full check flags it (`DegenerateRow`), so here it
/// goes halfway (coord test gap).
fn cusped() -> NurbsSurface<3> {
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut points = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            let z = if (1..3).contains(&i) && (1..3).contains(&j) {
                1.0
            } else {
                0.0
            };
            points.push([f64::from(i), f64::from(j), z]);
        }
    }
    // Net order is u outer: (i, j) at 4 i + j. The pin's `points[4] = points[1]` (u fastest)
    // is (0, 1) <- (1, 0); here (0, 1) <- (0.5, 0).
    points[1] = [0.5, 0.0, 0.0];
    NurbsSurface::new(k(), k(), Net::new(4, 4, points).unwrap(), None).unwrap()
}

fn run(
    source: &NurbsSurface<3>,
    wire: &[[f64; 2]],
    tol: f64,
) -> Result<scx_make::Made<Chart>, RechartError> {
    rechart(source, wire, tol, &mut PlainCx::new().cx(&doc()))
}

/// The distance from `p` to the closed polygon `wire`'s sides.
fn off_wire(p: [f64; 2], wire: &[[f64; 2]]) -> f64 {
    (0..wire.len())
        .map(|i| {
            let (a, b) = (wire[i], wire[(i + 1) % wire.len()]);
            let d = [b[0] - a[0], b[1] - a[1]];
            let t = (((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / (d[0] * d[0] + d[1] * d[1]))
                .clamp(0.0, 1.0);
            scx_num::fmath::hypot(p[0] - a[0] - t * d[0], p[1] - a[1] - t * d[1])
        })
        .fold(f64::INFINITY, f64::min)
}

/// Every open edge of `body` lies on `source` (its certified foot within 1e-9) over the sides of
/// `wire` (the foot's parameters within 1e-7 of them): the rim is the source's own. The count of
/// open curve edges.
#[track_caller]
fn rim_kept(source: &NurbsSurface<3>, body: &Brep, wire: &[[f64; 2]]) -> usize {
    let surface = scx_surface::Surface::Nurbs(std::sync::Arc::new(source.clone()));
    let mut open = 0;
    for e in body.edges().filter(|e| e.fins().len() == 1) {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        open += 1;
        for f in [0.0, 0.13, 0.57, 0.91, 1.0] {
            let p = curve.point(interval.min() + (interval.max() - interval.min()) * f);
            let foot = surface
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .into_foot();
            assert!(foot.distance <= 1e-9, "{} off the source", foot.distance);
            let uv = [foot.at.x, foot.at.y];
            assert!(off_wire(uv, wire) <= 1e-7, "{uv:?} off the trim");
        }
    }
    open
}

const BOX: [[f64; 2]; 4] = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
const DIAMOND: [[f64; 2]; 4] = [[0.5, 0.0], [1.0, 0.5], [0.5, 1.0], [0.0, 0.5]];

#[test]
fn a_singular_corner_takes_two_exact_pole_charts() {
    let s = cusped();
    let made = run(&s, &BOX, 0.05).unwrap();
    assert_eq!(made.faces, Chart::Exact);
    assert_eq!(made.faces.distance(), 0.0);
    assert_eq!(made.body.faces().len(), 2);
    // Each Duffy chart's pole side is a collapsed edge.
    assert_eq!(collapsed(&made.body), 2);
    full_clean(&made.body, Class::Sheet);
    assert_eq!(rim_kept(&s, &made.body, &BOX), 4);
    let exact = nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc())).unwrap();
    let (a, b) = (area_of(&made.body), area_of(&exact.body));
    assert!((a - b).abs() <= 1e-9 * b, "{a} vs {b}");
}

#[test]
fn a_diamond_trim_takes_one_fitted_chart_on_its_exact_rim() {
    let s = cusped();
    let tol = 0.04;
    let made = run(&s, &DIAMOND, tol).unwrap();
    let Chart::Fitted { distance, basis } = made.faces else {
        panic!("{:?}", made.faces)
    };
    assert!(distance <= tol, "{distance}");
    assert_eq!(
        basis,
        Basis::Sampled {
            owed: Owed::GuidedFit
        }
    );
    full_clean(&made.body, Class::Sheet);
    assert!(rim_kept(&s, &made.body, &DIAMOND) >= 4);
}

#[test]
fn an_error_budget_out_of_range_and_a_two_point_trim_are_refused() {
    let s = cusped();
    for tol in [-0.1, 1.5, f64::NAN, f64::INFINITY] {
        assert_eq!(run(&s, &BOX, tol).unwrap_err(), RechartError::Tolerance);
    }
    // The exact charts take no share of the budget; a fitted chart needs one.
    assert_eq!(run(&s, &BOX, 0.0).unwrap().faces, Chart::Exact);
    assert_eq!(run(&s, &DIAMOND, 0.0).unwrap_err(), RechartError::Tolerance);
    assert!(matches!(
        run(&s, &BOX[..2], 0.05).unwrap_err(),
        RechartError::Forms(_)
    ));
}

/// The recorded fit `name` (`tests/data/rechart/<name>.txt`): its sampled deviation (0 where
/// none is recorded) and its patches. Each patch is its degrees and counts, its two knot
/// vectors, then its homogeneous controls `x y z w`, u fastest (the pin's order).
fn recorded(name: &str) -> (f64, Vec<NurbsSurface<3>>) {
    let path = format!(
        "{}/tests/data/rechart/{name}.txt",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let nums = |l: &str| {
        l.split_whitespace()
            .map(|x| x.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let (mut deviation, mut patches) = (0.0, Vec::new());
    while let Some(line) = lines.next() {
        if let Some(d) = line.strip_prefix("deviation ") {
            deviation = d.parse().unwrap();
            continue;
        }
        let head: Vec<usize> = line
            .strip_prefix("patch ")
            .unwrap()
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        let [p, q, nu, nv] = [head[0], head[1], head[2], head[3]];
        let ku = KnotVector::new(p, nums(lines.next().unwrap())).unwrap();
        let kv = KnotVector::new(q, nums(lines.next().unwrap())).unwrap();
        let h: Vec<Vec<f64>> = (0..nu * nv).map(|_| nums(lines.next().unwrap())).collect();
        // Net order is u outer: (i, j) from the pin's j * nu + i.
        let at = |i: usize, j: usize| &h[j * nu + i];
        let points = (0..nu)
            .flat_map(|i| (0..nv).map(move |j| (i, j)))
            .map(|(i, j)| {
                let c = at(i, j);
                [c[0] / c[3], c[1] / c[3], c[2] / c[3]]
            });
        let weights = (0..nu)
            .flat_map(|i| (0..nv).map(move |j| (i, j)))
            .map(|(i, j)| at(i, j)[3]);
        let points = Net::new(nu, nv, points.collect()).unwrap();
        let weights = Net::new(nu, nv, weights.collect()).unwrap();
        patches.push(NurbsSurface::new(ku, kv, points, Some(weights)).unwrap());
    }
    (deviation, patches)
}

/// The corners of `s`'s domain, `00, 10, 11, 01`.
fn domain_box(s: &NurbsSurface<3>) -> [[f64; 2]; 4] {
    let (lo, hi) = (s.domain().min(), s.domain().max());
    [[lo.x, lo.y], [hi.x, lo.y], [hi.x, hi.y], [lo.x, hi.y]]
}

/// The singular patches of the pin's subdivision fit `name` whose index is in `range` (each
/// one's `fit_patches` patches of an open face with one point raised, a cube with an edge
/// dissolved, a face thickened sharp; the patches of the pin's
/// `sculpted_open_subdivision_charts_retain_their_rim_and_pass_native_checks`,
/// `dissolved_subdivision_cusps_use_exact_pole_charts_and_close_as_cad` and
/// `sharp_thickened_subdivision_sheet_sews_without_singular_planar_supports`): each takes
/// exact pole charts (no added error), its rim the source's own, with no finding, or with only
/// the known one where `known` (see [`known_degenerate_row`]); `count` of them are singular.
#[track_caller]
fn singular_patches_take_pole_charts(
    name: &str,
    tol: f64,
    range: core::ops::Range<usize>,
    known: bool,
    count: usize,
) {
    let (deviation, patches) = recorded(name);
    let mut singular = 0;
    for (i, p) in patches
        .iter()
        .enumerate()
        .filter(|(i, _)| range.contains(i))
    {
        if singular_corner(p).unwrap().is_none() {
            continue;
        }
        singular += 1;
        let wire = domain_box(p);
        let made = run(p, &wire, tol - deviation).unwrap();
        assert_eq!(made.faces, Chart::Exact, "{name} {i}");
        assert!(made.body.faces().len() >= 2, "{name} {i}");
        if known {
            known_degenerate_row(&made.body);
        } else {
            flawless(&made.body, Class::Sheet);
        }
        assert!(rim_kept(p, &made.body, &wire) >= 4, "{name} {i}");
    }
    assert_eq!(singular, count, "{name}");
}

/// The one known finding on a dissolved-cube patch's pole atlas, accepted for parity (ruling
/// PF2543, 12-09): the corner's two tangents are parallel and of equal length, so the first
/// Duffy chart (the body's face 0) has a point-sized first control row that is not its
/// collapsed pole side; the Full check flags it (`DegenerateRow`, U row 1, Sampled
/// `SurfaceHealth`), where the pin builds the same chart and its SMLib row test passes it only by
/// position (`bug:degenerate-row-test-depends-on-position`). A regular chart for that corner
/// is PF2551. The sculpted and thickened patches have the same equal-length corners but a
/// tangent about fifteen times longer, and no finding. Otherwise as [`flawless`].
#[track_caller]
fn known_degenerate_row(body: &Brep) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert!(
        matches!(
            found.list.as_slice(),
            [Finding::SurfaceFlaw {
                face,
                flaw: Flaw::DegenerateRow {
                    axis: ParamAxis::U,
                    index: 1
                },
                basis: Basis::Sampled {
                    owed: Owed::SurfaceHealth
                },
            }] if face.index() == 0
        ),
        "{found:?}"
    );
    assert!(
        found
            .undecided
            .iter()
            .all(|u| matches!(u, Undecided::SsiRefused { .. })),
        "{found:?}"
    );
    assert_eq!(found.class, Class::Sheet);
}

#[test]
fn singular_subdivision_patches_take_exact_pole_charts_on_their_rim_raised_2() {
    singular_patches_take_pole_charts("sculpted2", 0.05, 0..usize::MAX, false, 4);
}

#[test]
fn singular_subdivision_patches_take_exact_pole_charts_on_their_rim_raised_4() {
    singular_patches_take_pole_charts("sculpted4", 0.05, 0..usize::MAX, false, 4);
}

/// The dissolved cube's four singular patches (7, 13, 16, 19), two per test (each patch's
/// Full check takes some 25 s).
#[test]
fn singular_subdivision_patches_take_exact_pole_charts_on_their_rim_dissolved_a() {
    singular_patches_take_pole_charts("dissolved", 0.05, 0..14, true, 2);
}

#[test]
fn singular_subdivision_patches_take_exact_pole_charts_on_their_rim_dissolved_b() {
    singular_patches_take_pole_charts("dissolved", 0.05, 14..usize::MAX, true, 2);
}

#[test]
fn singular_subdivision_patches_take_exact_pole_charts_on_their_rim_thickened() {
    singular_patches_take_pole_charts("thickened", 0.02, 0..usize::MAX, false, 8);
}

/// The pin's `recharted_leaf_trims_keep_original_curves_and_exact_native_pcurves`: the first
/// patch of the raised face, trimmed to its two halves and to a diamond at 0.04; each sheet is
/// flawless, within the tolerance, and its rim on the source's own curves.
#[test]
fn leaf_trims_of_a_singular_patch_keep_its_curves() {
    let (_, patches) = recorded("sculpted2");
    let source = &patches[0];
    assert!(singular_corner(source).unwrap().is_some());
    let halves = [
        [[0.0, 0.0], [0.5, 0.0], [0.5, 1.0], [0.0, 1.0]],
        [[0.5, 0.0], [1.0, 0.0], [1.0, 1.0], [0.5, 1.0]],
    ];
    for wire in halves.iter().chain([&DIAMOND]) {
        let made = run(source, wire, 0.04).unwrap();
        assert!(made.faces.distance() <= 0.04, "{wire:?}");
        flawless(&made.body, Class::Sheet);
        assert!(rim_kept(source, &made.body, wire) >= 4, "{wire:?}");
    }
}
