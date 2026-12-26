// Written for solidcorex. Apache-2.0.
//! `sweep_point_path_joined` and `sweep_point_path_open_joined` (PF2618): runs of a profile's
//! free-form segments that the caller calls one curve sweep into one wall along a path of 3D
//! sketch curves, as the pin's `sweep_whole_sides` and `sweep_sheet_point_path_whole_curves`
//! sweep them. The free-form path is the Pythagorean-hodograph cubic of `cubic_path.rs`
//! (length 52, least radius of curvature 24, in the plane `z = 0`); each profile is symmetric
//! about its own `x` axis, which the sweep holds along the path's binormal (world `z`), so its
//! centroid stays on the path's plane and, by Pappus, the solid's volume is the profile's area
//! times the path's length, a mitre's two halves included (the bisecting plane's cut adds and
//! takes away equal wedges about a centroid on the turn's axis plane); a sheet's area is the
//! chain's length times the path's. Truth: the profile's area by Green's theorem on the exact
//! Beziers (Gauss-Legendre exact for their polynomial), the chain's length by quadrature.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{PathFrame, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{
    PathPiece, PathSeg, PathSweepCause, PathSwept, PointPath, SpaceBezier, sweep_point_path_joined,
    sweep_point_path_open_joined,
};
use scx_planar::{Polycurve, Region, Segment};

const LENGTH: f64 = 52.0;

fn p3(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

/// The planar PH cubic (`cubic_path.rs`): `|c'(t)| = 12 (4 + (2t - 1)^2)`, length 52.
const CUBIC: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [12.0, -16.0, 0.0],
    [32.0, -16.0, 0.0],
    [44.0, 0.0, 0.0],
];

fn cubic_seg() -> PathSeg {
    PathSeg::Bezier(SpaceBezier::cubic(CUBIC.map(p3)).unwrap())
}

/// The cubic alone, or carried on straight by a line of 20 along its end's tangent `(3, 4) / 5`
/// and then, round a corner of `atan(4/3)` in its plane, a line of `run` along `x`: a corner
/// between two straight runs, so the mitre's two cuts are exact wedges (module docs).
fn path(run: Option<f64>) -> PointPath {
    let mut segs = vec![cubic_seg()];
    if let Some(run) = run {
        let bend = Point3::new(56.0, 16.0, 0.0);
        segs.push(PathSeg::Line {
            a: p3(CUBIC[3]),
            b: bend,
        });
        segs.push(PathSeg::Line {
            a: bend,
            b: bend + Vec3::new(run, 0.0, 0.0),
        });
    }
    PointPath {
        pieces: vec![PathPiece::Segs(segs)],
    }
}

/// The profile's plane: square to the path at its start, its `x` axis world `z`.
fn plane() -> Frame {
    let t = p3(CUBIC[1]) - p3(CUBIC[0]);
    Frame::new(Point3::ORIGIN, t, Vec3::Z).unwrap()
}

fn lerp(a: Point2, b: Point2, t: f64) -> Point2 {
    Point2::new(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t)
}

/// The cubic of `c` split at `t` (de Casteljau).
fn split(c: [Point2; 4], t: f64) -> ([Point2; 4], [Point2; 4]) {
    let (a, b, d) = (
        lerp(c[0], c[1], t),
        lerp(c[1], c[2], t),
        lerp(c[2], c[3], t),
    );
    let (e, f) = (lerp(a, b, t), lerp(b, d, t));
    let g = lerp(e, f, t);
    ([c[0], a, e, g], [g, f, d, c[3]])
}

/// The cubic of `c` in three spans, at a third and two thirds.
fn three(c: [Point2; 4]) -> Vec<Segment> {
    let (first, rest) = split(c, 1.0 / 3.0);
    let (second, third) = split(rest, 0.5);
    [first, second, third]
        .into_iter()
        .map(|s| Segment::cubic(s[0], s[1], s[2], s[3]))
        .collect()
}

/// The arch: a cubic symmetric about the profile's `x` axis, from `(-4, -6)` out to `x = 5`
/// and back to `(-4, 6)`, reaching at most 7.3 from the path, well short of its radius 24.
const ARCH: [[f64; 2]; 4] = [[-4.0, -6.0], [8.0, -6.0], [8.0, 6.0], [-4.0, 6.0]];

fn arch() -> [Point2; 4] {
    ARCH.map(|p| Point2::new(p[0], p[1]))
}

/// The arch in three spans closed by the line back down `x = -4`.
fn arch_region() -> Region {
    let a = arch();
    let mut segs = three(a);
    segs.push(Segment::line(a[3], a[0]));
    Region::new(segs, Vec::new(), Document::default().resolution()).unwrap()
}

/// The arch's three spans joined, the line not.
fn arch_joins() -> Vec<Vec<bool>> {
    vec![vec![false, true, true, false]]
}

/// Gauss-Legendre nodes and weights on `[0, 1]`, 3 points (exact to degree 5).
const GL3: [(f64, f64); 3] = [
    (0.112_701_665_379_258_31, 5.0 / 18.0),
    (0.5, 8.0 / 18.0),
    (0.887_298_334_620_741_7, 5.0 / 18.0),
];

fn bez(c: [Point2; 4], t: f64) -> (Point2, Point2) {
    let s = 1.0 - t;
    let p = |i: usize| c[i];
    let at = Point2::new(
        s * s * s * p(0).x
            + 3.0 * s * s * t * p(1).x
            + 3.0 * s * t * t * p(2).x
            + t * t * t * p(3).x,
        s * s * s * p(0).y
            + 3.0 * s * s * t * p(1).y
            + 3.0 * s * t * t * p(2).y
            + t * t * t * p(3).y,
    );
    let d = Point2::new(
        3.0 * (s * s * (p(1).x - p(0).x)
            + 2.0 * s * t * (p(2).x - p(1).x)
            + t * t * (p(3).x - p(2).x)),
        3.0 * (s * s * (p(1).y - p(0).y)
            + 2.0 * s * t * (p(2).y - p(1).y)
            + t * t * (p(3).y - p(2).y)),
    );
    (at, d)
}

/// The area the arch closes with its line, by Green's theorem: `x y'` is of degree 5 on the
/// cubic, so three Gauss points are exact; the line `x = -4` from `y = 6` to `-6` adds 48.
fn arch_area() -> f64 {
    let on_cubic: f64 = GL3
        .iter()
        .map(|&(t, w)| {
            let (p, d) = bez(arch(), t);
            w * p.x * d.y
        })
        .sum();
    (on_cubic + (-4.0) * (-12.0)).abs()
}

/// The arch's length: composite 3-point Gauss-Legendre over 400 pieces.
fn arch_length() -> f64 {
    let n = 400;
    (0..n)
        .map(|k| {
            GL3.iter()
                .map(|&(t, w)| {
                    let (_, d) = bez(arch(), (f64::from(k) + t) / f64::from(n));
                    w * (d.x * d.x + d.y * d.y).sqrt() / f64::from(n)
                })
                .sum::<f64>()
        })
        .sum()
}

fn measures(b: &Brep) -> (f64, f64) {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (m.volume, m.area)
}

/// The body passes the full check with no finding, as a solid or a sheet.
fn clean(b: &Brep, class: scx_check::Class) {
    let d = Document::default();
    let mut plain = scx_brep::op::PlainCx::new();
    let report = scx_check::check(b, &mut plain.cx(&d), scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, class);
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

fn solid(
    region: &Region,
    joins: &[Vec<bool>],
    path: &PointPath,
    frame: &PathFrame,
) -> Result<(Brep, PathSwept), PathSweepCause> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = sweep_point_path_joined(
        region,
        joins,
        &plane(),
        path,
        frame,
        &mut cx,
        &mut Budget::unlimited(),
    )?;
    Ok((made.body, made.faces))
}

fn sheet(chain: &Polycurve, joins: &[bool], path: &PointPath, plane: &Frame) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    sweep_point_path_open_joined(
        chain,
        joins,
        plane,
        path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut cx,
        &mut Budget::unlimited(),
    )
    .unwrap()
    .body
}

fn plain() -> PathFrame {
    PathFrame::Shaped(Shape::PLAIN)
}

/// Along the cubic the arch's three spans loft into one wall, asked for or not (faces 1 + 1 +
/// 2 caps), the same solid either way: volume `A L` (Pappus), Full clean.
#[test]
fn a_run_along_a_cubic_path_lofts_one_wall() {
    let (joined, _) = solid(&arch_region(), &arch_joins(), &path(None), &plain()).unwrap();
    let (apart, _) = solid(&arch_region(), &[], &path(None), &plain()).unwrap();
    assert_eq!(joined.faces().len(), 4);
    // one cubic cut in place, so one wall unasked too (PF7381)
    assert_eq!(apart.faces().len(), 4);
    let want = arch_area() * LENGTH;
    let ((vj, _), (va, _)) = (measures(&joined), measures(&apart));
    near(vj, want, 1e-8, "joined volume");
    near(va, want, 1e-8, "apart volume");
    clean(&joined, scx_check::Class::Solid);
}

/// The cubic, a line on and a line round a corner: one wall per run of the path each side of
/// the mitre (2 x (1 + 1) walls and 2 caps), stitched into one solid of volume `A (L + 40)`. A cubic
/// profile there was refused before (the stitched sections took lines and circles only).
/// Apart, the sheet loft already makes one face where its columns run on into each other
/// (`loft_sheet`'s faces), so the three spans of one cubic are one wall either way.
#[test]
fn a_run_round_a_corner_of_a_free_form_path_sweeps_one_wall_each_side() {
    let (joined, _) = solid(&arch_region(), &arch_joins(), &path(Some(20.0)), &plain()).unwrap();
    let (apart, _) = solid(&arch_region(), &[], &path(Some(20.0)), &plain()).unwrap();
    assert_eq!(joined.faces().len(), 6);
    assert_eq!(apart.faces().len(), 6);
    let want = arch_area() * (LENGTH + 40.0);
    let ((vj, _), (va, _)) = (measures(&joined), measures(&apart));
    near(vj, want, 1e-6, "joined volume");
    near(va, want, 1e-6, "apart volume");
    clean(&joined, scx_check::Class::Solid);
}

/// The end caps of that sweep: each has two rims, one over the arch's three spans and one down
/// the straight side, meeting at the arch's two ends, 12 apart. So too with the profile drawn
/// from its second span on, where the joined run goes over the loop's start.
#[test]
fn a_run_round_a_corner_is_one_rim_of_each_end_cap() {
    let segs = arch_region().outer().segments().to_vec();
    let mut wrapped = segs.clone();
    wrapped.rotate_left(1);
    let wrapped = Region::new(wrapped, Vec::new(), Document::default().resolution()).unwrap();
    for (region, joins) in [
        (arch_region(), arch_joins()),
        (wrapped, vec![vec![true, true, false, false]]),
    ] {
        let (body, _) = solid(&region, &joins, &path(Some(20.0)), &plain()).unwrap();
        assert_eq!(body.faces().len(), 6);
        near(
            measures(&body).0,
            arch_area() * (LENGTH + 40.0),
            1e-6,
            "volume",
        );
        clean(&body, scx_check::Class::Solid);
        // a wall has four sides
        let caps: Vec<_> = body.faces().filter(|f| f.uses().count() == 2).collect();
        assert_eq!(caps.len(), 2);
        for u in caps.iter().flat_map(|cap| cap.uses()) {
            let apart = u.start().point().distance(u.end().point());
            near(apart, 12.0, 1e-9, "between a rim's ends");
        }
    }
}

/// Lines the joins join that carry on in one straight line sweep as the one line they are
/// (PF2632): a square whose side down `x = -4` is drawn in two, one wall fewer, volume
/// `A L`; unasked too, as they are one line (PF7381).
#[test]
fn collinear_lines_joined_along_a_cubic_path_sweep_one_wall() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let square = Region::new(
        vec![
            Segment::line(p(-4.0, -4.0), p(4.0, -4.0)),
            Segment::line(p(4.0, -4.0), p(4.0, 4.0)),
            Segment::line(p(4.0, 4.0), p(-4.0, 4.0)),
            Segment::line(p(-4.0, 4.0), p(-4.0, 0.0)),
            Segment::line(p(-4.0, 0.0), p(-4.0, -4.0)),
        ],
        Vec::new(),
        Document::default().resolution(),
    )
    .unwrap();
    let joins = vec![vec![false, false, false, false, true]];
    let (joined, _) = solid(&square, &joins, &path(None), &plain()).unwrap();
    let (apart, _) = solid(&square, &[], &path(None), &plain()).unwrap();
    assert_eq!(joined.faces().len(), 6);
    // pieces of one line, so one wall unasked too (PF7381)
    assert_eq!(apart.faces().len(), 6);
    near(measures(&joined).0, 64.0 * LENGTH, 1e-8, "volume");
    clean(&joined, scx_check::Class::Solid);
}

/// A twist places the profile at stations, and the arch's three pieces are one wall of its
/// sections whether the joins say so or not (PF7381): the same body.
#[test]
fn a_twisted_sweep_along_a_cubic_path_joins_its_run() {
    let twisted = PathFrame::Shaped(Shape {
        twist: 0.5,
        ..Shape::PLAIN
    });
    let (joined, _) = solid(&arch_region(), &arch_joins(), &path(None), &twisted).unwrap();
    let (apart, _) = solid(&arch_region(), &[], &path(None), &twisted).unwrap();
    assert_eq!(joined.faces().len(), 1 + 1 + 2);
    assert_eq!(apart.faces().len(), 1 + 1 + 2);
    assert_eq!(measures(&joined), measures(&apart), "the same body");
}

/// The arch's spans as an open chain: one sheet face along the cubic, and across the corner
/// one each side of the mitre (as apart: `loft_sheet` makes the smooth columns one face);
/// area the chain's length times the path's, Full clean.
#[test]
fn an_open_chain_s_run_along_a_free_form_path_sweeps_one_face_per_run() {
    let chain = Polycurve::new(three(arch()), Document::default().resolution()).unwrap();
    let joins = [false, true, true];
    for (run, faces, apart_faces) in [(None, 1, 1), (Some(20.0), 2, 2)] {
        let joined = sheet(&chain, &joins, &path(run), &plane());
        let apart = sheet(&chain, &[], &path(run), &plane());
        assert_eq!(joined.faces().len(), faces, "{run:?}");
        assert_eq!(apart.faces().len(), apart_faces, "{run:?}");
        let want = arch_length() * (LENGTH + run.map_or(0.0, |r| 20.0 + r));
        near(measures(&joined).1, want, 1e-6, "joined area");
        near(measures(&apart).1, want, 1e-6, "apart area");
        clean(&joined, scx_check::Class::Sheet);
    }
}

/// The pin's `sweep_sheet_whole_curves_sweeps_one_wall_over_the_spans_of_one_curve` on a
/// point path of lines (`scx_make::sweep_open_joined`): a spline's three spans up 10 are one
/// face (three apart), with a corner one each side of the mitre (six apart), the same area;
/// a twist sweeps as without joins.
#[test]
fn a_chain_s_spans_along_a_polyline_sweep_one_face_per_run() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let spans = three([p(0.0, 0.0), p(8.0, 12.0), p(22.0, 12.0), p(30.0, 0.0)]);
    let chain = Polycurve::new(spans, Document::default().resolution()).unwrap();
    let joins = [false, true, true];
    let xy = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let up = PointPath::polyline(vec![Point3::ORIGIN, Point3::new(0.0, 0.0, 10.0)]);
    let bent = PointPath::polyline(vec![
        Point3::ORIGIN,
        Point3::new(0.0, 0.0, 10.0),
        Point3::new(0.0, -10.0, 10.0),
    ]);
    for (path, faces, apart_faces) in [(&up, 1, 3), (&bent, 2, 6)] {
        let joined = sheet(&chain, &joins, path, &xy);
        let apart = sheet(&chain, &[], path, &xy);
        assert_eq!(joined.faces().len(), faces);
        assert_eq!(apart.faces().len(), apart_faces);
        near(
            measures(&joined).1,
            measures(&apart).1,
            1e-6,
            "the same surface",
        );
    }
}
