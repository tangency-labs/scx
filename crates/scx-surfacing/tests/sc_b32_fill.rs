// Written for solidcorex. Apache-2.0.
//! PF3018 batch B32: SolidCraft's edge-fill tests (`crates/kernel-solidcore/src/fill.rs` at
//! 3ca17ff6e4) restated over [`patch_edges`] on SolidCraft's cut cup: a prism on a polygon, 20
//! high, its top cut by a cylinder of radius 40 along y at z = 50, less the cut top; the rim's
//! edges picked at their middles.
//!
//! Truth: the patched cup is Full-clean and its volume is the cut prism's plus the fill's
//! height above the cylinder integrated over the polygon, the heights read by rays down onto
//! the patched body (midpoint sums on a 32 and a 64 grid, the bound twice their difference
//! plus SolidCraft's own margins); the hole is the rim's own edges; refusals are named. The
//! pin's fill of such a rim is one face, its height field over the rim's plane; scx's too,
//! but for a convex square, which takes the Coons patch (row PF3248).
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::cast_precision_loss,
    clippy::disallowed_methods
)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_bodyq::pick;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, EntityKind, FaceId};
use scx_curve::Curve;
use scx_make::{Join, RuledSide, ruled};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_repair::Fill;
use scx_stitch::{Want, stitch};
use scx_surface::Surface;
use scx_surfacing::FeatureError;
use scx_surfacing::fill::{FillCause, MAX_PICKS, Patch, PatchSpec, patch_edges};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The cutting cylinder along y: its radius and its axis's height.
#[derive(Clone, Copy)]
struct Tool {
    r: f64,
    z: f64,
}

/// SolidCraft's tool: radius 40 at z = 50.
const SC: Tool = Tool { r: 40.0, z: 50.0 };

/// A steep tool (fill-review-1): radius 20 at z = 20.5, so a rim reaching x = +-19.95 climbs
/// from 0.5 to about 19.1 within the prism's 20.
const STEEP: Tool = Tool { r: 20.0, z: 20.5 };

/// SolidCraft's `cut_height`: the cutting cylinder's underside over `x`.
fn cut_height(tool: Tool, x: f64) -> f64 {
    tool.z - (tool.r * tool.r - x * x).sqrt()
}

/// SolidCraft's `cup`: the cut prism, the same less its cut top (a sheet), and a point on
/// each rim edge (the polygon sides' middles in plan, at the cut's height).
fn cup(corners: &[[f64; 2]]) -> (Brep, Brep, Vec<Point3>) {
    cup_under(SC, corners)
}

/// [`cup`] cut by `tool`.
fn cup_under(tool: Tool, corners: &[[f64; 2]]) -> (Brep, Brep, Vec<Point3>) {
    let d = Document::default();
    let n = corners.len();
    let q = |k: usize| Point2::new(corners[k % n][0], corners[k % n][1]);
    let outer = (0..n).map(|k| Segment::line(q(k), q(k + 1))).collect();
    let r = Region::new(outer, vec![], d.resolution()).unwrap();
    let prism = with_cx(|cx| {
        scx_make::extrude(
            &r,
            &Frame::WORLD,
            scx_make::Span::new(mm(0.0), mm(20.0)),
            cx,
        )
    })
    .unwrap()
    .body;
    let axis = Frame::new(Point3::new(0.0, -60.0, tool.z), Vec3::Y, Vec3::X).unwrap();
    let cutter = with_cx(|cx| scx_make::cylinder(&axis, mm(tool.r), mm(120.0), cx))
        .unwrap()
        .body;
    let solid = with_cx(|cx| boolean(&prism, &cutter, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top: Vec<FaceId> = solid
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(top.len(), 1, "one cut top");
    let open = with_cx(|cx| scx_local::remove_faces(&solid, &top, cx))
        .unwrap()
        .done
        .body;
    let rim = (0..n)
        .map(|k| {
            let (a, b) = (q(k), q(k + 1));
            let (x, y) = (0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
            Point3::new(x, y, cut_height(tool, x))
        })
        .collect();
    (solid, open, rim)
}

fn regular(n: usize, phase: f64) -> Vec<[f64; 2]> {
    (0..n)
        .map(|k| {
            let a = phase + k as f64 * TAU / n as f64;
            [20.0 * a.cos(), 20.0 * a.sin()]
        })
        .collect()
}

fn patch(open: &Brep, rim: &[Point3]) -> Patch {
    with_cx(|cx| patch_edges(open, rim, &PatchSpec::default(), cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
}

/// Whether `(x, y)` is inside the polygon (crossings of the ray along +x).
fn inside(corners: &[[f64; 2]], x: f64, y: f64) -> bool {
    let n = corners.len();
    let mut odd = false;
    for k in 0..n {
        let ([ax, ay], [bx, by]) = (corners[k], corners[(k + 1) % n]);
        if (ay > y) != (by > y) && x < ax + (y - ay) * (bx - ax) / (by - ay) {
            odd = !odd;
        }
    }
    odd
}

/// The top of `b` over `(x, y)`: where a ray down from z = 100 first meets a face.
fn top_over(b: &Brep, x: f64, y: f64) -> f64 {
    let hits = pick(
        b,
        Point3::new(x, y, 100.0),
        Vec3::new(0.0, 0.0, -1.0),
        EntityKind::Face,
        mm(0.0),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    100.0 - hits[0].depth
}

/// The volume over the cylinder of `b`'s top: the midpoint sum on an `n` x `n` grid over the
/// polygon's box of the height of the top above the cut.
fn gained(tool: Tool, b: &Brep, corners: &[[f64; 2]], n: usize) -> f64 {
    let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
    for c in corners {
        for k in 0..2 {
            lo[k] = lo[k].min(c[k]);
            hi[k] = hi[k].max(c[k]);
        }
    }
    let (dx, dy) = ((hi[0] - lo[0]) / n as f64, (hi[1] - lo[1]) / n as f64);
    let mut sum = 0.0;
    for i in 0..n {
        for j in 0..n {
            let (x, y) = (lo[0] + (i as f64 + 0.5) * dx, lo[1] + (j as f64 + 0.5) * dy);
            if inside(corners, x, y) {
                sum += top_over(b, x, y) - cut_height(tool, x);
            }
        }
    }
    sum * dx * dy
}

/// The patched cup is a Full-clean solid, its hole the rim's own `n` edges, and its volume
/// the cut prism's and the fill's gain over the cylinder.
fn check_volume(name: &str, solid: &Brep, p: &Patch, corners: &[[f64; 2]]) {
    check_volume_under(SC, name, solid, p, corners);
}

/// [`check_volume`] for a cup cut by `tool`.
fn check_volume_under(tool: Tool, name: &str, solid: &Brep, p: &Patch, corners: &[[f64; 2]]) {
    let b = p.body.solid().expect("a solid").body.body();
    let r = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert_eq!(r.class, scx_check::Class::Solid, "{name}: {r:?}");
    assert!(r.list.is_empty(), "{name}: {r:?}");
    assert_eq!(
        p.hole.edges.len(),
        corners.len(),
        "{name}: the rim's own edges"
    );
    let (coarse, fine) = (gained(tool, b, corners, 32), gained(tool, b, corners, 64));
    let want = vol(solid) + fine;
    let got = vol(b);
    let bound = 2.0 * (fine - coarse).abs() + 1e-3 * fine.abs() + 5e-5 * want;
    assert!(
        (got - want).abs() <= bound,
        "{name}: closed {got}, cut prism and gain {want} (bound {bound}, gains {coarse} {fine})"
    );
}

/// SolidCraft's `regular_rims_of_three_to_eight_sides_fill_with_one_face_and_close_the_cup`.
#[test]
fn regular_rims_of_three_to_eight_sides_fill_and_close_the_cup() {
    for n in 3..=8 {
        let corners = regular(n, 0.3);
        let (solid, open, rim) = cup(&corners);
        check_volume(&format!("{n} sides"), &solid, &patch(&open, &rim), &corners);
    }
}

/// SolidCraft's `concave_rims_fill_with_one_face`, its arrow and plus.
#[test]
fn concave_rims_fill_and_close_the_cup() {
    let shapes: [(&str, Vec<[f64; 2]>); 2] = [
        (
            "arrow",
            vec![
                [-12.0, 0.0],
                [0.0, -10.0],
                [0.0, -4.0],
                [14.0, 0.0],
                [0.0, 4.0],
            ],
        ),
        (
            "plus",
            vec![
                [-4.0, -14.0],
                [4.0, -14.0],
                [4.0, -4.0],
                [14.0, -4.0],
                [14.0, 4.0],
                [4.0, 4.0],
                [4.0, 14.0],
                [-4.0, 14.0],
                [-4.0, 4.0],
                [-14.0, 4.0],
                [-14.0, -4.0],
                [-4.0, -4.0],
            ],
        ),
    ];
    for (name, corners) in shapes {
        let (solid, open, rim) = cup(&corners);
        check_volume(name, &solid, &patch(&open, &rim), &corners);
    }
}

/// SolidCraft's `concave_rims_fill_with_one_face`, its dart: the n-sided patch about its
/// middles' mean folded over the reflex corner (the mean lies outside the rim), Full-clean
/// but 2.8 over the volume its top bounds (row PF3248); the rim stands as a height field over
/// its plane and is that field, one face, as the pin's `patch_edges` fills it.
#[test]
fn a_concave_dart_rim_fills_and_closes_the_cup() {
    let corners = [[-10.0, 0.0], [15.0, -12.0], [3.0, 0.0], [15.0, 12.0]];
    let (solid, open, rim) = cup(&corners);
    let p = patch(&open, &rim);
    assert_eq!(
        (p.hole.fill, p.hole.faces.len()),
        (Fill::Matched, 1),
        "the height field"
    );
    check_volume("dart", &solid, &p, &corners);
}

/// SolidCraft's `imported_edges_whose_vertices_are_off_their_curves_fill`: the cup's vertices
/// moved 2e-5 off their curves, each recorded to 1e-4 as a file states it, fill as before
/// (row PF3247): the pentagon by its height field, and the convex square, which takes the
/// Coons patch, joined at the hole's corners within each vertex's recorded reach (it
/// refused `Defect(Draft)` when its corners were matched within the zone).
#[test]
fn imported_edges_whose_vertices_are_off_their_curves_fill() {
    for (n, fill) in [(5, Fill::Matched), (4, Fill::Coons)] {
        let corners = regular(n, 0.3);
        let (solid, open, rim) = cup(&corners);
        let doc = Document::default();
        let mut d = open.edit();
        let ids: Vec<_> = open.vertices().map(scx_brep::Vertex::id).collect();
        for v in ids {
            let r = d.vertex_mut(v).unwrap();
            r.point.x += 2e-5;
            r.accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(mm(1e-4)).unwrap(),
                basis: Basis::Stated,
            }));
        }
        let moved = d.finish(&doc).unwrap().0;
        let p = patch(&moved, &rim);
        assert_eq!(p.hole.fill, fill, "{n} sides");
        check_volume(&format!("imported {n}"), &solid, &p, &corners);
    }
}

/// Whether `b` records `owed` on some entity.
fn owes(b: &Brep, owed: scx_num::cert::Owed) -> bool {
    let kind = scx_brep::op::WarningKind::Sampled { owed };
    scx_brep::op::sampled_warnings(b)
        .iter()
        .any(|w| w.kind == kind)
}

/// fill-review-1's steep rims (fill-gap-2): a convex hexagon steep at both ends, and a
/// heptagon with a short (0.015) side, under the steep tool. Each stands as a height field
/// over its plane, but no grid of that field meets the loop (`MatchShort`, the field 0.027 and
/// 0.018 off it): the pin's `patch_loop` then takes its general fill, and scx the n-sided
/// patch, the pin's own retry (RD88, `Owed::PinRetry` on the result). Both build Full-clean,
/// their volume the cut prism's and the gain, as main built them (the pin builds the hexagon).
/// The route decision is sampled (`Owed::HeightFieldRoute`). The dart under SolidCraft's tool
/// takes the field itself and owes no retry.
#[test]
fn steep_rims_the_height_field_misses_take_the_n_sided_patch() {
    use scx_num::cert::Owed;
    let rims: [(&str, Vec<[f64; 2]>); 2] = [
        (
            "steep both ends",
            vec![
                [-19.95, -4.0],
                [0.0, -6.0],
                [19.95, -4.0],
                [19.95, 4.0],
                [0.0, 6.0],
                [-19.95, 4.0],
            ],
        ),
        (
            "short side steep",
            vec![
                [-19.95, -4.0],
                [0.0, -6.0],
                [19.95, -4.0],
                [19.95, 4.0],
                [0.0, 6.0],
                [-0.015, 6.0],
                [-19.95, 4.0],
            ],
        ),
    ];
    for (name, corners) in rims {
        let (solid, open, rim) = cup_under(STEEP, &corners);
        let p = patch(&open, &rim);
        assert_eq!(p.hole.fill, Fill::NSided, "{name}");
        let b = p.body.solid().expect("a solid").body.body();
        assert!(owes(b, Owed::PinRetry), "{name}: the pin's retry recorded");
        assert!(owes(b, Owed::HeightFieldRoute), "{name}: the route sampled");
        check_volume_under(STEEP, name, &solid, &p, &corners);
    }
    let corners = [[-10.0, 0.0], [15.0, -12.0], [3.0, 0.0], [15.0, 12.0]];
    let (_, open, rim) = cup(&corners);
    let p = patch(&open, &rim);
    let b = p.body.solid().expect("a solid").body.body();
    assert_eq!(p.hole.fill, Fill::Matched);
    assert!(!owes(b, Owed::PinRetry), "the dart's field is no retry");
    assert!(owes(b, Owed::HeightFieldRoute), "the dart's route sampled");
}

/// SolidCraft's `open_partial_or_hostile_picks_are_refused`, with the hostile points of
/// `per_edge_continuity_and_hostile_specs` (`fill_general_tests.rs`) the cup has no other
/// test of: a loop missing an edge is no loop; no picks, too many, a pick that is no number
/// or far off are refused by name; a point to pass through at infinity is refused.
#[test]
fn open_partial_or_hostile_picks_are_refused() {
    let (_, open, rim) = cup(&regular(5, 0.3));
    let run = |at: &[Point3], spec: &PatchSpec| match with_cx(|cx| patch_edges(&open, at, spec, cx))
        .unwrap_err()
    {
        FeatureError::Op { cause, .. } => cause,
        e => panic!("{e:?}"),
    };
    let plain = PatchSpec::default();
    assert!(
        matches!(run(&rim[..4], &plain), FillCause::Patch(_)),
        "a loop with a missing edge"
    );
    assert_eq!(run(&[], &plain), FillCause::Picks { count: 0 });
    let nan = Point3::new(f64::NAN, 0.0, 0.0);
    assert!(matches!(run(&[nan], &plain), FillCause::NoEdgeAt { .. }));
    let far = Point3::new(1e300, 0.0, 0.0);
    assert_eq!(run(&[far], &plain), FillCause::NoEdgeAt { at: far });
    let many = vec![rim[0]; 20_000];
    assert!(MAX_PICKS < many.len());
    assert_eq!(run(&many, &plain), FillCause::Picks { count: 20_000 });
    let endless = PatchSpec {
        points: vec![Point3::new(f64::INFINITY, 0.0, 0.0)],
        ..PatchSpec::default()
    };
    assert_eq!(run(&rim, &endless), FillCause::Points { count: 1 });
}

/// SolidCraft's `cusp_loop`: `n` cubic arcs, each of radius 10 bent in, meeting the next
/// tangent and turning back at the cusps on the angles `j 2 pi / n`, lifted by
/// `lift (x^2 - y^2)`; walls ruled straight down 10 from each, sewn into one sheet. The
/// walls, a point on each arc (its middle) and the cusps.
fn cusp_loop(n: usize, lift: f64) -> (Brep, Vec<Point3>, Vec<Point3>) {
    let r = 10.0;
    let step = TAU / n as f64;
    let sweep = PI - step;
    let handle = 4.0 / 3.0 * (sweep / 4.0).tan() * r;
    let lifted = |p: Point2| [p.x, p.y, lift * (p.x * p.x - p.y * p.y)];
    let polar = |a: f64, s: f64| Point2::new(s * a.cos(), s * a.sin());
    let tangent = |a: f64| Point2::new(-a.sin(), a.cos());
    let mut sheets = Vec::new();
    let (mut rim, mut cusps) = (Vec::new(), Vec::new());
    for j in (0..n).rev() {
        let middle = (j as f64 + 0.5) * step;
        let centre = polar(middle, r / (PI / n as f64).sin());
        let (from, to) = (middle + PI - sweep / 2.0, middle + PI + sweep / 2.0);
        let at = |a: f64| {
            let q = polar(a, r);
            Point2::new(centre.x + q.x, centre.y + q.y)
        };
        let (p0, p3) = (at(from), at(to));
        let step_along = |p: Point2, t: Point2, s: f64| Point2::new(p.x + t.x * s, p.y + t.y * s);
        let ctrl = [
            p0,
            step_along(p0, tangent(from), handle),
            step_along(p3, tangent(to), -handle),
            p3,
        ];
        let knots = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let up: Vec<[f64; 3]> = ctrl.iter().map(|p| lifted(*p)).collect();
        let down: Vec<[f64; 3]> = up.iter().map(|p| [p[0], p[1], p[2] - 10.0]).collect();
        let curve = |pts: Vec<[f64; 3]>| {
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots(), pts, None).unwrap()))
        };
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let top = RuledSide::new(curve(up.clone()), unit);
        let bottom = RuledSide::new(curve(down), unit);
        rim.push(top.curve.point(0.5));
        let [x, y, z] = up[0];
        cusps.push(Point3::new(x, y, z));
        sheets.push(
            with_cx(|cx| ruled(&top, &bottom, Join::Same, cx))
                .unwrap()
                .body,
        );
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    let walls = with_cx(|cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body;
    (walls, rim, cusps)
}

/// SolidCraft's `a_loop_out_of_plane_whose_edges_meet_tangent_is_refused_at_a_corner`
/// (#27709): a loop of four or five arcs meeting tangent at cusps. In the plane z = 0 it is
/// that plane, one face on the loop's own edges, closing the walls Full-clean. Lifted out of
/// the plane, SolidCraft refuses it naming a cusp (its patches' directions run parallel
/// there); scx must refuse it or give a sheet that passes the Full check, plain and through
/// a point.
#[test]
fn a_loop_of_cusps_is_its_plane_in_plane_and_never_a_bad_patch_out_of_it() {
    for n in [4, 5] {
        let (walls, rim, _) = cusp_loop(n, 0.0);
        let r = with_cx(|cx| scx_check::check(&walls, cx, scx_check::Scope::Full)).unwrap();
        assert!(r.list.is_empty(), "{n} cusps, the walls: {r:?}");
        let lid = patch(&walls, &rim);
        assert_eq!(lid.hole.fill, Fill::Plane, "{n} cusps: the loop's plane");
        assert_eq!(
            (lid.hole.faces.len(), lid.hole.edges.len()),
            (1, n),
            "{n} cusps: one face on the loop's edges"
        );
        let b = lid.body.body();
        let r = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
        assert!(r.list.is_empty(), "{n} cusps, flat: {r:?}");

        let (walls, rim, cusps) = cusp_loop(n, 0.02);
        let through = PatchSpec {
            points: vec![Point3::ORIGIN],
            ..PatchSpec::default()
        };
        for (name, spec) in [
            ("plain", PatchSpec::default()),
            ("through a point", through),
        ] {
            match with_cx(|cx| patch_edges(&walls, &rim, &spec, cx)) {
                Err(e) => eprintln!("{n} cusps, {name}: refused {e:?} (cusps {cusps:?})"),
                Ok(p) => {
                    let b = p.body.body();
                    let r = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
                    assert!(r.list.is_empty(), "{n} cusps, {name}: {r:?}");
                }
            }
        }
    }
}
