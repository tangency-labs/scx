// Written for solidcorex. Apache-2.0.
//! Six edges at one vertex, three concave and three convex, every one rounded (row `PF5933`,
//! the pin's convex N x N corner and its n-sided patch), against the closed form.
//!
//! A tower `(-5..5)^2 x 10..20` on an L of three squares `(-5..5)^2`, `(5..15) x (-5..5)`,
//! `(-5..5) x (5..15)`, all `0..10` high. At `V = (5, 5, 10)` six edges meet: the tower's
//! upright edge, each wing's top edge beside the other wing (convex), the tower's foot on each
//! wing and the wings' inner upright edge (concave). No face's corner at `V` is concave, so the
//! pin builds its convex N x N corner (`find_concave_edgeuses` finds none), its patch the
//! n-sided one of six sides. The body's volume is `100 * 10 * 3 + 100 * 10 = 4000`; near `V`
//! the solid is the point reflection through `V` of its complement (`H = 2 h`, wings and tower
//! of 10), so rounding all six with one radius `r < 5` adds as much as it removes: `4000`
//! exactly, as the pin builds it. That is the reflection's doing, not the patch's: any patch
//! through the same rims keeps it, so the patch's tangency to its rounds is asserted on its
//! own, along every join. `h = 15` (`H = 20`) is the control the reflection does not cancel:
//! only the concave run past the tower's reflection, 10 long, survives, so
//! `V = 5000 + 10 * r^2 (1 - pi / 4)`, `5019.31416529423` at `r = 3`.
//!
//! Drafted (row `PF6121`): a piece's walls tilted in or out (the case lab's `taper_tower`,
//! `taper_wing_x`, `taper_wing_y`), each two rounds' rails on a face cross at different
//! distances along each round, so a round ends on a rib between its two crossings that is no
//! section of it: its arc carried along its axis, leaving each end along the other round's
//! rail, so the patch is tangent to both rounds at each crossing (the pin's ellipse rib does
//! not leave so). No closed form: each body is asserted sound under both proof modes with its
//! patch proved G1, each rib on its round ending on its rails, and the one-twist condition at
//! each crossing; the volume is reported against the pin's, not asserted.
//!
//! The patch is an interpolation over sections of six centres, built in no rolling pass:
//! the rolling ball's corner refuses it (`RollingBallWhy::Shape`), blend-wide and picked at
//! the vertex; the setback corner refuses it as mixed.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::rolling_corner::RollingBallWhy;
use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, CornerAt, CornerChoice, CornerError, CornerRoute, FillError,
    InsertError, SetBack, SetbackStyleWhy, Size, blend_with, classify, plan,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom, VertexId};
use scx_check::{Class, Contacts, Scope, Undecided};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_ssi::SsiError;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// `scx_make::G1_ANGLE`, 0.5 degrees: the patch's joins are proved within it.
const G1: f64 = 0.5 * core::f64::consts::PI / 180.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(pts: &[[f64; 2]], z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

/// The tower on its L of wings `h` high, the tower to 20.
fn tower(h: f64) -> Brep {
    let wings = prism(
        &[
            [-5.0, -5.0],
            [15.0, -5.0],
            [15.0, 5.0],
            [5.0, 5.0],
            [5.0, 15.0],
            [-5.0, 15.0],
        ],
        0.0,
        h,
    );
    let up = prism(
        &[[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]],
        h,
        20.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&wings, &up, BooleanOp::Union, &mut cx)
        .unwrap()
        .body
}

/// The six edges at `V = (5, 5, h)`, by their middles.
fn six(body: &Brep, h: f64) -> Vec<EdgeId> {
    let middles = [
        [5.0, 5.0, (h + 20.0) / 2.0],
        [10.0, 5.0, h],
        [5.0, 10.0, h],
        [5.0, 0.0, h],
        [0.0, 5.0, h],
        [5.0, 5.0, h / 2.0],
    ];
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                middles
                    .iter()
                    .any(|m| (p - Point3::new(m[0], m[1], m[2])).length() < 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 6, "{found:?}");
    found
}

fn asks(body: &Brep, h: f64, r: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges: six(body, h),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }]
}

fn vertex_at(body: &Brep, at: Point3) -> VertexId {
    body.vertices()
        .find(|v| (v.point() - at).length() < 1e-9)
        .unwrap()
        .id()
}

fn run(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Brep, InsertError> {
    run_in(body, asks, opts, Proofs::Prove)
}

fn run_in(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    run_as(body, asks, opts, Settings::new().with_proofs(proofs))
}

fn run_as(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    settings: Settings,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, opts, &mut cx).map(|b| b.done.body)
}

/// `b` is a solid with no Full finding, nothing undecided or unchecked, and keeps its
/// contract.
fn clean(b: &Brep) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert!(report.undecided.is_empty(), "{:?}", report.undecided);
    assert!(report.unchecked.is_empty(), "{:?}", report.unchecked);
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The largest angle between the normals of the two faces of edge `e` along it, at 33
/// points, each read on its face's surface at the use's pcurve.
fn crease(b: &Brep, e: EdgeId) -> f64 {
    let edge = b.edge(e).unwrap();
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        panic!("edge {e:?} is collapsed");
    };
    let n = 32;
    (0..=n)
        .map(|i| {
            let t = interval.min() + interval.length() * f64::from(i) / f64::from(n);
            let normals: Vec<Vec3> = edge
                .uses()
                .map(|u| {
                    let UseGeom::Pcurve { curve, .. } = u.geom() else {
                        panic!("edge {e:?} has a use with no pcurve");
                    };
                    u.face()
                        .surface()
                        .normal(curve.point(t), [Approach::Above; 2])
                        .unwrap()
                        .into()
                })
                .collect();
            let [a, b] = normals.as_slice() else {
                panic!("edge {e:?} is not between two faces");
            };
            fmath::atan2(a.cross(*b).length(), a.dot(*b).abs())
        })
        .fold(0.0, f64::max)
}

/// The largest crease of the patch: its joins to the rounds (outer) and between its own
/// faces (inner).
fn patch_creases(b: &Brep) -> [f64; 2] {
    let mut worst = [0.0_f64; 2];
    for e in b.edges() {
        let kinds: Vec<bool> = e
            .uses()
            .map(|u| matches!(u.face().surface(), Surface::Nurbs(_)))
            .collect();
        let k = match kinds.as_slice() {
            [true, true] => 1,
            [true, false] | [false, true] => 0,
            _ => continue,
        };
        worst[k] = worst[k].max(crease(b, e.id()));
    }
    worst
}

#[test]
fn six_rounds_at_one_vertex_keep_the_volume() {
    let body = tower(10.0);
    assert!((vol(&body) - 4000.0).abs() < 1e-7);
    for r in [1.0, 3.0] {
        let asks = asks(&body, 10.0, r);
        // the pin's convex N x N corner: no face's corner at V is concave
        let p = plan(
            &body,
            &asks,
            mm(1e-7),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let at_v = p.corners().iter().find(|c| c.blended().len() == 6).unwrap();
        assert_eq!(
            classify(&body, &p, &asks, at_v, &BlendOptions::default()),
            CornerRoute::ConvexNxN
        );
        let out = run(&body, &asks, &BlendOptions::default()).unwrap();
        clean(&out);
        // 12 planes, 6 cylinders, 6 patch faces: the pin's 24
        assert_eq!(out.faces().count(), 24, "r {r}");
        let v = vol(&out);
        assert!((v - 4000.0).abs() < 1e-7, "r {r}: {v}");
    }
}

#[test]
fn the_six_sided_patch_is_tangent_to_its_rounds_and_itself() {
    let body = tower(10.0);
    for r in [0.25, 3.0, 4.9] {
        let out = run(&body, &asks(&body, 10.0, r), &BlendOptions::default()).unwrap();
        let [outer, inner] = patch_creases(&out);
        assert!(
            outer < G1 && inner < G1,
            "r {r}: outer {outer}, inner {inner}"
        );
    }
}

#[test]
fn a_lower_pair_of_wings_is_the_closed_form_s() {
    let body = tower(15.0);
    let r = 3.0;
    let out = run(&body, &asks(&body, 15.0, r), &BlendOptions::default()).unwrap();
    clean(&out);
    assert_eq!(out.faces().count(), 24);
    let want = 5000.0 + 10.0 * r * r * (1.0 - core::f64::consts::FRAC_PI_4);
    let v = vol(&out);
    assert!((v - want).abs() < 1e-7, "{v} against {want}");
}

#[test]
fn no_ball_rolls_the_six_sided_corner_and_no_setback_takes_it() {
    let body = tower(10.0);
    let asks = asks(&body, 10.0, 3.0);
    let v = vertex_at(&body, Point3::new(5.0, 5.0, 10.0));
    let style = |corner| BlendOptions {
        corner,
        ..BlendOptions::default()
    };
    let picked = |corner| BlendOptions {
        corner_at: vec![CornerAt { vertex: v, corner }],
        ..BlendOptions::default()
    };
    for opts in [
        style(CornerChoice::RollingBall),
        picked(CornerChoice::RollingBall),
    ] {
        match run(&body, &asks, &opts) {
            Err(InsertError::Fill {
                vertex,
                cause: FillError::RollingBall { why, .. },
            }) => {
                assert_eq!(vertex, v);
                assert_eq!(why, RollingBallWhy::Shape);
            }
            other => panic!("{other:?}"),
        }
    }
    for opts in [style(CornerChoice::Setback), picked(CornerChoice::Setback)] {
        match run(&body, &asks, &opts) {
            Err(InsertError::Fill {
                vertex,
                cause: FillError::Setback { why, .. },
            }) => {
                assert_eq!(vertex, v);
                assert_eq!(why, SetbackStyleWhy::Mixed);
            }
            other => panic!("{other:?}"),
        }
    }
}

/// A setback asked along any one round of the six-edge corner, whose rounds end at their
/// rails' crossings, is refused naming the corner (row `PF5803`): of the corners of both
/// convexities only the crossing of two convex ridges takes one (row `PF5994`).
#[test]
fn a_setback_asked_at_the_six_sided_corner_is_refused() {
    let body = tower(10.0);
    let asks = asks(&body, 10.0, 1.0);
    let v = vertex_at(&body, Point3::new(5.0, 5.0, 10.0));
    for edge in six(&body, 10.0) {
        let opts = BlendOptions {
            setbacks: vec![SetBack {
                edge,
                vertex: Some(v),
                distance: mm(2.0),
            }],
            ..BlendOptions::default()
        };
        match run(&body, &asks, &opts) {
            Err(InsertError::MixedSetback { vertex, .. }) => assert_eq!(vertex, v),
            other => panic!("{other:?}"),
        }
    }
}

/// The frustum on the rectangle about `c` of half sizes `half` along the unit `o[0]` and
/// `o[1]`, `len` long along `e = o[0] x o[1]`, its four walls drafted in by `deg` degrees
/// (out where negative): each wall's distance from the axis falls by `tan deg` per unit
/// along `e`, the case lab's `six_edge_vertex` walls.
fn frustum(c: Point3, o: [Vec3; 2], half: [f64; 2], len: f64, deg: f64) -> Brep {
    let e = o[0].cross(o[1]);
    let k = fmath::tan(deg.to_radians());
    let mut corners = Vec::with_capacity(8);
    for (l, shrink) in [(0.0, 0.0), (len, k * len)] {
        for (s0, s1) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
            corners.push(
                c + e * l + o[0] * (s0 * (half[0] - shrink)) + o[1] * (s1 * (half[1] - shrink)),
            );
        }
    }
    let rings = [
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
        [4, 5, 6, 7],
        [3, 2, 1, 0],
    ];
    scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

/// The case lab's `six_edge_vertex` at `h = 10`, `H = 20`, its tower and wings drafted by
/// `[tower, wing x, wing y]` degrees: the box `(-5..5)^2 x 0..10` and the three frustums on
/// its faces at `z = 10`, `x = 5` and `y = 5`.
fn drafted(deg: [f64; 3]) -> Brep {
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let core = frustum(Point3::new(0.0, 0.0, 0.0), [x, y], [5.0, 5.0], 10.0, 0.0);
    let tower = frustum(
        Point3::new(0.0, 0.0, 10.0),
        [x, y],
        [5.0, 5.0],
        10.0,
        deg[0],
    );
    let wing_x = frustum(Point3::new(5.0, 0.0, 5.0), [y, z], [5.0, 5.0], 10.0, deg[1]);
    let wing_y = frustum(Point3::new(0.0, 5.0, 5.0), [z, x], [5.0, 5.0], 10.0, deg[2]);
    union(&union(&union(&core, &tower), &wing_x), &wing_y)
}

/// The edges at `v`.
fn edges_at(body: &Brep, v: VertexId) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| e.ends().contains(&v))
        .map(scx_brep::Edge::id)
        .collect()
}

/// `b` is a solid with no Full finding and nothing undecided, and keeps its contract; under
/// Prove nothing is left unchecked either (a Sample build lists its sampled decisions there).
fn sound(b: &Brep, proofs: Proofs) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert!(report.undecided.is_empty(), "{:?}", report.undecided);
    if proofs == Proofs::Prove {
        assert!(report.unchecked.is_empty(), "{:?}", report.unchecked);
    }
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// The distance of `p` from the plane `s`, or `None` for another surface.
fn off_plane(s: &Surface, p: Point3) -> Option<f64> {
    let Surface::Plane(pl) = s else { return None };
    let f = pl.frame();
    Some((p - f.origin()).dot(f.z().as_vec()).abs())
}

/// One piece of a rib of a rounded body (an edge between a round's cylinder and the patch):
/// its curve's degree, its cylinder's axis and radius, and each end with its unit tangent
/// leaving the piece there, where that end is on one of the body's planes (a crossing).
struct RibPiece {
    /// How far its points spread along its axis (zero for a section).
    rise: f64,
    origin: Point3,
    axis: Vec3,
    r: f64,
    feet: Vec<(Point3, Vec3)>,
}

/// Every rib piece of `b`, each point of it (33 along it) asserted on its cylinder within
/// `tol`.
fn rib_pieces(b: &Brep, tol: f64) -> Vec<RibPiece> {
    let mut out = Vec::new();
    for e in b.edges() {
        let faces: Vec<&Surface> = e.uses().map(|u| u.face().surface()).collect();
        let ([Surface::Cylinder(cyl), Surface::Nurbs(_)]
        | [Surface::Nurbs(_), Surface::Cylinder(cyl)]) = faces.as_slice()
        else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a rib is collapsed");
        };
        let (f, r) = (cyl.frame(), cyl.radius().mm());
        let (o, z) = (f.origin(), f.z().as_vec());
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for i in 0..=32 {
            let p = curve.point(interval.min() + interval.length() * f64::from(i) / 32.0);
            let d = p - o;
            let gap = ((d - z * d.dot(z)).length() - r).abs();
            assert!(gap <= tol, "rib {:?} off its cylinder by {gap}", e.id());
            (lo, hi) = (lo.min(d.dot(z)), hi.max(d.dot(z)));
        }
        let mut feet = Vec::new();
        for (t, side, sign) in [
            (interval.min(), Approach::Above, 1.0),
            (interval.max(), Approach::Below, -1.0),
        ] {
            let p = curve.point(t);
            let planes = b
                .faces()
                .filter(|g| off_plane(g.surface(), p).is_some_and(|d| d <= tol))
                .count();
            if planes >= 1 {
                let dir: Vec3 = curve.tangent_dir(t, side).unwrap().into();
                feet.push((p, dir * sign));
            }
        }
        out.push(RibPiece {
            rise: hi - lo,
            origin: o,
            axis: z,
            r,
            feet,
        });
    }
    out
}

/// The shape operator of the cylinder of unit `axis` and radius `r` on the tangent `v`: its
/// part square to the axis over `r`.
fn shape(axis: Vec3, r: f64, v: Vec3) -> Vec3 {
    (v - axis * v.dot(axis)) * (1.0 / r)
}

/// Row `PF6121`: the six rounds of 3 at `V` on the body drafted by `deg`, built under
/// `proofs`, are a sound solid of `faces` faces (the pin's count) whose patch is proved G1 to its
/// rounds and itself (the fill refuses a patch not proved within `G1_ANGLE`,
/// `FillError::ConvexNxNNotG1`): each rib on its round's cylinder, some rising along it
/// (lifted), ending on a plane (on its rails, the round's feet), and at each of the six
/// crossings the two ribs meeting there satisfy the one-twist condition
/// `T_j . W_i(T_i) = s T_i . W_j(T_j)` a patch tangent to both rounds there needs (`W` each
/// cylinder's shape operator for its outward normal, `s` the normals' dot, `-1` where a
/// convex round meets a concave one), each leaving along the other round's axis. No volume
/// is asserted: there is no closed form, and the pin's patch (its ribs the ellipses through
/// the ends) is not this one and is creased against the rounds
/// (`bug:convex-nxn-patch-creased-at-its-rounds`); the case lab's points record both.
fn drafted_rounds_end_on_ribs_a_g1_patch_meets(deg: [f64; 3], proofs: Proofs, faces: usize) {
    let r = 3.0;
    let body = drafted(deg);
    let v = vertex_at(&body, Point3::new(5.0, 5.0, 10.0));
    let edges = edges_at(&body, v);
    assert_eq!(edges.len(), 6);
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let out = run_in(&body, &asks, &BlendOptions::default(), proofs).unwrap();
    sound(&out, proofs);
    assert_eq!(out.faces().count(), faces);
    let tol = out.resolution().approx().mm();
    let pieces = rib_pieces(&out, tol);
    assert!(pieces.iter().any(|p| p.rise > tol), "no rib is lifted");
    let feet: Vec<(Point3, Vec3, &RibPiece)> = pieces
        .iter()
        .flat_map(|p| p.feet.iter().map(move |&(x, t)| (x, t, p)))
        .collect();
    let normal = |p: &RibPiece, x: Point3| {
        let d = x - p.origin;
        (d - p.axis * d.dot(p.axis)) * (1.0 / p.r)
    };
    // six ribs, two feet each, every one at a crossing shared with another rib
    assert_eq!(feet.len(), 12);
    let mut pairs = std::collections::BTreeSet::new();
    for (i, &(x, ti, pi)) in feet.iter().enumerate() {
        let others: Vec<usize> = (0..feet.len())
            .filter(|&j| {
                let (y, _, p) = feet[j];
                (y - x).length() <= tol && !(p.axis == pi.axis && p.origin == pi.origin)
            })
            .collect();
        let &[j] = others.as_slice() else {
            panic!("the foot at {x:?} has the partners {others:?}");
        };
        pairs.insert([i.min(j), i.max(j)]);
        let (_, tj, pj) = feet[j];
        let along = ti.cross(pj.axis).length();
        assert!(along <= 1e-9, "a rib {along} off its partner's axis");
        let s = normal(pi, x).dot(normal(pj, x));
        assert!((s.abs() - 1.0).abs() <= 1e-9, "normals {s}");
        let lhs = tj.dot(shape(pi.axis, pi.r, ti));
        let rhs = s * ti.dot(shape(pj.axis, pj.r, tj));
        assert!((lhs - rhs).abs() <= 1e-9 / r, "twist {lhs} {rhs}");
    }
    // six pairs of twelve feet, no foot in two: each crossing its own
    assert_eq!(pairs.len(), 6, "{pairs:?}");
    let at: Vec<Point3> = pairs.iter().map(|p| feet[p[0]].0).collect();
    for (i, p) in at.iter().enumerate() {
        assert!(
            at[..i].iter().all(|q| p.distance(*q) > 0.1),
            "one crossing twice"
        );
    }
}

/// Brett's 12-21 report: the tower drafted in 10 degrees.
#[test]
fn a_tower_drafted_in_builds_sampled() {
    drafted_rounds_end_on_ribs_a_g1_patch_meets([10.0, 0.0, 0.0], Proofs::Sample, 26);
}

#[test]
fn a_tower_drafted_in_builds_proved() {
    drafted_rounds_end_on_ribs_a_g1_patch_meets([10.0, 0.0, 0.0], Proofs::Prove, 26);
}

#[test]
fn a_tower_drafted_out_builds() {
    drafted_rounds_end_on_ribs_a_g1_patch_meets([-5.0, 0.0, 0.0], Proofs::Prove, 26);
}

/// A wing drafted: other rounds of the six lifted than the tower's. The case lab runs every
/// piece drafted in and out.
#[test]
fn a_wing_drafted_in_builds() {
    drafted_rounds_end_on_ribs_a_g1_patch_meets([0.0, 5.0, 0.0], Proofs::Sample, 26);
}

/// Every piece drafted: every round of the six lifted, and the wings' round ends at its other
/// end on the plane through their lower edges (row `PF6385`), which both kernels build with
/// 33 faces.
#[test]
fn every_piece_drafted_builds() {
    drafted_rounds_end_on_ribs_a_g1_patch_meets([5.0, 5.0, 5.0], Proofs::Sample, 33);
}

#[test]
fn pieces_drafted_in_and_out_build() {
    drafted_rounds_end_on_ribs_a_g1_patch_meets([5.0, -5.0, 5.0], Proofs::Sample, 33);
}

/// The six edges at `V` of `body`, rounded 3, in one ask.
fn all_six(body: &Brep) -> [BlendAsk; 1] {
    let edges = edges_at(body, vertex_at(body, Point3::new(5.0, 5.0, 10.0)));
    assert_eq!(edges.len(), 6);
    [BlendAsk {
        edges,
        size: Size::Radius(mm(3.0)),
        section: Section::Circle,
    }]
}

/// Row `PF6552`: the body drafted by `deg` with every face its NURBS image rounds as the planes
/// do: a sound solid of the same faces and edges, its volume the plane body's. With geometry
/// promotion on the corner is put on its planes first, with it off it is solved on the nets
/// themselves; one body either way. The two bodies' ribs differ by the nets' fits, each held to
/// the approximation tolerance over the rounds and the patch, some 500 mm2.
fn the_twin_rounds_as_its_planes(deg: [f64; 3], proofs: Proofs) {
    let flat = drafted(deg);
    let want = run_in(&flat, &all_six(&flat), &BlendOptions::default(), proofs).unwrap();
    let twin = scx_bodyq::nurbs_twin(&flat, &[]).unwrap().body;
    let within = 500.0 * want.resolution().approx().mm();
    for off in [false, true] {
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(off);
        let got = run_as(&twin, &all_six(&twin), &BlendOptions::default(), settings).unwrap();
        sound(&got, proofs);
        assert_eq!(
            got.faces().count(),
            want.faces().count(),
            "promotion off {off}"
        );
        assert_eq!(
            got.edges().count(),
            want.edges().count(),
            "promotion off {off}"
        );
        let (a, b) = (vol(&got), vol(&want));
        println!(
            "{deg:?} {proofs:?} off {off}: {a} planes {b} gap {:e}",
            a - b
        );
        assert!((a - b).abs() <= within, "promotion off {off}: {a} {b}");
    }
}

#[test]
fn nets_untapered_round_as_their_planes() {
    the_twin_rounds_as_its_planes([0.0; 3], Proofs::Sample);
}

#[test]
fn nets_with_the_tower_drafted_in_round_as_their_planes() {
    the_twin_rounds_as_its_planes([10.0, 0.0, 0.0], Proofs::Sample);
}

#[test]
fn nets_with_the_tower_drafted_in_round_as_their_planes_proved() {
    the_twin_rounds_as_its_planes([10.0, 0.0, 0.0], Proofs::Prove);
}

#[test]
fn nets_with_the_tower_drafted_out_round_as_their_planes() {
    the_twin_rounds_as_its_planes([-5.0, 0.0, 0.0], Proofs::Sample);
}

#[test]
fn nets_with_a_wing_drafted_in_round_as_their_planes() {
    the_twin_rounds_as_its_planes([0.0, 5.0, 0.0], Proofs::Sample);
}

/// Row `PF8396`: the rounded body with a wing drafted in, as its NURBS image, chamfered along the
/// tower's foot on wing x's far side, as drawn and turned about a skew axis. The rounds end there
/// on ribs, whose pcurves put four round faces' uv boxes `3e-13` past a quarter arc, more than the
/// ulps of the parameter: the image of each had a knot span that long, with no normal of its own,
/// so the image was no sound solid and no chamfer on it was. The edges chamfered are two lines 7
/// long and the quarter arc `r = 3` between them, their faces square to each other: the chamfer
/// `d` takes a right triangle `d^2 / 2`, its centroid at `r + d / 3` along the arc, so it takes
/// `d^2 / 2 (14 + pi / 2 (r + d / 3))` by Pappus.
fn a_rounded_twin_is_chamfered(angle: f64) {
    let (r, d) = (3.0, 0.2267);
    let sharp = drafted([0.0, 0.0, 5.0]);
    let round = run_in(
        &sharp,
        &all_six(&sharp),
        &BlendOptions::default(),
        Proofs::Sample,
    )
    .unwrap();
    let k = r * core::f64::consts::FRAC_1_SQRT_2;
    let middles = [
        Point3::new(5.0, -5.0, 16.5),
        Point3::new(8.0 - k, -5.0, 13.0 - k),
        Point3::new(11.5, -5.0, 10.0),
    ];
    let edges: Vec<EdgeId> = round
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                middles.iter().any(|m| (p - *m).length() < 1e-6)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 3, "{edges:?}");
    let doc = Document::default();
    let turn =
        Affine::rotation(Point3::new(3.0, -2.0, 1.0), Vec3::new(1.0, 2.0, 3.0), angle).unwrap();
    let mut draft = round.edit();
    draft.transform(&turn, &doc).unwrap();
    let turned = draft.finish(&doc).unwrap().0;
    let twin = scx_bodyq::nurbs_twin(&turned, &[]).unwrap().body;
    for f in twin.faces() {
        let Surface::Nurbs(n) = f.surface() else {
            continue;
        };
        for axis in [ParamAxis::U, ParamAxis::V] {
            let at: Vec<f64> = n.knot_vector(axis).breakpoints().map(|(k, _)| k).collect();
            let whole = at[at.len() - 1] - at[0];
            for w in at.windows(2) {
                assert!(w[1] - w[0] > 1e-6 * whole, "{:?} {at:?}", f.id());
            }
        }
    }
    sound(&twin, Proofs::Sample);
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_geometry_promotion_disabled(true);
    let got = run_as(&twin, &[ask], &BlendOptions::default(), settings).unwrap();
    sound(&got, Proofs::Sample);
    assert_eq!(got.faces().count(), round.faces().count() + 3);
    let quarter = core::f64::consts::FRAC_PI_2;
    let takes = d * d / 2.0 * (14.0 + quarter * (r + d / 3.0));
    // the band is `d sqrt 2` wide and under 19 long, each net on it held to the approximation
    // tolerance
    let within = 19.0 * d * core::f64::consts::SQRT_2 * got.resolution().approx().mm();
    let (a, b) = (vol(&round) - vol(&got), takes);
    assert!((a - b).abs() <= within, "{a} {b}");
}

#[test]
fn a_rounded_twin_is_chamfered_as_drawn() {
    a_rounded_twin_is_chamfered(0.0);
}

#[test]
fn a_rounded_twin_is_chamfered_turned() {
    a_rounded_twin_is_chamfered(0.7);
}

/// `body`'s net twin with every whole rectangle at `V` bowed out of its plane, its four edges
/// kept, and what the bows add to the volume. Over the rectangle's `[0, 1]^2` the k-th bow is
/// `16 c_k s (1 - s) t (1 - t)` along the normal, a net of degree 2, `c_k = c (1 + 0.3 k)`: no two alike, so
/// no symmetry makes two sides of a corner agree. It adds `16 c_k A / 36` of its area `A`, out
/// of the material or into it. At `V`, a corner of the rectangle, its bend is all twist.
fn bowed(body: &Brep, c: f64, least: u8) -> (Brep, f64) {
    let v = vertex_at(body, Point3::new(5.0, 5.0, 10.0));
    let twin = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    let mut draft = twin.edit();
    let (mut any, mut added) = (0_u8, 0.0);
    for f in twin.faces() {
        let Surface::Nurbs(n) = f.surface() else {
            panic!("a face of the twin is no net");
        };
        let d = n.domain();
        // its trims run along its domain's ends, so its edges stay where they are
        let whole = f.uses().count() == 4
            && f.uses().all(|u| {
                let UseGeom::Pcurve { curve, interval } = u.geom() else {
                    panic!("a use has no pcurve");
                };
                [interval.min(), interval.max()].iter().all(|&t| {
                    let p = curve.point(t);
                    let at_end =
                        |x: f64, a: f64, b: f64| (x - a).abs().min((x - b).abs()) < 1e-9 * (b - a);
                    at_end(p.x, d.x_min(), d.x_max()) && at_end(p.y, d.y_min(), d.y_max())
                })
            });
        if !whole || !f.uses().any(|u| u.end().id() == v) {
            continue;
        }
        let at = |s: f64, t: f64| {
            let uv = Point2::new(
                d.x_min() + s * (d.x_max() - d.x_min()),
                d.y_min() + t * (d.y_max() - d.y_min()),
            );
            f.surface().point(uv)
        };
        let big = (at(0.5, 0.0) - at(0.0, 0.0)).cross(at(0.0, 0.5) - at(0.0, 0.0)) * 4.0;
        let area = big.length();
        let c = c * (1.0 + 0.3 * f64::from(any));
        any += 1;
        added += outward(f) * 16.0 * c * area / 36.0;
        let lift = big * (4.0 * c / area);
        let mut pts = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                // the plane's own points between its corners, for a quarter and half way
                let p = at(0.0, 0.0)
                    + (at(0.5, 0.0) - at(0.0, 0.0)) * f64::from(i)
                    + (at(0.0, 0.5) - at(0.0, 0.0)) * f64::from(j);
                let p = if i == 1 && j == 1 { p + lift } else { p };
                pts.push([p.x, p.y, p.z]);
            }
        }
        let knots = |a: f64, b: f64| scx_nurbs::KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap();
        let s = scx_nurbs_surface::NurbsSurface::new(
            knots(d.x_min(), d.x_max()),
            knots(d.y_min(), d.y_max()),
            scx_nurbs_surface::Net::new(3, 3, pts).unwrap(),
            None,
        )
        .unwrap();
        draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(s));
    }
    assert!(any >= least, "{any} faces bowed");
    (draft.finish(&Document::default()).unwrap().0, added)
}

/// `1` where a face's natural normal points out of the solid, `-1` where into it.
fn outward(f: scx_brep::Face<'_>) -> f64 {
    if f.shell(scx_brep::FaceSide::Front).region().is_solid() {
        -1.0
    } else {
        1.0
    }
}

/// The volume of `b` by quadrature of its definition, reading only its surfaces' points and
/// partials and its pcurves (none of `scx_mass`): the flux of `p / 3` through each face, `p`
/// from `V`; over the face's trims by Green's theorem, `g = p . (S_u x S_v) / 3` integrated in
/// `u` from the domain's start and that along the trims in `v`. Both are Gauss's rule of five
/// points over pieces cut at the knots and halved `cut` times.
fn flux(b: &Brep, cut: u32) -> f64 {
    let from = Point3::new(5.0, 5.0, 10.0);
    let gauss = |a: f64, b: f64, f: &dyn Fn(f64) -> f64| {
        let nodes = [
            (0.0, 128.0 / 225.0),
            (0.538_469_310_105_683, 0.478_628_670_499_366_5),
            (-0.538_469_310_105_683, 0.478_628_670_499_366_5),
            (0.906_179_845_938_664, 0.236_926_885_056_189_08),
            (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
        ];
        let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
        nodes.iter().map(|(x, w)| w * f(m + h * x)).sum::<f64>() * h
    };
    // the pieces of `[a, b]` (`a < b`) between the knots inside it, each in `n` parts
    let parts = |a: f64, b: f64, knots: &[f64], n: u32| -> Vec<[f64; 2]> {
        let mut at = vec![a, b];
        at.extend(knots.iter().copied().filter(|k| a < *k && *k < b));
        at.sort_by(f64::total_cmp);
        at.dedup();
        let step = |w: &[f64]| {
            let (a, h) = (w[0], (w[1] - w[0]) / f64::from(n));
            (0..n)
                .map(|i| [a + h * f64::from(i), a + h * f64::from(i + 1)])
                .collect::<Vec<_>>()
        };
        at.windows(2).flat_map(step).collect()
    };
    let mut total = 0.0;
    for f in b.faces() {
        let s = f.surface();
        let net = match s {
            Surface::Nurbs(n) => Some((**n).clone()),
            Surface::Procedural(p) => Some(p.net().clone()),
            _ => None,
        };
        let u_knots = net
            .as_ref()
            .map_or_else(Vec::new, |n| n.knots(ParamAxis::U).to_vec());
        let start = u_knots.first().copied().unwrap_or(0.0);
        let g = |u: f64, v: f64| {
            let j = s.jet::<1>(Point2::new(u, v), [Approach::Above; 2]);
            let n = j.get(1, 0).unwrap().cross(j.get(0, 1).unwrap());
            (j.point() - from.to_vec()).dot(n) / 3.0
        };
        let inner = |u: f64, v: f64| {
            let (a, b) = (start.min(u), start.max(u));
            let sum: f64 = parts(a, b, &u_knots, 1 << cut)
                .iter()
                .map(|&[a, b]| gauss(a, b, &|x| g(x, v)))
                .sum();
            if u < start { -sum } else { sum }
        };
        let mut around = 0.0;
        for u in f.uses() {
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                continue; // a collapsed side has no height
            };
            let knots = match curve {
                scx_curve::Curve2::Nurbs(n) => n.knots().to_vec(),
                _ => Vec::new(),
            };
            let along = |t: f64| {
                let j = curve.jet::<1>(t, Approach::Above);
                let [d] = j.d;
                if d.y == 0.0 {
                    0.0
                } else {
                    inner(j.point.x, j.point.y) * d.y
                }
            };
            let sum: f64 = parts(interval.min(), interval.max(), &knots, 1 << cut)
                .iter()
                .map(|&[a, b]| gauss(a, b, &along))
                .sum();
            around += if u.sense() == scx_num::frame::Sense::Forward {
                sum
            } else {
                -sum
            };
        }
        total += outward(f) * around;
    }
    total
}

/// Row `PF6552`, on faces no plane holds: the six rounds on walls [`bowed`] by `c`, where the
/// two rounds' twists at a crossing are a face's second form and not zero. The body is a solid
/// of the plane body's faces with no finding, and its volume is the quadrature's ([`flux`]),
/// which on the sharp body gives the closed form: the plane body's and what the bows add.
///
/// The rib is the round's own only at its ends, and deeper bows take it off the round between
/// them ([`a_rib_off_its_round_between_its_ends_is_refused_by_name`]).
fn bowed_walls_round(deg: [f64; 3], c: f64, proofs: Proofs) -> Brep {
    let flat = drafted(deg);
    let (body, added) = bowed(&flat, c, 3);
    let sharp = vol(&flat) + added;
    let read = flux(&body, 0);
    assert!((read - sharp).abs() <= 1e-8 * sharp, "{read} {sharp}");
    let settings = Settings::new().with_proofs(proofs);
    let got = run_as(&body, &all_six(&body), &BlendOptions::default(), settings).unwrap();
    let plain = run_in(
        &flat,
        &all_six(&flat),
        &BlendOptions::default(),
        Proofs::Sample,
    )
    .unwrap();
    assert_eq!(got.faces().count(), plain.faces().count());
    let (coarse, fine) = (flux(&got, 1), flux(&got, 2));
    let made = vol(&got);
    println!("{deg:?} bow {c} {proofs:?}: volume {made} flux {coarse} {fine}");
    assert!((made - fine).abs() <= 1e-6 * made, "{made} {fine} {coarse}");
    got
}

/// Nothing on these walls is left undecided.
#[test]
fn six_rounds_on_shallow_bowed_walls_build() {
    sound(
        &bowed_walls_round([0.0; 3], 0.002, Proofs::Sample),
        Proofs::Sample,
    );
}

/// Under a tower drafted 5 degrees the ribs run obliquely, and leave their rounds sooner: by
/// 1.3e-6 between their ends at this bow, and past the tolerance of 5e-6 at 0.005.
#[test]
fn six_rounds_on_bowed_walls_under_a_drafted_tower_build() {
    sound(
        &bowed_walls_round([5.0, 0.0, 0.0], 0.001, Proofs::Sample),
        Proofs::Sample,
    );
}

/// Deeper, the check may leave a round undecided against the wall it is tangent to, and only
/// where the two upright rounds end away from `V` (row `PF7127`): at most one pair within 0.2
/// of each end of a contact.
#[test]
fn six_rounds_on_bowed_walls_build() {
    sound_but_at_the_uprights_ends(&bowed_walls_round([0.0; 3], 0.02, Proofs::Sample));
}

/// The same six rounds proved (row `PF7126`), the sampled body's volume within the nets' fits.
/// Their ribs on the bowed end faces run past the rounds' ends, so each round must be run on
/// past its own (row `PF7460`); before, they were refused `RibNeedsGeneral`.
#[test]
fn six_rounds_on_bowed_walls_build_proved() {
    let proved = bowed_walls_round([0.0; 3], 0.02, Proofs::Prove);
    sound_but_at_the_uprights_ends(&proved);
    let sampled = bowed_walls_round([0.0; 3], 0.02, Proofs::Sample);
    let within = 500.0 * proved.resolution().approx().mm();
    let (p, s) = (vol(&proved), vol(&sampled));
    assert!((p - s).abs() < within, "{p} {s}");
}

fn sound_but_at_the_uprights_ends(got: &Brep) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(got, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    let ends = [Point3::new(5.0, 2.0, 20.0), Point3::new(5.0, 8.0, 0.0)];
    let mut seen = [0_u8; 2];
    for u in &report.undecided {
        let Undecided::SsiRefused {
            cause: SsiError::Unresolved { at, .. },
            ..
        } = u
        else {
            panic!("{u:?}");
        };
        let end = ends.iter().position(|e| e.distance(*at) <= 0.2);
        seen[end.unwrap_or_else(|| panic!("{u:?}"))] += 1;
    }
    assert!(seen.iter().all(|&n| n <= 1), "{:?}", report.undecided);
}

/// The distance of `c` from the surface `s`: the least at a point where the way to `c` is
/// square to both its partials, by Newton's method on those two from the nearest of a grid.
fn distance_to(s: &Surface, over: scx_num::extent2d::Extent2d, c: Point3) -> f64 {
    let at = |i: u32, j: u32| {
        let f = |a: f64, b: f64, k: u32| a + (b - a) * f64::from(k) / 16.0;
        Point2::new(
            f(over.x_min(), over.x_max(), i),
            f(over.y_min(), over.y_max(), j),
        )
    };
    let mut uv = (0..=16)
        .flat_map(|i| (0..=16).map(move |j| (i, j)))
        .map(|(i, j)| at(i, j))
        .min_by(|a, b| {
            let d = |q: &Point2| (s.point(*q) - c).length();
            d(a).total_cmp(&d(b))
        })
        .unwrap();
    let (hu, hv) = (
        1e-5 * (over.x_max() - over.x_min()),
        1e-5 * (over.y_max() - over.y_min()),
    );
    // half the square of the distance, its gradient and second differences
    let g = |u: f64, v: f64| {
        let w = s.point(Point2::new(u, v)) - c;
        0.5 * w.dot(w)
    };
    for _ in 0..20 {
        let (u, v) = (uv.x, uv.y);
        let (gu, gv) = (
            (g(u + hu, v) - g(u - hu, v)) / (2.0 * hu),
            (g(u, v + hv) - g(u, v - hv)) / (2.0 * hv),
        );
        let guu = (g(u + hu, v) - 2.0 * g(u, v) + g(u - hu, v)) / (hu * hu);
        let gvv = (g(u, v + hv) - 2.0 * g(u, v) + g(u, v - hv)) / (hv * hv);
        // the walls bow by a hundredth: the mixed partial is left to the iteration
        uv = Point2::new(u - gu / guu, v - gv / gvv);
    }
    (s.point(uv) - c).length()
}

/// Row `PF7126`: the one concave round of 3 along (5, 5, 10)-(5, -5, 10) of a box with a tower
/// on it and a wing beside it, the tower's wall and the wing's top bowed, certified and sampled.
/// Its rib on the end net at `y = 5` runs past the round's end. The body is a solid with no
/// finding, its volume the quadrature's, and its round the ball's: 3 in from each of its
/// points along the normal stands a centre 3 from the tower's wall and 3 from the wing's top.
#[test]
fn a_round_between_bowed_walls_whose_rib_runs_past_its_end_builds() {
    let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
    let core = frustum(Point3::ORIGIN, [x, y], [5.0, 5.0], 10.0, 0.0);
    let tower = frustum(Point3::new(0.0, 0.0, 10.0), [x, y], [5.0, 5.0], 10.0, 0.0);
    let wing = frustum(Point3::new(5.0, 0.0, 5.0), [y, z], [5.0, 5.0], 10.0, 0.0);
    let (body, _) = bowed(&union(&union(&core, &tower), &wing), 0.02, 2);
    let ends = [5.0, -5.0].map(|y| vertex_at(&body, Point3::new(5.0, y, 10.0)));
    let edge = edges_at(&body, ends[0])
        .into_iter()
        .find(|&e| body.edge(e).unwrap().ends().contains(&ends[1]))
        .unwrap();
    let walls: Vec<_> = body
        .edge(edge)
        .unwrap()
        .uses()
        .map(|u| {
            let Surface::Nurbs(n) = u.face().surface() else {
                panic!("a wall is no net");
            };
            (u.face().surface().clone(), n.domain())
        })
        .collect();
    assert_eq!(walls.len(), 2);
    let ask = [BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(3.0)),
        section: Section::Circle,
    }];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        let got = run_as(&body, &ask, &BlendOptions::default(), settings).unwrap();
        sound(&got, proofs);
        assert_eq!(got.faces().count(), body.faces().count() + 1, "{proofs:?}");
        let (made, read) = (vol(&got), flux(&got, 2));
        assert!(
            (made - read).abs() <= 1e-6 * made,
            "{proofs:?}: {made} {read}"
        );
        let new: Vec<_> = got
            .faces()
            .filter(|f| body.faces().all(|b| b.surface() != f.surface()))
            .collect();
        let [round] = new.as_slice() else {
            panic!("{proofs:?}: {} new faces", new.len());
        };
        // points round its trims, and between them
        let trims: Vec<Point2> = round
            .uses()
            .flat_map(|u| {
                let UseGeom::Pcurve { curve, interval } = u.geom() else {
                    panic!("a use has no pcurve");
                };
                let at = |k: u32| interval.min() + interval.length() * f64::from(k) / 6.0;
                (0..6).map(|k| curve.point(at(k))).collect::<Vec<_>>()
            })
            .collect();
        let mut worst = 0.0_f64;
        for (i, a) in trims.iter().enumerate() {
            for b in trims.iter().skip(i) {
                let uv = Point2::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
                let p = round.surface().point(uv);
                let n: Vec3 = round
                    .surface()
                    .normal(uv, [Approach::Above; 2])
                    .unwrap()
                    .into();
                // the ball is on the air's side, up and out of the corner
                let n = if n.x + n.z > 0.0 { n } else { -n };
                for (wall, over) in &walls {
                    let d = distance_to(wall, *over, p + n * 3.0);
                    worst = worst.max((d - 3.0).abs());
                }
            }
        }
        assert!(worst < 2e-5, "{proofs:?}: {worst}");
    }
}

/// The corner at `(5, 5, 10)` on walls [`bowed`] by `c` is refused as unsupported, and for a rib
/// off its round, named by an edge that was asked for.
fn a_rib_is_off_its_round(deg: [f64; 3], c: f64) {
    let (body, _) = bowed(&drafted(deg), c, 3);
    let v = vertex_at(&body, Point3::new(5.0, 5.0, 10.0));
    let asks = all_six(&body);
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let e = match run_as(&body, &asks, &BlendOptions::default(), settings) {
        Err(e) => e,
        Ok(b) => panic!("built {} faces", b.faces().count()),
    };
    assert_eq!(e.kind(), ErrorKind::Unsupported, "{e:?}");
    // the end faces are solved first where they lean, and ask for the corner themselves
    let e = match e {
        InsertError::EndFaces { cause, .. } => *cause,
        e => e,
    };
    let InsertError::CornerSolve {
        vertex,
        cause: CornerError::RibOffRound { edge },
        ..
    } = e
    else {
        panic!("{e:?}");
    };
    assert_eq!(vertex, v);
    assert!(asks[0].edges.contains(&edge), "{edge:?}");
}

/// Row `PF6552`: on walls bowed 0.05 a rib stands some 5.5e-6 off its round between its ends,
/// past the approximation tolerance of 5e-6, and the corner is refused for that rib by name.
/// A rib that lies on the round's net all along is row `PF7054`.
#[test]
fn a_rib_off_its_round_between_its_ends_is_refused_by_name() {
    a_rib_is_off_its_round([0.0; 3], 0.05);
}

/// Under a tower drafted 5 degrees a tenth of that bow is enough: 6.8e-6 off at 0.005.
#[test]
fn a_rib_off_its_round_under_a_drafted_tower_is_refused_by_name() {
    a_rib_is_off_its_round([5.0, 0.0, 0.0], 0.005);
}
