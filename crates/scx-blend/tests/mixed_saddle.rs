// Written for solidcorex. Apache-2.0.
//! Row `PF2160`: valence-3 corners of three plane rounds with one odd round (the pin's
//! `mixed_saddle_passes`, #26824 with 88f26488b8 and 7b734a1394) build in two passes, the odd
//! round first; the corner is then a torus of the pair's radius about the odd round's axis.
//! The pin's tests `mixed_valence3_saddle_torus_exact_volume` and
//! `same_convexity_valence3_unequal_radii_exact_corners`, against Pappus closed forms.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn boxed(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    prism(
        &[
            [lo[0], lo[1]],
            [hi[0], lo[1]],
            [hi[0], hi[1]],
            [lo[0], hi[1]],
        ],
        lo[2],
        hi[2],
    )
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn ask(e: EdgeId, r: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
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

/// The body passes scx's own Full check with no finding (undecided pairs pass with a
/// warning, as SolidCraft reads them).
fn assert_clean(b: &Brep, name: &str) {
    with_cx(|cx| {
        let r = scx_check::check(b, cx, Scope::Full).unwrap();
        assert_eq!(r.class, Class::Solid, "{name}");
        assert!(r.list.is_empty(), "{name}: {:?}", r.list);
    });
}

/// Faces, edges with a curve (a collapsed pole edge is not one of the pin's), vertices.
fn counts(b: &Brep) -> [usize; 3] {
    [
        b.faces().count(),
        b.edges()
            .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
            .count(),
        b.vertices().count(),
    ]
}

fn surfaces(b: &Brep, f: impl Fn(&Surface) -> bool) -> usize {
    b.faces().filter(|x| f(x.surface())).count()
}

fn rel(got: f64, want: f64) -> f64 {
    (got - want).abs() / want.abs()
}

fn built(body: &Brep, asks: &[BlendAsk], name: &str) -> Brep {
    with_cx(|cx| blend(body, asks, cx))
        .unwrap_or_else(|e| panic!("{name}: {e:?}"))
        .done
        .body
}

const L: f64 = 30.0;
const W: f64 = 12.0;
const BACK_X: f64 = 25.0;
const H: f64 = 10.0;
const R: f64 = 2.0;

fn v_notch(deg: f64) -> Brep {
    let t = (0.5 * deg).to_radians();
    let (ct, st) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
    let p1 = [-L * ct, L * st];
    let p2 = [-L * ct, -L * st];
    let q1 = [p1[0] + W * st, p1[1] + W * ct];
    let q2 = [p2[0] + W * st, p2[1] - W * ct];
    prism(
        &[p1, [0.0, 0.0], p2, q2, [BACK_X, q2[1]], [BACK_X, q1[1]], q1],
        0.0,
        H,
    )
}

fn deltas(deg: f64, big_r: f64) -> (f64, f64, f64) {
    let t = (0.5 * deg).to_radians();
    let alpha = PI - 2.0 * t;
    let cot = scx_num::fmath::cos(t) / scx_num::fmath::sin(t);
    let dv_vert = H * big_r * big_r * (cot - 0.5 * alpha);
    let dv_legs = 2.0 * (L - big_r * cot) * R * R * (1.0 - 0.25 * PI);
    let dv_saddle =
        alpha * (big_r * R * R * (1.0 - 0.25 * PI) + R * R * R * (5.0 / 6.0 - 0.25 * PI));
    (dv_vert, dv_legs, dv_saddle)
}

/// Concave V-notches across acute, right and obtuse wedges, either side of the fold
/// (`R_fold = r sin(theta) / (1 - sin(theta))`, 1.24 at 45 degrees): an exact torus, the
/// pin's counts and the Pappus volume.
#[test]
fn notch_corners_are_exact_tori() {
    for (deg, radii) in [
        (30.0, &[1.0, 2.0, 3.0][..]),
        (45.0, &[1.0, 1.5, 2.0, 3.0]),
        (60.0, &[1.0, 2.0, 3.0]),
        (90.0, &[1.0, 2.0, 5.0]),
        (120.0, &[2.0, 3.0]),
    ] {
        let t = (0.5_f64 * deg).to_radians();
        let (ct, st) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
        for &big_r in radii {
            let name = format!("notch {deg} R={big_r}");
            let b = v_notch(deg);
            let base = vol(&b);
            let e = [
                edge_at(&b, p(-0.5 * L * ct, 0.5 * L * st, H)),
                edge_at(&b, p(-0.5 * L * ct, -0.5 * L * st, H)),
                edge_at(&b, p(0.0, 0.0, 0.5 * H)),
            ];
            let out = built(&b, &[ask(e[0], R), ask(e[1], R), ask(e[2], big_r)], &name);
            assert_clean(&out, &name);
            assert_eq!(counts(&out), [13, 31, 20], "{name}");
            assert_eq!(
                surfaces(&out, |s| matches!(s, Surface::Torus(_))),
                1,
                "{name}"
            );
            let (a, l, s) = deltas(deg, big_r);
            let want = base + a - l - s;
            assert!(
                rel(vol(&out), want) < 1e-9,
                "{name}: {} vs {want}",
                vol(&out)
            );
        }
    }
}

fn boss(deg: f64) -> (Brep, [EdgeId; 3]) {
    let t = (0.5 * deg).to_radians();
    let (ct, st) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
    let plate = boxed([-20.0, -35.0, -5.0], [60.0, 35.0, 0.0]);
    let kite = prism(
        &[
            [0.0, 0.0],
            [L * ct, -L * st],
            [L / ct, 0.0],
            [L * ct, L * st],
        ],
        0.0,
        H,
    );
    let b = with_cx(|cx| boolean(&plate, &kite, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let e = [
        edge_at(&b, p(0.5 * L * ct, -0.5 * L * st, 0.0)),
        edge_at(&b, p(0.5 * L * ct, 0.5 * L * st, 0.0)),
        edge_at(&b, p(0.0, 0.0, 0.5 * H)),
    ];
    (b, e)
}

/// A kite boss on a plate (two concave floor rounds `r`, one convex upright `R`) past the
/// fold: the saddle passes give the exact torus where the one-pass corner patch was 2.6e-4
/// (45 degrees, R = 2), 4.4e-4 (R = 3) and 2.0e-6 (60 degrees, R = 2) off the Pappus volume.
#[test]
fn boss_corners_past_the_fold_are_exact_tori() {
    for (deg, big_r) in [(45.0_f64, 2.0_f64), (45.0, 3.0), (60.0, 2.0)] {
        let name = format!("boss {deg} R={big_r}");
        let (b, e) = boss(deg);
        let base = vol(&b);
        let out = built(&b, &[ask(e[0], R), ask(e[1], R), ask(e[2], big_r)], &name);
        assert_clean(&out, &name);
        assert_eq!(counts(&out), [15, 34, 22], "{name}");
        assert_eq!(
            surfaces(&out, |s| matches!(s, Surface::Torus(_))),
            1,
            "{name}"
        );
        let (a, l, s) = deltas(deg, big_r);
        let want = base - a + l + s;
        assert!(
            rel(vol(&out), want) < 1e-9,
            "{name}: {} vs {want}",
            vol(&out)
        );
    }
}

/// The boss below the fold (45 degrees, R = 1): both kernels keep the one pass, whose corner
/// face is the exact ring torus about the upright's axis (major `R + r`, minor `r`, row
/// `PF2253`) and meets the Pappus volume, as the pin's; the Coons fill of the same sides was
/// 4.1e-7 off it.
#[test]
fn boss_corner_below_the_fold_meets_pappus() {
    let (deg, big_r) = (45.0, 1.0);
    let (b, e) = boss(deg);
    let base = vol(&b);
    let out = built(
        &b,
        &[ask(e[0], R), ask(e[1], R), ask(e[2], big_r)],
        "boss below",
    );
    assert_clean(&out, "boss below");
    assert_eq!(counts(&out), [15, 34, 22]);
    assert_eq!(surfaces(&out, |s| matches!(s, Surface::Torus(_))), 1);
    let (a, l, s) = deltas(deg, big_r);
    let want = base - a + l + s;
    assert!(rel(vol(&out), want) < 1e-9, "{} vs {want}", vol(&out));
}

/// Same-convexity convex kites (top pair `r`, upright `R`) over the pin's wedges: `R > r` an
/// exact torus of major radius `R - r` (`[10, 22, 14]`, Pappus volume, no fitted face),
/// `R = r` the ball, `R < r` the tight corner bridged across the upright's arc (`[10, 21,
/// 13]`); the volume falls strictly as `R` grows.
#[test]
fn same_convexity_kite_corners() {
    let l = 40.0;
    for deg in [30.0_f64, 45.0, 60.0, 75.0, 90.0, 120.0, 150.0] {
        let t = (0.5 * deg).to_radians();
        let (ct, st) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
        let mut last = f64::INFINITY;
        for big_r in [0.5_f64, 1.0, 2.0, 3.0, 4.0] {
            let name = format!("kite {deg} R={big_r}");
            let b = prism(
                &[
                    [0.0, 0.0],
                    [l * ct, -l * st],
                    [l / ct, 0.0],
                    [l * ct, l * st],
                ],
                0.0,
                H,
            );
            let e = [
                edge_at(&b, p(0.5 * l * ct, -0.5 * l * st, H)),
                edge_at(&b, p(0.5 * l * ct, 0.5 * l * st, H)),
                edge_at(&b, p(0.0, 0.0, 0.5 * H)),
            ];
            let out = built(&b, &[ask(e[0], R), ask(e[1], R), ask(e[2], big_r)], &name);
            assert_clean(&out, &name);
            let v = vol(&out);
            assert!(v < last, "{name}: {v} not below {last}");
            last = v;
            if big_r > R {
                assert_eq!(counts(&out), [10, 22, 14], "{name}");
                assert_eq!(
                    surfaces(&out, |s| matches!(s, Surface::Nurbs(_))),
                    0,
                    "{name}"
                );
                let alpha = PI - 2.0 * t;
                let cot = ct / st;
                let want = H * l * l * scx_num::fmath::tan(t)
                    - H * big_r * big_r * (cot - 0.5 * alpha)
                    - 2.0 * (l - big_r * cot) * R * R * (1.0 - 0.25 * PI)
                    - alpha
                        * (big_r * R * R * (1.0 - 0.25 * PI)
                            - (R * R * R) * (5.0 / 6.0 - 0.25 * PI));
                assert!(rel(v, want) < 1e-9, "{name}: {v} vs {want}");
            } else {
                assert_eq!(counts(&out), [10, 21, 13], "{name}");
            }
        }
    }
}

/// The pin's kernel case: a cube corner rounded (2, 2, 3) is a 10-face body with an exact
/// torus corner (it was the 15-face setback fill, 1.3e-4 off).
#[test]
fn cube_corner_with_an_equal_pair_is_an_exact_torus() {
    let b = boxed([0.0, 0.0, 0.0], [20.0, 20.0, 20.0]);
    let e = [
        edge_at(&b, p(10.0, 20.0, 20.0)),
        edge_at(&b, p(20.0, 10.0, 20.0)),
        edge_at(&b, p(20.0, 20.0, 10.0)),
    ];
    let (r, big_r) = (2.0_f64, 3.0_f64);
    let out = built(&b, &[ask(e[0], r), ask(e[1], r), ask(e[2], big_r)], "cube");
    assert_clean(&out, "cube");
    assert_eq!(counts(&out), [10, 22, 14]);
    let sp = 1.0 - 0.25 * PI;
    let want = 8000.0
        - 20.0 * big_r * big_r * sp
        - 2.0 * (20.0 - big_r) * r * r * sp
        - 0.5 * PI * (big_r * r * r * sp - (r * r * r) * (5.0 / 6.0 - 0.25 * PI));
    assert!(rel(vol(&out), want) < 1e-9, "{} vs {want}", vol(&out));
}

/// All-concave pocket corners (floor pair `r`, upright `R` either side of it) build valid
/// solids with the pin's counts; the larger upright round adds more material.
#[test]
fn pocket_corners_build() {
    let mut vols = Vec::new();
    for (big_r, want) in [(1.0_f64, [15, 33, 21]), (3.0, [15, 34, 22])] {
        let name = format!("pocket R={big_r}");
        let outer = boxed([0.0, 0.0, 0.0], [50.0, 50.0, 20.0]);
        let cavity = boxed([10.0, 10.0, 8.0], [40.0, 40.0, 20.0]);
        let b = with_cx(|cx| boolean(&outer, &cavity, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let e = [
            edge_at(&b, p(25.0, 10.0, 8.0)),
            edge_at(&b, p(10.0, 25.0, 8.0)),
            edge_at(&b, p(10.0, 10.0, 14.0)),
        ];
        let out = built(&b, &[ask(e[0], R), ask(e[1], R), ask(e[2], big_r)], &name);
        assert_clean(&out, &name);
        assert_eq!(counts(&out), want, "{name}");
        vols.push(vol(&b) - vol(&out));
    }
    assert!(vols[1] < vols[0], "{vols:?}");
}

/// Row `PF2308`: a D-shaped upright (the cylinder of radius 8 about `z` cut by the plane
/// `x = 4`) on a plate as a boss (`pocket` false: the upright's top at `z = 10`), or cut
/// into a block as a pocket open at its top (`pocket` true). The edges: the two upright
/// edges where the flat wall meets the round one (`y > 0`, then `y < 0`), each a corner's
/// `K`; the arc where the round wall meets the top `T` (`A`, rounded as a torus about the
/// upright's axis); the flat wall's line on `T` (`B`).
fn d_shape(pocket: bool) -> (Brep, [EdgeId; 4]) {
    const RC: f64 = 8.0;
    const D: f64 = 4.0;
    let (z0, z1) = if pocket { (-5.0, 5.0) } else { (-1.0, 10.0) };
    let c = with_cx(|cx| {
        scx_make::cylinder(
            &Frame::new(
                p(0.0, 0.0, z0),
                scx_num::vector3d::Vec3::Z,
                scx_num::vector3d::Vec3::X,
            )
            .unwrap(),
            mm(RC),
            mm(z1 - z0),
            cx,
        )
    })
    .unwrap()
    .body;
    let half = boxed([-30.0, -30.0, z0 - 1.0], [D, 30.0, z1 + 1.0]);
    let d = with_cx(|cx| boolean(&c, &half, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    let b = if pocket {
        let blk = boxed([-20.0, -20.0, -10.0], [20.0, 20.0, 0.0]);
        with_cx(|cx| boolean(&blk, &d, BooleanOp::Subtract, cx))
    } else {
        let plate = boxed([-20.0, -20.0, -5.0], [20.0, 20.0, 0.0]);
        with_cx(|cx| boolean(&plate, &d, BooleanOp::Union, cx))
    }
    .unwrap()
    .body;
    let yk = (RC * RC - D * D).sqrt();
    let kz = if pocket { -2.5 } else { 5.0 };
    let e = [
        edge_at(&b, p(D, yk, kz)),
        edge_at(&b, p(D, -yk, kz)),
        edge_at(&b, p(-RC, 0.0, 0.0)),
        edge_at(&b, p(D, 0.0, 0.0)),
    ];
    (b, e)
}

/// Row `PF2308`: the D-shaped boss (`R` 1 and 0.5) and pocket (`R` 1) of `d_shape` with both
/// upright edges rounded `R` and the floor (or rim) arc and line rounded 2: each upright's
/// corner is a concave N x N corner whose `A` is a torus round (about the upright's axis, major 10) and
/// whose `B` is a cylinder. The ball rolling on `T` round `K` sweeps the ring torus about
/// `K`'s axis (major `R + 2`, minor 2), and the corner face is that torus, as the pin's: its
/// one-pass patch lies on it within 1e-12 (the pin's probe at ba1011fe0d). The pin's counts
/// and volumes (15 faces, 32 edges); the boss's corner was a Coons fill before this row.
#[test]
fn d_shape_corners_are_exact_tori() {
    for (pocket, big_r, pin) in [
        (false, 1.0, 9_659.140_579_378_962),
        (false, 0.5, 9_660.222_316_503_661),
        (true, 1.0, 15_148.999_088_720_999),
    ] {
        let name = format!("d-shape pocket {pocket} R={big_r}");
        let (b, e) = d_shape(pocket);
        let asks = [
            ask(e[0], big_r),
            ask(e[1], big_r),
            ask(e[2], R),
            ask(e[3], R),
        ];
        let out = built(&b, &asks, &name);
        assert_clean(&out, &name);
        assert_eq!(counts(&out)[..2], [15, 32], "{name}");
        // the floor arc's round and the two ring corners, each about its upright's axis
        let corners: Vec<_> = out
            .faces()
            .filter_map(|f| match f.surface() {
                Surface::Torus(t) if (t.major().mm() - (big_r + R)).abs() < 1e-12 => Some(*t),
                _ => None,
            })
            .collect();
        assert_eq!(corners.len(), 2, "{name}");
        let yk = ((8.0 - big_r) * (8.0 - big_r) - (4.0 - big_r) * (4.0 - big_r)).sqrt();
        for t in &corners {
            let o = t.frame().origin();
            let want = p(4.0 - big_r, yk.copysign(o.y), if pocket { -R } else { R });
            assert!((o - want).length() < 1e-9, "{name}: {o:?}");
            assert!((t.minor().mm() - R).abs() < 1e-12, "{name}");
            assert!(
                t.frame()
                    .z()
                    .as_vec()
                    .cross(scx_num::vector3d::Vec3::Z)
                    .length()
                    < 1e-12
            );
        }
        assert!(rel(vol(&out), pin) < 1e-9, "{name}: {} vs {pin}", vol(&out));
    }
}
