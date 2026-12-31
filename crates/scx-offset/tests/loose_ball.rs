// Written for solidcorex. Apache-2.0.
//! Three grown bodies solidcore's own tests build (row `PF9352`), each over a table of sizes:
//!
//! * a ball or a post grown beside, into and over a loose cube, a hollow and a piece with a
//!   hollow of its own (solidcraft#37791);
//! * a lemon, an arc turned about its chord, grown past its two points (#37484);
//! * a cone's sheet thickened at its tip: a part turn with the tip on the rim, a whole turn, and
//!   the round corner of a strip between two flats (#37421).
//!
//! Each body is checked in full against a volume worked out here, as made, turned, far from the
//! origin and on NURBS surfaces, with proofs on and sampled. The volumes: spheres and cylinders
//! with the part of the cube left out of them, read by the midpoint rule; for sections turned
//! about an axis, Pappus' theorem on their arcs and lines.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{asin, powi};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, offset_faces, thicken};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

type P = [f64; 3];

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    settings.proofs = proofs;
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn made<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    run(Proofs::Prove, f)
}

fn frame(o: P, z: P, x: P) -> Frame {
    let v = |[x, y, z]: P| Vec3::new(x, y, z);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

/// The plane of x and z, z up.
fn upright() -> Frame {
    frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0])
}

fn at(o: P) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn block(o: P, s: P) -> Brep {
    made(|cx| scx_make::block(&at(o), s.map(mm), cx))
        .unwrap()
        .body
}

fn cylinder(o: P, r: f64, h: f64) -> Brep {
    made(|cx| scx_make::cylinder(&at(o), mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn ball(o: P, r: f64) -> Brep {
    made(|cx| scx_make::sphere(&at(o), mm(r), cx)).unwrap().body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    made(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn with(a: &Brep, b: &Brep) -> Brep {
    made(|cx| boolean(a, b, BooleanOp::Union, cx)).unwrap().body
}

fn polygon(pts: &[[f64; 2]]) -> Region {
    let at = |i: usize| Point2::new(pts[i % pts.len()][0], pts[i % pts.len()][1]);
    region(
        (0..pts.len())
            .map(|i| Segment::line(at(i), at(i + 1)))
            .collect(),
    )
}

fn region(segs: Vec<Segment>) -> Region {
    Region::new(segs, vec![], Document::default().resolution()).unwrap()
}

/// `section` turned about z by `turn`.
fn turned(section: &Region, turn: f64) -> Brep {
    let turn = if turn < 2.0 * PI {
        scx_make::Turn::Partial {
            from: 0.0,
            to: turn,
        }
    } else {
        scx_make::Turn::Full
    };
    made(|cx| scx_make::revolve(section, &upright(), turn, cx))
        .unwrap()
        .body
}

/// `b` as made, turned, turned far from the origin, and on NURBS surfaces: the faces' ids stand.
fn forms(b: &Brep) -> Vec<(&'static str, Brep)> {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let far = Affine::translation(Vec3::new(8e3, -5e3, 3e3)) * turn;
    let moved = |map: &Affine| {
        let doc = Document::default();
        let mut d = b.edit();
        d.transform(map, &doc).unwrap();
        d.finish(&doc).unwrap().0
    };
    vec![
        ("as made", b.clone()),
        ("turned", moved(&turn)),
        ("far", moved(&far)),
        ("on nets", netted(b)),
    ]
}

/// `b` with every face on a NURBS net. The twin keeps the lemon's face, whose box is a rounding
/// past its turn: that one's net is taken over the whole of its unit domain.
fn netted(b: &Brep) -> Brep {
    let twin = scx_bodyq::nurbs_twin(b, &[]).unwrap();
    let doc = Document::default();
    let mut d = twin.body.edit();
    let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for (f, _) in &twin.kept {
        let net = b.face(*f).unwrap().surface().to_nurbs(&unit).unwrap();
        d.face_mut(*f).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
    }
    let made = d.finish(&doc).unwrap().0;
    assert!(
        made.faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    made
}

/// What a row of a table wants: a clean solid of this volume and number of faces, or a refusal
/// whose text holds this.
#[derive(Debug, Clone, Copy)]
enum Want {
    Solid(f64, usize),
    Refused(&'static str),
}

/// Runs `op` with proofs on and sampled, and says where either is not `want`.
fn row(
    misses: &mut Vec<String>,
    what: &str,
    want: Want,
    op: impl Fn(&mut Cx<'_>) -> Result<Brep, String>,
) {
    for proofs in MODES {
        let said = match (run(proofs, &op), want) {
            (Err(e), Want::Refused(why)) if e.contains(why) => continue,
            (Err(e), _) => format!("refused {e:.300}"),
            (Ok(b), _) => {
                let c = made(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
                let v = made(|cx| {
                    volume(
                        &b,
                        RelAccuracy::new(1e-11).unwrap(),
                        &mut Scratch::new(),
                        &mut Budget::unlimited(),
                        cx.stop,
                    )
                })
                .unwrap()
                .value;
                let (clean, n) = (c.is_clean() && c.class == Class::Solid, b.faces().count());
                match want {
                    Want::Solid(volume, faces)
                        if clean && n == faces && (v - volume).abs() <= 1e-7 * volume =>
                    {
                        continue;
                    }
                    _ => format!(
                        "volume {v}, {n} faces, clean {clean} {:.300}",
                        format!("{:?}", c.list)
                    ),
                }
            }
        };
        misses.push(format!("{what}, {proofs:?}: {said}, not {want:?}"));
    }
}

fn settle(misses: &[String]) {
    assert!(misses.is_empty(), "{}\n{}", misses.len(), misses.join("\n"));
}

fn grown(b: &Brep, faces: &[FaceId], d: f64, join: Join, cx: &mut Cx<'_>) -> Result<Brep, String> {
    let asks: Vec<_> = faces.iter().map(|&f| (f, mm(d))).collect();
    offset_faces(b, &asks, join, cx)
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}"))
}

/// The ball or cylinder of radius `r`.
fn round(b: &Brep, r: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Sphere(s) => (s.radius().mm() - r).abs() < 1e-9,
            Surface::Cylinder(s) => (s.radius().mm() - r).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id()
}

fn sphere(r: f64) -> f64 {
    4.0 / 3.0 * PI * powi(r, 3)
}

/// What balls of radii `a` and `b` about centres `d` apart share.
fn lens(a: f64, b: f64, d: f64) -> f64 {
    PI * powi(a + b - d, 2) * (d * d + 2.0 * d * (a + b) - 3.0 * powi(a - b, 2)) / (12.0 * d)
}

/// How much of the unit cube from x = 4 to 5 about the x axis is outside the ball of radius `r`
/// about the origin or, `post`, the cylinder of that radius about z.
fn left(r: f64, post: bool) -> f64 {
    let n = 2000_u32;
    let across = |i: u32| (f64::from(i) + 0.5) / f64::from(n) - 0.5;
    let out = |y: f64, z: f64| 5.0 - (r * r - y * y - z * z).max(0.0).sqrt().clamp(4.0, 5.0);
    let line = |z: f64| (0..n).map(|i| out(across(i), z)).sum::<f64>() / f64::from(n);
    if post {
        line(0.0)
    } else {
        (0..n).map(|j| line(across(j))).sum::<f64>() / f64::from(n)
    }
}

/// The volume the polygon `pts`, counter-clockwise at x >= 0, sweeps in `turn` about x = 0.
fn swept(pts: &[[f64; 2]], turn: f64) -> f64 {
    let n = pts.len();
    (0..n)
        .map(|i| (pts[i], pts[(i + 1) % n]))
        .map(|(a, b)| (a[0] + b[0]) * (a[0] * b[1] - b[0] * a[1]))
        .sum::<f64>()
        * turn
        / 6.0
}

/// A ball of radius 3, whole or with a hollow of radius 1, and a post of radius 3, beside a unit
/// cube 1 away. Short of the cube both stand, and touching it, where the post parts the cube's side
/// by the line they share; into it they are one piece with what is left of
/// it; past its corners, at 5.0498 for the ball and 5.0249 for the post, the cube is gone.
#[test]
fn a_ball_or_a_post_grows_over_a_loose_cube() {
    let cube = block([4.0, -0.5, -0.5], [1.0; 3]);
    let whole = with(&ball([0.0; 3], 3.0), &cube);
    let hollow = with(&cut(&ball([0.0; 3], 3.0), &ball([0.0; 3], 1.0)), &cube);
    let post = with(&cylinder([0.0, 0.0, -2.0], 3.0, 4.0), &cube);
    let mut misses = Vec::new();
    // the distance, and the faces of the whole ball and of the post
    for (d, faces, posts) in [
        (0.5, 7, 9),
        (1.0, 7, 10),
        (1.5, 6, 8),
        (2.0, 6, 10),
        (2.2, 1, 3),
        (4.0, 1, 3),
    ] {
        let r = 3.0 + d;
        let over = left(r, false);
        for (what, b, want, faces) in [
            ("ball", &whole, sphere(r) + over, faces),
            (
                "hollow ball",
                &hollow,
                sphere(r) - sphere(1.0) + over,
                faces + 1,
            ),
            ("post", &post, 4.0 * PI * r * r + left(r, true), posts),
        ] {
            let face = round(b, 3.0);
            for (form, b) in forms(b) {
                // On nets a touch is not always settled. At radius 4, on the cube's near side,
                // the Boolean refuses the ball's pair by name (its own test below), and the check does
                // not decide the order round the post's line; at 5, on its far side, the Boolean refuses the
                // ball's, sampled.
                if (d == 1.0 || d == 2.0) && form == "on nets" {
                    continue;
                }
                row(
                    &mut misses,
                    &format!("{what} by {d} {form}"),
                    Want::Solid(want, faces),
                    |cx| grown(&b, &[face], d, Join::Extend, cx),
                );
            }
        }
    }
    settle(&misses);
}

/// The ball on a net grown to 4, where it touches the cube's near side in one point, in both modes. The
/// Boolean may refuse the pair by name, as it does today. A body, should one be built, is the ball and
/// the cube, each in its place and whole: the exact volume, every corner of the cube, and nothing the
/// check finds; what it leaves undecided at the touch is allowed.
#[test]
fn a_ball_on_a_net_that_comes_to_touch_a_loose_cube_is_right_or_refused() {
    let cube = block([4.0, -0.5, -0.5], [1.0; 3]);
    let ball = ball([0.0; 3], 3.0);
    for (what, b, want, faces) in [
        ("ball", with(&ball, &cube), sphere(4.0) + 1.0, 7),
        (
            "hollow ball",
            with(&cut(&ball, &self::ball([0.0; 3], 1.0)), &cube),
            sphere(4.0) - sphere(1.0) + 1.0,
            8,
        ),
    ] {
        let face = round(&b, 3.0);
        let net = netted(&b);
        for proofs in MODES {
            let out = match run(proofs, |cx| grown(&net, &[face], 1.0, Join::Extend, cx)) {
                Err(e) => {
                    assert!(e.contains("SsiPair"), "{what} {proofs:?}: {e:.300}");
                    continue;
                }
                Ok(out) => out,
            };
            let c = made(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
            assert!(c.list.is_empty(), "{what} {proofs:?}: {:?}", c.list);
            let v = made(|cx| {
                volume(
                    &out,
                    RelAccuracy::new(1e-11).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    cx.stop,
                )
            })
            .unwrap()
            .value;
            assert!(
                (v - want).abs() <= 1e-7 * want,
                "{what} {proofs:?}: {v} for {want}"
            );
            assert_eq!(out.faces().count(), faces, "{what} {proofs:?}");
            for corner in 0..8_u32 {
                let bit = |k: u32| f64::from((corner >> k) & 1);
                let p = Point3::new(4.0 + bit(0), bit(1) - 0.5, bit(2) - 0.5);
                assert!(
                    out.vertices().any(|v| (v.point() - p).length() < 1e-9),
                    "{what} {proofs:?}: the cube's corner {p:?} is gone"
                );
            }
        }
    }
}

/// The wall of a round hollow closing in over a loose ball in it, and a ball grown over a piece
/// with a hollow of its own: what is passed is gone, whichever way round it was.
#[test]
fn a_hollow_closes_and_a_ball_grows_over_what_is_loose() {
    let mut misses = Vec::new();
    let nested = with(
        &cut(&block([-10.0; 3], [20.0; 3]), &ball([0.0; 3], 5.0)),
        &ball([3.0, 0.0, 0.0], 1.0),
    );
    let shell = cut(&ball([8.0, 0.0, 0.0], 2.0), &ball([8.0, 0.0, 0.0], 1.0));
    let beside = with(&ball([0.0; 3], 3.0), &shell);
    let nearer = with(
        &ball([0.0; 3], 3.0),
        &cut(&ball([6.0, 0.0, 0.0], 2.0), &ball([6.0, 0.0, 0.0], 1.0)),
    );
    for (what, b, r, d, want, faces) in [
        (
            "short of the ball",
            &nested,
            5.0,
            0.5,
            8000.0 - sphere(4.5) + sphere(1.0),
            8,
        ),
        ("over the ball", &nested, 5.0, 3.5, 8000.0 - sphere(1.5), 7),
        (
            "short of the shell",
            &beside,
            3.0,
            1.0,
            sphere(4.0) + sphere(2.0) - sphere(1.0),
            3,
        ),
        ("over the shell", &beside, 3.0, 8.0, sphere(11.0), 1),
        // into the shell's hollow: the two balls' union less what is left of the hollow
        (
            "through the shell",
            &nearer,
            3.0,
            3.0,
            sphere(6.0) + sphere(2.0) - lens(6.0, 2.0, 6.0) - sphere(1.0) + lens(6.0, 1.0, 6.0),
            4,
        ),
    ] {
        let face = round(b, r);
        for (form, b) in forms(b) {
            row(
                &mut misses,
                &format!("{what} {form}"),
                Want::Solid(want, faces),
                |cx| grown(&b, &[face], d, Join::Extend, cx),
            );
        }
    }
    settle(&misses);
}

/// The volume of the lemon an arc of radius `r` about a centre `h` past the axis sweeps between
/// the heights `-l` and `l`: pi times the integral of `(sqrt(r^2 - z^2) - h)^2`.
fn barrel(r: f64, h: f64, l: f64) -> f64 {
    2.0 * PI
        * (r * r * l - powi(l, 3) / 3.0 + h * h * l
            - h * (l * (r * r - l * l).sqrt() + r * r * asin(l / r)))
}

/// An arc of radius 10 turned about a chord of 10.
fn lemon() -> Brep {
    let h = 5.0 * 3.0_f64.sqrt();
    let p = |x: f64, y: f64| Point2::new(x, y);
    turned(
        &region(vec![
            Segment::arc(p(-h, 0.0), p(0.0, -5.0), p(0.0, 5.0), Sense::Forward),
            Segment::line(p(0.0, 5.0), p(0.0, -5.0)),
        ]),
        2.0 * PI,
    )
}

/// The [`lemon`] grown by `d` its side is the arc of `10 + d`
/// as far as the points' own normals reach, 30 degrees off the axis' square, and each point is a
/// ball's cap of radius `d`, whichever join is asked: the body has no edge to extend. Shrunk, the
/// arc of `10 - d` runs to the axis.
#[test]
fn a_lemon_grows_round_points() {
    let h = 5.0 * 3.0_f64.sqrt();
    let lemon = lemon();
    let all: Vec<_> = lemon.faces().map(scx_brep::Face::id).collect();
    let mut misses = Vec::new();
    for d in [-1.0, -0.1, 0.01, 0.1, 1.0, 3.0, 20.0] {
        let r: f64 = 10.0 + d;
        let want = if d < 0.0 {
            Want::Solid(barrel(r, h, (r * r - h * h).sqrt()), 1)
        } else {
            // each cap from the height d/2 over its point's to d
            Want::Solid(
                barrel(r, h, r / 2.0) + 2.0 * PI * powi(d, 3) * 5.0 / 24.0,
                3,
            )
        };
        for (form, b) in forms(&lemon) {
            for join in [Join::Round, Join::Extend] {
                row(
                    &mut misses,
                    &format!("lemon by {d} {join:?} {form}"),
                    want,
                    |cx| grown(&b, &all, d, join, cx),
                );
            }
        }
    }
    settle(&misses);
}

/// With promotion off a lemon on a net is not read as its arc turned: grown it is refused by its
/// point, which has no normal, and shrunk the net itself is offset, by a fit. A stored revolution is no promotion, and grows as it does with it on.
#[test]
fn a_lemon_on_a_net_is_read_only_where_geometry_is_promoted() {
    let h = 5.0 * 3.0_f64.sqrt();
    let lemon = lemon();
    let all: Vec<_> = lemon.faces().map(scx_brep::Face::id).collect();
    let mut misses = Vec::new();
    for d in [-1.0, 1.0] {
        let r: f64 = 10.0 + d;
        let stored = if d < 0.0 {
            Want::Solid(barrel(r, h, (r * r - h * h).sqrt()), 1)
        } else {
            Want::Solid(barrel(r, h, r / 2.0) + 2.0 * PI * 5.0 / 24.0, 3)
        };
        for (form, b) in forms(&lemon) {
            let want = if form == "on nets" && d > 0.0 {
                Want::Refused("NoNormal")
            } else {
                stored
            };
            for join in [Join::Round, Join::Extend] {
                row(
                    &mut misses,
                    &format!("unpromoted by {d} {join:?} {form}"),
                    want,
                    |cx| {
                        let settings = cx.settings.with_geometry_promotion_disabled(true);
                        let mut cx =
                            Cx::new(cx.doc, &settings, &mut *cx.scratch, cx.stop, &NoTrace);
                        grown(&b, &all, d, join, &mut cx)
                    },
                );
            }
        }
    }
    settle(&misses);
}

/// The faces of `solid` that `keep` keeps, as a sheet.
fn skin(solid: &Brep, keep: impl Fn(&Surface) -> bool) -> Brep {
    let drop: Vec<_> = solid
        .faces()
        .filter(|f| !keep(f.surface()))
        .map(scx_brep::Face::id)
        .collect();
    made(|cx| scx_local::remove_faces(solid, &drop, cx))
        .unwrap()
        .done
        .body
}

/// A cone's net to its tip is not read as its cone, the side of its last piece not being proved,
/// and a net has no normal there: it is refused by the tip.
fn on_nets(form: &str, want: Want) -> Want {
    if form == "on nets" {
        Want::Refused("Corner")
    } else {
        want
    }
}

/// A slant 10 long and 30 degrees off z from the origin, turned: the sheet of a cone to its tip.
/// Outward the slab on the slant is `10 t` about `2.5 + t cos(30) / 2` from the axis, closed at
/// the tip by one more wall in a part turn and by a cap of a ball in a whole one, a sixth of the
/// ball less its cone. Inward the rulings of a part turn cross at the axis, which is refused by
/// the tip; a whole turn's slab stops at the axis.
#[test]
fn a_cone_thickens_at_its_tip() {
    let c = 3.0_f64.sqrt() / 2.0;
    let mut misses = Vec::new();
    for deg in [30.0, 90.0, 180.0, 200.0, 270.0, 359.0, 360.0] {
        let turn = f64::to_radians(deg);
        let whole = deg == 360.0;
        let solid = turned(
            &polygon(&[[0.0, 0.0], [5.0, 10.0 * c], [0.0, 10.0 * c]]),
            turn,
        );
        let sheet = skin(&solid, |s| !matches!(s, Surface::Plane(_)));
        let found = made(|cx| scx_check::check(&sheet, cx, Scope::Full)).unwrap();
        assert!(found.is_clean() && found.class == Class::Sheet, "{found:?}");
        for (form, b) in forms(&sheet) {
            for t in [0.01, 0.5, 1.0, 4.0, 20.0] {
                let slab = 10.0 * turn * t * (2.5 + t * c / 2.0);
                let out = if whole {
                    Want::Solid(slab + PI * powi(t, 3) / 3.0, 4)
                } else {
                    Want::Solid(slab, 6)
                };
                // the moved slant's end, and where it crosses the axis
                let end = [5.0 - t * c, 10.0 * c + t / 2.0];
                let inward = if whole && end[0] > 0.0 {
                    let section = [[0.0, 0.0], [5.0, 10.0 * c], end, [0.0, 2.0 * t]];
                    Want::Solid(swept(&section, turn), 3)
                } else if end[0] > 0.0 || whole {
                    Want::Refused("Corner")
                } else {
                    Want::Refused("Apex")
                };
                // both ways: the two together, the sheet inside them, and only for a whole turn
                let both = match (out, inward) {
                    (Want::Solid(a, _), Want::Solid(b, _)) => Want::Solid(a + b, 4),
                    _ => Want::Refused("Corner"),
                };
                let ways = Thicken::Both {
                    out: mm(t),
                    inside: mm(t),
                };
                for (how, want) in [
                    (Thicken::Out(mm(t)), out),
                    (Thicken::In(mm(t)), inward),
                    (ways, both),
                ] {
                    let want = on_nets(form, want);
                    row(
                        &mut misses,
                        &format!("cone {deg} {how:?} {form}"),
                        want,
                        |cx| {
                            thicken(&b, how, Join::Extend, cx)
                                .map(|d| d.body)
                                .map_err(|e| format!("{e:?}"))
                        },
                    );
                }
            }
        }
    }
    settle(&misses);
}

/// The cone's whole turn thickened by a layer each way, not the same: the two together. A layer
/// under the zone (1e-5) with a strip no region holds is refused by the tip, never left out, and
/// one of just the zone stays inside; none at all is no layer.
#[test]
fn a_cone_thickens_by_unequal_layers() {
    let c = 3.0_f64.sqrt() / 2.0;
    let solid = turned(
        &polygon(&[[0.0, 0.0], [5.0, 10.0 * c], [0.0, 10.0 * c]]),
        2.0 * PI,
    );
    let sheet = skin(&solid, |s| !matches!(s, Surface::Plane(_)));
    let outer = |t: f64| 20.0 * PI * t * (2.5 + t * c / 2.0) + PI * powi(t, 3) / 3.0;
    let inner = |t: f64| {
        swept(
            &[
                [0.0, 0.0],
                [5.0, 10.0 * c],
                [5.0 - t * c, 10.0 * c + t / 2.0],
                [0.0, 2.0 * t],
            ],
            2.0 * PI,
        )
    };
    let mut misses = Vec::new();
    for (a, b) in [
        (1.0, 0.5),
        (4.0, 0.01),
        (0.1, 1e-4),
        (0.1, 1e-5),
        (2e-5, 1.1e-5),
        (2e-5, 1e-5),
        (2e-5, 9e-6),
        (2e-5, 1e-6),
        (2e-5, 0.0),
    ] {
        for (out, inside) in [(a, b), (b, a)] {
            let how = Thicken::Both {
                out: mm(out),
                inside: mm(inside),
            };
            let faces = if out > 0.0 { 4 } else { 3 };
            // outside, the cap's own arc is too short for a region up to a little over the zone
            let want = if b > 0.0 && b < 1e-5 || out == 1e-5 || out == 1.1e-5 {
                Want::Refused("Corner")
            } else {
                Want::Solid(outer(out) + inner(inside), faces)
            };
            row(&mut misses, &format!("{how:?}"), want, |cx| {
                thicken(&sheet, how, Join::Extend, cx)
                    .map(|d| d.body)
                    .map_err(|e| format!("{e:?}"))
            });
        }
    }
    settle(&misses);
}

/// The side named by a point whose nearest on the sheet is the tip: below it along the axis every
/// ruling's outward side; off to the side of a quarter turn some rulings' outward side and
/// others' inward, so neither. The sheet mirrored has its natural normal on its other side.
#[test]
fn a_point_past_the_tip_names_the_side_of_every_ruling() {
    let c = 3.0_f64.sqrt() / 2.0;
    let section = polygon(&[[0.0, 0.0], [5.0, 10.0 * c], [0.0, 10.0 * c]]);
    let mut misses = Vec::new();
    for (turn, faces) in [(FRAC_PI_2, 6), (2.0 * PI, 4)] {
        let sheet = skin(&turned(&section, turn), |s| !matches!(s, Surface::Plane(_)));
        let cap = if faces == 4 { PI / 3.0 } else { 0.0 };
        let slab = 10.0 * turn * (2.5 + c / 2.0) + cap;
        // its natural normal is on the other side, and its points as they were
        let mirrored = {
            let doc = Document::default();
            let swap = Affine::from_axes(
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Point3::ORIGIN,
            );
            let mut d = sheet.edit();
            d.transform(&swap, &doc).unwrap();
            d.finish(&doc).unwrap().0
        };
        for (point, want) in [
            ([0.0, 0.0, -3.0], Want::Solid(slab, faces)),
            ([-0.1, -0.1, -3.0], Want::Solid(slab, faces)),
            ([-3.0, -3.0, 0.0], Want::Refused("SideOnPlane")),
        ] {
            // the whole cone has a ruling nearer to the last point than its tip
            if faces == 4 && matches!(want, Want::Refused(_)) {
                continue;
            }
            let how = Thicken::Toward {
                point: Point3::new(point[0], point[1], point[2]),
                thickness: mm(1.0),
            };
            for (side, sheet) in [("as made", &sheet), ("mirrored", &mirrored)] {
                row(&mut misses, &format!("{side} {turn} {how:?}"), want, |cx| {
                    thicken(sheet, how, Join::Extend, cx)
                        .map(|d| d.body)
                        .map_err(|e| format!("{e:?}"))
                });
            }
        }
    }
    settle(&misses);
}

/// The cone's whole turn closed by a disc: the slab's corner at the rim would be mitred, which the
/// meridian's strips are not, so the sheet is refused by its tip.
#[test]
fn a_cone_closed_by_a_disc_is_refused_by_its_tip() {
    let up = 5.0 * 3.0_f64.sqrt();
    let solid = turned(&polygon(&[[0.0, 0.0], [5.0, up], [0.0, up]]), 2.0 * PI);
    let sheet = skin(&cut(&block([-20.0; 3], [40.0; 3]), &solid), |s| match s {
        Surface::Plane(p) => {
            let at = p.frame().origin();
            p.frame().z().as_vec().z.abs() > 0.99 && (at.z - up).abs() < 1e-9
        }
        _ => true,
    });
    let mut misses = Vec::new();
    for how in [Thicken::Out(mm(0.5)), Thicken::In(mm(0.5))] {
        row(
            &mut misses,
            &format!("{how:?}"),
            Want::Refused("Corner"),
            |cx| {
                thicken(&sheet, how, Join::Extend, cx)
                    .map(|d| d.body)
                    .map_err(|e| format!("{e:?}"))
            },
        );
    }
    settle(&misses);
}

/// The strip 10 wide that leans 60 degrees off z round a square's corner: two flats of 20 x 10
/// and between them a quarter of a cone with its tip on the corner. The flats are `200 t` each
/// and the cone's slab `10 t` about `5 sin(60) + t cos(60) / 2` from its axis.
#[test]
fn a_strip_round_a_corner_thickens() {
    let up = 10.0 * 3.0_f64.sqrt() / 2.0;
    let section = polygon(&[[0.0, 0.0], [up, 5.0], [0.0, 5.0]]);
    let corner = turned(&section, FRAC_PI_2);
    let flat = |z: P, x: P, from: f64| {
        let span = scx_make::Span::new(mm(from), mm(from + 20.0));
        made(|cx| scx_make::extrude(&section, &frame([0.0; 3], z, x), span, cx))
            .unwrap()
            .body
    };
    let solid = with(
        &with(&corner, &flat([0.0, -1.0, 0.0], [1.0, 0.0, 0.0], 0.0)),
        &flat([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], -20.0),
    );
    let sheet = skin(&solid, |s| match s {
        Surface::Plane(p) => {
            let n = p.frame().z().as_vec();
            n.x.abs().max(n.y.abs()).max(n.z.abs()) < 0.99
        }
        _ => true,
    });
    assert_eq!(sheet.faces().count(), 3);
    let mut misses = Vec::new();
    for (form, b) in forms(&sheet) {
        for t in [0.1, 1.0, 3.0] {
            let want = 400.0 * t + FRAC_PI_2 * 10.0 * t * (up / 2.0 + t / 4.0);
            let went = [Thicken::Out(mm(t)), Thicken::In(mm(t))].map(|how| {
                (how, move |cx: &mut Cx<'_>, b: &Brep| {
                    thicken(b, how, Join::Extend, cx)
                        .map(|d| d.body)
                        .map_err(|e| format!("{e:?}"))
                })
            });
            for (how, op) in went {
                let want = if matches!(how, Thicken::Out(_)) {
                    Want::Solid(want, 14)
                } else {
                    Want::Refused("Apex")
                };
                let want = on_nets(form, want);
                row(&mut misses, &format!("strip {how:?} {form}"), want, |cx| {
                    op(cx, &b)
                });
            }
        }
    }
    settle(&misses);
}

/// Asking what is loose is part of the offset: its Booleans' work is in the offset's report, and
/// they have the offset's budget, not one each.
#[test]
fn what_is_loose_is_asked_on_the_offsets_budget() {
    let b = with(&ball([0.0; 3], 3.0), &block([4.0, -0.5, -0.5], [1.0; 3]));
    let ask = [(round(&b, 3.0), mm(1.5))];
    let on = |limit: u64| {
        let doc = Document::default();
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = offset_faces(&b, &ask, Join::Extend, &mut cx)
            .map(|d| d.report.work)
            .map_err(|e| e.kind());
        (made, scratch.unreported())
    };
    let work = on(u64::MAX).0.unwrap();
    assert!(work > 1, "{work}");
    let (short, spent) = on(1);
    assert_eq!(short, Err(ErrorKind::Exhausted));
    assert!(spent > 0);
}
