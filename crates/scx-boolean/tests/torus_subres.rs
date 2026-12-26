// Written for solidcorex. Apache-2.0.
//! PF3553: a torus and a block overlapping under the resolution at a touch on the tube's
//! outside (Brett 12-12: thinner-than-resolution geometry is gone, never refused; leftovers
//! touching at an edge or a vertex build and warn), and a ball whose seam runs within the
//! resolution of a block's rim edge.
//!
//! - Union, the touch inside the block's face (at the torus's seam vertex, on its seam at 60
//!   degrees round the tube, and on its outer equator at 60 degrees round the axis): two
//!   solids meeting at the touch, Full clean, the neck named `FeatureRemoved` (collapsed) and
//!   recorded with a bound holding the volume's distance from the truth (the lens's closed
//!   form `pi d^2 sqrt(R1 R2)` by the principal radii). Main refused the seam cases
//!   `NonManifold` in place (the general path's touch `2e-4` off the deepest point), and
//!   built them silently or refused turned.
//! - Subtraction of the same, and of a block whose rim edge runs by the touch: one solid,
//!   Full clean, the dimple under the resolution left out (volume the torus's within the
//!   lens). Main refused the rim ones `Defect(Build)` in place.
//! - Union, the touch on or by the block's rim edge: refused by name (`ThinnerThanResolution`,
//!   PF3939's clipped neck), not built with Full findings.
//! - The block's side parted by a seam beside the touch: as the whole side (PF8415, PF8416).
//! - Subtraction and intersection, the touch on the block's face or clipped off it with the
//!   lens reaching across its rim: the lens left out is named `FeatureRemoved` (`Closed`, the
//!   dimple filled; `Opened`, the lens dropped) and recorded; a face beside the lens, nothing.
//! - A ball less a block whose rim edge dips under the resolution into the ball 3e-6 from its
//!   seam: built, Full clean (main: `imprint_piece` in every frame).
//!
//! Each in place, turned about (1, 2, 3) by 0.7 and moved far off.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_check::{Contacts, Finding, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, sphere, torus};

const BIG: f64 = 4.0;
const SMALL: f64 = 1.5;
const BALL: f64 = 2.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A rigid placement: turned about the unit `axis` by `angle`, then moved by `to`.
#[derive(Clone, Copy)]
struct Place {
    name: &'static str,
    axis: Vec3,
    angle: f64,
    to: Vec3,
}

impl Place {
    fn v(&self, v: Vec3) -> Vec3 {
        let (s, c) = (self.angle.sin(), self.angle.cos());
        let u = self.axis;
        v * c + u.cross(v) * s + u * (u.dot(v) * (1.0 - c))
    }

    fn p(&self, p: Point3) -> Point3 {
        Point3::new(0.0, 0.0, 0.0) + self.v(p - Point3::new(0.0, 0.0, 0.0)) + self.to
    }

    fn frame(&self, o: Point3, z: Vec3, x: Vec3) -> Frame {
        Frame::new(self.p(o), self.v(z), self.v(x)).unwrap()
    }
}

fn places() -> [Place; 3] {
    let axis = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap().as_vec();
    let zero = Vec3::new(0.0, 0.0, 0.0);
    [
        Place {
            name: "world",
            axis: Vec3::new(0.0, 0.0, 1.0),
            angle: 0.0,
            to: zero,
        },
        Place {
            name: "turned",
            axis,
            angle: 0.7,
            to: zero,
        },
        Place {
            name: "far",
            axis,
            angle: 0.7,
            to: Vec3::new(1234.5, -876.25, 432.125),
        },
    ]
}

fn ring(pl: &Place, doc: Document) -> Brep {
    let f = pl.frame(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    torus(&f, mm(BIG), mm(SMALL), &doc).unwrap().body
}

/// A block `w` square and 1 deep, its face of normal `-n` centred on `p` moved by `e` along
/// `n` (negative: into the body), its sides along `t` and `n x t`.
fn tangent_block(pl: &Place, p: Point3, n: Vec3, t: Vec3, e: f64, doc: Document) -> Brep {
    let w = 0.6;
    let u = n.cross(t);
    let o = p + n * e - t * (0.5 * w) - u * (0.5 * w);
    block(&pl.frame(o, n, t), [mm(w), mm(w), mm(1.0)], &doc)
        .unwrap()
        .body
}

/// The block 1 x 0.6 x 0.6 with its face `x = x0` (the touch side), from `y = off` and
/// `z = -0.3`: the touch at `y = 0, z = 0` lies on its rim edge `y = off`'s line.
fn rim_block(pl: &Place, x0: f64, off: f64, doc: Document) -> Brep {
    let f = pl.frame(
        Point3::new(x0, off, -0.3),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    block(&f, [mm(1.0), mm(0.6), mm(0.6)], &doc).unwrap().body
}

/// The same block turned a quarter about the `x` axis: from `y = -0.3` and `z = off`, its rim
/// edge `z = off` running along the parallel, `off` round the tube from the touch.
fn across_block(pl: &Place, x0: f64, off: f64, doc: Document) -> Brep {
    let f = pl.frame(
        Point3::new(x0, -0.3, off),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    block(&f, [mm(1.0), mm(0.6), mm(0.6)], &doc).unwrap().body
}

/// The block `x[0] <= x <= x[1]`, 16 wide about `y = 0` and 4 high about `z = 0` where it holds the
/// ring, 4 x 4 where it stands beside it.
fn side_block(pl: &Place, x: [f64; 2], doc: Document) -> Brep {
    let wide = if x[1] - x[0] > 2.0 { 16.0 } else { 4.0 };
    let f = pl.frame(Point3::new(x[0], -0.5 * wide, -2.0), Vec3::Z, Vec3::X);
    block(&f, [mm(x[1] - x[0]), mm(wide), mm(4.0)], &doc)
        .unwrap()
        .body
}

/// `body` with every face parted by the plane of `at`.
fn parted(body: &Brep, at: &Frame, doc: Document) -> Brep {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let by = scx_surface::Surface::Plane(scx_surface::Plane::new(*at));
    let faces: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
    scx_boolean::split_faces(body, &faces, &[scx_boolean::Tool::Surface(&by)], &mut cx)
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, doc: Document, tag: &str) -> Done<NoItems> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    scx_check::contract(&done.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{tag}: contract {e:?}"));
    done
}

/// The Full check's findings (none undecided).
fn findings(b: &Brep, doc: Document, tag: &str) -> Vec<Finding> {
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(r.undecided.is_empty(), "{tag}: {r:?}");
    r.list
}

fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

/// The neck named collapsed and recorded, its bound no less than the lens and holding the
/// volume `v` against the truth `want`.
fn held(d: &Done<NoItems>, v: f64, want: f64, lens: f64, tag: &str) {
    assert!(
        d.report.warnings.iter().any(|w| w.kind
            == WarningKind::FeatureRemoved {
                how: Removal::Collapsed
            }),
        "{tag}: {:?}",
        d.report.warnings
    );
    let bound: f64 = d
        .body
        .removed()
        .iter()
        .filter(|r| r.how == Removal::Collapsed)
        .map(|r| r.bound)
        .sum();
    assert!(bound >= lens, "{tag}: bound {bound:e} < lens {lens:e}");
    assert!(
        (v - want).abs() <= bound + 1e-12 * want,
        "{tag}: volume {v} against {want}, bound {bound:e}"
    );
}

/// The paraboloid cap a plane cuts `d` deep at a point of principal radii `r1`, `r2`.
fn lens(d: f64, r1: f64, r2: f64) -> f64 {
    PI * d * d * (r1 * r2).sqrt()
}

const DEPTHS: [f64; 2] = [3e-6, 1e-7];

#[test]
fn a_torus_and_a_block_overlapping_under_the_resolution_build_held_at_the_touch() {
    let doc = Document::default();
    let (c60, s60) = (0.5, 0.75_f64.sqrt());
    // The touch, the torus's outward normal there, a side of the block, and the principal
    // radii (the tube's, the parallel's normal section `(BIG + SMALL cos) / cos`).
    let cases = [
        (
            "seam vertex",
            Point3::new(BIG + SMALL, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            BIG + SMALL,
        ),
        (
            "seam at 60",
            Point3::new(BIG + SMALL * c60, 0.0, SMALL * s60),
            Vec3::new(c60, 0.0, s60),
            Vec3::new(0.0, 1.0, 0.0),
            (BIG + SMALL * c60) / c60,
        ),
        (
            "equator at 60",
            Point3::new((BIG + SMALL) * c60, (BIG + SMALL) * s60, 0.0),
            Vec3::new(c60, s60, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            BIG + SMALL,
        ),
    ];
    for pl in places() {
        let tor = ring(&pl, doc);
        let vt = volume(&tor);
        for (name, p, n, t, r2) in cases {
            for d in DEPTHS {
                let blk = tangent_block(&pl, p, n, t, -d, doc);
                let vb = volume(&blk);
                let cap = lens(d, SMALL, r2);
                let tag = format!("{} {name} {d:e}", pl.name);
                let u = run(&tor, &blk, BooleanOp::Union, doc, &tag);
                assert_eq!(solids(&u.body), 2, "{tag}");
                assert!(findings(&u.body, doc, &tag).is_empty(), "{tag}");
                scx_testkit::relations::valid(&u.body).unwrap_or_else(|e| panic!("{tag}: {e}"));
                held(&u, volume(&u.body), vt + vb - cap, cap, &tag);
                let s = run(&tor, &blk, BooleanOp::Subtract, doc, &tag);
                assert_eq!(solids(&s.body), 1, "{tag}");
                assert!(findings(&s.body, doc, &tag).is_empty(), "{tag}");
                let v = volume(&s.body);
                assert!((v - (vt - cap)).abs() <= cap + 1e-12 * vt, "{tag}: {v}");
            }
        }
    }
}

/// PF8415, PF8416: a block whose side is parted by a seam within the lens about the touch, and
/// the ring outside it or inside: read as the whole side is, the seam no rim. Outside, two solids
/// meeting at the touch (refused `ThinnerThanResolution` before); inside, the block less the ring
/// holds its lining at the touch (the contract's nesting read a point of the lining `2e-6` past
/// the side as outside the block's skin, `NotNested`).
///
/// The seam is cut where it passes the ring within the coincidence, so both shells hold a vertex
/// there, on edges of both (t2 1276L), beside the touch's own vertex inside the ring's face. The
/// report says each once; Full, which passes a point inside a face, names the seam's alone. A seam
/// through the touch has the one vertex. The lens's own warning and record stay beside them; at depth 0
/// the touches are the same and nothing was removed. A seam far from the touch is not cut there.
///
/// Volumes: what is held is the two whole bodies, side by side (union), or the block less the whole
/// ring (subtraction). The exact answers differ by the lens: the union has it once, not twice, and
/// the exact cut keeps it, as it stands past the side. That difference, at most 9e-11 mm3, is under
/// the rounding of the volume read here, so a union's one record is held against the lens itself;
/// a subtraction is held to say what it says with an unparted side (today nothing).
#[test]
fn a_seam_beside_a_torus_touch_is_no_rim() {
    let doc = Document::default();
    for pl in places() {
        let tor = ring(&pl, doc);
        let vt = volume(&tor);
        for off in [1e-3, -1e-3, 3e-6, 0.0, 4e-3, 0.5] {
            for d in [0.0, DEPTHS[1], DEPTHS[0]] {
                let cap = lens(d, SMALL, BIG + SMALL);
                let tag = format!("{} seam {off:e} {d:e}", pl.name);
                let along = pl.frame(Point3::new(0.0, off, 0.0), Vec3::Y, Vec3::X);
                let part = |b: &Brep| parted(b, &along, doc);
                let x = BIG + SMALL - d;
                let whole = [[x, x + 1.0], [-8.0, x]].map(|x| side_block(&pl, x, doc));
                let [out, around] = whole.each_ref().map(part);
                let [out_whole, around_whole] = &whole;
                let [both, cut] = [vt + 16.0, (x + 8.0) * 16.0 * 4.0 - vt];
                for (a, b, op, count, want, [wa, wb]) in [
                    (&tor, &out, BooleanOp::Union, 2, both, [&tor, out_whole]),
                    (&out, &tor, BooleanOp::Union, 2, both, [out_whole, &tor]),
                    (
                        &around,
                        &tor,
                        BooleanOp::Subtract,
                        1,
                        cut,
                        [around_whole, &tor],
                    ),
                ] {
                    let tag = format!("{tag} {op:?}");
                    let done = run(a, b, op, doc, &tag);
                    assert_eq!(solids(&done.body), count, "{tag}");
                    let touch = pl.p(Point3::new(BIG + SMALL, 0.0, 0.0));
                    let at_seam = pl.p(Point3::new(BIG + SMALL, off, 0.0));
                    let cut = off < 0.1;
                    let touches: &[Point3] = if cut && off.abs() > 1e-5 {
                        &[touch, at_seam]
                    } else {
                        &[touch]
                    };
                    pinched_at(&done, touches, cut, doc, &tag);
                    let v = volume(&done.body);
                    assert!((v - want).abs() <= 1e-12 * want, "{tag}: {v} not {want}");
                    // What an unparted side says of the lens, and no more.
                    let plain = run(wa, wb, op, doc, &tag);
                    assert_eq!(lost(&done), lost(&plain), "{tag}");
                    if d > 0.0 && op == BooleanOp::Union {
                        held(&done, v, want - cap, cap, &tag);
                        assert_eq!(done.body.removed().len(), 1, "{tag}");
                    }
                    if d == 0.0 {
                        assert_eq!(lost(&done), (vec![], 0), "{tag}");
                    }
                }
            }
        }
    }
}

/// The kinds of loss `d` warns, each once, and how many it records.
fn lost(d: &Done<NoItems>) -> (Vec<Removal>, usize) {
    let mut how: Vec<Removal> = (d.report.warnings.iter())
        .filter_map(|w| match w.kind {
            WarningKind::FeatureRemoved { how } => Some(how),
            _ => None,
        })
        .collect();
    how.dedup();
    (how, d.body.removed().len())
}

/// The result touches itself at `touches`, each within 2e-5, and nowhere else: the report has one
/// [`WarningKind::Pinched`] for each, on its vertex, with its point. With `seam` the last of them is
/// on edges of both, and Full's one finding names that vertex; else Full finds nothing.
fn pinched_at(d: &Done<NoItems>, touches: &[Point3], seam: bool, doc: Document, tag: &str) {
    let mut said: Vec<_> = (d.report.warnings.iter())
        .filter_map(|w| match (w.kind, w.entity) {
            (WarningKind::Pinched { at: [x, y, z] }, Entity::Vertex(v)) => {
                Some((v, Point3::new(x.mm(), y.mm(), z.mm())))
            }
            (WarningKind::Pinched { .. }, e) => panic!("{tag}: pinched at {e:?}"),
            _ => None,
        })
        .collect();
    let all = format!("{tag}: {said:?}");
    let mut last = None;
    for near in touches {
        let i = (said.iter().position(|(_, p)| p.distance(*near) < 2e-5)).expect(&all);
        let (v, p) = said.remove(i);
        assert_eq!(d.body.vertex(v).unwrap().point(), p, "{all}");
        last = Some(v);
    }
    assert!(said.is_empty(), "{all}, {} wanted", touches.len());
    let found = findings(&d.body, doc, tag);
    if seam {
        let [Finding::VertexNotManifold { vertex, pieces: 2 }] = found.as_slice() else {
            panic!("{tag}: {found:?}");
        };
        assert_eq!(Some(*vertex), last, "{tag}");
    } else {
        assert!(found.is_empty(), "{tag}: {found:?}");
    }
}

/// The rim cases: the subtraction builds; the union's neck reaches the block's rim edge,
/// past which the torus crosses the block's side face under the resolution, which a held
/// touch would keep (the Full check's `ShellsTouch`, as for a ball's clipped weld): refused
/// by name as that is (PF3939), where main built it with Full findings. So with the touch
/// just outside the block's face (`off` past 0, the face's extent clipping the touch out)
/// while the face still crosses the lens about it (seam-subres-review-1: built two solids
/// meeting at a vertex, `VertexNotManifold`, no warning): the lens at `3e-6` reaches
/// `sqrt(2 5.5 3e-6) = 5.7e-3` along the parallel.
#[test]
fn a_torus_by_a_block_rim_edge_under_the_resolution_subtracts_and_refuses_the_union_by_name() {
    let doc = Document::default();
    for pl in places() {
        let tor = ring(&pl, doc);
        let vt = volume(&tor);
        for off in [0.0, 3e-6, -3e-6, 1e-4, 1e-3, 4e-3] {
            for d in DEPTHS {
                let tag = format!("{} rim off {off:e} {d:e}", pl.name);
                let blk = rim_block(&pl, BIG + SMALL - d, off, doc);
                let cap = lens(d, SMALL, BIG + SMALL);
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let u = boolean(&tor, &blk, BooleanOp::Union, &mut cx);
                assert!(
                    matches!(
                        u,
                        Err(BooleanError::Refused(
                            BooleanRefusal::ThinnerThanResolution { .. }
                        ))
                    ),
                    "{tag}: {:?}",
                    u.as_ref().map(|d| d.report.warnings.len())
                );
                let s = run(&tor, &blk, BooleanOp::Subtract, doc, &tag);
                assert_eq!(solids(&s.body), 1, "{tag}");
                assert!(findings(&s.body, doc, &tag).is_empty(), "{tag}");
                let v = volume(&s.body);
                assert!((v - vt).abs() <= cap + 1e-12 * vt, "{tag}: {v}");
            }
        }
        // The face clear of the lens (`2e-2` past the touch, where the torus stands `3.6e-5`
        // short of the face's plane): the union is the two solids apart, as answered.
        for d in DEPTHS {
            let tag = format!("{} rim clear {d:e}", pl.name);
            let blk = rim_block(&pl, BIG + SMALL - d, 2e-2, doc);
            let u = run(&tor, &blk, BooleanOp::Union, doc, &tag);
            assert_eq!(solids(&u.body), 2, "{tag}");
            assert!(
                u.report.warnings.is_empty(),
                "{tag}: {:?}",
                u.report.warnings
            );
            assert!(findings(&u.body, doc, &tag).is_empty(), "{tag}");
            let v = volume(&u.body);
            let want = vt + volume(&blk);
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
        }
    }
}

/// A rim edge running along the parallel `8e-3` round the tube from the touch: the lens
/// reaches `sqrt(2 1.5 3e-6) = 3e-3` round the tube, so the rim is clear of the neck there
/// though within the ball's bound (`sqrt(2 5.5 (3e-6 + reach))`, the parallel's), which alone
/// refused both (main built both two solids apart, unwarned). With the touch on the face the
/// union is held at it, named and recorded; with the face beside the touch, the two solids are
/// apart (the torus stands `2e-5` short of the face at its rim).
#[test]
fn a_torus_by_a_rim_round_the_tube_from_the_touch_holds_or_parts_the_union() {
    let doc = Document::default();
    for pl in places() {
        let tor = ring(&pl, doc);
        let vt = volume(&tor);
        for d in DEPTHS {
            let tag = format!("{} across held {d:e}", pl.name);
            let blk = across_block(&pl, BIG + SMALL - d, -8e-3, doc);
            let vb = volume(&blk);
            let cap = lens(d, SMALL, BIG + SMALL);
            let u = run(&tor, &blk, BooleanOp::Union, doc, &tag);
            assert_eq!(solids(&u.body), 2, "{tag}");
            assert!(findings(&u.body, doc, &tag).is_empty(), "{tag}");
            held(&u, volume(&u.body), vt + vb - cap, cap, &tag);
            let tag = format!("{} across apart {d:e}", pl.name);
            let blk = across_block(&pl, BIG + SMALL - d, 8e-3, doc);
            let u = run(&tor, &blk, BooleanOp::Union, doc, &tag);
            assert_eq!(solids(&u.body), 2, "{tag}");
            assert!(
                u.report.warnings.is_empty(),
                "{tag}: {:?}",
                u.report.warnings
            );
            assert!(findings(&u.body, doc, &tag).is_empty(), "{tag}");
            let v = volume(&u.body);
            let want = vt + volume(&blk);
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "{tag}: {v} against {want}"
            );
        }
    }
}

#[test]
fn a_ball_less_a_block_whose_rim_dips_under_the_resolution_by_its_seam_builds() {
    let doc = Document::default();
    for pl in places() {
        let f = pl.frame(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let ball = sphere(&f, mm(BALL), &doc).unwrap().body;
        let vball = volume(&ball);
        for d in [3e-6, 1e-6, 1e-7] {
            let tag = format!("{} ball rim {d:e}", pl.name);
            let blk = rim_block(&pl, BALL - d, -3e-6, doc);
            let cap = lens(d, BALL, BALL);
            let s = run(&ball, &blk, BooleanOp::Subtract, doc, &tag);
            assert_eq!(solids(&s.body), 1, "{tag}");
            assert!(findings(&s.body, doc, &tag).is_empty(), "{tag}");
            let v = volume(&s.body);
            assert!((v - vball).abs() <= cap + 1e-12 * vball, "{tag}: {v}");
        }
    }
}

/// Whether `d` warns `how`. The lens is a torus's and a plane's, which no proved bound reads:
/// where named its figure is owed by the body, and no entry claims one (PF6251).
fn named(d: &Done<NoItems>, how: Removal) -> bool {
    let warnings = &d.report.warnings;
    let kind = WarningKind::FeatureRemoved { how };
    let warned = warnings.iter().any(|w| w.kind == kind);
    let owed = d.body.noted().contains(&Basis::Sampled {
        owed: Owed::LensBound,
    });
    assert_eq!(warned, owed, "{warnings:?} {:?}", d.body.noted());
    let recorded = d.body.removed().iter().any(|r| r.how == how);
    assert!(!recorded, "{:?}", d.body.removed());
    // Whoever reads the volume sees the debt, as made and saved and reloaded.
    if d.body.faces().next().is_some() {
        let doc = Document::default();
        let saved = scx_record::encode(&d.body).unwrap();
        let back = scx_record::decode(&saved, &doc, scx_record::Limits::default()).unwrap();
        for b in [&d.body, &back] {
            let m = scx_mass::mass(
                b,
                &scx_mass::MassSpec::new(scx_mass::RelAccuracy::new(1e-6).unwrap()),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(m.removed_owed, warned.then_some(Owed::LensBound));
        }
    }
    warned
}

/// seam-subres-fix-2: the subtraction and the intersection leave out the lens under the
/// resolution that the torus's touch reading stands for, so they name and record it (the
/// 12-12 sub-resolution ruling: gone, never silently): a subtraction fills the dimple
/// (`Closed`), an intersection drops the lens (`Opened`, empty). So with the touch clipped
/// off the block's face while the lens still reaches across its rim (main traced the lens
/// and named it; the touch reading had left it out silently), along the parallel (`1e-3`
/// beside at `1e-7`, the lens reaching `sqrt(2 5.5 1e-7) = 1.05e-3`; `4e-3` at `3e-6`,
/// `5.7e-3`) and round the tube (`2e-3` at `3e-6`, `sqrt(2 1.5 3e-6) = 3e-3`). A face beside
/// the lens (`2e-3` at `1e-7`; `1e-2` at `3e-6`; `4e-3` round the tube) loses nothing: no
/// warning.
#[test]
fn a_torus_lens_left_out_on_or_beside_a_block_face_is_named() {
    let doc = Document::default();
    for pl in places() {
        let tor = ring(&pl, doc);
        let vt = volume(&tor);
        let cases: [(&str, f64, f64, bool); 9] = [
            ("rim", -1e-3, 3e-6, true),
            ("rim", 0.0, 1e-7, true),
            ("rim", 1e-3, 1e-7, true),
            ("rim", 4e-3, 3e-6, true),
            ("rim", 2e-3, 1e-7, false),
            ("rim", 1e-2, 3e-6, false),
            ("across", -8e-3, 3e-6, true),
            ("across", 2e-3, 3e-6, true),
            ("across", 4e-3, 3e-6, false),
        ];
        for (kind, off, d, crosses) in cases {
            let tag = format!("{} {kind} off {off:e} {d:e}", pl.name);
            let blk = if kind == "rim" {
                rim_block(&pl, BIG + SMALL - d, off, doc)
            } else {
                across_block(&pl, BIG + SMALL - d, off, doc)
            };
            let cap = lens(d, SMALL, BIG + SMALL);
            let s = run(&tor, &blk, BooleanOp::Subtract, doc, &tag);
            assert_eq!(solids(&s.body), 1, "{tag}");
            assert!(findings(&s.body, doc, &tag).is_empty(), "{tag}");
            let v = volume(&s.body);
            assert!((v - vt).abs() <= cap + 1e-12 * vt, "{tag}: {v}");
            assert_eq!(named(&s, Removal::Closed), crosses, "{tag} subtract");
            // The empty body has no shell for the contract to read.
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let i = boolean(&tor, &blk, BooleanOp::Intersect, &mut cx)
                .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            assert_eq!(solids(&i.body), 0, "{tag}");
            assert_eq!(named(&i, Removal::Opened), crosses, "{tag} intersect");
        }
    }
}
