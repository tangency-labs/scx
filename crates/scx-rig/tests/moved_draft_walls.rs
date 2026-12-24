// Written for solidcorex. Apache-2.0.
//! What the operations build on a body whose drafted walls were moved more than once has a
//! record (row PF7730): a wall moved again is its unplaced net mapped once by the whole
//! placement, which is what the reader builds. Before, the second move mapped a net already
//! mapped, and the body was refused (`NoRecord`, `draft_wall`) wherever the last bits
//! differed: a design turned, then shifted, could not be saved, nor what was built on it.
//!
//! The body is an ellipse 10 by 6 raised 8 and leaning in by a tenth, alone, cut, and joined
//! to a plate. Each result is written, read, and written again as the same bytes, its
//! surfaces the same to the bit; then moved twice more, saved between or not.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{PI, TAU};

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_sheet, offset_sheets};
use scx_planar::{Corner, Region, Segment};
use scx_prismatic::{Layout, Op, Pattern, Seed, Spacing, pattern};
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn raised(outline: Vec<Segment>, h: f64, slope: f64, corner: Corner) -> Brep {
    with(Proofs::Sample, |cx| {
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(0.0), mm(h));
        let taper = scx_taper::Taper::new(fmath::atan(slope), corner);
        scx_taper::extrude(&region, &Frame::WORLD, span, taper, cx)
            .unwrap()
            .body
    })
}

/// An ellipse 10 by 6 raised 8, leaning in by a tenth.
fn oval() -> Brep {
    let c = p(0.0, 0.0);
    let m = Vec2::new(10.0, 0.0);
    let (e, w) = (p(10.0, 0.0), p(-10.0, 0.0));
    raised(
        vec![
            Segment::ellipse(c, m, 0.6, [e, w], Sense::Forward),
            Segment::ellipse(c, m, 0.6, [w, e], Sense::Forward),
        ],
        8.0,
        0.1,
        Corner::Round,
    )
}

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    with(Proofs::Prove, |cx| {
        scx_make::block(&at, size.map(mm), cx).unwrap().body
    })
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with(Proofs::Prove, |cx| boolean(a, b, op, cx).unwrap().body)
}

fn moved(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-8).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn is_draft(s: &Surface) -> bool {
    matches!(s, Surface::Procedural(p) if matches!(p.definition(), Definition::DraftWall(_)))
}

fn walls(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| is_draft(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

fn turn() -> Affine {
    Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 1.0, 1.0), 0.3).unwrap()
}

fn shift() -> Affine {
    Affine::translation(Vec3::new(0.1, 0.7, -3.3))
}

/// The rigid map that turns, then shifts, as [`Motion::TurnThenShift`] states it: one map.
fn turn_then_shift() -> Affine {
    shift() * turn()
}

/// The volume of the leaning ellipse: `int (A - L t z + pi t^2 z^2) dz` over its height, `A`
/// its area, `L` its perimeter `4 a E(e)` by the arithmetic-geometric mean, `t` the slope.
fn oval_volume() -> f64 {
    let (a, b, h, t) = (10.0_f64, 6.0, 8.0, 0.1);
    let (mut x, mut y) = (1.0, b / a);
    let mut c = f64::sqrt(1.0 - y * y);
    let (mut sum, mut pow) = (0.5 * c * c, 1.0);
    for _ in 0..16 {
        (x, y, c) = (0.5 * (x + y), f64::sqrt(x * y), 0.5 * (x - y));
        pow *= 2.0;
        sum += 0.5 * pow * c * c;
    }
    let perimeter = TAU * a / x * (1.0 - sum);
    PI * a * b * h - perimeter * t * h * h / 2.0 + PI * t * t * h * h * h / 3.0
}

fn close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

/// Whether `a` and `b` are the same to the bit. A blend's face is held to its net: its bound
/// is proved again on read, and may be larger the first time (`scx-record`, `blend.rs`).
fn same(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Procedural(p), Surface::Procedural(q))
            if matches!(p.definition(), Definition::Blend(_))
                && matches!(q.definition(), Definition::Blend(_)) =>
        {
            p.net() == q.net()
        }
        _ => a == b,
    }
}

/// `a` and `b` have the same surfaces ([`same`]), in whatever order they hold their faces.
fn same_surfaces(a: &Brep, b: &Brep, what: &str) {
    let mut left: Vec<&Surface> = b.faces().map(scx_brep::Face::surface).collect();
    for f in a.faces() {
        let i = left.iter().position(|s| same(s, f.surface()));
        left.swap_remove(i.unwrap_or_else(|| panic!("{what}: {:?} has no equal", f.id())));
    }
    assert!(left.is_empty(), "{what}: {} faces over", left.len());
}

/// `b` written and read, once it is the body written: the same surfaces, the same bytes.
fn read_back(b: &Brep, what: &str) -> Brep {
    let bytes = scx_record::encode(b).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let back = scx_record::decode(&bytes, &Document::default(), scx_record::Limits::DEFAULT)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    same_surfaces(b, &back, what);
    assert_eq!(scx_record::encode(&back).unwrap(), bytes, "{what}");
    back
}

/// `b` reads back, and so it does moved twice more, whether saved between the moves or not;
/// the two moves are the one map that turns and then shifts, to the bit.
fn stores(b: &Brep, what: &str) {
    let saved = read_back(b, what);
    let once = moved(b, &turn());
    let twice = moved(&once, &shift());
    read_back(&twice, &format!("{what}, moved twice"));
    let between = moved(&read_back(&once, &format!("{what}, moved")), &shift());
    same_surfaces(&between, &twice, &format!("{what}, saved between"));
    let after = moved(&moved(&saved, &turn()), &shift());
    same_surfaces(&after, &twice, &format!("{what}, saved before"));
    for f in walls(b) {
        let one = moved(b, &turn_then_shift());
        let [p, q] = [&one, &twice].map(|b| b.face(f).unwrap().surface().clone());
        assert_eq!(p, q, "{what}: one map or two, {f:?}");
    }
}

#[test]
fn a_drafted_body_moved_twice_reads_back() {
    let plain = oval();
    let want = oval_volume();
    close(volume(&plain), want, "plain");
    assert_eq!(walls(&plain).len(), 2);
    let twice = moved(&moved(&plain, &turn()), &shift());
    close(volume(&twice), want, "moved twice");
    close(volume(&read_back(&twice, "twice")), want, "read back");
    stores(&plain, "plain");
    stores(&twice, "moved twice");
}

/// Each edge of a cut wall that takes a round, along its rims and up its sides, on the body
/// where it was made and on the body moved twice: the same volume, and stored.
#[test]
fn rounds_on_a_wall_moved_twice_read_back() {
    let plate = block([4.0, -20.0, -5.0], [20.0, 40.0, 20.0]);
    let plain = joined(&oval(), &plate, BooleanOp::Subtract);
    let twice = moved(&moved(&plain, &turn()), &shift());
    for proofs in MODES {
        let round = |b: &Brep, e| {
            let asks = [BlendAsk {
                edges: vec![e],
                size: Size::Radius(mm(0.5)),
                section: Section::Circle,
            }];
            with(proofs, |cx| {
                blend_with(b, &asks, &BlendOptions::default(), cx).map(|d| d.done.body)
            })
        };
        let mut built = 0;
        for e in plain.edges() {
            let on_wall = e
                .fins()
                .any(|f| is_draft(plain.face(f.face).unwrap().surface()));
            let Some(at_rest) = on_wall.then(|| round(&plain, e.id()).ok()).flatten() else {
                continue;
            };
            let what = format!("{proofs:?} {:?}", e.id());
            let got = round(&twice, e.id()).unwrap_or_else(|x| panic!("{what}: {x}"));
            close(volume(&got), volume(&at_rest), &what);
            stores(&got, &what);
            built += 1;
        }
        // a rim and a side of each of the two walls
        assert_eq!(built, 4, "{proofs:?}");
    }
}

/// The solid moved out on every side, and the walls copied out as a sheet where they stand
/// and half a millimetre out.
#[test]
fn outsets_of_a_body_moved_twice_read_back() {
    let plain = oval();
    let twice = moved(&moved(&plain, &turn()), &shift());
    for proofs in MODES {
        for join in [Join::Extend, Join::Round] {
            let [at_rest, got] = [&plain, &twice].map(|b| {
                with(proofs, |cx| {
                    offset_sheet(b, mm(0.5), join, cx).unwrap().body
                })
            });
            let what = format!("{proofs:?} {join:?}");
            close(volume(&got), volume(&at_rest), &what);
            // read once: each read proves the round join's tubes again, and no wall is left
            read_back(&moved(&got, &shift()), &what);
        }
        for d in [0.0, 0.5] {
            let asks: Vec<_> = walls(&twice).into_iter().map(|f| (f, mm(d))).collect();
            let sheet = with(proofs, |cx| {
                offset_sheets(&twice, &asks, 1e-6, cx).unwrap().done.body
            });
            assert_eq!(sheet.faces().count(), 2);
            stores(&sheet, &format!("{proofs:?} sheet at {d}"));
        }
    }
}

fn plate() -> Brep {
    block([-30.0, -30.0, -5.0], [60.0, 60.0, 5.0])
}

/// The plate's volume.
const PLATE: f64 = 60.0 * 60.0 * 5.0;

/// The drafted boss of a plate slid along it, on a body moved twice: the operation maps the
/// boss's walls once more itself.
#[test]
fn a_drafted_boss_slid_on_a_body_moved_twice_reads_back() {
    let boss = joined(&plate(), &oval(), BooleanOp::Union);
    let body = moved(&moved(&boss, &turn()), &shift());
    let top = turn_then_shift().apply(Point3::new(0.0, 0.0, 8.0));
    let up = turn().apply_vec(Vec3::Z);
    let mut feature = walls(&body);
    feature.extend(body.faces().filter_map(|f| {
        let Surface::Plane(q) = f.surface() else {
            return None;
        };
        let (n, o) = (q.frame().z().as_vec(), q.frame().origin());
        (n.dot(up).abs() > 0.99 && n.dot(top - o).abs() < 1e-6).then(|| f.id())
    }));
    assert_eq!(feature.len(), 3);
    let by = Motion::Translate(turn().apply_vec(Vec3::new(3.0, 2.0, 0.0)));
    for proofs in MODES {
        let got = with(proofs, |cx| {
            direct::move_faces(&body, &feature, by, cx).unwrap().body
        });
        assert_eq!(walls(&got).len(), 2, "{proofs:?}");
        close(volume(&got), PLATE + oval_volume(), "slid");
        stores(&got, &format!("{proofs:?} slid"));
    }
}

/// A drafted boss moved twice, then copied along a line and round an axis onto a plate moved
/// with it: each copy maps the boss once more.
#[test]
fn a_pattern_of_a_drafted_boss_moved_twice_reads_back() {
    let [tool, body] = [oval(), plate()].map(|b| moved(&moved(&b, &turn()), &shift()));
    let layouts = [
        Layout::Linear {
            step: turn().apply_vec(Vec3::new(0.0, 14.0, 0.0)),
            count: 2,
        },
        Layout::Circular {
            origin: turn_then_shift().apply(Point3::new(-12.0, 0.0, 0.0)),
            axis: turn().apply_vec(Vec3::Z),
            count: 2,
            spacing: Spacing::Fill,
        },
    ];
    for proofs in MODES {
        for layout in layouts {
            let what = format!("{proofs:?} {layout:?}");
            let seed = Seed::Tool {
                body: &tool,
                op: Op::Join,
            };
            let got = with(proofs, |cx| {
                let made = pattern(&body, &Pattern { seed, layout }, cx);
                made.unwrap_or_else(|e| panic!("{what}: {e}"))
                    .body
                    .into_body()
            });
            assert_eq!(walls(&got).len(), 4, "{what}");
            close(volume(&got), PLATE + 2.0 * oval_volume(), &what);
            stores(&got, &what);
        }
    }
}

/// A round that runs a moved wall on past its range: a slab over (or under) half of the
/// leaning ellipse, overhanging it, and the hollow edge between the two filled. The fill ends
/// on the drafted walls run on past the rim, and the walls' faces hold the longer wall.
/// Before, a wall was run on by fitting it where it lay, not by moving the fit, so that a body
/// moved only once had no record after the round.
#[test]
fn a_round_that_runs_a_moved_wall_on_reads_back() {
    let r = 0.5;
    let (hollow, reach) = (
        r * r * (1.0 - PI / 4.0),
        r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI),
    );
    // (the slab, the hollow edge's height, the walls' half width there)
    let cases = [
        (
            block([-20.0, -20.0, 8.0], [20.0, 40.0, 4.0]),
            8.0,
            5.2,
            -0.1,
        ),
        (
            block([-20.0, -20.0, -5.0], [20.0, 40.0, 5.0]),
            0.0,
            6.0,
            0.1,
        ),
    ];
    for (slab, z, half, lean) in cases {
        let plain = joined(&oval(), &slab, BooleanOp::Union);
        let middle = Point3::new(0.0, 0.0, z);
        let edge = plain.edges().find(|e| {
            let [p, q] = e.ends().map(|v| plain.vertex(v).unwrap().point());
            (p + (q - p) * 0.5).distance(middle) < 1e-6 && p.distance(q) > 1.0
        });
        let edge = edge.unwrap().id();
        let once = moved(&plain, &turn());
        let twice = moved(&once, &shift());
        // The hollow's section times the walls' distance at its centroid, `reach` past the
        // rim, to the walls' curve across it.
        let filled = hollow * 2.0 * (half + lean * reach);
        for proofs in MODES {
            for (how, body) in [
                ("made", &plain),
                ("moved once", &once),
                ("moved twice", &twice),
            ] {
                let asks = [BlendAsk {
                    edges: vec![edge],
                    size: Size::Radius(mm(r)),
                    section: Section::Circle,
                }];
                let got = with(proofs, |cx| {
                    blend_with(body, &asks, &BlendOptions::default(), cx)
                        .unwrap()
                        .done
                        .body
                });
                let what = format!("{proofs:?} at {z}, {how}");
                let added = volume(&got) - volume(body);
                assert!((added - filled).abs() < 2e-4, "{what}: {added}, {filled}");
                for f in walls(&got) {
                    let Surface::Procedural(p) = got.face(f).unwrap().surface() else {
                        panic!("{what}: {f:?}");
                    };
                    let v = p.net().domain().y_interval();
                    assert!(v.min() < -r || v.max() > 8.0 + r, "{what}: {v:?}");
                }
                stores(&got, &what);
            }
        }
    }
}
