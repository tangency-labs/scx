// Written for solidcorex. Apache-2.0.
//! A blend of an upright edge that runs over the rim of a hole beside it and ends where the bevels or
//! rounds of the top meet over the edge (row `PF13001`, issue 3716), and one that ends on three
//! bevels, with no hole. The block is 40 x 30 x 20 with a corner at the origin; the edge stands on it.
//!
//! No one face ends such a blend. Its section runs on up past all of them, and each cuts it: what it
//! takes is, over each point of its section, as much as stands there, which [`taken`] adds up. That
//! sum shares nothing with the kernel but the body before the blend.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, InsertError, RollWhy, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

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

fn less(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn block(at: Point3, z: Vec3, x: Vec3, size: [f64; 3]) -> Brep {
    let frame = Frame::new(at, z, x).unwrap();
    made::block(&frame, size.map(mm), &Document::default())
        .unwrap()
        .body
}

const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const O: Point3 = Point3::new(0.0, 0.0, 0.0);

/// The block under each plane `z = 18 + a x + b y` of `planes`.
fn under(planes: &[[f64; 2]]) -> Brep {
    let mut b = block(O, UP, X, [40.0, 30.0, 20.0]);
    for &[p, q] in planes {
        let n = Vec3::new(-p, -q, 1.0);
        let n = n * (1.0 / n.length());
        let x = Vec3::new(1.0, 0.0, p);
        let x = x * (1.0 / x.length());
        let at = Point3::new(0.0, 0.0, 18.0) - (x + n.cross(x)) * 90.0;
        b = less(&b, &block(at, n, x, [180.0, 180.0, 80.0]));
    }
    b
}

/// `b` less a hole of radius 2.5, 10 deep, 5 from the edge at height `z`: into the side `y = 0`, or
/// into `x = 0`.
fn drilled(b: &Brep, into_y: bool, z: f64) -> Brep {
    let (at, way, x) = if into_y {
        (Point3::new(5.0, -1.0, z), Y, X)
    } else {
        (Point3::new(-1.0, 5.0, z), X, Y)
    };
    let frame = Frame::new(at, way, x).unwrap();
    let tool = made::cylinder(&frame, mm(2.5), mm(11.0), &Document::default()).unwrap();
    less(b, &tool.body)
}

/// How high such a hole is over a point `u` from the edge.
fn hole(u: f64) -> f64 {
    2.0 * (6.25 - (u - 5.0) * (u - 5.0)).max(0.0).sqrt()
}

/// The edges of `b` whose middle is within 0.2 of one of `near`.
fn edges(b: &Brep, near: &[Point3]) -> Vec<EdgeId> {
    let mid = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
        EdgeShape::Collapsed => None,
    };
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| mid(e).is_some_and(|m| near.iter().any(|q| m.distance(*q) < 0.2)))
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), near.len());
    found
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Round,
    Bevel,
}

fn asked(edges: Vec<EdgeId>, kind: Kind, size: f64) -> BlendAsk {
    let (size, section) = match kind {
        Kind::Round => (Size::Radius(mm(size)), Section::Circle),
        Kind::Bevel => (Size::Chamfer(Chamfer::Equal(mm(size))), Section::Chord),
    };
    BlendAsk {
        edges,
        size,
        section,
    }
}

fn blended(b: &Brep, ask: BlendAsk, proofs: Proofs, promote: bool) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promote);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    Ok(blend(b, &[ask], &mut cx)?.done.body)
}

/// The upright edge at the origin of `b`.
fn upright(b: &Brep) -> EdgeId {
    let on = |p: Point3| p.x.abs() < 1e-6 && p.y.abs() < 1e-6;
    let mut all = b
        .edges()
        .filter(|e| on(e.start().point()) && on(e.end().point()));
    let e = all.next().unwrap().id();
    assert!(all.next().is_none());
    e
}

/// The volume a blend `size` wide takes at the edge where `stands(x, y)` of the block stands over
/// each point of its section, by the middle rule.
fn taken(kind: Kind, size: f64, stands: impl Fn(f64, f64) -> f64) -> f64 {
    let (n, m) = (4000, 60);
    let mut sum = 0.0;
    for i in 0..n {
        let x = size * (f64::from(i) + 0.5) / f64::from(n);
        let deep = match kind {
            Kind::Round => size - (size * size - (size - x) * (size - x)).sqrt(),
            Kind::Bevel => size - x,
        };
        let h = deep / f64::from(m);
        let column: f64 = (0..m).map(|j| stands(x, h * (f64::from(j) + 0.5))).sum();
        sum += column * h;
    }
    sum * size / f64::from(n)
}

/// `b` with its upright edge blended is one checked solid that lacks `want` of `b`.
fn blends(b: &Brep, (kind, size): (Kind, f64), proofs: Proofs, promote: bool, want: f64) {
    let what = format!("{kind:?} {size} {proofs:?} {promote}");
    let made = blended(b, asked(vec![upright(b)], kind, size), proofs, promote)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let took = vol(b) - vol(&made);
    assert!(
        (took - want).abs() < 3e-3,
        "{what}: took {took}, not {want}"
    );
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let report = scx_check::check(&made, &mut plain.cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
}

/// The block with the two edges of its top beside the origin blended by `c`: they meet over the edge.
fn topped(kind: Kind, c: f64) -> Brep {
    let b = under(&[]);
    let near = [Point3::new(20.0, 0.0, 20.0), Point3::new(0.0, 15.0, 20.0)];
    let ask = asked(edges(&b, &near), kind, c);
    blended(&b, ask, Proofs::Prove, true).unwrap()
}

/// How far below 20 the top stands `u` in from a blend `c` wide.
fn off(kind: Kind, c: f64, u: f64) -> f64 {
    match kind {
        _ if u >= c => 0.0,
        Kind::Bevel => c - u,
        Kind::Round => c - (c * c - (c - u) * (c - u)).sqrt(),
    }
}

/// The table of issue 3716, both ways the hole may lie: refused before in Sample at every size, and
/// in every mode where the round is as wide as the bevels.
#[test]
fn a_round_past_a_holes_rim_ends_where_two_bevels_meet() {
    for c in [1.0, 2.0, 3.0] {
        let b = topped(Kind::Bevel, c);
        for r in [3.0, 4.0] {
            let want = taken(Kind::Round, r, |x, y| {
                20.0 - off(Kind::Bevel, c, x.min(y)) - hole(x)
            });
            for (into_y, proofs) in [(true, Proofs::Sample), (false, Proofs::Prove)] {
                blends(
                    &drilled(&b, into_y, 10.0),
                    (Kind::Round, r),
                    proofs,
                    true,
                    want,
                );
            }
        }
    }
}

/// A hole in each side, and two in one side: more than one rail leaves its face.
#[test]
fn a_round_past_two_rims_ends_where_two_bevels_meet() {
    let b = topped(Kind::Bevel, 2.0);
    let stands = |x: f64, y: f64| 20.0 - off(Kind::Bevel, 2.0, x.min(y));
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let either = drilled(&drilled(&b, true, 5.0), false, 14.0);
        let want = taken(Kind::Round, 3.5, |x, y| stands(x, y) - hole(x) - hole(y));
        blends(&either, (Kind::Round, 3.5), proofs, true, want);
        let pair = drilled(&drilled(&b, true, 5.0), true, 14.0);
        let want = taken(Kind::Round, 3.5, |x, y| stands(x, y) - 2.0 * hole(x));
        blends(&pair, (Kind::Round, 3.5), proofs, true, want);
    }
}

/// The top rounded, not bevelled: the two rounds run on smoothly into the sides, so no plane at the
/// vertex says where a rail ends. A bevel of the edge ends there as a round does.
#[test]
fn a_blend_past_a_holes_rim_ends_where_two_rounds_meet() {
    for c in [1.0, 3.0] {
        let b = drilled(&topped(Kind::Round, c), true, 10.0);
        for (kind, size) in [(Kind::Round, 3.0), (Kind::Round, 4.0), (Kind::Bevel, 3.5)] {
            let want = taken(kind, size, |x, y| {
                20.0 - off(Kind::Round, c, x.min(y)) - hole(x)
            });
            for proofs in [Proofs::Sample, Proofs::Prove] {
                blends(&b, (kind, size), proofs, true, want);
            }
        }
    }
}

/// The faces stored as nets, read as the planes they are or not: the same body. At a radius of 3 the
/// Boolean still refuses the region between nets that are not read as planes, here as beside one bevel.
#[test]
fn a_round_past_a_holes_rim_ends_so_on_spline_copies() {
    let b = drilled(&topped(Kind::Bevel, 2.0), true, 10.0);
    let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let want = taken(Kind::Round, 4.0, |x, y| {
        20.0 - off(Kind::Bevel, 2.0, x.min(y)) - hole(x)
    });
    for promote in [true, false] {
        blends(&nets, (Kind::Round, 4.0), Proofs::Sample, promote, want);
    }
}

/// Three bevels, and four, that meet at the edge's end. With no hole the round was built with a flat
/// cap at the end, and what stands under the middle bevel past it was left on (0.4811 at a radius of
/// 3), in a body with nothing found; past a hole's rim it was refused.
#[test]
fn a_blend_ends_where_three_bevels_meet_with_a_hole_beside_it_and_without() {
    let three: &[[f64; 2]] = &[[0.0, 1.0], [1.0, 0.0], [0.35, 0.35]];
    let four: &[[f64; 2]] = &[[0.0, 2.0], [2.0, 0.0], [0.2, 0.9], [0.9, 0.2]];
    for planes in [three, four] {
        let b = under(planes);
        let top = |x: f64, y: f64| {
            (planes.iter()).fold(20.0_f64, |z, [p, q]| z.min(18.0 + p * x + q * y))
        };
        for (kind, size) in [(Kind::Round, 3.0), (Kind::Bevel, 3.0)] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                blends(&b, (kind, size), proofs, true, taken(kind, size, top));
                let want = taken(kind, size, |x, y| top(x, y) - hole(x));
                blends(&drilled(&b, true, 8.0), (kind, size), proofs, true, want);
            }
        }
    }
}

/// A post on the top whose foot the round's section comes under is not cut into: the round is refused.
#[test]
fn a_round_past_a_holes_rim_does_not_cut_a_post_over_its_end() {
    let doc = Document::default();
    let post = block(Point3::new(1.05, 1.05, 20.0), UP, X, [8.0, 8.0, 5.0]);
    let b = boolean(
        &topped(Kind::Bevel, 1.0),
        &post,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let b = drilled(&b, true, 10.0);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let ask = asked(vec![upright(&b)], Kind::Round, 4.0);
        let refused = blended(&b, ask, proofs, true).unwrap_err();
        assert!(
            matches!(refused, InsertError::TooLarge { .. }),
            "{refused:?}"
        );
    }
}

/// A loft 12 high, one corner of whose outline is at the origin of both ends: the side y = 0 comes to it,
/// and the wall that goes on from there runs out to (6, 1) at z = 0 and to (6, `h`) at z = 12, straight, or
/// bent so that the two meet smoothly. At the end `top` or the bottom the corner is cut by two bevels
/// that lean `0.6 x` and `0.9 x + 0.5 y` into it.
fn twisted(h: f64, smooth: bool, top: bool) -> Brep {
    let doc = Document::default();
    let mut own = PlainCx::new();
    let section = |z: f64, h: f64| {
        let p = [[-6.0, -8.0], [6.0, -8.0], [6.0, h], [0.0, 0.0], [-6.0, 0.0]]
            .map(|[x, y]| Point2::new(x, y));
        let side = |k: usize| {
            let (a, b) = (p[k], p[(k + 1) % 5]);
            if k != 2 || !smooth {
                return Segment::line(a, b);
            }
            // the circle through both that is level at the origin
            let r = (36.0 + h * h) / (2.0 * h);
            let turn = 2.0 * scx_num::fmath::atan2(h.abs(), 6.0);
            let (from, sweep) = if h > 0.0 {
                (turn - core::f64::consts::FRAC_PI_2, -turn)
            } else {
                (core::f64::consts::FRAC_PI_2 - turn, turn)
            };
            crate::sc::arc([0.0, r], r.abs(), from, sweep)
        };
        let at = Frame::new(Point3::new(0.0, 0.0, z), UP, X).unwrap();
        scx_make::loft::Section::new(at, (0..5).map(side).collect())
    };
    let sections = [section(0.0, 1.0), section(12.0, h)];
    let how = scx_make::loft::Loft::new(scx_make::loft::LoftRules::as_saved());
    let made = scx_make::loft::loft(&sections, &how, &mut own.cx(&doc));
    let mut b = made.unwrap().body;
    let (z, way) = if top { (12.0, 1.0) } else { (0.0, -1.0) };
    for [p, q] in [[0.6, 0.0], [0.9, 0.5]] {
        let n = Vec3::new(p, q, way);
        let n = n * (1.0 / n.length());
        let x = Vec3::new(way, 0.0, -p);
        let x = x * (1.0 / x.length());
        let at = Point3::new(0.0, 0.0, z) - (x + n.cross(x)) * 30.0;
        b = less(&b, &block(at, n, x, [60.0, 60.0, 40.0]));
    }
    b
}

/// The edge of the side y = 0 at the bottom, whose end is concave: the wall there runs on out past the
/// side, though in the middle of the edge between them it falls back. The blend ends flat at the
/// corner. Run on past it, it cut a groove along under the wall: 0.2 to 6 more of a round or bevel 1 to 5 wide.
#[test]
fn a_blend_ends_flat_where_the_wall_past_it_turns_concave_at_the_end() {
    for (h, smooth) in [(-0.5, false), (-1.5, false), (-3.0, false), (-1.0, true)] {
        let b = twisted(h, smooth, false);
        let edge = edges(&b, &[Point3::new(-3.0, 0.0, 0.0)]);
        for (kind, size) in [(Kind::Round, 1.0), (Kind::Round, 2.0), (Kind::Bevel, 2.0)] {
            let what = format!("{h} {smooth} {kind:?} {size}");
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let made = blended(&b, asked(edge.clone(), kind, size), proofs, true)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let took = vol(&b) - vol(&made);
                let want = taken(kind, size, |_, _| 6.0);
                assert!((took - want).abs() < 1e-4, "{what}: {took}, not {want}");
                let doc = Document::default();
                let mut plain = PlainCx::new();
                let report = scx_check::check(&made, &mut plain.cx(&doc), Scope::Full).unwrap();
                assert!(report.is_clean(), "{what}: {report:?}");
            }
        }
    }
}

/// The same edge at the top, where the wall falls back from the side at the end, and farther down comes
/// out past it: at a depth of 4 (`h` = -0.5) or 6 (the bent wall). A blend that ends above that
/// is cut at each face, whichever way the edge between them bends in its middle; one that reaches it is
/// refused, and names the wall.
#[test]
fn a_blend_runs_past_a_wall_that_turns_only_where_it_turns_below_the_blend() {
    for (h, smooth, turns) in [(-0.5, false, 4.0), (-3.0, false, 9.0), (-1.0, true, 6.0)] {
        let b = twisted(h, smooth, true);
        let edge = edges(&b, &[Point3::new(-3.0, 0.0, 12.0)]);
        for (kind, size) in [
            (Kind::Round, 1.0),
            (Kind::Round, 3.0),
            (Kind::Bevel, 3.0),
            (Kind::Round, 5.0),
            (Kind::Round, 7.0),
        ] {
            let what = format!("{h} {smooth} {kind:?} {size}");
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let made = blended(&b, asked(edge.clone(), kind, size), proofs, true);
                if size > turns {
                    let refused = made.map(|m| vol(&b) - vol(&m)).expect_err(&what);
                    let InsertError::EndFaces { cause, .. } = &refused else {
                        panic!("{what}: {refused:?}");
                    };
                    assert!(
                        matches!(
                            **cause,
                            InsertError::Unrolled {
                                why: RollWhy::Leans { .. },
                                ..
                            }
                        ),
                        "{what}: {refused:?}"
                    );
                    continue;
                }
                let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let took = vol(&b) - vol(&made);
                if !smooth {
                    // `u` in from the side and `down` from the top
                    let want = taken(kind, size, |u, down| {
                        let out = 1.0 + (h - 1.0) * (12.0 - down) / 12.0;
                        let wall = 6.0 * u / -out;
                        6.0 + (down / 0.6).min((down + 0.5 * u) / 0.9).min(wall).min(6.0)
                    });
                    assert!((took - want).abs() < 3e-3, "{what}: {took}, not {want}");
                }
                assert!(
                    took > taken(kind, size, |_, _| 6.0) + 0.03,
                    "{what}: {took}"
                );
                let doc = Document::default();
                let mut plain = PlainCx::new();
                let report = scx_check::check(&made, &mut plain.cx(&doc), Scope::Full).unwrap();
                assert!(report.is_clean(), "{what}: {report:?}");
            }
        }
    }
}
