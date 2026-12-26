// Written for solidcorex. Apache-2.0.
//! The pin's offset and thicken changes between d917cbe37f and 0b976da3bc (row PF8955) on sheets and
//! nets: each on a plain body against a closed form.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::Motion;
use scx_make::{Span, cylinder, extrude, nurbs_sheet};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, Thicken, offset_faces, offset_sheets, thicken};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn short(e: &dyn core::fmt::Debug) -> String {
    format!("{e:?}").chars().take(300).collect()
}

fn acc() -> RelAccuracy {
    RelAccuracy::new(1e-10).unwrap()
}

fn vol(b: &Brep) -> f64 {
    let (s, mut n) = (&mut Scratch::new(), Budget::unlimited());
    volume(b, acc(), s, &mut n, &Stop::new()).unwrap().value
}

fn total_area(b: &Brep) -> f64 {
    let (s, mut n) = (&mut Scratch::new(), Budget::unlimited());
    area(b, acc(), s, &mut n, &Stop::new()).unwrap().value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import))
        .unwrap()
        .class
}

fn prism(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let region = Region::new(segs, vec![], Document::default().resolution()).unwrap();
    with_cx(|cx| extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), cx))
        .unwrap()
        .body
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    let p = [[0.0, 0.0], [s[0], 0.0], [s[0], s[1]], [0.0, s[1]]]
        .map(|[x, y]| Point2::new(o[0] + x, o[1] + y));
    let segs = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
    prism(segs.collect(), o[2], o[2] + s[2])
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The only plane face square to z at `z`, or the only face not on a plane for `None`.
fn level(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| {
            let bx = f.bounding_box().unwrap();
            (bx.min().z - z).abs() < 1e-3 && (bx.max().z - z).abs() < 1e-3
        })
        .unwrap()
        .id()
}

fn edge(b: &Brep, p: Point3) -> EdgeId {
    let away = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=40)
            .map(|i| {
                let t = interval.min() + f64::from(i) / 40.0 * interval.length();
                (curve.point(t) - p).length()
            })
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    let near = |a: &scx_brep::Edge<'_>, b: &scx_brep::Edge<'_>| away(a).total_cmp(&away(b));
    b.edges().min_by(near).unwrap().id()
}

/// The faces of `b` but `keep` taken off.
fn only(b: &Brep, keep: impl Fn(FaceId) -> bool) -> Brep {
    let drop: Vec<_> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| !keep(f))
        .collect();
    with_cx(|cx| scx_local::remove_faces(b, &drop, cx))
        .unwrap()
        .done
        .body
}

/// The walls of `sheet`, `t` thick to each side: clean solids whose volumes together are
/// `2 area t`, up to `t^3` (Steiner), and each within `bent` of `area t`.
fn walls(what: &str, sheet: &Brep, t: f64, bent: f64, tol: f64, wrong: &mut Vec<String>) {
    let a = total_area(sheet);
    let mut both = 0.0;
    for how in [Thicken::Out(mm(t)), Thicken::In(mm(t))] {
        match with_cx(|cx| thicken(sheet, how, Join::Extend, cx)) {
            Err(e) => wrong.push(format!("{what} {how:?}: refused {}", short(&e))),
            Ok(d) => {
                let (v, c) = (vol(&d.body), class(&d.body));
                both += v;
                if c != Class::Solid || (v / (a * t) - 1.0).abs() > bent + tol {
                    let n = d.body.faces().count();
                    wrong.push(format!(
                        "{what} {how:?}: {c:?} {v} for {}, {n} faces",
                        a * t
                    ));
                }
            }
        }
    }
    if (both / (2.0 * a * t) - 1.0).abs() > tol {
        wrong.push(format!("{what} {t}: both {both} for {}", 2.0 * a * t));
    }
}

/// Solidcore's #38617: the hollow tops of slots a cylinder cut. Such a cover bends one way only, so a wall `t` thick is within `t / (2 r)` of `area t`.
#[test]
fn the_cover_of_a_slot_with_a_hollow_top_thickens_and_offsets_to_either_side() {
    let mut wrong = Vec::new();
    for (w, l, r) in [
        (3.5, 3.8, 20.5),
        (3.178_543_3, 2.921_806_3, 20.509_15),
        (
            5.126_315_738_991_209,
            7.724_663_731_574_385,
            21.892_059_637_610_437,
        ),
    ] {
        let high = r + 3.0;
        let p = |x, y| Point2::new(x, y);
        let segs = vec![
            Segment::line(p(w, -l), p(w, l)),
            Segment::arc(p(0.0, l), p(w, l), p(-w, l), Sense::Forward),
            Segment::line(p(-w, l), p(-w, -l)),
            Segment::arc(p(0.0, -l), p(-w, -l), p(w, -l), Sense::Forward),
        ];
        let y = Frame::new(Point3::new(0.0, -50.0, high), Vec3::Y, Vec3::X).unwrap();
        let tool = with_cx(|cx| cylinder(&y, mm(r), mm(100.0), cx))
            .unwrap()
            .body;
        let cup = op(&prism(segs, 0.0, high), &tool, BooleanOp::Subtract);
        let top = cup
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9))
            .unwrap()
            .id();
        let cover = only(&cup, |f| f == top);
        let a = total_area(&cover);
        let of = format!("slot {w}, area {a}");
        for t in [0.02, 0.05, 0.1, 0.2, 0.3] {
            walls(&of, &cover, t, t / (2.0 * r), 1e-4, &mut wrong);
            let mut both = 0.0;
            for d in [t, -t] {
                let asks: Vec<_> = cover.faces().map(|f| (f.id(), mm(d))).collect();
                match with_cx(|cx| offset_sheets(&cover, &asks, 0.01, cx)) {
                    Err(e) => wrong.push(format!("{of} sheet {d}: refused {}", short(&e))),
                    Ok(s) => both += total_area(&s.done.body),
                }
            }
            if (both / (2.0 * a) - 1.0).abs() > 1e-4 {
                wrong.push(format!("{of} sheets {t}: {both} for {}", 2.0 * a));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Solidcore's #37507: a cubic patch over a 3 x 3 square with one inner control point raised is a
/// height over its plane and nowhere folds, however steep it is.
#[test]
fn a_steep_bump_over_a_square_thickens() {
    let mut wrong = Vec::new();
    for (high, t) in [(1.0, 0.02), (5.0, 0.02), (20.0, 0.02)] {
        let pts = (0..16_u32)
            .map(|n| {
                let z = if n == 5 { high } else { 0.0 };
                [f64::from(n / 4), f64::from(n % 4), z]
            })
            .collect();
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let s = NurbsSurface::new(k.clone(), k, Net::new(4, 4, pts).unwrap(), None).unwrap();
        let sheet = with_cx(|cx| nurbs_sheet(s, None, cx)).unwrap().body;
        walls(&format!("bump {high}"), &sheet, t, 0.1, 1e-3, &mut wrong);
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Solidcore's #37929: a box whose top is a net, flat or with one corner `raised` by less than the
/// tolerance or a little more: the top moved out and in. A bilinear corner adds a quarter of the
/// raise over the 200 mm2.
#[test]
fn a_top_on_a_flat_net_moves_as_a_plane_does() {
    let mut wrong = Vec::new();
    for (degree, spans) in [(1, 1), (3, 2)] {
        for raised in [0.0, 1e-7, 1e-6, 1e-5] {
            let b = block([0.0; 3], [20.0, 10.0, 8.0]);
            let top = level(&b, 8.0);
            let made = with_cx(|cx| {
                let how = ((degree, degree), (spans, spans));
                scx_local::rebuild_face(&b, top, how.0, how.1, 1e-9, cx)
            });
            let b = match made {
                Ok(m) => m.done.body,
                Err(e) => {
                    wrong.push(format!("{degree} net: {}", short(&e)));
                    continue;
                }
            };
            let top = level(&b, 8.0);
            let lift = |cx: &mut Cx<'_>| {
                let net = scx_local::surface_net(&b, top, 1000).unwrap();
                let at = net.surface.points().get(0, 0).copied().unwrap();
                let to = [at[0], at[1], at[2] + raised];
                scx_local::move_face_cvs(&b, top, &[((0, 0), to)], cx)
            };
            let b = if raised == 0.0 {
                b.clone()
            } else {
                match with_cx(lift) {
                    Ok(m) => m.body,
                    Err(e) => {
                        wrong.push(format!("{degree} raised {raised}: {}", short(&e)));
                        continue;
                    }
                }
            };
            let (top, was) = (level(&b, 8.0), vol(&b));
            let kind = matches!(b.face(top).unwrap().surface(), Surface::Nurbs(_));
            for d in [2.0, -2.0] {
                match with_cx(|cx| offset_faces(&b, &[(top, mm(d))], Join::Extend, cx)) {
                    Err(e) => wrong.push(format!(
                        "degree {degree}, raised {raised}, net {kind}, by {d}: refused {}",
                        short(&e)
                    )),
                    Ok(m) => {
                        let (v, c) = (vol(&m.body), class(&m.body));
                        if (v - was - 200.0 * d).abs() > 1e-6 + 2e3 * raised || c != Class::Solid {
                            wrong.push(format!(
                                "degree {degree}, raised {raised} by {d}: {c:?} {v}"
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Solidcore's #38647: the top of a plate whose far side is one cubic, copied out as a sheet. The
/// area under the cubic is 20 (10 + 13 + 11 + 10) / 4 = 220.
#[test]
fn the_flat_top_of_a_plate_with_a_cubic_side_offsets_as_a_sheet() {
    let p = |x, y| Point2::new(x, y);
    let b = prism(
        vec![
            Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
            Segment::line(p(20.0, 0.0), p(20.0, 10.0)),
            Segment::Cubic {
                start: p(20.0, 10.0),
                c1: p(40.0 / 3.0, 11.0),
                c2: p(20.0 / 3.0, 13.0),
                end: p(0.0, 10.0),
            },
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ],
        0.0,
        3.0,
    );
    for (z, d) in [(3.0, -1.0), (3.0, 2.0), (0.0, 1.0)] {
        let ask = [(level(&b, z), mm(d))];
        let made = with_cx(|cx| offset_sheets(&b, &ask, 0.01, cx)).unwrap();
        let (a, bx) = (
            total_area(&made.done.body),
            made.done.body.bounding_box().unwrap(),
        );
        let at = if z > 0.0 { z + d } else { z - d };
        assert!((a - 220.0).abs() < 1e-6, "{z} {d}: {a}");
        assert!(
            (bx.min().z - at).abs() < 1e-4 && (bx.max().z - at).abs() < 1e-4,
            "{bx:?}"
        );
    }
}

/// Solidcore's #38657: `n` x `n` cells of 45 x 45, each a plate 2 thick over a 40 x 40 x 4 pad with
/// its four lower edges chamfered 2, every chamfer moved in at once by 0.25: a chamfer `d` wide
/// takes `d^2 / 2` along 40, and two share `d^3 / 3` at a corner.
#[test]
fn many_chamfers_moved_at_once_are_right() {
    let cell = |d: f64| 4050.0 + 6400.0 - 80.0 * d * d + 4.0 / 3.0 * d * d * d;
    for n in [1_u32, 2, 3] {
        let side = 45.0 * f64::from(n);
        let mut b = block([0.0, 0.0, 4.0], [side, side, 2.0]);
        let mut at = Vec::new();
        for i in 0..n * n {
            let (x, y) = (2.5 + 45.0 * f64::from(i % n), 2.5 + 45.0 * f64::from(i / n));
            b = op(&b, &block([x, y, 0.0], [40.0, 40.0, 4.0]), BooleanOp::Union);
            let mids = [[20.0, 0.0], [20.0, 40.0], [0.0, 20.0], [40.0, 20.0]];
            let ask = BlendAsk {
                edges: mids
                    .map(|[u, v]| edge(&b, Point3::new(x + u, y + v, 0.0)))
                    .to_vec(),
                size: Size::ChordWidth(mm(2.0 * core::f64::consts::SQRT_2)),
                section: Section::Chord,
            };
            b = with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx))
                .unwrap()
                .done
                .body;
            at.push((x, y));
        }
        let leaning = |f: &scx_brep::Face<'_>| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec().z.abs();
                z > 0.1 && z < 0.9
            }
            _ => false,
        };
        let asks: Vec<_> = b
            .faces()
            .filter(leaning)
            .map(|f| (f.id(), mm(-0.25)))
            .collect();
        assert_eq!(asks.len(), 4 * at.len());
        let was = f64::from(n * n) * cell(2.0);
        assert!((vol(&b) - was).abs() < 1e-6 * was, "{} for {was}", vol(&b));
        let made = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx))
            .unwrap()
            .body;
        let want = f64::from(n * n) * cell(2.0 + 0.25 * core::f64::consts::SQRT_2);
        assert!(
            (vol(&made) - want).abs() < 1e-6 * want,
            "{} for {want}",
            vol(&made)
        );
    }
}

/// Solidcore's #35392: the top of a 40 x 30 x 20 block moved down 25.
#[test]
fn a_top_moved_past_the_floor_is_refused() {
    let b = block([0.0; 3], [40.0, 30.0, 20.0]);
    let by = Motion::Translate(Vec3::new(0.0, 0.0, -25.0));
    let top = level(&b, 20.0);
    let said = with_cx(|cx| scx_offset::direct::move_faces(&b, &[top], by, cx))
        .map(|d| vol(&d.body))
        .map_err(|e| format!("{e} | {e:?}"));
    assert!(said.is_err(), "{said:?}");
}
