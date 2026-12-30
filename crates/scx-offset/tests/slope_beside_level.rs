// Written for solidcorex. Apache-2.0.
//! A slope moved up past the level of a flat face beside it (row `PF10599`). A wall parts the two, so
//! the slope goes on up between its own sides; it was cut off flat at that level. Volumes are worked
//! out by hand from the planes.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::Motion;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn block(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    scx_make::block(&at, size.map(mm), cx).unwrap().body
}

/// The half space over the plane `z = a x + b y + c`, as a large block.
fn over([a, b, c]: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let up = Vec3::new(-a, -b, 1.0);
    let f = Frame::new(Point3::new(0.0, 0.0, c), up, Vec3::new(1.0, 0.0, a)).unwrap();
    let o = f.origin() - f.x().as_vec() * 150.0 - f.y().as_vec() * 150.0;
    let f = Frame::new(o, f.z().as_vec(), f.x().as_vec()).unwrap();
    scx_make::block(&f, [mm(300.0); 3], cx).unwrap().body
}

/// A plate 40 by 40 by 20, x and y from -20, cut down to `plane` over x > 0.
fn plate(plane: [f64; 3]) -> Brep {
    with_cx(Proofs::Prove, |cx| {
        let plate = block([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0], cx);
        let part = block([0.0, -30.0, -40.0], [30.0, 60.0, 100.0], cx);
        let off = over(plane, cx);
        let off = boolean(&part, &off, BooleanOp::Intersect, cx).unwrap().body;
        boolean(&plate, &off, BooleanOp::Subtract, cx).unwrap().body
    })
}

/// The volume of a clean solid.
fn clean_volume(body: &Brep, what: &str) -> f64 {
    let check = with_cx(Proofs::Prove, |cx| {
        scx_check::check(body, cx, Scope::Full).unwrap()
    });
    assert!(
        check.is_clean() && check.class == Class::Solid,
        "{what}: {check:?}"
    );
    let made = volume(
        body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    made.unwrap().value
}

/// The slope's far corner starts at z 19 under the other half's top at 20 and climbs past it from a
/// rise of 1 on; from 11 on the slope is over all of the wall between them. From a rise of 3 on it is
/// over the bottom everywhere, and its middle is at z 8 + rise.
#[test]
fn a_slope_goes_on_up_past_the_level_beside_it() {
    let body = plate([0.5, 0.3, 3.0]);
    let up = Vec3::new(-0.5, -0.3, 1.0);
    let n = up * (1.0 / up.length());
    let mut on = body.faces().filter(|f| {
        f.outward_flat()
            .is_some_and(|(_, m)| (m - n).length() < 1e-9)
    });
    let slope: FaceId = on.next().unwrap().id();
    assert!(on.next().is_none());
    for rise in [3.0, 10.9, 12.0, 14.0, 17.0] {
        let want = 16000.0 + 800.0 * (8.0 + rise);
        let by = mm(rise / up.length());
        let whole = Motion::Translate(Vec3::Z * rise);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = with_cx(proofs, |cx| {
                [
                    direct::move_faces(&body, &[slope], Motion::Offset(by), cx).map(|d| d.body),
                    direct::move_faces(&body, &[slope], whole, cx).map(|d| d.body),
                    offset_faces(&body, &[(slope, by)], Join::Extend, cx).map(|d| d.body),
                ]
            });
            for (way, made) in ["move", "whole", "offset"].into_iter().zip(made) {
                let what = format!("up {rise}, {way}, {proofs:?}");
                let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let has = clean_volume(&made, &what);
                assert!((has - want).abs() < 1e-9 * want, "{what}: {has} for {want}");
            }
        }
    }
}

/// A 12 by 12 plate, 4 thick, carrying a bar 2 wide which leans 6 over its height of 8.
/// Cut it out of a taller block or extrude the entire outline in one piece (#2653).
fn leaning_bar(cut: bool) -> Brep {
    leaning_bar_at(cut, 0.0)
}

/// [`leaning_bar`] with its sole at the height `up`.
fn leaning_bar_at(cut: bool, up: f64) -> Brep {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    with_cx(Proofs::Prove, |cx| {
        let prism = |points: &[[f64; 2]], pad: f64, cx: &mut Cx<'_>| {
            let at = |&[x, z]: &[f64; 2]| Point2::new(x, z);
            let edges = points
                .iter()
                .zip(points.iter().cycle().skip(1))
                .map(|(p, q)| Segment::line(at(p), at(q)))
                .collect();
            let region = Region::new(edges, vec![], cx.doc.resolution()).unwrap();
            let plane = Frame::new(Point3::new(0.0, 0.0, up), -Vec3::Y, Vec3::X).unwrap();
            let span = scx_make::Span::new(mm(-12.0 - pad), mm(pad));
            scx_make::extrude(&region, &plane, span, cx).unwrap().body
        };
        if cut {
            let stock = block([0.0, 0.0, up], [12.0, 12.0, 14.0], cx);
            let tool = prism(
                &[
                    [-1., 4.],
                    [2., 4.],
                    [8., 12.],
                    [10., 12.],
                    [4., 4.],
                    [13., 4.],
                    [13., 15.],
                    [-1., 15.],
                ],
                1.0,
                cx,
            );
            boolean(&stock, &tool, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        } else {
            prism(
                &[
                    [0., 0.],
                    [12., 0.],
                    [12., 4.],
                    [4., 4.],
                    [10., 12.],
                    [8., 12.],
                    [2., 4.],
                    [0., 4.],
                ],
                0.0,
                cx,
            )
        }
    })
}

/// The bar's top is 2 by 12 at every height. Its side is 10 by 12 (a run of 6, rise of 8)
/// wherever it stands between the top and the plate. The sole is 12 square. Each volume
/// change is therefore exactly the corresponding area times the signed normal displacement.
#[test]
fn a_flat_face_moves_by_exactly_the_resolution() {
    for cut in [true, false] {
        let body = leaning_bar(cut);
        let before = clean_volume(&body, "before");
        assert!((before - (12. * 4. + 2. * 8.) * 12.).abs() < 1e-9);
        let zone = body.resolution().zone().mm();
        for (n, area) in [
            (Vec3::Z, 24.),
            (-Vec3::Z, 144.),
            (Vec3::new(0.8, 0., -0.6), 120.),
        ] {
            let mut matching = body.faces().filter(|f| {
                f.outward_flat().is_some_and(|(p, m)| {
                    (m - n).length() < 1e-10 && (n != Vec3::Z || (p.z - 12.).abs() < 1e-10)
                })
            });
            let id = matching.next().unwrap().id();
            assert!(matching.next().is_none());
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for step in [0.9 * zone, zone, 1.1 * zone] {
                    for d in [step, -step] {
                        let shift = Motion::Translate(n * d);
                        let offset = Motion::Offset(mm(d));
                        let made = with_cx(proofs, |cx| {
                            [
                                scx_local::move_faces(&body, &[id], shift, cx).unwrap().body,
                                direct::move_faces(&body, &[id], shift, cx).unwrap().body,
                                direct::move_faces(&body, &[id], offset, cx).unwrap().body,
                                offset_faces(&body, &[(id, mm(d))], Join::Extend, cx)
                                    .unwrap()
                                    .body,
                            ]
                        });
                        // Below the resolution a translation within the same plane is ignored.
                        // A normal offset and the direct edit of the sole already take that step.
                        let local = if step < zone { 0. } else { d };
                        let direct = if n == -Vec3::Z { d } else { local };
                        let asks = [
                            ("local", local),
                            ("direct", direct),
                            ("normal", d),
                            ("offset", d),
                        ];
                        for ((way, travel), result) in asks.into_iter().zip(made) {
                            let what = format!("cut {cut}, {n:?}, {d}, {way}, {proofs:?}");
                            let got = clean_volume(&result, &what) - before;
                            let want = area * travel;
                            assert!((got - want).abs() < 1e-9, "{what}: {got} for {want}");
                        }
                    }
                }
            }
        }
    }
}

/// A 20 by 20 by 12 block with one top edge rounded by 3, its top pushed by exactly the resolution: the
/// round goes with it at its size, so the volume changes by the step times 20 by 20. The edit that takes
/// the round off asks the same question as the move, whether the top moves at all, and the two agree
/// also on a block that leans, where the step rounds to a last digit under the resolution.
#[test]
fn a_round_goes_with_a_face_moved_by_exactly_the_resolution() {
    use scx_blend::{BlendAsk, Size, blend};
    use scx_num::fmath::{cos, sin};
    use scx_surface::blend::Section;

    let zone = Document::default().resolution().zone().mm();
    let mut under = 0;
    for i in 0..12 {
        let i = f64::from(i);
        let z = Vec3::new(sin(7.0 * i), cos(11.0 * i) - 1.0, 1.2 + cos(i));
        let at = Frame::new(Point3::new(3.0 * i, -i, 2.0), z, Vec3::new(0.9, 0.3, -0.2)).unwrap();
        let on = |x: f64, y: f64, z: f64| {
            at.origin() + at.x().as_vec() * x + at.y().as_vec() * y + at.z().as_vec() * z
        };
        let body = with_cx(Proofs::Prove, |cx| {
            let block = scx_make::block(&at, [20.0, 20.0, 12.0].map(mm), cx).unwrap();
            let middle = on(20.0, 10.0, 12.0);
            let mid = |e: &scx_brep::Edge<'_>| {
                let [p, q] = e.ends().map(|v| block.body.vertex(v).unwrap().point());
                (p + (q - p) * 0.5 - middle).length() < 1e-9
            };
            let ask = BlendAsk {
                edges: vec![block.body.edges().find(mid).unwrap().id()],
                size: Size::Radius(mm(3.0)),
                section: Section::Circle,
            };
            blend(&block.body, &[ask], cx).unwrap().done.body
        });
        let before = clean_volume(&body, "before");
        let up = at.z().as_vec();
        let is_top = |f: &scx_brep::Face<'_>| {
            f.outward_flat()
                .is_some_and(|(_, n)| (n - up).length() < 1e-9)
        };
        let top = body.faces().find(is_top).unwrap();
        let n = top.outward_flat().unwrap().1;
        under += usize::from((n * zone).dot(n) < zone);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for step in [zone, -zone] {
                let by = Motion::Translate(n * step);
                let made = with_cx(proofs, |cx| {
                    direct::move_faces(&body, &[top.id()], by, cx).unwrap().body
                });
                let what = format!("block {i}, step {step}, {proofs:?}");
                let got = clean_volume(&made, &what) - before;
                assert!((got - 400.0 * step).abs() < 1e-6, "{what}: {got}");
            }
        }
    }
    assert!(under > 0, "no step rounds to under the resolution");
}

/// The direct edit goes by the step alone too, wherever the body stands: a block far out in a leaning
/// frame is moved by exactly the resolution, though the step rounds to under it, and the top of a bar at a
/// height of 3e7 is not moved by 0.99 of it, though what is stored there rounds to more.
#[test]
fn a_direct_step_counts_the_same_far_from_the_origin() {
    use scx_num::fmath::{cos, sin};
    let zone = Document::default().resolution().zone().mm();
    let high = |b: &Brep, from: Point3, n: Vec3| {
        let up = b.vertices().map(|v| (v.point() - from).dot(n));
        up.fold(f64::NEG_INFINITY, f64::max)
    };
    let z = Vec3::new(sin(224.0), cos(352.0), 0.3 + sin(96.0));
    let at = Point3::new(1e8, 1e8, 1e8);
    let at = Frame::new(at, z, Vec3::new(0.3, 0.9, -0.2)).unwrap();
    let far = with_cx(Proofs::Prove, |cx| {
        scx_make::block(&at, [mm(10.0); 3], cx).unwrap()
    });
    let n = far.body.face(far.faces.top).unwrap().outward_flat();
    let n = n.unwrap().1;
    assert!((n * zone).dot(n) < zone);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for step in [zone, -zone] {
            let by = Motion::Translate(n * step);
            let made = with_cx(proofs, |cx| {
                direct::move_faces(&far.body, &[far.faces.top], by, cx).unwrap()
            });
            let went = high(&made.body, at.origin(), n) - high(&far.body, at.origin(), n);
            assert!((went - step).abs() < 1e-7, "{step} {proofs:?}: {went}");
        }
    }
    let bar = leaning_bar_at(false, 3e7);
    let top = bar.faces().find(|f| {
        f.outward_flat()
            .is_some_and(|(p, n)| n == Vec3::Z && p.z > 3e7 + 10.0)
    });
    let top = top.unwrap().id();
    for (step, moves) in [(0.99 * zone, false), (zone, true)] {
        let by = Motion::Translate(Vec3::Z * step);
        let made = with_cx(Proofs::Prove, |cx| {
            direct::move_faces(&bar, &[top], by, cx).unwrap().body
        });
        let sole = Point3::new(0.0, 0.0, 3e7);
        let went = high(&made, sole, Vec3::Z) - high(&bar, sole, Vec3::Z);
        let want = if moves { step } else { 0.0 };
        assert!(
            (went - want).abs() < 1e-8 * f64::from(u8::from(moves)) + 1e-12,
            "{step}: {went}"
        );
    }
}

/// The direct edit leaves a leaning face where it is under a slide exactly in its plane, however long.
#[test]
fn a_direct_slide_of_any_length_is_no_step() {
    let bar = leaning_bar_at(false, 0.0);
    let leaning = bar.faces().find_map(|f| {
        let n = f.outward_flat()?.1;
        let lean = [n.x, n.y, n.z].iter().filter(|c| c.abs() > 0.01).count();
        (lean == 2).then_some((f.id(), n))
    });
    let (face, n) = leaning.unwrap();
    // Exactly square to the normal, and a power of two keeps it so.
    let along = if n.x == 0.0 {
        Vec3::new(0.0, n.z, -n.y)
    } else if n.y == 0.0 {
        Vec3::new(n.z, 0.0, -n.x)
    } else {
        Vec3::new(n.y, -n.x, 0.0)
    };
    for power in [27, 37, 40, 500] {
        let by = Motion::Translate(along * scx_num::fmath::powi(2.0, power));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = with_cx(proofs, |cx| {
                direct::move_faces(&bar, &[face], by, cx).unwrap()
            });
            assert!(made.changes.is_empty(), "{power} {proofs:?}");
        }
    }
}
