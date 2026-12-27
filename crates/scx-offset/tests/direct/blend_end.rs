// Written for solidcorex. Apache-2.0.
//! The end of a blend round a cylinder, where a flat stops the cylinder's
//! wall, moved along the blend: the cylinder shows beside it (PF9536).
//! And that end moved with the flat, in either order (PF9537).
use super::*;
use scx_brep::op::{Proofs, Settings};
use scx_num::fmath;
use std::f64::consts::PI;

const R: f64 = 11.;
const C: f64 = 0.3;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Part {
    /// A round bar with two flats, its lower end blended.
    Bar,
    /// The same bar standing on a plate, blended at its foot.
    Foot,
    /// Its hole through the plate, blended at the lower mouth.
    Bore,
}

/// The part with its flat at `y`, the arc past the positive X axis
/// blended, and the end of the blend at the flat.
fn part(kind: Part, y: f64, round: bool, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let mut block = |at: Point3, size: [f64; 3]| {
        let on = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&on, size.map(mm), cx).unwrap().body
    };
    let keep = block(Point3::new(-9., y - 30., -2.), [30., 30., 30.]);
    let plate = match kind {
        Part::Foot => block(Point3::new(-22., -22., -17.), [44., 44., 17.]),
        _ => block(Point3::new(-22., -22., 0.), [44., 44., 17.]),
    };
    let (low, tall) = match kind {
        Part::Bar => (0., 17.),
        _ => (-1., 19.),
    };
    let on = Frame::new(Point3::new(0., 0., low), Vec3::Z, Vec3::X).unwrap();
    let bar = scx_make::cylinder(&on, mm(R), mm(tall), cx).unwrap().body;
    let mut join = |a: &Brep, b: &Brep, op| scx_boolean::boolean(a, b, op, cx).unwrap().body;
    let bar = join(&keep, &bar, scx_boolean::BooleanOp::Intersect);
    let b = match kind {
        Part::Bar => bar,
        Part::Foot => join(&plate, &bar, scx_boolean::BooleanOp::Union),
        Part::Bore => join(&plate, &bar, scx_boolean::BooleanOp::Subtract),
    };
    let x = (R * R - y * y).sqrt();
    let edge = b
        .edges()
        .find(|e| {
            let ends = [e.start().point(), e.end().point()];
            let corner = Point3::new(x, y, 0.);
            matches!(
                e.shape(),
                scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(_),
                    ..
                }
            ) && ends.iter().all(|p| p.z.abs() < 1e-6)
                && ends.iter().any(|p| p.distance(corner) < 1e-6)
        })
        .unwrap()
        .id();
    let ask = if round {
        BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(C)),
            section: Section::Circle,
        }
    } else {
        BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(C))),
            section: Section::Chord,
        }
    };
    let b = scx_blend::blend(&b, &[ask], cx).unwrap().done.body;
    let end = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p) if {
                let n = p.frame().z().as_vec();
                (n.x * y / R - n.y * x / R).abs() > 0.999
            }) && f.uses().count() == 3
        })
        .unwrap()
        .id();
    (b, end)
}

fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let step = (b - a) / 64.;
    let weight = |i: i32| match i {
        0 | 64 => 1.,
        i if i % 2 == 0 => 2.,
        _ => 4.,
    };
    let sum: f64 = (0..=64)
        .map(|i| weight(i) * f(a + step * f64::from(i)))
        .sum();
    sum * step / 3.
}

/// What the blend takes off or puts on between the radial plane at the
/// corner and the one `d` along the blend, layer by layer in height. At
/// the height `z` it reaches from the cylinder to a circle `w` away.
fn strip(kind: Part, round: bool, d: f64) -> f64 {
    // Eased at both ends: a round's section stands upright at the wall.
    let ease = |s: f64| (1. - fmath::cos(PI * s)) / 2.;
    simpson(0., 1., |s| {
        let z = C * ease(s);
        let slope = C * PI * fmath::sin(PI * s) / 2.;
        let w = if round {
            C - (C * C - (C - z) * (C - z)).sqrt()
        } else {
            C - z
        };
        let other = if kind == Part::Bar { R - w } else { R + w };
        let across = |r: f64| simpson(0., d, |t| (r * r - t * t).sqrt());
        slope * (across(R) - across(other)).abs()
    })
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.vertices().count(), b.edges().count(), b.faces().count()]
}

/// No corner beyond the bar: one corner and one edge more, no new face.
#[test]
fn a_blends_end_moved_along_it_stops_on_the_cylinder() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    for kind in [Part::Bar, Part::Foot, Part::Bore] {
        for round in [false, true] {
            for (y, ds) in [(10.99, [1e-3, 0.5]), (10.875, [0.1, 1.])] {
                // The parts on a plate take the most time to check.
                if kind != Part::Bar && y > 10.9 {
                    continue;
                }
                let (b, end) = part(kind, y, round, cx);
                let before = valid(&b, cx);
                for d in ds {
                    // The fill at a foot is material: its end goes into it.
                    let sign = if kind == Part::Foot { -1. } else { 1. };
                    let want = before + sign * strip(kind, round, d);
                    let by = mm(sign * d);
                    let made = direct::move_faces(&b, &[end], Motion::Offset(by), cx).unwrap();
                    no_tool(&made.changes);
                    let [v, e, f] = counts(&b);
                    assert_eq!(counts(&made.body), [v + 1, e + 1, f]);
                    assert_eq!(made.changes.faces.kept(end).len(), 1);
                    let off = valid(&made.body, cx) - want;
                    assert!(off.abs() < 1e-7, "{kind:?} {round} {y} {d}: {off}");
                    // The face offset makes the same body.
                    let asks = [(end, by)];
                    let offset =
                        scx_offset::offset_faces(&b, &asks, scx_offset::Join::Extend, cx).unwrap();
                    assert_eq!(counts(&offset.body), counts(&made.body));
                    let off = valid(&offset.body, cx) - want;
                    assert!(off.abs() < 1e-7, "{kind:?} {round} {y} {d}: {off}");
                }
            }
        }
    }
}

/// Turned, far off, and a hundred times larger, the strip is the same.
#[test]
fn a_blends_end_stops_on_the_cylinder_wherever_the_part_lies() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let turn = Affine::rotation(Point3::new(0.3, -2., 5.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    let far = Affine::translation(Vec3::new(1e3, -7e2, 4e2)) * turn;
    let large = Affine::uniform_scaling(Point3::ORIGIN, 100.).unwrap();
    for (map, s) in [(far, 1.), (large * turn, 100.)] {
        for round in [false, true] {
            let (b, end) = part(Part::Bar, 10.875, round, cx);
            let mut draft = b.edit();
            draft.transform(&map, &doc).unwrap();
            let b = draft.finish(&doc).unwrap().0;
            let before = valid(&b, cx);
            let made = direct::move_faces(&b, &[end], Motion::Offset(mm(0.5 * s)), cx).unwrap();
            let off = (valid(&made.body, cx) - before) / (s * s * s) - strip(Part::Bar, round, 0.5);
            assert!(off.abs() < 1e-7, "{round} {s}: {off}");
        }
    }
}

/// Where the strip is not made (the local edit alone, spline faces, a hole
/// through the bevel in the way) the move is refused: before, the flat and
/// the bevel ran on past the bar and met there, a lip nobody was told of.
#[test]
fn a_flat_never_runs_on_past_the_bar() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    for y in [10.99, 10.875] {
        let (b, end) = part(Part::Bar, y, false, cx);
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for d in [0.02, 0.1, 0.5] {
            let by = Motion::Offset(mm(d));
            for b in [&b, &twin] {
                let e = scx_local::move_faces(b, &[end], by, cx).unwrap_err();
                assert!(format!("{e:?}").contains("GapDoesNotClose"), "{e:?}");
            }
            let e = direct::move_faces(&twin, &[end], by, cx).unwrap_err();
            assert!(format!("{e:?}").contains("GapDoesNotClose"), "{e:?}");
        }
        // A pin hole up through the bevel, 0.4 along it from the corner.
        let x = (R * R - y * y).sqrt();
        let (ux, uy) = (x / R, y / R);
        let at = Point3::new(10.85 * ux + 0.4 * uy, 10.85 * uy - 0.4 * ux, -1.);
        let on = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let pin = scx_make::cylinder(&on, mm(0.05), mm(3.), cx).unwrap().body;
        let bored = scx_boolean::boolean(&b, &pin, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let e = direct::move_faces(&bored, &[end], Motion::Offset(mm(0.5)), cx).unwrap_err();
        assert!(format!("{e:?}").contains("GapDoesNotClose"), "{e:?}");
        // Short of the hole it is made.
        let before = valid(&bored, cx);
        let made = direct::move_faces(&bored, &[end], Motion::Offset(mm(0.2)), cx).unwrap();
        let off = valid(&made.body, cx) - before - strip(Part::Bar, false, 0.2);
        assert!(off.abs() < 1e-7, "{off}");
    }
}

/// The bar with its flat at `y`, less the bevel from the plane `d` short
/// of the radial one at the corner of the flat at `was`.
fn both_moved(was: f64, y: f64, d: f64) -> f64 {
    let cut = |h: f64| R * R * fmath::acos(h / R) - h * (R * R - h * h).sqrt();
    let bar = 17. * (PI * R * R - cut(y) - cut(9.));
    let corner = fmath::asin(was / R);
    // From the end's plane or the flat, whichever the radius meets first.
    let first = |r: f64| {
        fmath::asin(-d / r).max(if y < r {
            corner - fmath::asin(y / r)
        } else {
            -9.
        })
    };
    let last = |r: f64| corner + PI - fmath::acos(9. / r);
    let layer = |r: f64| r * (r - (R - C)) * (last(r) - first(r));
    // Where the end's plane meets the flat, the one bound takes over from the other.
    let (s, c) = fmath::sin_cos(corner);
    let kink = fmath::hypot((c * y - d) / s, y).clamp(R - C, R);
    let ease = |a: f64, b: f64| {
        simpson(0., 1., |t| {
            let r = a + (b - a) * t * t;
            layer(r) * 2. * t * (b - a)
        })
    };
    bar - ease(R - C, kink) - ease(kink, R)
}

/// The end and the flat moved into the bar by one call give one body,
/// whichever is named first.
#[test]
fn an_end_and_its_flat_move_together_in_either_order() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    for y in [10.99, 10.875] {
        let (b, end) = part(Part::Bar, y, false, cx);
        let flat = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().y.abs() > 0.99999))
            .unwrap()
            .id();
        assert!((valid(&b, cx) - both_moved(y, y, 0.)).abs() < 1e-7);
        for d in [0.02, 0.05, 0.1] {
            let by = Length::from_mm(-d);
            for faces in [[end, flat], [flat, end]] {
                let made = direct::move_faces(&b, &faces, Motion::Offset(by), cx).unwrap();
                let off = valid(&made.body, cx) - both_moved(y, y - d, d);
                assert!(off.abs() < 1e-7, "{y} {d} {faces:?}: {off}");
                let [v, e, f] = counts(&b);
                assert_eq!(counts(&made.body), [v + 1, e + 1, f]);
            }
        }
    }
}

/// `b` with its rim at the corner of the flat at `y` cut at each angle of
/// `cuts` from that corner. The cylinder and the bevel share the rim.
fn split_rim(b: &Brep, y: f64, cuts: &[f64], doc: Document) -> Brep {
    let corner = Point3::new((R * R - y * y).sqrt(), y, C);
    let mut draft = b.edit();
    let e = b
        .edges()
        .find(|e| {
            let round = matches!(
                e.shape(),
                scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(_),
                    ..
                }
            );
            round
                && [e.start(), e.end()]
                    .iter()
                    .any(|v| v.point().distance(corner) < 1e-6)
        })
        .unwrap();
    let scx_brep::EdgeShape::Curve { interval, .. } = e.shape() else {
        panic!("the rim has no curve");
    };
    // The cut farthest off first: the piece at the corner keeps its edge
    // where the rim starts there, and the new one is at it where it ends.
    let first = e.start().point().distance(corner) < 1e-6;
    let mut at = e.id();
    for &a in cuts.iter().rev() {
        let t = if first {
            interval.min() + a
        } else {
            interval.max() - a
        };
        let (_, new) = draft.split_edge(at, t).unwrap();
        if !first {
            at = new;
        }
    }
    draft.finish(&doc).unwrap().0
}

/// A rim divided near the corner, and its spline twin made after that, are
/// the same bodies: no lip by the edge next to the corner being short. The
/// local edit and the twin refuse with geometry promotion on or off, the
/// direct move builds the strip.
#[test]
fn a_divided_rim_lets_no_lip_through() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let plain = &mut plain.cx(&doc);
    for (y, cuts) in [
        (10.875, &[0.01][..]),
        (10.99, &[0.01]),
        (10.875, &[1e-3, 0.01, 0.03]),
    ] {
        let (b, end) = part(Part::Bar, y, false, plain);
        let b = split_rim(&b, y, cuts, doc);
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let before = valid(&b, plain);
        for (proofs, off) in [
            (Proofs::Prove, false),
            (Proofs::Prove, true),
            (Proofs::Sample, false),
            (Proofs::Sample, true),
        ] {
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(off);
            let cx = &mut Cx::new(&doc, &settings, plain.scratch, plain.stop, plain.trace);
            for d in [0.05, 0.2, 0.5] {
                let by = Motion::Offset(mm(d));
                let case = format!("{y} {cuts:?} {proofs:?} {off} {d}");
                let made = direct::move_faces(&b, &[end], by, cx).unwrap();
                let gain = valid(&made.body, cx) - before - strip(Part::Bar, false, d);
                assert!(gain.abs() < 1e-7, "{case}: {gain}");
                assert!(scx_local::move_faces(&b, &[end], by, cx).is_err(), "{case}");
                assert!(
                    scx_local::move_faces(&twin, &[end], by, cx).is_err(),
                    "{case}"
                );
                assert!(direct::move_faces(&twin, &[end], by, cx).is_err(), "{case}");
            }
            let flat = b
                .faces()
                .find(
                    |f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().y.abs() > 0.99999),
                )
                .unwrap()
                .id();
            // The flat's corner slides along the rim, at 0.05 past the cut.
            for faces in [[end, flat], [flat, end]] {
                for d in [1e-4, 0.05] {
                    let by = Motion::Offset(Length::from_mm(-d));
                    let case = format!("{y} {cuts:?} {proofs:?} {off} {d} {faces:?}");
                    let made = direct::move_faces(&b, &faces, by, cx)
                        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    let gap = valid(&made.body, cx) - both_moved(y, y - d, d);
                    assert!(gap.abs() < 1e-7, "{case}: {gap}");
                }
            }
        }
    }
}
