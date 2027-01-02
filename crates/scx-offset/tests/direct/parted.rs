// Written for solidcorex. Apache-2.0.
//! Round bars cut until their two ends met, and the ends set apart again (PF9374).
use super::*;
use scx_brep::op::NotHonoured;

/// The end at height `h + a x + b y` over the frame of a bar, its normal up the axis or down.
fn end(at: &Frame, [h, a, b]: [f64; 3], up: f64) -> Surface {
    let (x, y, z) = (at.x().as_vec(), at.y().as_vec(), at.z().as_vec());
    let n = (z - x * a - y * b) * up;
    let frame = Frame::new(at.origin() + z * h, n, x).unwrap();
    Surface::Plane(scx_surface::Plane::new(frame))
}

/// A bar of radius 10 about the axis of `at` between -3 and 3, its ends then moved to
/// `bottom` and `top`: the body and the two ends in it.
fn cut(at: &Frame, bottom: [f64; 3], top: [f64; 3], cx: &mut Cx<'_>) -> (Brep, [FaceId; 2]) {
    let foot = Frame::new(
        at.origin() - at.z().as_vec() * 3.,
        at.z().as_vec(),
        at.x().as_vec(),
    )
    .unwrap();
    let bar = scx_make::cylinder(&foot, mm(10.), mm(6.), cx).unwrap();
    let ends = [bar.faces.bottom, bar.faces.top];
    let mut asks = Vec::new();
    if bottom != [-3., 0., 0.] {
        asks.push((ends[0], end(at, bottom, -1.)));
    }
    if top != [3., 0., 0.] {
        asks.push((ends[1], end(at, top, 1.)));
    }
    let made = direct::replace_faces(&bar.body, &asks, cx).unwrap();
    valid(&made.body, cx);
    let ends = ends.map(|f| made.changes.faces.kept(f).first().copied().unwrap());
    (made.body, ends)
}

fn places() -> [Frame; 3] {
    let lean = Vec3::new(-0.7, 0.1, 0.4);
    [
        frame(0., 0., 0.),
        Frame::new(Point3::new(3., -7., 11.), lean, Vec3::Y).unwrap(),
        Frame::new(Point3::new(-1500., 2100., 900.), lean, Vec3::Y).unwrap(),
    ]
}

/// Over a disk the height between two planes is linear, so the volume is the disk by the height
/// on the axis. The chord lies across the bar's seam and away from it, with one end tilted and
/// with both, and at a touch in one point; the ends come apart by half a millimetre and by two
/// zones at the nearest.
#[test]
fn ends_that_met_come_apart_in_any_place() {
    let level = [3., 0., 0.];
    let foot = [-3., 0., 0.];
    let cuts = [
        (foot, [3., 0.78, 0.]),
        (foot, [3., -0.9, 0.]),
        (foot, [3., 0.36, 0.48]),
        (foot, [3., 0., 1.5]),
        ([-3., 0.8, 0.1], level),
        ([-3., -0.3, -0.35], [3., 0.35, 0.3]),
    ];
    in_both_places(|at, zone, cx| {
        for (bottom, top) in cuts {
            let (b, [lo, hi]) = cut(at, bottom, top, cx);
            for gap in [0.5, 2. * zone] {
                let apart = |from: [f64; 3], to: [f64; 3]| {
                    gap + 10. * scx_num::fmath::hypot(from[1] - to[1], from[2] - to[2])
                };
                let (low, mut tilted) = ([-2., 0.2, 0.1], [0., 0.3, -0.1]);
                tilted[0] = low[0] + apart(low, tilted);
                let mut raised = [0., 0.1, -0.15];
                raised[0] = bottom[0] + apart(bottom, raised);
                let one = vec![(hi, end(at, raised, 1.))];
                let both = vec![(lo, end(at, low, -1.)), (hi, end(at, tilted, 1.))];
                for (asks, high) in [(one, apart(bottom, raised)), (both, apart(low, tilted))] {
                    let made = direct::replace_faces(&b, &asks, cx).unwrap();
                    no_tool(&made.changes);
                    let v = valid(&made.body, cx);
                    assert!(
                        (v - 100. * core::f64::consts::PI * high).abs() < 1e-6,
                        "{v}"
                    );
                    let n = [
                        made.body.faces().len(),
                        made.body.edges().len(),
                        made.body.vertices().len(),
                    ];
                    assert_eq!(n, [3, 3, 2]);
                    for f in [lo, hi] {
                        assert_eq!(made.changes.faces.kept(f), [f]);
                    }
                    // The wall between two ends that both turn is not read.
                    let mut said = made.report.warnings.iter().map(|w| w.kind);
                    assert!(
                        said.all(|k| k == WarningKind::EndNotDecided),
                        "{:?}",
                        made.report
                    );
                }
            }
        }
    });
}

fn in_both_places(f: impl Fn(&Frame, f64, &mut Cx<'_>)) {
    bar::in_both(|cx| {
        let zone = cx.doc.resolution().zone().mm();
        for at in places() {
            f(&at, zone, cx);
        }
    });
}

/// Only an end asked onto the plane it already has is said to be unchanged: not the end left
/// alone, nor one that comes back to where the bar's own frame stands.
#[test]
fn only_an_end_asked_onto_its_own_plane_is_said_unchanged() {
    in_both_places(|at, _, cx| {
        let (b, [lo, hi]) = cut(at, [-3., 0., 0.], [3., 0.78, 0.], cx);
        let back = end(at, [3., 0., 0.], 1.);
        let own = b.face(lo).unwrap().surface().clone();
        let alone = direct::replace_faces(&b, &[(hi, back.clone())], cx).unwrap();
        assert!(alone.report.warnings.is_empty(), "{:?}", alone.report);
        let with = direct::replace_faces(&b, &[(hi, back), (lo, own)], cx).unwrap();
        assert_eq!(
            with.report.warnings,
            [Warning {
                entity: Entity::Face(lo),
                kind: WarningKind::PickNotHonoured {
                    why: NotHonoured::SurfaceUnchanged
                },
            }]
        );
        for made in [alone, with] {
            assert!((valid(&made.body, cx) - 600. * core::f64::consts::PI).abs() < 1e-6);
        }
    });
}

/// Ends nearer than the resolution somewhere are refused, and so is a cut bar with a bore
/// along it, a hole across it or a flat.
#[test]
fn ends_not_clear_and_bars_with_more_on_them_are_refused() {
    in_both_places(|at, zone, cx| {
        let (b, [_, hi]) = cut(at, [-3., 0., 0.], [3., 0.78, 0.], cx);
        for gap in [0., 0.5 * zone] {
            let near = end(at, [-3. + gap + 1., 0.1, 0.], 1.);
            let out = direct::replace_faces(&b, &[(hi, near)], cx);
            assert!(
                matches!(out, Err(scx_offset::OffsetError::Local(_))),
                "{gap}"
            );
        }
        let (x, y, z) = (at.x().as_vec(), at.y().as_vec(), at.z().as_vec());
        let foot = Frame::new(at.origin() - z * 20., z, x).unwrap();
        let bore = scx_make::cylinder(&foot, mm(2.), mm(40.), cx);
        let across = Frame::new(at.origin() + x * 6. + z - y * 20., y, x).unwrap();
        let cross = scx_make::cylinder(&across, mm(0.5), mm(40.), cx);
        let beside = Frame::new(at.origin() + x * 9. - y * 20. - z * 20., z, x).unwrap();
        let flat = scx_make::block(&beside, [mm(20.), mm(40.), mm(40.)], cx);
        for tool in [bore.unwrap().body, cross.unwrap().body, flat.unwrap().body] {
            let less =
                scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Subtract, cx).unwrap();
            let top = less.changes.faces.kept(hi)[0];
            let out = direct::replace_faces(&less.body, &[(top, end(at, [3., 0., 0.], 1.))], cx);
            assert!(
                matches!(out, Err(scx_offset::OffsetError::Local(_))),
                "{:?}",
                out.map(|d| valid(&d.body, cx))
            );
        }
    });
}
