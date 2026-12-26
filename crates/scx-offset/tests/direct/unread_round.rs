// Written for solidcorex. Apache-2.0.
//! A round whose rails stand a hair off (row PF7932). The post is a cylinder of radius 11 and
//! height 17 cut by a flat, the flat's upright edge rounded first and then the top's rim. The
//! rim's rail on the cap came from the trace's own foot, up to 1e-6 off; the round was no longer
//! read as one, and lowering the cap moved it as an ordinary face, into a wrong body.
//!
//! Volumes: the post's section less its rounded corner, by its height, less the rim round's
//! drop integrated over the section (Simpson, 20000 steps), worked out apart from the kernel.
use super::*;
use scx_brep::{EdgeShape, op::NoTrace, op::Settings};
use scx_curve::Curve;
use scx_local::blend::{Recognised, identify};
use scx_num::{cert::Proofs, fmath, frame::Sense, vector2d::Point2};
use scx_offset::{BlendWhy, OffsetError, OffsetUnsupported};
use scx_planar::{Region, Segment};

const BIG: f64 = 11.;
const HIGH: f64 = 17.;

/// The angle of the edge the upright round takes off, for the flat at 9.
fn corner() -> f64 {
    fmath::atan2((BIG * BIG - 81.).sqrt(), -9.)
}

/// The post, its wall's seam at the angle `seam`; the flat at x = `-flat`.
fn post(flat: f64, r: f64, seam: f64, cx: &mut Cx<'_>) -> Brep {
    let at = |x, y, z, a: f64| {
        Frame::new(
            Point3::new(x, y, z),
            Vec3::Z,
            Vec3::new(fmath::cos(a), fmath::sin(a), 0.),
        )
        .unwrap()
    };
    let rod = scx_make::cylinder(&at(0., 0., 0., seam), mm(BIG), mm(HIGH), cx)
        .unwrap()
        .body;
    let block = scx_make::block(&at(-flat, -30., -5., 0.), [mm(40.), mm(60.), mm(30.)], cx)
        .unwrap()
        .body;
    let sharp = scx_boolean::boolean(&rod, &block, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let on_flat = |p: Point3| (p.x + flat).abs() < 1e-7;
    let up: Vec<EdgeId> = sharp
        .edges()
        .filter(|e| {
            let (a, b) = (e.start().point(), e.end().point());
            on_flat(a) && on_flat(b) && a.y > 0. && b.y > 0. && (a.z - b.z).abs() > 1.
        })
        .map(scx_brep::Edge::id)
        .collect();
    let rim: Vec<EdgeId> = sharp
        .edges()
        .filter(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) && (e.start().point().z - HIGH).abs() < 1e-7
        })
        .map(scx_brep::Edge::id)
        .collect();
    let round = |b: &Brep, edges, cx: &mut Cx<'_>| {
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        scx_blend::blend(b, &[ask], cx).unwrap().done
    };
    let one = round(&sharp, up, cx);
    let rim = rim
        .iter()
        .flat_map(|&e| one.changes.edges.kept(e))
        .collect();
    round(&one.body, rim, cx).body
}

fn cap(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if (p.frame().origin().z - HIGH).abs() < 1e-7 && p.frame().z().as_vec().z.abs() > 0.9)
        })
        .unwrap()
        .id()
}

fn with(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>)) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
}

fn moved(b: &Brep, f: FaceId, by: Vec3) -> Surface {
    let s = b.face(f).unwrap().surface();
    s.transformed(&Affine::translation(by)).unwrap().0
}

/// The rim round's circles are the ball's own contacts: `11` on the wall, `11 - r` on the cap.
#[test]
fn a_rim_round_past_an_upright_one_stands_on_its_exact_rails() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with(proofs, |cx| {
            for (flat, r) in [(9., 1.), (-8., 1.), (9., 0.3), (-8., 0.3)] {
                for seam in [0., 1., corner()] {
                    let b = post(flat, r, seam, cx);
                    let torus = b
                        .faces()
                        .find(|f| matches!(f.surface(), Surface::Torus(_)))
                        .unwrap();
                    let mut rails = 0;
                    for u in torus.uses() {
                        let EdgeShape::Curve {
                            curve: Curve::Circle(c),
                            ..
                        } = u.edge().shape()
                        else {
                            continue;
                        };
                        let high = c.frame().origin().z > HIGH - r / 2.;
                        let want = if high { BIG - r } else { BIG };
                        let off = c.radius().mm() - want;
                        assert!(
                            off.abs() < 1e-13 * BIG,
                            "{proofs:?} {flat} {r} {seam}: {off:e}"
                        );
                        rails += 1;
                    }
                    assert_eq!(rails, 2, "{proofs:?} {flat} {r} {seam}");
                    let read = identify(&b, torus.id(), cx).unwrap();
                    assert!(
                        matches!(read, Recognised::Found(_)),
                        "{proofs:?} {flat} {r} {seam}: {read:?}"
                    );
                }
            }
        });
    }
}

/// The cap moved by 0.14 either way, over a flat short of the axis and one past it: the edit
/// is right or refused, never another body.
#[test]
fn a_cap_is_never_moved_off_its_rim_round() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with(proofs, |cx| {
            for (flat, r, down, up) in [
                (9., 1., 6_107.060_097_675, 6_208.678_700_587),
                (9., 0.3, 6_117.989_981_302, 6_219.611_407_082),
                (-8., 1., 485.107_625_190, 493.211_534_224),
                (-8., 0.3, 522.328_647_494, 531.008_223_289),
            ] {
                for seam in [0., 1., corner()] {
                    let b = post(flat, r, seam, cx);
                    for (by, want) in [(-0.14, down), (0.14, up)] {
                        let at = format!("{proofs:?} {flat} {r} {seam} {by}");
                        let ask = [(cap(&b), moved(&b, cap(&b), Vec3::Z * by))];
                        match direct::replace_faces(&b, &ask, cx) {
                            Ok(d) => {
                                let got = valid(&d.body, cx);
                                assert!((got - want).abs() < 1e-6, "{at}: {got}");
                            }
                            Err(e) => assert!(
                                matches!(
                                    e,
                                    OffsetError::Local(scx_local::LocalError::Unsupported(_))
                                ),
                                "{at}: {e:?}"
                            ),
                        }
                    }
                }
            }
        });
    }
}

/// A bar 10 x 10 x 5 whose corner at (10, 10) is an arc from (10, 9) to (9, 10) about
/// `(9 - off, 9 - off)`: `off` radians off tangent at both its ends.
fn bar(off: f64, cx: &mut Cx<'_>) -> Brep {
    let p = Point2::new;
    let c = 9. - off;
    let section = vec![
        Segment::line(p(0., 0.), p(10., 0.)),
        Segment::line(p(10., 0.), p(10., 9.)),
        Segment::arc(p(c, c), p(10., 9.), p(9., 10.), Sense::Forward),
        Segment::line(p(9., 10.), p(0., 10.)),
        Segment::line(p(0., 10.), p(0., 0.)),
    ];
    let region = Region::new(section, vec![], cx.doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    scx_make::extrude(&region, &frame, scx_make::Span::new(mm(0.), mm(5.)), cx)
        .unwrap()
        .body
}

/// A corner a millionth of a radian off tangent is a round to the body's resolution and is
/// refused by name; one a thousandth off is an arc of its own, and stays where it is.
#[test]
fn a_round_a_hair_off_tangent_is_refused_and_not_left_behind() {
    // the bar cut at x = 9.8, its arc in place: 5 (98 - the corner's area over 9 <= x <= 9.8)
    let left = 489.516_875_823_373;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with(proofs, |cx| {
            for off in [1e-6, 1e-3] {
                let b = bar(off, cx);
                let wall = b
                    .faces()
                    .find(|f| {
                        matches!(f.surface(), Surface::Plane(p)
                            if (p.frame().origin().x - 10.).abs() < 1e-7
                                && p.frame().z().as_vec().x.abs() > 0.9)
                    })
                    .unwrap()
                    .id();
                let ask = [(wall, moved(&b, wall, Vec3::X * -0.2))];
                let got = direct::replace_faces(&b, &ask, cx);
                if off < 1e-4 {
                    assert!(
                        matches!(
                            got,
                            Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
                                why: BlendWhy::NotTangent { .. },
                                ..
                            }))
                        ),
                        "{proofs:?}: {got:?}"
                    );
                } else {
                    let v = valid(&got.unwrap().body, cx);
                    assert!((v - left).abs() < 1e-9, "{proofs:?}: {v}");
                }
            }
        });
    }
}
