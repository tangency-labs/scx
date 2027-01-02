// Written for solidcorex. Apache-2.0.
//! Edges the zone long to the last bit (row PF3449): a step's riser left the zone tall by an
//! offset or a move of its tread, and a rib drafted to a top the zone wide. Each is made at
//! the zone and a unit in the last place either side of it (the draft by its angle, a quarter
//! of a unit of the top's width at a time). The replacement decides a
//! straight edge's length by the exact predicate scx-check's `DegenerateEdge` uses, so what
//! is built passes the full check with nothing undecided, and what is refused is refused for
//! an edge the check would find degenerate.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use scx_brep::Brep;
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal, ReplaceRefusal, move_faces};
use scx_num::fmath::atan;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_offset::{Join, OffsetError, OffsetFacesError, draft_faces, offset_faces};
use scx_surface::Plane;

use crate::sc_b11::{
    block, cut, cylinder, extrude_in, extrude_xy, face_at, frame, mm, polygon, union, vol, with_cx,
};

/// The full check of a body built at the knife: a solid with nothing found and nothing left
/// undecided (before PF3449 the riser's and the column's edges left `DegenerateEdge`
/// undecided, `Why::Enclosure`).
fn decided(case: &str, b: &Brep) {
    let r = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full).unwrap());
    assert!(
        r.is_clean() && r.class == scx_check::Class::Solid && r.undecided.is_empty(),
        "{case}: {r:?}"
    );
}

/// An L-section bar 10 deep: a floor 20 wide at `y = 10`, its left half raised to `top`.
fn step(top: f64) -> Brep {
    extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, top],
            [0.0, top],
        ]),
        0.0,
        10.0,
    )
}

/// The tread of [`step`] raised to the highest double leaving a riser not under the zone
/// (`at`, 1.4e-10 of a zone past it, a unit of `10`'s last place), one ulp lower (`over`) and
/// one higher (`under`, 3.8e-11 of a zone short). At and over, the offset and the move both
/// build the step (8 faces) and the full check decides every edge. Under, the offset lands the tread
/// on the top (6 faces, the step gone with its warning, PF3448, PF7149). The move refuses it by name (PF12159):
/// a riser short of the zone by its places' rounding alone counts as one the zone tall, which stays (D190), and
/// the Boolean that makes the move would take it.
#[test]
fn a_riser_the_zone_tall_to_one_ulp_builds_decided() {
    let zone = scx_brep::Document::default().resolution().zone().mm();
    let top = 10.0 + 3.0 * zone;
    let b = step(top);
    let tread = face_at(&b, [15.0, 10.0, 5.0]);
    let mut at = 10.0 + 2.0 * zone;
    while top - at < zone {
        at = f64::next_down(at);
    }
    while top - f64::next_up(at) >= zone {
        at = f64::next_up(at);
    }
    for (name, y) in [
        ("over", f64::next_down(at)),
        ("at", at),
        ("under", f64::next_up(at)),
    ] {
        // exact: y and 10 are within a factor of two
        let d = y - 10.0;
        let stands = top - y >= zone;
        let off = with_cx(|cx| offset_faces(&b, &[(tread, mm(d))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("offset {name}: {e:?}"));
        decided(&format!("offset {name}"), &off.body);
        assert_eq!(
            off.body.faces().len(),
            if stands { 8 } else { 6 },
            "offset {name}"
        );
        assert_eq!(off.report.warnings.is_empty(), stands, "offset {name}");
        let mv =
            with_cx(|cx| move_faces(&b, &[tread], Motion::Translate(Vec3::new(0.0, d, 0.0)), cx));
        if !stands {
            let e = mv.map(|m| m.body.faces().len());
            assert!(
                matches!(
                    &e,
                    Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::StepLost { face, .. })))
                        if *face == tread
                ),
                "move {name}: {e:?}"
            );
            continue;
        }
        let mv = mv.unwrap_or_else(|e| panic!("move {name}: {e:?}"));
        decided(&format!("move {name}"), &mv.body);
        assert_eq!(mv.body.faces().len(), 8, "move {name}");
        assert!(mv.report.warnings.is_empty(), "move {name}");
    }
}

/// A ridge one millimetre wide and high on a 20 by 10 bar, 10 deep (#2683).
/// Moving both flanks at x = 10 used to lose the ridge with `FeatureRemoved`
/// even at the resolution. Moving just one could lose it with `FaceUsedUp`.
#[test]
fn a_ridge_left_exactly_the_resolution_wide_stays() {
    use scx_brep::op::{Removal, WarningKind};
    use scx_brep::{Document, Entity};
    use scx_num::math::Affine;
    use scx_num::vector3d::Point3;

    let bar = extrude_xy(
        polygon(&[
            [0., 0.],
            [20., 0.],
            [20., 10.],
            [11., 10.],
            [11., 11.],
            [10., 11.],
            [10., 10.],
            [0., 10.],
        ]),
        0.,
        10.,
    );
    let left = face_at(&bar, [10., 10.5, 5.]);
    let right = face_at(&bar, [11., 10.5, 5.]);
    let zone = bar.resolution().zone().mm();
    let turn = Affine::rotation(Point3::new(0., 0., 0.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    let shift = |x| Affine::translation(Vec3::new(x, 0., 0.));
    for (name, map, share) in [
        ("both", Affine::IDENTITY, 0.5),
        ("right at zero", shift(-10.), 0.),
        ("left turned far out", turn * shift(810.), 1.),
        ("both turned", turn, 0.25),
    ] {
        let doc = Document::default();
        let mut edit = bar.edit();
        edit.transform(&map, &doc).unwrap();
        let b = edit.finish(&doc).unwrap().0;
        for k in [0.99, 1., 1.01] {
            let case = format!("{name} at {k} zones");
            let width = k * zone;
            let (a, b_move) = (share * (1. - width), (1. - share) * (1. - width));
            let asks: Vec<_> = [(left, mm(-a)), (right, mm(-b_move))]
                .into_iter()
                .filter(|(_, d)| d.mm() != 0.)
                .collect();
            let made = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            let out = &made.body;
            decided(&case, out);
            let want = 2000. + if k < 1. { 0. } else { 10. * width };
            let got = vol(out);
            assert!((got - want).abs() < 1e-9, "{case}: {got} vs {want}");
            if k < 1. {
                assert_eq!(out.faces().len(), 6, "{case}");
                for wall in [left, right] {
                    assert!(
                        made.report.warnings.iter().any(|w| {
                            w.entity == Entity::Face(wall)
                                && w.kind
                                    == WarningKind::FeatureRemoved {
                                        how: Removal::Collapsed,
                                    }
                        }),
                        "{case}: {:?}",
                        made.report.warnings
                    );
                }
                let [loss] = out.removed() else {
                    panic!("{case}: {:?}", out.removed())
                };
                assert_eq!(loss.how, Removal::Collapsed);
                assert!(loss.bound >= 10. * width, "{case}: {loss:?}");
            } else {
                assert_eq!(out.faces().len(), 10, "{case}");
                assert!(
                    made.report.warnings.is_empty(),
                    "{case}: {:?}",
                    made.report.warnings
                );
                assert!(out.removed().is_empty(), "{case}");
                // Each end of the crest has its own edge, in the requested place.
                for z in [0., 10.] {
                    let p = map.apply(Point3::new(10. + a, 11., z));
                    let q = map.apply(Point3::new(11. - b_move, 11., z));
                    let spans =
                        |u: Point3, v: Point3| (u - p).length() < 1e-11 && (v - q).length() < 1e-11;
                    assert!(
                        out.edges().any(|e| {
                            let (u, v) = (e.start().point(), e.end().point());
                            (spans(u, v) || spans(v, u)) && ((u - v).length() - width).abs() < 1e-11
                        }),
                        "{case} at z = {z}"
                    );
                }
            }
        }
    }
}

/// The ridge of [`a_ridge_left_exactly_the_resolution_wide_stays`] does not hang on what else is asked or how the bar
/// was drawn: beside a round hole, with the bar's end moved too or named and left where it is, and with
/// every plane made from corners of its own, turned. Just thinner it goes in each.
#[test]
fn a_ridge_stays_beside_a_hole_another_move_or_drawn_turned() {
    let bar = |turn: f64| {
        let (s, c) = scx_num::fmath::sin_cos(turn);
        let place = move |[x, y]: [f64; 2]| [c * x - s * y, s * x + c * y];
        let outline = [
            [0., 0.],
            [20., 0.],
            [20., 10.],
            [11., 10.],
            [11., 11.],
            [10., 11.],
            [10., 10.],
            [0., 10.],
        ];
        let body = extrude_xy(polygon(&outline.map(place)), 0., 10.);
        let faces = [[10., 10.5], [11., 10.5], [20., 5.]].map(|p| {
            let [x, y] = place(p);
            face_at(&body, [x, y, 5.])
        });
        (body, faces)
    };
    let (plain, picks) = bar(0.);
    let drill = cylinder([4., 5., -1.], [0., 0., 1.], 2., 12.);
    let holed = cut(&plain, &drill);
    let of_holed = [[10., 10.5, 5.], [11., 10.5, 5.], [20., 5., 5.]].map(|p| face_at(&holed, p));
    let (turned, of_turned) = bar(0.7);
    let round = 40. * core::f64::consts::PI;
    for (name, body, [left, right, end], hole, moved) in [
        ("hole", &holed, of_holed, round, None),
        ("end still", &plain, picks, 0., Some(0.)),
        ("end moved", &plain, picks, 0., Some(-3.)),
        ("drawn turned", &turned, of_turned, 0., None),
    ] {
        let zone = body.resolution().zone().mm();
        for k in [0.99, 1., 1.01] {
            let case = format!("{name} at {k} zones");
            let go = 0.5 * (1. - k * zone);
            let mut asks = vec![(left, mm(-go)), (right, mm(-go))];
            asks.extend(moved.map(|d| (end, mm(d))));
            let made = with_cx(|cx| offset_faces(body, &asks, Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            decided(&case, &made.body);
            let stands = k >= 1.;
            let lost = if stands { 0 } else { 4 };
            let faces = body.faces().len() - lost;
            assert_eq!(made.body.faces().len(), faces, "{case}");
            assert_eq!(made.report.warnings.is_empty(), stands, "{case}");
            let ridge = if stands { 10. * k * zone } else { 0. };
            let want = 2000. + 100. * moved.unwrap_or(0.) - hole + ridge;
            let got = vol(&made.body);
            assert!((got - want).abs() < 1e-8, "{case}: {got} vs {want}");
        }
    }
}

/// Two ridges narrowed by one call, in either order of the asks: both stay from the resolution up, and both go below.
#[test]
fn two_ridges_narrowed_at_once_stay_at_the_resolution() {
    let bar = extrude_xy(
        polygon(&[
            [0., 0.],
            [20., 0.],
            [20., 10.],
            [15., 10.],
            [15., 11.],
            [14., 11.],
            [14., 10.],
            [11., 10.],
            [11., 11.],
            [10., 11.],
            [10., 10.],
            [0., 10.],
        ]),
        0.,
        10.,
    );
    let flanks = [10., 11., 14., 15.].map(|x| face_at(&bar, [x, 10.5, 5.]));
    let zone = bar.resolution().zone().mm();
    for widths in [[1., 1.], [1., 1.01], [5., 1.], [0.5, 0.5]] {
        for back in [false, true] {
            let case = format!("{widths:?} zones, backwards {back}");
            let go = widths.map(|k| mm(-0.5 * (1. - k * zone)));
            let mut asks: Vec<_> = flanks
                .into_iter()
                .zip([go[0], go[0], go[1], go[1]])
                .collect();
            if back {
                asks.reverse();
            }
            let made = with_cx(|cx| offset_faces(&bar, &asks, Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            decided(&case, &made.body);
            let gone = widths.iter().filter(|&&k| k < 1.).count();
            assert_eq!(made.body.faces().len(), 14 - 4 * gone, "{case}");
            assert_eq!(made.report.warnings.is_empty(), gone == 0, "{case}");
            let ridges: f64 = widths
                .iter()
                .filter(|&&k| k >= 1.)
                .map(|k| 10. * k * zone)
                .sum();
            let got = vol(&made.body);
            assert!((got - 2000. - ridges).abs() < 1e-8, "{case}: {got}");
        }
    }
}

/// A flank picked twice is refused by its name, whichever distance comes first, also
/// where one is nothing or both are the same, and never moved by one of the two.
#[test]
fn a_flank_of_a_ridge_picked_twice_is_refused() {
    let bar = extrude_xy(
        polygon(&[
            [0., 0.],
            [20., 0.],
            [20., 10.],
            [15., 10.],
            [15., 11.],
            [14., 11.],
            [14., 10.],
            [11., 10.],
            [11., 11.],
            [10., 11.],
            [10., 10.],
            [0., 10.],
        ]),
        0.,
        10.,
    );
    let [flank, other] = [10., 11.].map(|x| face_at(&bar, [x, 10.5, 5.]));
    let zone = bar.resolution().zone().mm();
    // Half the resolution is left, and all of it.
    for d in [0.5 * zone - 1., zone - 1.] {
        for [a, b] in [[-0.2, d], [d, -0.2], [d, d], [0., d], [d, 0.], [0., 0.]] {
            let twice = [(flank, mm(a)), (flank, mm(b))];
            let between = [twice[0], (other, mm(-0.)), twice[1]];
            for asks in [&twice[..], &between] {
                let made = with_cx(|cx| offset_faces(&bar, asks, Join::Extend, cx));
                assert!(
                    matches!(
                        made,
                        Err(OffsetError::Faces(OffsetFacesError::Repeated { face })) if face == flank
                    ),
                    "{asks:?}: {made:?}"
                );
            }
        }
    }
}

/// One flank shared by two ridges, both left exactly the resolution wide, with a taller block between them. The flank goes
/// by the fraction of the ridge that asks for the larger correction, and the other ridge's own flank by its own, so
/// that ridge is wider than either correction makes it: by less than twice the larger one.
#[test]
fn two_ridges_on_one_flank_are_a_rounding_wider_at_most() {
    let floor = block([0., 0., 0.], [40., 10., 20.]);
    let low = block([10., 10., 0.], [1., 1., 5.]);
    let tall = block([10., 10., 5.], [25., 2., 10.]);
    let high = block([10., 10., 15.], [10., 1., 5.]);
    let b = [low, tall, high].iter().fold(floor, |b, t| union(&b, t));
    let [flank, near, far] =
        [[10., 11., 10.], [11., 10.5, 2.5], [20., 10.5, 17.5]].map(|p| face_at(&b, p));
    let res = b.resolution();
    let zone = res.zone().mm();
    let off = zone
        - scx_num::tol::least_apart_along(res, Vec3::X, [40., 12., 20.])
            .unwrap()
            .mm();
    let mut asks = [(flank, -0.9), (near, zone - 0.1), (far, zone - 9.1)].map(|(f, d)| (f, mm(d)));
    for _ in 0..2 {
        let made = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
        decided("one flank", &made.body);
        assert!(
            made.report.warnings.is_empty(),
            "{:?}",
            made.report.warnings
        );
        assert_eq!(made.body.faces().len(), b.faces().len());
        let got = vol(&made.body);
        assert!((got - 8482. - 10. * zone).abs() < 1e-8, "{got}");
        let widths = [0., 20.].map(|z| {
            let on =
                |p: &scx_num::vector3d::Point3| (p.z - z).abs() < 1e-9 && (p.y - 11.).abs() < 1e-9;
            let xs = made
                .body
                .vertices()
                .map(scx_brep::Vertex::point)
                .filter(on)
                .map(|p| p.x);
            let (lo, hi) = xs.fold((f64::MAX, f64::MIN), |(l, h), x| (l.min(x), h.max(x)));
            hi - lo
        });
        // A correction is twice `off` at most, and here `off`; the rest is the rounding of these places.
        for w in widths {
            assert!(w >= zone && w < zone + 2. * off + 1e-14, "{widths:?} {off}");
        }
        assert!(widths[1] > zone + 1.5 * off, "{widths:?} {off}");
        asks.reverse();
    }
}

/// A known limit, as before #2683: where one move leaves two ridges on a shared flank exactly the resolution wide and
/// uses up the step between their other flanks, both are lost, with warnings. By hand 4800.0002 is left.
#[test]
fn two_ridges_on_one_flank_go_with_the_step_between_them() {
    let floor = block([0., 0., 0.], [24., 10., 20.]);
    let low = block([10., 10., 0.], [1., 1., 20.]);
    let high = block([11., 10., 10.], [2., 1., 10.]);
    let b = union(&union(&floor, &low), &high);
    let zone = b.resolution().zone().mm();
    let flank = (face_at(&b, [10., 10.5, 5.]), mm(zone - 1.));
    let upper = (face_at(&b, [13., 10.5, 15.]), mm(-2.));
    for asks in [[flank, upper], [upper, flank]] {
        let made = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
        decided("a step between", &made.body);
        assert_eq!(made.body.faces().len(), 6);
        assert!(!made.report.warnings.is_empty());
        let got = vol(&made.body);
        assert!((got - 4800.).abs() < 1e-9, "{got}");
    }
}

/// A floor 20 wide and 10 deep under `z = 0`, a rib 1e-3 wide and 1 tall standing on it
/// about `x = 10`.
fn rib() -> Brep {
    let (a, b) = (10.0 - 5e-4, 10.0 + 5e-4);
    extrude_in(
        &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        polygon(&[
            [0.0, -10.0],
            [20.0, -10.0],
            [20.0, 0.0],
            [b, 0.0],
            [b, 1.0],
            [a, 1.0],
            [a, 0.0],
            [0.0, 0.0],
        ]),
        Vec::new(),
        -10.0,
        0.0,
    )
}

/// The rib's two walls drafted in toward a top the zone wide: the angle swept a quarter of
/// a unit of `10`'s last place of the top's width at a time across the knife, and drafted
/// out the same. Narrowing, the draft builds while the top's edges are past the zone and
/// refuses `GapDoesNotClose` from where they are within it on (one switch, no flicker); every
/// body built, narrowed or widened, passes the full check with nothing undecided. Before
/// PF3449 a top the zone wide to rounding built a body whose top edges the check left
/// undecided, or refused, by which side its points rounded to.
#[test]
fn a_rib_drafted_to_a_top_the_zone_wide_builds_decided_or_refuses() {
    let zone = scx_brep::Document::default().resolution().zone().mm();
    let body = rib();
    let walls = [
        face_at(&body, [10.0 - 5e-4, 5.0, 0.5]),
        face_at(&body, [10.0 + 5e-4, 5.0, 0.5]),
    ];
    let width = (10.0 + 5e-4) - (10.0 - 5e-4);
    let floor = Plane::new(scx_num::frame::Frame::WORLD);
    let base = atan(0.5 * (width - zone));
    let mut refused = Vec::new();
    for j in -6_i32..=6 {
        let angle = base + f64::from(j) * 2.5e-16;
        for sign in [1.0, -1.0] {
            let case = format!("j {j} sign {sign}");
            match with_cx(|cx| {
                draft_faces(
                    &body,
                    &walls,
                    &floor,
                    UnitVec3::Z,
                    scx_local::DraftAngle::FromPull(sign * angle),
                    cx,
                )
            }) {
                Ok(done) => {
                    decided(&case, &done.body);
                    assert_eq!(done.body.faces().len(), 10, "{case}");
                }
                Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
                    ReplaceRefusal::GapDoesNotClose { .. },
                )))) if sign > 0.0 => refused.push(j),
                Err(e) => panic!("{case}: {e:?}"),
            }
        }
    }
    // the narrowed top refuses from one angle on, and builds short of it
    let first = refused.first().copied().unwrap_or(7);
    assert!(refused.iter().copied().eq(first..=6), "{refused:?}");
    assert!(
        (-5..=5).contains(&first),
        "the knife is in the sweep: {refused:?}"
    );
}
