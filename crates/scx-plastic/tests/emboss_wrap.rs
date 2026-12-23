// Written for solidcorex. Apache-2.0.
//! The exact wrap of an emboss round a cylindrical wall (research 88 PT38b), judged against
//! closed forms.
//!
//! Truths: a profile of area `A` laid on a wall of radius `r` and raised or sunk to the
//! radius `rr` adds or removes `A |rr^2 - r^2| / 2r` (the bend's Jacobian is `u / r`); every
//! edge the wrap makes between two points of one of the radii `r` and `rr` lies on that
//! cylinder along its length; the refusals are named by cause.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::f64::consts::{PI, TAU};

use scx_bodyq::BodyqError;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_plastic::FeatureError;
use scx_plastic::emboss::{
    CylinderEmboss, EmbossCause, Miss, Missed, emboss_cylinder, has_cylinder_emboss_wall,
    infer_cylinder_emboss,
};
use scx_testkit::bodies::made::{block, cylinder};

const R: f64 = 10.0;
const H: f64 = 40.0;

fn doc() -> Document {
    Document::default()
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn polygon(points: &[[f64; 2]]) -> Region {
    let n = points.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    Region::new(segs, Vec::new(), doc().resolution()).unwrap()
}

fn disc(c: [f64; 2], radius: f64) -> Region {
    let segs = vec![Segment::circle(
        Point2::new(c[0], c[1]),
        radius,
        Sense::Forward,
    )];
    Region::new(segs, Vec::new(), doc().resolution()).unwrap()
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-11).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

#[track_caller]
fn close(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got}, want {want}"
    );
}

/// The wrapped volume: area times `|rr^2 - r^2| / 2r`.
fn wrapped(area: f64, r: f64, rr: f64) -> f64 {
    area * (rr * rr - r * r).abs() / (2.0 * r)
}

/// A solid cylinder of radius `R` and height `H` about z.
fn rod() -> Brep {
    cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(R),
        Length::from_mm(H),
        &doc(),
    )
    .unwrap()
    .body
}

/// A sleeve about z: outside radius 20, a bore of radius `R`, height `H`.
fn sleeve() -> Brep {
    let outer = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(20.0),
        Length::from_mm(H),
        &doc(),
    )
    .unwrap()
    .body;
    let bore = cylinder(
        &frame([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(R),
        Length::from_mm(H + 2.0),
        &doc(),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&outer, &bore, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The rod with the side `y < cut` taken off: a partial wall about `+y`.
fn flatted(cut: f64) -> Brep {
    let keep = block(
        &frame([-20.0, cut, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [40.0, 20.0, H + 2.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&rod(), &keep, BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

/// The sketch plane touching the wall of radius `R` at `+y`, its x round the wall and its y
/// up the axis; its normal away from the axis (`outward`) or towards it.
fn sketch(outward: bool) -> Frame {
    if outward {
        frame([0.0, R, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0])
    } else {
        frame([0.0, R, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0])
    }
}

fn wrap(body: &Brep, regions: &[Region], plane: Frame, depth: f64) -> Result<Brep, EmbossCause> {
    let e = CylinderEmboss {
        regions,
        plane,
        at: None,
        depth,
    };
    with_cx(|cx| emboss_cylinder(body, &e, cx))
        .map(|d| d.body.body().clone())
        .map_err(|e| match e {
            FeatureError::Op { cause, .. } => cause,
            other => panic!("{other:?}"),
        })
}

/// Every curved edge of `b` whose ends are both on the cylinder of radius `rr` about z lies
/// on it at nine points along its length, and there is at least one such edge; returns how
/// many.
fn edges_on(b: &Brep, rr: f64) -> usize {
    let radius = |p: Point3| (p.x * p.x + p.y * p.y).sqrt();
    let mut n = 0;
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let (t0, t1) = (interval.min(), interval.max());
        let ends = [curve.point(t0), curve.point(t1)];
        // the wall's own circles and lines at its ends are the body's, not the wrap's
        if ends
            .iter()
            .any(|p| p.z.abs() < 1e-6 || (p.z - H).abs() < 1e-6)
        {
            continue;
        }
        if ends.iter().all(|p| (radius(*p) - rr).abs() < 1e-7) {
            for k in 0..=8 {
                let p = curve.point(t0 + (t1 - t0) * f64::from(k) / 8.0);
                assert!(
                    (radius(p) - rr).abs() < 1e-6,
                    "an edge off the cylinder of radius {rr}: {} at {k}/8",
                    radius(p)
                );
            }
            n += 1;
        }
    }
    n
}

#[test]
fn a_raised_and_a_sunk_rectangle_change_the_rod_by_the_wrapped_volume() {
    let body = rod();
    let v0 = volume(&body);
    let rect = polygon(&[[-2.0, 15.0], [2.0, 15.0], [2.0, 18.0], [-2.0, 18.0]]);
    for depth in [1.0, -1.5] {
        let out = wrap(&body, std::slice::from_ref(&rect), sketch(true), depth).unwrap();
        let rr = R + depth;
        close(
            (volume(&out) - v0).abs(),
            wrapped(12.0, R, rr),
            1e-7,
            &format!("depth {depth}"),
        );
        assert!(edges_on(&out, R) >= 4, "depth {depth}: the footprint");
        assert!(edges_on(&out, rr) >= 4, "depth {depth}: the cap");
    }
}

#[test]
fn two_profiles_wrap_together_to_the_closed_form() {
    let body = rod();
    let v0 = volume(&body);
    let a = polygon(&[[-6.0, 5.0], [-1.0, 5.0], [-1.0, 10.0], [-6.0, 10.0]]);
    let b = polygon(&[[0.0, 20.0], [7.0, 20.0], [7.0, 22.0], [0.0, 22.0]]);
    let out = wrap(&body, &[a, b], sketch(true), 0.8).unwrap();
    close(
        volume(&out) - v0,
        wrapped(25.0 + 14.0, R, R + 0.8),
        1e-7,
        "two profiles",
    );
    assert!(edges_on(&out, R + 0.8) >= 8);
}

#[test]
fn a_round_profile_wraps_to_the_closed_form() {
    // A disc's wall is the bend of a cylinder: an arc wall of FE5b's certified forms.
    let body = rod();
    let v0 = volume(&body);
    let round = disc([3.0, 25.0], 2.0);
    for depth in [0.8, -0.8] {
        let out = wrap(&body, std::slice::from_ref(&round), sketch(true), depth).unwrap();
        close(
            (volume(&out) - v0).abs(),
            wrapped(PI * 4.0, R, R + depth),
            1e-7,
            &format!("depth {depth}"),
        );
        assert!(
            edges_on(&out, R + depth) >= 1,
            "depth {depth}: the cap's rim"
        );
    }
}

#[test]
fn a_slanted_profile_waits_on_the_boolean_over_its_helicoid_walls() {
    // A slanted line's wall is the bend's helicoid, a NURBS face the Boolean does not take
    // yet: refused by the Boolean's cause, not built wrong (research 88 PT38b, Open).
    let body = rod();
    let slant = polygon(&[[-2.0, 5.0], [1.0, 5.0], [2.0, 10.0], [-1.0, 10.0]]);
    for depth in [0.8, -0.8] {
        let c = wrap(&body, std::slice::from_ref(&slant), sketch(true), depth).unwrap_err();
        assert!(
            matches!(&c, EmbossCause::Boolean(_)) && format!("{c:?}").contains("Nurbs"),
            "depth {depth}: {c:?}"
        );
    }
}

#[test]
fn a_wrap_in_a_bore_raises_towards_the_axis() {
    let body = sleeve();
    let v0 = volume(&body);
    let rect = polygon(&[[-2.0, 15.0], [2.0, 15.0], [2.0, 18.0], [-2.0, 18.0]]);
    let out = wrap(&body, std::slice::from_ref(&rect), sketch(false), 1.0).unwrap();
    close(volume(&out) - v0, wrapped(12.0, R, R - 1.0), 1e-7, "raised");
    assert!(edges_on(&out, R - 1.0) >= 4);
    let out = wrap(&body, &[rect], sketch(false), -1.0).unwrap();
    close(v0 - volume(&out), wrapped(12.0, R, R + 1.0), 1e-7, "sunk");
}

#[test]
fn a_partial_wall_takes_a_wrap_and_refuses_one_that_breaks_out() {
    let body = flatted(5.0);
    let v0 = volume(&body);
    let rect = polygon(&[[-2.0, 15.0], [2.0, 15.0], [2.0, 18.0], [-2.0, 18.0]]);
    let out = wrap(&body, std::slice::from_ref(&rect), sketch(true), 1.0).unwrap();
    close(
        volume(&out) - v0,
        wrapped(12.0, R, R + 1.0),
        1e-7,
        "partial",
    );
    // sunk to radius 4, through the flat at y = 5
    assert_eq!(
        wrap(&body, &[rect], sketch(true), -6.0).unwrap_err(),
        EmbossCause::Meets { raised: false }
    );
    // past the wall's side (its angles are +-60 degrees about +y, 10.47 mm of arc)
    let wide = polygon(&[[-12.0, 15.0], [2.0, 15.0], [2.0, 18.0], [-12.0, 18.0]]);
    assert_eq!(
        wrap(&body, &[wide], sketch(true), 1.0).unwrap_err(),
        EmbossCause::CrossesEdge { profile: 1 }
    );
}

#[test]
fn refusals_are_named_by_cause() {
    let body = rod();
    let rect = polygon(&[[-2.0, 15.0], [2.0, 15.0], [2.0, 18.0], [-2.0, 18.0]]);
    let one = [rect.clone()];
    assert_eq!(
        wrap(&body, &one, sketch(true), -R).unwrap_err(),
        EmbossCause::DepthPastRadius
    );
    assert_eq!(
        wrap(&body, &one, sketch(true), f64::NAN).unwrap_err(),
        EmbossCause::Params
    );
    assert_eq!(
        wrap(&body, &[], sketch(true), 1.0).unwrap_err(),
        EmbossCause::Params
    );
    // a plane clear of the wall
    let clear = frame([0.0, R + 1.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]);
    assert_eq!(
        wrap(&body, &one, clear, 1.0).unwrap_err(),
        EmbossCause::NoWall
    );
    // past the top
    let tall = polygon(&[[-2.0, 35.0], [2.0, 35.0], [2.0, 45.0], [-2.0, 45.0]]);
    assert_eq!(
        wrap(&body, &[tall], sketch(true), 1.0).unwrap_err(),
        EmbossCause::CrossesEdge { profile: 1 }
    );
    // round the seam at +x (a quarter turn, 15.7 mm of arc, from the contact)
    let seam = polygon(&[[-17.0, 15.0], [-14.0, 15.0], [-14.0, 18.0], [-17.0, 18.0]]);
    assert_eq!(
        wrap(&body, &[seam], sketch(true), 1.0).unwrap_err(),
        EmbossCause::CrossesEdge { profile: 1 }
    );
    // a pick off the wall
    let e = CylinderEmboss {
        regions: &one,
        plane: sketch(true),
        at: Some(Point3::new(0.0, R, H + 5.0)),
        depth: 1.0,
    };
    assert!(matches!(
        with_cx(|cx| emboss_cylinder(&body, &e, cx)),
        Err(FeatureError::Op {
            cause: EmbossCause::Pick,
            ..
        })
    ));
}

#[test]
fn the_qualifying_search_names_the_wall_and_a_point_on_it() {
    let body = rod();
    let rect = polygon(&[[-2.0, 15.0], [2.0, 15.0], [2.0, 18.0], [-2.0, 18.0]]);
    let one = [rect];
    let e = CylinderEmboss {
        regions: &one,
        plane: sketch(true),
        at: None,
        depth: 1.0,
    };
    let (face, at) = with_cx(|cx| infer_cylinder_emboss(&body, &e, cx))
        .unwrap()
        .unwrap();
    assert!(body.face(face).is_some());
    close((at.x * at.x + at.y * at.y).sqrt(), R, 1e-12, "on the wall");
    assert!(at.z > 0.0 && at.z < H);
    // the point names the same wall when saved as the pick
    let picked = CylinderEmboss { at: Some(at), ..e };
    assert!(with_cx(|cx| emboss_cylinder(&body, &picked, cx)).is_ok());
    // the plane touching the wall from inside faces the wrong way
    let inward = CylinderEmboss {
        plane: sketch(false),
        ..e
    };
    assert!(matches!(
        with_cx(|cx| infer_cylinder_emboss(&body, &inward, cx)),
        Err(FeatureError::Op {
            cause: EmbossCause::Facing,
            ..
        })
    ));
    // a plane clear of every wall qualifies nothing
    let clear = CylinderEmboss {
        plane: frame([0.0, R + 1.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]),
        ..e
    };
    assert_eq!(
        with_cx(|cx| infer_cylinder_emboss(&body, &clear, cx)).unwrap(),
        None
    );
    assert!(has_cylinder_emboss_wall(&body));
    let cube = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [10.0; 3].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    assert!(!has_cylinder_emboss_wall(&cube));
}

/// The pin's sleeve for PF114 (#24713): a cylinder of radius `R`, height 20, about z.
fn short_rod(r: f64) -> Brep {
    cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(r),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap()
    .body
}

/// The short rod with the side past the plane `x = 1 + 0.4 z` cut off: the wall under a badge
/// at `+y` is bounded by the two ellipse arcs where the plane meets the cylinder, which unroll
/// to cosines.
fn slanted_flat() -> Brep {
    let s = 0.4;
    let keep = block(
        &frame(
            [1.0 + s * 30.0, -30.0, 30.0],
            [-1.0, 0.0, s],
            [0.0, 1.0, 0.0],
        ),
        [60.0, 60.0, 60.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&short_rod(R), &keep, BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

/// `body` less the box from `lo` to `hi`.
fn cut_box(body: &Brep, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let tool = block(
        &frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(body, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The badge 4 x 5 at heights 5 to 10, on the wall at `+y`.
fn badge() -> Region {
    polygon(&[[-2.0, 5.0], [2.0, 5.0], [2.0, 10.0], [-2.0, 10.0]])
}

/// A badge raised and sunk by 1 changes `body` by its wrapped volume, and its cap lies on its
/// radius.
fn badge_wraps(body: &Brep) {
    let v0 = volume(body);
    for depth in [1.0, -1.0] {
        let out = wrap(body, &[badge()], sketch(true), depth).unwrap();
        close(
            (volume(&out) - v0).abs(),
            wrapped(20.0, R, R + depth),
            1e-7,
            &format!("depth {depth}"),
        );
    }
}

#[test]
fn a_badge_wraps_onto_a_wall_a_slanted_flat_bounds() {
    // PF114 (#24713): the wall is bounded by the flat's two ellipse arcs, read as the cosines
    // they unroll to; the badge is clear of them, so it wraps to the closed form,
    // 4 * 5 * (11^2 - 10^2) / 20 raised and (10^2 - 9^2) sunk.
    let body = slanted_flat();
    assert!(body.faces().len() >= 4);
    badge_wraps(&body);
}

#[test]
fn a_badge_across_a_slanted_flats_edge_is_refused() {
    // The flat's edge runs at 60 degrees round from +x at z = 10 (cos = (1 + 4) / 10), through
    // a badge whose middle is at 66 degrees, z = 8 to 12.
    let body = slanted_flat();
    let t = 66.0_f64.to_radians();
    let (c, s) = (t.cos(), t.sin());
    let across = frame([R * c, R * s, 0.0], [c, s, 0.0], [-s, c, 0.0]);
    let rect = polygon(&[[-2.0, 8.0], [2.0, 8.0], [2.0, 12.0], [-2.0, 12.0]]);
    assert_eq!(
        wrap(&body, &[rect], across, -1.0).unwrap_err(),
        EmbossCause::CrossesEdge { profile: 1 }
    );
    // the same badge wholly past the edge, on the flat's side, is off the wall
    let past = polygon(&[[-14.0, 8.0], [-10.0, 8.0], [-10.0, 12.0], [-14.0, 12.0]]);
    assert!(matches!(
        wrap(&body, &[badge(), past], sketch(true), 1.0).unwrap_err(),
        EmbossCause::NotFitting { profiles }
            if matches!(profiles[..], [Missed { profile: 2, at: Some(_), why: Miss::Off }])
    ));
}

/// A profile no corner or middle of whose sides is on the wall is said to be off it only where no other
/// point of it can be: one that runs across the wall, and one drawn round the whole of it, are refused as
/// crossing it.
#[test]
fn a_profile_is_off_a_partial_wall_only_where_none_of_it_can_be_on_it() {
    let body = slanted_flat();
    let across = polygon(&[[-2.0, -30.0], [2.0, -30.0], [2.0, 25.0], [-2.0, 25.0]]);
    let round = polygon(&[[-60.0, -60.0], [60.0, -60.0], [60.0, 50.0], [-60.0, 50.0]]);
    let clear = polygon(&[[-2.0, 25.0], [2.0, 25.0], [2.0, 30.0], [-2.0, 30.0]]);
    // 4e-6 short of the wall's end, and 1e-3
    let close = |gap: f64| {
        let z = 20.0 + gap;
        polygon(&[[-2.0, z], [2.0, z], [2.0, 30.0], [-2.0, 30.0]])
    };
    for depth in [1.0, -1.0] {
        for r in [&across, &round, &close(4e-6)] {
            assert_eq!(
                wrap(&body, std::slice::from_ref(r), sketch(true), depth).unwrap_err(),
                EmbossCause::CrossesEdge { profile: 1 }
            );
        }
        for r in [&clear, &close(1e-3)] {
            let got = wrap(&body, std::slice::from_ref(r), sketch(true), depth).unwrap_err();
            assert!(
                matches!(&got, EmbossCause::NotFitting { profiles }
                    if matches!(profiles[..], [Missed { profile: 1, at: Some(_), why: Miss::Off }])),
                "{got:?}"
            );
        }
        // beside a profile that is on the wall
        assert_eq!(
            wrap(&body, &[badge(), round.clone()], sketch(true), depth).unwrap_err(),
            EmbossCause::CrossesEdge { profile: 2 }
        );
    }
}

/// The rectangle from `lo` to `hi`, moved `turns` whole turns of the wall round it.
fn turned(lo: [f64; 2], hi: [f64; 2], turns: f64) -> Region {
    let x = turns * TAU * R;
    let [a, b] = [lo[0] + x, hi[0] + x];
    polygon(&[[a, lo[1]], [b, lo[1]], [b, hi[1]], [a, hi[1]]])
}

/// A sketch drawn whole turns further round a partial wall lies on the same patch of it, and is built there.
#[test]
fn a_profile_any_number_of_turns_round_lands_on_the_wall() {
    let body = slanted_flat();
    let v0 = volume(&body);
    for turns in [1.0, -2.0, 3.0, 10.0, -10.0] {
        let far = turned([-2.0, 5.0], [2.0, 10.0], turns);
        for depth in [1.0, -1.0] {
            let out = wrap(&body, std::slice::from_ref(&far), sketch(true), depth).unwrap();
            close(
                (volume(&out) - v0).abs(),
                wrapped(20.0, R, R + depth),
                1e-7,
                &format!("{turns} turns, depth {depth}"),
            );
        }
    }
}

/// Two profiles on one partial wall a whole turn or more apart are more than one wrap takes. The second is
/// refused as that, whichever comes first, and not as off the wall.
#[test]
fn profiles_on_two_turns_of_a_wall_are_not_off_it() {
    let body = slanted_flat();
    for turns in [1.0, -1.0, 10.0] {
        let above = turned([-2.0, 12.0], [2.0, 14.0], turns);
        for regions in [[badge(), above.clone()], [above, badge()]] {
            for depth in [1.0, -1.0] {
                assert_eq!(
                    wrap(&body, &regions, sketch(true), depth).unwrap_err(),
                    EmbossCause::OtherTurn { profile: 2 }
                );
            }
        }
    }
    // on one turn, both are built
    let v0 = volume(&body);
    let both = [badge(), turned([-2.0, 12.0], [2.0, 14.0], 0.0)];
    let out = wrap(&body, &both, sketch(true), 1.0).unwrap();
    close(volume(&out) - v0, wrapped(28.0, R, R + 1.0), 1e-7, "both");
}

/// Each profile off the wall is named, whichever comes first and beside one that is on it; on the turn it
/// is drawn on, or on any other.
#[test]
fn every_profile_off_a_partial_wall_is_named() {
    let body = slanted_flat();
    let off = |turns| turned([-14.0, 8.0], [-10.0, 12.0], turns);
    for (regions, want) in [
        (vec![off(0.0), badge()], vec![1]),
        (vec![badge(), off(7.0)], vec![2]),
        (vec![off(0.0), badge(), off(-4.0)], vec![1, 3]),
        (vec![off(3.0), off(0.0)], vec![1, 2]),
    ] {
        let got = wrap(&body, &regions, sketch(true), 1.0).unwrap_err();
        let EmbossCause::NotFitting { profiles } = got else {
            panic!("{got:?}");
        };
        assert!(profiles.iter().all(|m| m.why == Miss::Off));
        assert_eq!(profiles.iter().map(|m| m.profile).collect::<Vec<_>>(), want);
    }
}

/// Two windows in one partial wall, a quarter turn and just over half a turn round it from the sketch's line
/// of contact: read from there, the one or the other starts on another turn than the wall's outline. A
/// profile across the side of either crosses an edge, one inside either is off the wall, and one beside
/// either is built.
#[test]
fn a_window_is_seen_on_whichever_turn_its_outline_starts() {
    let near = cut_box(&slanted_flat(), [-12.0, -1.0, 5.0], [0.0, 1.0, 9.0]);
    let body = cut_box(&near, [1.0, -12.0, 10.0], [3.0, 0.0, 14.0]);
    let v0 = volume(&body);
    // the arc lengths of the windows' first sides
    let quarter = R * (0.5 * PI - 0.1_f64.asin());
    let half = R * (PI + 0.1_f64.asin());
    for (side, z) in [(quarter, 6.0), (half, 11.0)] {
        let put = |lo: f64, hi: f64| {
            let r = turned([side + lo, z], [side + hi, z + 2.0], 0.0);
            wrap(&body, &[r], sketch(true), 1.0)
        };
        assert_eq!(
            put(-0.5, 0.5).unwrap_err(),
            EmbossCause::CrossesEdge { profile: 1 }
        );
        let got = put(0.5, 1.5).unwrap_err();
        assert!(
            matches!(&got, EmbossCause::NotFitting { profiles }
                if matches!(profiles[..], [Missed { profile: 1, why: Miss::Off, .. }])),
            "{got:?}"
        );
        let out = put(-1.5, -0.5).unwrap();
        close(volume(&out) - v0, wrapped(2.0, R, R + 1.0), 1e-6, "beside");
    }
}

/// A profile that passes 1e-3 above the wall's end and comes down past its side is off it. Drawn with a
/// cubic, bowed up by 1.5e-3, for the long side beside that end, whose pieces are read by a bound on how far they bend, the
/// halvings run out before that is known: it is undecided, not off the wall and not across its edge.
#[test]
fn a_profile_not_told_from_the_wall_s_edge_is_undecided() {
    let body = slanted_flat();
    let c = [
        [-16.0, 5.0],
        [-14.0, 5.0],
        [-14.0, 20.001],
        [5.0, 20.001],
        [5.0, 25.0],
        [-16.0, 25.0],
    ]
    .map(|[x, y]| Point2::new(x, y));
    let hook = |curved: bool| {
        let side = |i: usize| {
            let (a, b) = (c[i], c[(i + 1) % c.len()]);
            if curved && i == 2 {
                let bow = |t: f64| a + (b - a) * t + Vec2::new(0.0, 0.002);
                Segment::cubic(a, bow(1.0 / 3.0), bow(2.0 / 3.0), b)
            } else {
                Segment::line(a, b)
            }
        };
        let sides = (0..c.len()).map(side).collect();
        Region::new(sides, Vec::new(), doc().resolution()).unwrap()
    };
    for depth in [1.0, -1.0] {
        for before in [vec![], vec![badge()]] {
            let profile = before.len() + 1;
            let put = |curved| {
                let regions = [before.clone(), vec![hook(curved)]].concat();
                wrap(&body, &regions, sketch(true), depth).unwrap_err()
            };
            assert_eq!(put(true), EmbossCause::Unsettled { profile, at: None });
            let got = put(false);
            assert!(
                matches!(&got, EmbossCause::NotFitting { profiles }
                    if matches!(profiles[..], [Missed { profile: of, why: Miss::Off, .. }] if of == profile)),
                "{got:?}"
            );
        }
    }
}

/// Stopped, or out of work, while it looks for where a profile lies off the wall, the wrap says so, and does
/// not call the profile off the wall.
#[test]
fn an_interrupted_search_for_a_miss_is_no_miss() {
    let body = slanted_flat();
    let past = polygon(&[[-14.0, 8.0], [-10.0, 8.0], [-10.0, 12.0], [-14.0, 12.0]]);
    for regions in [vec![past.clone()], vec![badge(), past]] {
        let profile = regions.len();
        let e = CylinderEmboss {
            regions: &regions,
            plane: sketch(true),
            at: None,
            depth: 1.0,
        };
        let d = doc();
        let stop = Stop::new();
        stop.set();
        let stopped = emboss_cylinder(&body, &e, &mut PlainCx::new().cx_stopping(&d, &stop));
        let spent = emboss_cylinder(&body, &e, &mut PlainCx::with_budget(0).cx(&d));
        for (got, want) in [
            (stopped, BodyqError::Cancelled),
            (spent, BodyqError::Exhausted { limit: 0 }),
        ] {
            let Err(FeatureError::Op { cause, .. }) = got else {
                panic!("{:?}", got.map(|_| ()));
            };
            let EmbossCause::Interrupted {
                profile: of, why, ..
            } = cause
            else {
                panic!("{cause:?}");
            };
            assert_eq!((of, why), (profile, want));
        }
    }
}

#[test]
fn a_deboss_that_would_break_through_a_thin_wall_is_refused() {
    // A sleeve of radii 10 and 9.5 with a slot through its -x side: the wall is 0.5 thick, so
    // a 1 deep deboss breaks into the bore; 0.25 stays inside it and removes
    // 4 * 5 * (10^2 - 9.75^2) / 20.
    let bore = cylinder(
        &frame([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(9.5),
        Length::from_mm(22.0),
        &doc(),
    )
    .unwrap()
    .body;
    let sleeve = with_cx(|cx| boolean(&short_rod(R), &bore, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let body = cut_box(&sleeve, [-12.0, -1.0, -1.0], [-8.0, 1.0, 21.0]);
    let v0 = volume(&body);
    assert_eq!(
        wrap(&body, &[badge()], sketch(true), -1.0).unwrap_err(),
        EmbossCause::Meets { raised: false }
    );
    let out = wrap(&body, &[badge()], sketch(true), -0.25).unwrap();
    close(
        v0 - volume(&out),
        wrapped(20.0, R, R - 0.25),
        1e-7,
        "sunk 0.25",
    );
}

#[test]
fn a_badge_wraps_onto_a_tube_with_a_slot_across_its_end() {
    // A tube of radii 10 and 6 with a slot 2 wide through its top half along x: the outer wall
    // is one face notched at +-x; the badge at +y below the slot is clear of it.
    let bore = cylinder(
        &frame([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(6.0),
        Length::from_mm(22.0),
        &doc(),
    )
    .unwrap()
    .body;
    let tube = with_cx(|cx| boolean(&short_rod(R), &bore, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let body = cut_box(&tube, [-12.0, -1.0, 10.0], [12.0, 1.0, 21.0]);
    badge_wraps(&body);
}

/// A cylinder of radius `r` and height 20 about z with a disc of radius `rho` at height 7 sunk
/// `depth` into its wall (pin #26682's pocket).
fn wrapped_round_pocket(r: f64, rho: f64, depth: f64) -> Brep {
    let sleeve = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(r),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap()
    .body;
    let plane = frame([0.0, r, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]);
    wrap(&sleeve, &[disc([0.0, 7.0], rho)], plane, -depth).unwrap()
}

/// The pocket's floor edge: on the floor's radius (its wrapped curve within its fit), at the
/// sketch's height.
fn pocket_floor(pocket: &Brep, r: f64, rho: f64, depth: f64) -> Vec<scx_brep::EdgeId> {
    let floor: Vec<_> = pocket
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|k| {
                let p = curve
                    .point(interval.min() + (interval.max() - interval.min()) * f64::from(k) / 8.0);
                ((p.x * p.x + p.y * p.y).sqrt() - (r - depth)).abs() < 1e-5
                    && (p.z - 7.0).abs() <= rho + 1e-5
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!floor.is_empty(), "R {r}: the floor edge");
    floor
}

/// The pocket's floor edge blended by `size` and `section`: built as a solid that adds `flat`,
/// the flat pocket's ring, to within the wrap's bound.
///
/// Truth, as the pin derives it: the flat pocket's ring is its section turned about the
/// pocket's axis; wrapped onto radius `R` lengths scale by `r / R` for `r` in `[R - d, R]`
/// and the walls tilt by at most `rho / R`, so the ring differs from the flat one by at most
/// `(rho + d)/R + (rho/R)^2` of it.
fn blends_the_pocket_floor(
    (r, rho, depth, d): (f64, f64, f64, f64),
    size: scx_blend::Size,
    section: scx_surface::blend::Section,
    flat: f64,
) {
    use scx_blend::{BlendAsk, blend};
    let pocket = wrapped_round_pocket(r, rho, depth);
    let floor = pocket_floor(&pocket, r, rho, depth);
    let before = volume(&pocket);
    let ask = BlendAsk {
        edges: floor,
        size,
        section,
    };
    let made =
        with_cx(|cx| blend(&pocket, &[ask], cx)).unwrap_or_else(|e| panic!("R {r}, d {d}: {e:?}"));
    let class = with_cx(|cx| {
        scx_check::check(&made.done.body, cx, scx_check::Scope::Import)
            .unwrap()
            .class
    });
    assert_eq!(class, scx_check::Class::Solid, "R {r}, d {d}");
    let added = volume(&made.done.body) - before;
    let bound = (rho + d) / r + (rho / r) * (rho / r);
    assert!(
        (added - flat).abs() <= bound * flat,
        "R {r}, d {d}: added {added}, flat ring {flat}, bound {bound}"
    );
}

/// The floor edge chamfered by `d`: the flat ring adds `pi (rho d^2 - d^3/3)` (a section
/// `d^2 / 2` turned about the pocket's axis at `rho - d/3`).
fn chamfers_the_pocket_floor(r: f64, rho: f64, depth: f64, d: f64) {
    use scx_blend::{Chamfer, Size};
    use scx_surface::blend::Section;
    let flat = PI * (rho * d * d - d * d * d / 3.0);
    blends_the_pocket_floor(
        (r, rho, depth, d),
        Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        Section::Chord,
        flat,
    );
}

/// The pin's `wrapped_round_pocket_takes_a_chamfer_as_deep_as_the_pocket` (pin #26682): a
/// round pocket of radius 1 sunk 0.2 into a cylinder's wall (radius 10 or 22, height 20, the
/// sketch at height 7), its floor edge chamfered by the depth and by just under it. At the
/// depth the chamfer's top rail runs along the pocket's rim and touches it tangentially where
/// the wall runs round the axis; the pin refused that (radius 22) or lost volume (radius 10)
/// until its curve classification collapsed the touch's tolerance range to one point. scx's
/// meets are certified crossings, so the rail ends on the rim with no range to collapse.
/// scx refused it (`Rib`) while the wrapped floor circle's fit turned through its seam
/// (row PF1877).
#[test]
fn a_wrapped_round_pocket_takes_a_chamfer_as_deep_as_the_pocket() {
    for r in [10.0_f64, 22.0] {
        for d in [0.2, 0.999 * 0.2] {
            chamfers_the_pocket_floor(r, 1.0, 0.2, d);
        }
    }
}

/// The same pocket at radius 10 chamfered by half its depth. Its rails' gap to the wrapped
/// wall equals the tolerance to within the wall net's bound, and asked against it alone the
/// gap search ran on for over 30 minutes under an unlimited budget (row PF1878).
#[test]
fn a_wrapped_round_pocket_takes_a_chamfer_half_as_deep_as_the_pocket() {
    chamfers_the_pocket_floor(10.0, 1.0, 0.2, 0.1);
}

/// The same pocket at radius 10, its floor edge rounded by the depth and by half of it (row
/// PF1877: refused `Rib` at the depth while the floor circle's fit turned through its seam).
/// The flat ring is the spandrel `d^2 (1 - pi/4)` turned at `rho - c d`, its centroid
/// `c d = d (10 - 3 pi) / (12 - 3 pi)` from the wall.
#[test]
fn a_wrapped_round_pocket_takes_a_round_as_deep_as_the_pocket() {
    use scx_blend::Size;
    use scx_surface::blend::Section;
    let rho = 1.0;
    let c = (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    for d in [0.2, 0.1] {
        let flat = 2.0 * PI * (rho - c * d) * d * d * (1.0 - PI / 4.0);
        blends_the_pocket_floor(
            (10.0, rho, 0.2, d),
            Size::Radius(Length::from_mm(d)),
            Section::Circle,
            flat,
        );
    }
}
