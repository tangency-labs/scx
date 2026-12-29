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

use std::collections::BTreeSet;
use std::f64::consts::{PI, TAU};

use scx_bodyq::{BodyqError, PointClass, classify_point};
use scx_boolean::{BooleanOp, Imprint, boolean, imprint};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeShape, Entity, FaceId};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_plastic::FeatureError;
use scx_plastic::emboss::{
    CylinderEmboss, EmbossCause, Miss, Missed, emboss_cylinder, has_cylinder_emboss_wall,
    infer_cylinder_emboss,
};
use scx_surface::Surface;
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
fn a_slanted_profile_wraps_to_the_closed_form() {
    // A slanted line's wall is the bend's helicoid. The section's uv on it runs a hair past the
    // wall's net, which the Boolean refused before row PF8450. The bend keeps the profile's area,
    // 15, whatever the slant.
    let body = rod();
    let v0 = volume(&body);
    let slant = polygon(&[[-2.0, 5.0], [1.0, 5.0], [2.0, 10.0], [-1.0, 10.0]]);
    for depth in [0.8, -0.8] {
        let out = wrap(&body, std::slice::from_ref(&slant), sketch(true), depth).unwrap();
        close(
            (volume(&out) - v0).abs(),
            wrapped(15.0, R, R + depth),
            1e-7,
            &format!("depth {depth}"),
        );
        assert_eq!(
            out.faces().len(),
            8,
            "depth {depth}: three of the rod, its cap and four walls"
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

/// The box from `lo` to `hi`.
fn box_of(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    block(
        &frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body
}

/// `body` with a hole of radius `r` along z through all of it.
fn drilled(body: &Brep, r: f64) -> Brep {
    let bore = cylinder(
        &frame([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(r),
        Length::from_mm(22.0),
        &doc(),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(body, &bore, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// `body` less the box from `lo` to `hi`.
fn cut_box(body: &Brep, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let tool = box_of(lo, hi);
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

/// `body` with `regions` put on its wall at `+y` by `depth`, clean under the full check; and the profiles a
/// warning says were cut off, each with the face that did it and where.
fn put_round(
    body: &Brep,
    regions: &[Region],
    outward: bool,
    depth: f64,
) -> (Brep, Vec<(usize, FaceId, Point3)>) {
    let e = CylinderEmboss {
        regions,
        plane: sketch(outward),
        at: None,
        depth,
    };
    let out = with_cx(|cx| emboss_cylinder(body, &e, cx)).unwrap();
    let made = out.body.body().clone();
    let found = with_cx(|cx| scx_check::check(&made, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.is_clean(), "depth {depth}: {found:?}");
    let clips = out.report.warnings.iter().filter_map(|w| match w.kind {
        WarningKind::ProfileClipped { profile, at } => {
            let Entity::Face(by) = w.entity else {
                panic!("{w:?}");
            };
            let [x, y, z] = at.map(scx_brep::op::Mm::mm);
            Some((profile, by, Point3::new(x, y, z)))
        }
        _ => None,
    });
    (made, clips.collect())
}

/// A profile drawn round a whole window of a partial wall leaves the window open, raised and sunk alike
/// (Brett, D105). The window is 2 wide and 3 high. Raised, the sides of the opening stand square to the wall,
/// so it adds the badge's wrapped volume less that over the window's outline; sunk, it takes the material
/// under the badge, and what the window held of it was not there. A warning names each of the four faces at
/// the window's sides.
#[test]
fn a_profile_drawn_round_a_window_leaves_it_open() {
    let window = |b: &Brep, y: f64| cut_box(b, [-1.0, y, 6.0], [1.0, 25.0, 9.0]);
    let slanted = {
        // its ends on the planes z = 6 + 0.3 x and z = 9 + 0.3 x: ellipse arcs on the wall
        let c = [[8.7, -1.0], [9.3, 1.0], [6.3, 1.0], [5.7, -1.0]];
        let tool = scx_make::extrude(
            &polygon(&c),
            &frame([0.0, 5.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
            scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(20.0)),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        with_cx(|cx| boolean(&short_rod(R), &tool, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    for (what, body, outward) in [
        ("a pocket", window(&short_rod(R), 5.0), true),
        ("a tube's", window(&drilled(&short_rod(R), 6.0), 0.0), true),
        ("a slanted one", slanted, true),
        (
            "a bore's",
            window(&drilled(&short_rod(20.0), R), 5.0),
            false,
        ),
    ] {
        let v0 = volume(&body);
        for depth in [1.0, -1.0] {
            let rr = if outward { R + depth } else { R - depth };
            for turn in [0.0, 1.0] {
                let profile = turned([-2.0, 5.0], [2.0, 10.0], turn);
                let (out, clips) = put_round(&body, &[profile], outward, depth);
                let over = if depth > 0.0 {
                    wrapped(3.0 * 2.0 * R * 0.1_f64.asin(), R, rr)
                } else {
                    3.0 * 2.0 * (sector(1.0, R) - sector(1.0, rr)).abs()
                };
                let what = format!("{what}, depth {depth}, turn {turn}");
                close(
                    volume(&out) - v0,
                    depth.signum() * (wrapped(20.0, R, rr) - over),
                    1e-6,
                    &what,
                );
                for y in [R, 0.5 * (R + rr), rr] {
                    let at = Point3::new(0.0, y, 7.5);
                    let of = classify_point(&out, at, &mut Budget::unlimited(), &Stop::new());
                    let open = PointClass::In(out.outside().id());
                    assert_eq!(of.unwrap(), open, "{what}: {at:?}");
                }
                let by: BTreeSet<FaceId> = clips.iter().map(|c| c.1).collect();
                assert_eq!((clips.len(), by.len()), (4, 4), "{what}");
                for (profile, _, at) in clips {
                    assert_eq!(profile, 1);
                    let off = (at.x * at.x + at.y * at.y).sqrt() - R;
                    assert!(off.abs() < 1e-6, "{what}: {at:?}");
                    assert!(at.x.abs() < 1.0 + 1e-6, "{what}: {at:?}");
                }
            }
        }
    }
}

/// Two windows in one profile both stay open, the one beside it is left alone, and a profile with a hole of
/// its own round a window is not cut off by it.
#[test]
fn each_window_a_profile_is_drawn_round_stays_open() {
    let pocket = |b: &Brep, x: f64| cut_box(b, [x, 5.0, 6.0], [x + 1.0, 12.0, 9.0]);
    let body = [-2.5, 0.0, 4.0]
        .iter()
        .fold(short_rod(R), |b, x| pocket(&b, *x));
    let v0 = volume(&body);
    // the sketch's x runs towards -x: the pockets' outlines from 0 to 1 and from -2.5 to -1.5
    let arc = |a: f64, b: f64| R * ((b / R).asin() - (a / R).asin());
    let (first, second) = (3.0 * arc(0.0, 1.0), 3.0 * arc(1.5, 2.5));
    let wide = polygon(&[[-3.0, 5.0], [3.5, 5.0], [3.5, 10.0], [-3.0, 10.0]]);
    let (out, clips) = put_round(&body, std::slice::from_ref(&wide), true, 1.0);
    let want = wrapped(32.5 - first - second, R, R + 1.0);
    close(volume(&out) - v0, want, 1e-6, "two windows");
    assert_eq!(clips.len(), 8);
    let hole = polygon(&[[-1.4, 5.5], [0.4, 5.5], [0.4, 9.5], [-1.4, 9.5]]);
    let hole = hole.outer().segments().iter().rev().map(Segment::reversed);
    let ring = Region::new(
        wide.outer().segments().to_vec(),
        vec![hole.collect()],
        doc().resolution(),
    )
    .unwrap();
    let (out, clips) = put_round(&body, &[ring], true, 1.0);
    let want = wrapped(32.5 - 1.8 * 4.0 - second, R, R + 1.0);
    close(volume(&out) - v0, want, 1e-6, "one in the ring's hole");
    assert_eq!(clips.len(), 4);
}

/// Sunk deeper than a pocket in the wall, a profile drawn round the pocket would break into its floor: that
/// is refused as before, and so is one that breaks into a tube's bore beside a window. Raised, both are built.
#[test]
fn sunk_round_a_window_a_profile_breaks_out_of_nothing_but_the_window() {
    let shallow = cut_box(&short_rod(R), [-1.0, 9.5, 6.0], [1.0, 12.0, 9.0]);
    let thin = drilled(&short_rod(R), 9.5);
    let thin = cut_box(&thin, [-1.0, 0.0, 6.0], [1.0, 12.0, 9.0]);
    let over = wrapped(20.0 - 6.0 * R * 0.1_f64.asin(), R, R + 1.0);
    for body in [shallow, thin] {
        assert_eq!(
            wrap(&body, &[badge()], sketch(true), -1.0).unwrap_err(),
            EmbossCause::Meets { raised: false }
        );
        let v0 = volume(&body);
        let (out, _) = put_round(&body, &[badge()], true, 1.0);
        close(volume(&out) - v0, over, 1e-6, "raised");
    }
}

/// Land that a groove a hundredth wide parts from the wall is the wall as much as land a wide one does: its outline runs
/// beside the loop it is in and shares no edge with it, straight along the wall and across it on a slant.
#[test]
fn land_close_inside_a_loop_goes_with_the_wall() {
    const W: f64 = 0.01;
    // clear of the ruling the sketch touches the wall in
    const X: [f64; 2] = [0.3, 1.5];
    let cut = |a: &Brep, b: &Brep| {
        with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let ring = cut(
        &box_of([X[0], 9.0, 6.0], [X[1], 12.0, 9.0]),
        &box_of([X[0] + W, 5.0, 6.0 + W], [X[1] - W, 13.0, 9.0 - W]),
    );
    let straight = cut(&short_rod(R), &ring);
    // the two ends on planes z = c + 0.3 x: ellipse arcs on the wall
    let slab = |lo: f64, hi: f64, x: [f64; 2], y: [f64; 2]| {
        let c = [
            [hi + 0.3 * x[0], x[0]],
            [hi + 0.3 * x[1], x[1]],
            [lo + 0.3 * x[1], x[1]],
            [lo + 0.3 * x[0], x[0]],
        ];
        scx_make::extrude(
            &polygon(&c),
            &frame([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
            scx_make::Span::new(Length::from_mm(y[0]), Length::from_mm(y[1])),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body
    };
    let slanted = cut(
        &slab(6.0, 9.0, X, [9.0, 12.0]),
        &slab(6.0 + W, 9.0 - W, [X[0] + W, X[1] - W], [5.0, 13.0]),
    );
    let slanted = cut(&short_rod(R), &slanted);
    // both have the heights 3 and 3 - 2 W over every x
    let share = (3.0 - 2.0 * W) / 3.0;
    let open = 3.0 * arc(X[0], X[1]) - 3.0 * share * arc(X[0] + W, X[1] - W);
    let held = |rr: f64| slot(X[0], X[1], R, rr) - share * slot(X[0] + W, X[1] - W, R, rr);
    // Raised, the slanted land is refused by the slab's offset, however wide its groove.
    for (what, body, depths) in [
        ("straight", straight, &[0.5, -0.5][..]),
        ("slanted", slanted, &[-0.5]),
    ] {
        for &depth in depths {
            let rr = R + depth;
            let want = if depth > 0.0 {
                wrapped(20.0 - open, R, rr)
            } else {
                held(rr) - wrapped(20.0, R, rr)
            };
            let what = format!("{what}, depth {depth}");
            let (out, clips) = put_round(&body, &[badge()], true, depth);
            close(volume(&out) - volume(&body), want, 1e-6, &what);
            assert_eq!(clips.len(), 8, "{what}");
        }
    }
}

/// The floor of a pocket under a wall is no more of the wall, however little it leans from it: a floor of the wall's
/// own radius about an axis 1e-4 rad off it stands 0.6 to 0.9 um under the wall, and a sink of 1 meets it. So it
/// does with the same floor written about another point of its axis. Raised, the pocket stays open.
#[test]
fn a_floor_that_leans_under_the_wall_is_no_more_of_the_wall() {
    let (sin, cos) = 1e-4_f64.sin_cos();
    for (along, way) in [(0.0, 1.0), (-6.0, 1.0), (20.0, -1.0)] {
        let o = [0.0, -sin * along, cos * along];
        let under = cylinder(
            &frame(o, [0.0, -sin * way, cos * way], [1.0, 0.0, 0.0]),
            Length::from_mm(R),
            Length::from_mm(30.0),
            &doc(),
        )
        .unwrap()
        .body;
        let block = box_of([0.5, 5.0, 6.0], [1.5, 12.0, 9.0]);
        let cut = |a: &Brep, b: &Brep| {
            with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
                .unwrap()
                .body
        };
        let body = cut(&short_rod(R), &cut(&block, &under));
        let floors = body.faces().filter(|f| match f.surface() {
            Surface::Cylinder(c) => {
                let at = c.frame().origin();
                (at - Point3::new(o[0], o[1], o[2])).length() < 1e-12
                    && Vec3::from(c.frame().z()).y != 0.0
            }
            _ => false,
        });
        assert_eq!(floors.count(), 1, "the floor as it was written");
        assert_eq!(
            wrap(&body, &[badge()], sketch(true), -1.0).unwrap_err(),
            EmbossCause::Meets { raised: false },
            "written {along} along its axis, {way}"
        );
        let (out, clips) = put_round(&body, &[badge()], true, 1.0);
        let want = wrapped(20.0 - 3.0 * arc(0.5, 1.5), R, R + 1.0);
        close(volume(&out) - volume(&body), want, 1e-6, "raised");
        assert_eq!(clips.len(), 4);
    }
}

/// So it is where the wall and the floor are written on reversed cylinders, as a mirror writes them: `v` runs against
/// their axes. The floor's axis meets the wall's at the origin and is written from a point 3.04 up it: the pocket, 6 to
/// 6.15 up, stands 6e-4 under the wall, and its heights read the other way are 0.08 to -0.07, no more than 8e-6 off it.
#[test]
fn a_floor_that_leans_under_a_reversed_wall_is_no_more_of_it() {
    let (sin, cos) = 1e-4_f64.sin_cos();
    let under = cylinder(
        &frame(
            [0.0, -sin * 3.04, cos * 3.04],
            [0.0, -sin, cos],
            [1.0, 0.0, 0.0],
        ),
        Length::from_mm(R),
        Length::from_mm(10.0),
        &doc(),
    )
    .unwrap()
    .body;
    let cut = |a: &Brep, b: &Brep| {
        with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let block = box_of([0.5, 5.0, 6.0], [1.5, 12.0, 6.15]);
    let body = cut(&short_rod(R), &cut(&block, &under));
    let mut mirrored = body.edit();
    let map = Affine::reflection(Point3::ORIGIN, Vec3::X).unwrap();
    mirrored.transform(&map, &doc()).unwrap();
    let mirrored = mirrored.finish(&doc()).unwrap().0;
    let want = wrapped(20.0 - 0.15 * arc(0.5, 1.5), R, R + 1.0);
    for (body, sense) in [(&body, Sense::Forward), (&mirrored, Sense::Reversed)] {
        let written = body.faces().filter(|f| match f.surface() {
            Surface::Cylinder(c) => c.sense() == sense,
            _ => false,
        });
        assert_eq!(written.count(), 2, "the wall and the floor, {sense:?}");
        assert_eq!(
            wrap(body, &[badge()], sketch(true), -1.0).unwrap_err(),
            EmbossCause::Meets { raised: false },
            "{sense:?}"
        );
        let (out, clips) = put_round(body, &[badge()], true, 1.0);
        close(volume(&out) - volume(body), want, 1e-6, "raised");
        assert_eq!(clips.len(), 4, "{sense:?}");
    }
}

/// `body` with the box from `lo` to `hi` joined to it.
fn with_box(body: &Brep, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let boss = box_of(lo, hi);
    with_cx(|cx| boolean(body, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The area under the circle of radius `r` about the origin, above `y = 0`, from `x = 0` to `x = a`.
fn sector(a: f64, r: f64) -> f64 {
    0.5 * (r * r * (a / r).asin() + a * (r * r - a * a).sqrt())
}

/// What a box 3 high whose sides are the planes `x = a` and `x = b` holds between the radii `r` and `rr`.
fn slot(a: f64, b: f64, r: f64, rr: f64) -> f64 {
    let up_to = |r: f64| sector(b, r) - sector(a, r);
    3.0 * (up_to(r) - up_to(rr)).abs()
}

/// The arc of the wall between the planes `x = a` and `x = b`.
fn arc(a: f64, b: f64) -> f64 {
    R * ((b / R).asin() - (a / R).asin())
}

/// Where the point `radius` from the axis lies, on the ruling the plane `x = at` meets the wall in, at
/// height 7.5.
fn class_under(b: &Brep, at: f64, radius: f64) -> PointClass {
    let (x, y) = (at / R, (1.0 - at * at / (R * R)).sqrt());
    let p = Point3::new(x * radius, y * radius, 7.5);
    classify_point(b, p, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// A boss inside a sunk profile stands on the wall as it did: the cut leaves the material under its foot,
/// square to the wall, whether or not a window is inside the profile too. The window is taken down with its
/// own sides. Each side of the boss and of the window is named, and is where the cut stops.
/// Raised, a boss is in the way.
#[test]
fn a_boss_inside_a_sunk_profile_keeps_the_land_under_it() {
    let sleeve = drilled(&short_rod(20.0), R);
    for (what, wall, outward) in [
        ("rod", short_rod(R), true),
        ("tube", drilled(&short_rod(R), 6.0), true),
        ("bore", sleeve, false),
    ] {
        let boss = with_box(
            &wall,
            [0.5, if outward { 9.0 } else { 7.0 }, 6.0],
            [1.5, if outward { 13.0 } else { 11.0 }, 9.0],
        );
        let window = cut_box(&boss, [-1.5, 8.0, 6.0], [-0.5, 12.0, 9.0]);
        let rr = if outward { R - 1.0 } else { R + 1.0 };
        for (body, open) in [(&boss, 0.0), (&window, slot(-1.5, -0.5, R, rr))] {
            for turn in [0.0, 1.0] {
                let what = format!("{what}, window {open}, turn {turn}");
                let profile = turned([-2.0, 5.0], [2.0, 10.0], turn);
                let (out, clips) = put_round(body, std::slice::from_ref(&profile), outward, -1.0);
                assert_eq!(out.lumps().count(), 1, "{what}");
                let taken = wrapped(20.0 - 3.0 * arc(0.5, 1.5), R, rr) - open;
                close(volume(body) - volume(&out), taken, 1e-6, &what);
                let air = PointClass::In(out.outside().id());
                for radius in [0.5 * (R + rr), R] {
                    assert!(
                        matches!(class_under(&out, 1.0, radius), PointClass::In(r) if PointClass::In(r) != air),
                        "{what}: under the boss at {radius}"
                    );
                    assert_eq!(class_under(&out, 0.0, radius), air, "{what}: beside it");
                }
                let by: BTreeSet<FaceId> = clips.iter().map(|c| c.1).collect();
                let sides = if open > 0.0 { 8 } else { 4 };
                assert_eq!((clips.len(), by.len()), (sides, sides), "{what}");
                for (_, by, at) in clips {
                    // on a side of the boss or of the window, at the wall
                    assert!(((at.x * at.x + at.y * at.y).sqrt() - R).abs() < 1e-6);
                    let side = body.face(by).unwrap().bounding_box().unwrap();
                    assert!(side.max().x < -0.4 || side.min().x > 0.4, "{what}: {at:?}");
                }
                let raised = wrap(body, &[profile], sketch(outward), 1.0);
                assert_eq!(raised.unwrap_err(), EmbossCause::Meets { raised: true });
            }
        }
    }
}

/// Beside a boss, too, a profile sunk deeper than a pocket is refused at the pocket's floor, and at a tube's
/// bore; and so is a window that shares the boss's foot, where the wall ends on one side and goes up on the
/// other.
#[test]
fn a_boss_inside_a_sunk_profile_lets_it_break_out_of_nothing_more() {
    let boss = |b: &Brep| with_box(b, [0.5, 9.0, 6.0], [1.5, 13.0, 9.0]);
    let shallow = cut_box(&boss(&short_rod(R)), [-1.5, 9.5, 6.0], [-0.5, 12.0, 9.0]);
    let thin = with_box(
        &cut_box(
            &drilled(&short_rod(R), 9.5),
            [-1.5, 0.0, 6.0],
            [-0.5, 12.0, 9.0],
        ),
        [0.5, 9.7, 6.0],
        [1.5, 13.0, 9.0],
    );
    let beside = cut_box(&boss(&short_rod(R)), [-0.5, 8.0, 6.0], [0.5, 14.0, 9.0]);
    for (what, body) in [("a pocket", shallow), ("a tube", thin), ("one rim", beside)] {
        for depth in [1.0, -1.0] {
            let got = wrap(&body, &[badge()], sketch(true), depth);
            let raised = depth > 0.0;
            assert_eq!(got.unwrap_err(), EmbossCause::Meets { raised }, "{what}");
        }
    }
}

/// More of the wall inside a profile is raised and sunk with the rest of it: a patch marked off by an
/// outline printed on the wall, which cuts nothing off; the land a groove goes round; and, sunk, the land
/// inside a hollow boss. None of them is where the sketch touches the wall, which two faces there would leave open.
#[test]
fn more_of_the_wall_inside_a_profile_goes_with_it() {
    let printed = {
        let patch = box_of([0.3, 5.0, 6.0], [1.5, 12.0, 9.0]);
        with_cx(|cx| imprint(&short_rod(R), &patch, Imprint::Edges, cx))
            .unwrap()
            .body
    };
    let ring = |lo: f64, hi: f64| {
        cut_box(
            &box_of([-1.5, lo, 6.0], [1.5, hi, 9.0]),
            [0.3, lo - 1.0, 7.0],
            [0.8, hi + 1.0, 8.0],
        )
    };
    let groove = with_cx(|cx| boolean(&short_rod(R), &ring(5.0, 12.0), BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let hollow = with_cx(|cx| boolean(&short_rod(R), &ring(9.0, 13.0), BooleanOp::Union, cx))
        .unwrap()
        .body;
    let foot = 3.0 * arc(-1.5, 1.5) - arc(0.3, 0.8);
    let (up, down) = (R + 1.0, R - 1.0);
    let groove_held = slot(-1.5, 1.5, R, down) - slot(0.3, 0.8, R, down) / 3.0;
    for (what, body, depth, want, sides) in [
        ("printed", &printed, 1.0, wrapped(20.0, R, up), 0),
        ("printed", &printed, -1.0, -wrapped(20.0, R, down), 0),
        ("a groove", &groove, 1.0, wrapped(20.0 - foot, R, up), 8),
        (
            "a groove",
            &groove,
            -1.0,
            groove_held - wrapped(20.0, R, down),
            8,
        ),
        (
            "a hollow boss",
            &hollow,
            -1.0,
            -wrapped(20.0 - foot, R, down),
            8,
        ),
    ] {
        let (out, clips) = put_round(body, &[badge()], true, depth);
        let what = format!("{what}, depth {depth}");
        close(volume(&out) - volume(body), want, 1e-6, &what);
        assert_eq!(clips.len(), sides, "{what}");
        assert_eq!(out.lumps().count(), 1, "{what}");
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

/// [`wrap`] of one profile raised by 1, the wall picked at `at`.
fn wrap_at(body: &Brep, region: Region, at: Option<Point3>) -> Result<Brep, EmbossCause> {
    let e = CylinderEmboss {
        regions: &[region],
        plane: sketch(true),
        at,
        depth: 1.0,
    };
    with_cx(|cx| emboss_cylinder(body, &e, cx))
        .map(|d| d.body.body().clone())
        .map_err(|e| match e {
            FeatureError::Op { cause, .. } => cause,
            other => panic!("{other:?}"),
        })
}

/// The rod with a groove 2 deep round it at heights 14 to 18: two walls of one radius on one
/// axis, one above the other.
fn grooved() -> Brep {
    let up = |r: f64, z: f64, h: f64| {
        cylinder(
            &frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            Length::from_mm(r),
            Length::from_mm(h),
            &doc(),
        )
        .unwrap()
        .body
    };
    let less = |a: &Brep, b: &Brep| {
        with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let ring = less(&up(R + 5.0, 14.0, 4.0), &up(R - 2.0, 13.0, 6.0));
    less(&rod(), &ring)
}

fn upright(x: f64, lo: f64, hi: f64) -> Region {
    polygon(&[[-x, lo], [x, lo], [x, hi], [-x, hi]])
}

/// Either side of a groove the walls differ in height alone. A profile that reaches one goes on
/// it, with no pick or with one on it; one that reaches both is ambiguous until a pick names
/// the wall, whose end it then crosses; a pick in the groove names neither.
#[test]
fn a_pick_names_the_wall_beside_a_groove() {
    let b = grooved();
    let v0 = volume(&b);
    let on = |z: f64| Some(Point3::new(0.0, R, z));
    let raised = wrapped(20.0, R, R + 1.0);
    for (lo, pick) in [(5.0, 7.0), (25.0, 30.0)] {
        let badge = || upright(2.0, lo, lo + 5.0);
        // a pick anywhere round the wall names it
        for at in [None, on(pick), Some(Point3::new(0.0, -R, pick))] {
            let out = wrap_at(&b, badge(), at).unwrap();
            close(volume(&out) - v0, raised, 1e-7, &format!("{lo} {at:?}"));
        }
        // the other wall, which the profile does not reach
        assert_eq!(
            wrap_at(&b, badge(), on(35.0 - pick)).err(),
            Some(EmbossCause::Pick)
        );
    }
    let across = || upright(2.0, 10.0, 22.0);
    assert_eq!(
        wrap_at(&b, across(), None).err(),
        Some(EmbossCause::AmbiguousWall)
    );
    for z in [7.0, 30.0] {
        assert_eq!(
            wrap_at(&b, across(), on(z)).err(),
            Some(EmbossCause::CrossesEdge { profile: 1 }),
            "{z}"
        );
    }
    assert_eq!(
        wrap_at(&b, across(), on(16.0)).err(),
        Some(EmbossCause::NoWall)
    );
    // the same rod with its back cut off: a pick where the lower wall no longer is names neither
    let half = cut_box(&b, [-20.0, -20.0, -1.0], [20.0, 0.0, H + 1.0]);
    let back = Some(Point3::new(0.0, -R, 7.0));
    for (at, want) in [
        (on(7.0), EmbossCause::CrossesEdge { profile: 1 }),
        (back, EmbossCause::NoWall),
    ] {
        assert_eq!(wrap_at(&half, across(), at).err(), Some(want), "{at:?}");
    }
}

/// Half way round the wall of radius `R`.
const HALF_TURN: f64 = PI * R;

/// Two walls at one height, about `+y` and `-y`, each with a slot across its top: the outline
/// of neither is a rectangle.
fn two_slotted_walls() -> Brep {
    let mut b = short_rod(R);
    for (lo, hi) in [
        ([6.0, -20.0, -1.0], [20.0, 20.0, 21.0]),
        ([-20.0, -20.0, -1.0], [-6.0, 20.0, 21.0]),
        ([-1.0, -20.0, 17.0], [1.0, 20.0, 21.0]),
    ] {
        b = cut_box(&b, lo, hi);
    }
    b
}

/// Walls round one axis at one height differ in angle alone. A profile laid on one of them goes
/// there, with no pick or with one on that wall; a pick anywhere else is off it. One long enough
/// to come to both is ambiguous until a pick names a wall, whose edge it then crosses.
#[test]
fn a_profile_goes_on_the_wall_it_lies_on_of_two_round_one_axis() {
    let b = two_slotted_walls();
    let v0 = volume(&b);
    let raised = wrapped(20.0, R, R + 1.0);
    let (near, far) = (Point3::new(0.0, R, 7.0), Point3::new(0.0, -R, 7.0));
    // the badge at the line of contact, and half a turn from it, on the other wall
    let moved = || {
        polygon(&[
            [HALF_TURN - 2.0, 5.0],
            [HALF_TURN + 2.0, 5.0],
            [HALF_TURN + 2.0, 10.0],
            [HALF_TURN - 2.0, 10.0],
        ])
    };
    for (own, other, region) in [
        (near, far, badge as fn() -> Region),
        (far, near, moved as fn() -> Region),
    ] {
        for at in [None, Some(own)] {
            let out = wrap_at(&b, region(), at).unwrap();
            close(volume(&out) - v0, raised, 1e-7, &format!("{at:?}"));
            // its cap is on the side of the axis it was laid on
            let top = out
                .vertices()
                .map(|v| v.point())
                .filter(|p| (p.x.hypot(p.y) - R - 1.0).abs() < 1e-9)
                .collect::<Vec<_>>();
            assert_eq!(top.len(), 4);
            assert!(top.iter().all(|p| p.y * own.y > 0.0), "{at:?}: {top:?}");
        }
        // on the other wall, on the flat between them, and in the slot across the wall's top
        let slot = Point3::new(0.0, own.y, 18.5);
        for at in [other, Point3::new(R, 0.0, 7.0), slot] {
            assert_eq!(
                wrap_at(&b, region(), Some(at)).err(),
                Some(EmbossCause::Pick),
                "{at:?}"
            );
        }
    }
    let long = || upright(HALF_TURN, 5.0, 10.0);
    assert_eq!(
        wrap_at(&b, long(), None).err(),
        Some(EmbossCause::AmbiguousWall)
    );
    for at in [near, far] {
        assert_eq!(
            wrap_at(&b, long(), Some(at)).err(),
            Some(EmbossCause::CrossesEdge { profile: 1 }),
            "{at:?}"
        );
    }
    // clear of both walls, beside the flat between them
    let flat = || polygon(&[[13.0, 5.0], [18.0, 5.0], [18.0, 10.0], [13.0, 10.0]]);
    assert_eq!(wrap_at(&b, flat(), None).err(), Some(EmbossCause::NoWall));
    // a pick on the very end of a wall is on none, as it is on one that is a rectangle
    for end in [0.0, 20.0] {
        let end = Some(Point3::new(3.0, (R * R - 9.0).sqrt(), end));
        let got = wrap_at(&b, long(), end).err();
        assert_eq!(got, Some(EmbossCause::NoWall), "{end:?}");
    }
    // a pick on the flat, at the walls' height and radius, is on neither
    let beside = Point3::new(R, 0.0, 7.0);
    assert_eq!(
        wrap_at(&b, long(), Some(beside)).err(),
        Some(EmbossCause::NoWall)
    );
}

/// A notch in the end of a wall ends it there too: a pick on the notch's top or side is on no
/// wall, though the wall runs on below it elsewhere. One clear of them is, and so is one on the
/// wall's seam.
#[test]
fn a_pick_on_the_end_of_a_wall_in_a_notch_is_off_it() {
    let b = cut_box(&short_rod(R), [-1.0, -20.0, -1.0], [1.0, -8.0, 3.0]);
    let side = (R * R - 1.0).sqrt();
    for (at, on) in [
        ([0.0, -R, 3.0], false),
        ([0.0, -R, 1.0], false),
        ([1.0, -side, 1.0], false),
        ([-1.0, -side, 1.0], false),
        ([1.0, -side, 3.0], false),
        ([0.0, -R, 3.1], true),
        ([1.1, -(R * R - 1.21).sqrt(), 1.0], true),
        ([R, 0.0, 7.0], true),
        ([-R, 0.0, 7.0], true),
    ] {
        let got = wrap_at(&b, badge(), Some(Point3::from(at)));
        if on {
            close(
                volume(&got.unwrap()) - volume(&b),
                wrapped(20.0, R, R + 1.0),
                1e-7,
                &format!("{at:?}"),
            );
        } else {
            assert_eq!(got.err(), Some(EmbossCause::Pick), "{at:?}");
        }
    }
}

/// A wall whose outline is not read (a round hole across it) is not ruled out by a pick at its
/// radius and height: with two such walls it stays open which is meant, and the pick is not said
/// to be on none. One off the radius, or above them, is on none.
#[test]
fn a_pick_does_not_rule_out_a_wall_it_cannot_read() {
    let mut b = two_slotted_walls();
    let bore = cylinder(
        &frame([4.0, -20.0, 14.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        Length::from_mm(1.0),
        Length::from_mm(40.0),
        &doc(),
    )
    .unwrap()
    .body;
    b = with_cx(|cx| boolean(&b, &bore, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let named = |at| wrap_at(&b, badge(), at).err();
    for at in [None, Some([0.0, R, 7.0]), Some([0.0, -R, 7.0])] {
        let at = at.map(Point3::from);
        assert_eq!(named(at), Some(EmbossCause::AmbiguousWall), "{at:?}");
    }
    for at in [[0.0, R - 1.0, 7.0], [0.0, R, 25.0]] {
        let at = Some(Point3::from(at));
        assert_eq!(named(at), Some(EmbossCause::NoWall), "{at:?}");
    }
}

/// The point the search gives lies on the wall it names, in the middle of the profile's lower
/// side, and taken as the pick it builds the same body as no pick: for a profile drawn round a
/// slanted flat's wall, a slotted one, a rectangular one and a whole one. Each body has the
/// places, in turns from the line of contact, where the search finds the wall; at the others it
/// finds none.
#[test]
fn an_inferred_pick_is_on_the_wall_and_names_it() {
    let half = cut_box(&short_rod(R), [-20.0, -20.0, -1.0], [20.0, 0.0, 21.0]);
    let bodies = [
        (
            "slanted",
            slanted_flat(),
            &[0.0, 0.1, 0.25, 0.4, 0.5, -0.5][..],
        ),
        ("slotted", two_slotted_walls(), &[0.0, 0.5, -0.5]),
        ("half", half, &[0.0, 0.1, -0.1]),
        ("whole", short_rod(R), &[0.0, 0.1, 0.25, 0.4, 0.5, -0.1]),
    ];
    for (name, b, on) in &bodies {
        for turns in [0.0, 0.1, 0.25, 0.4, 0.5, -0.1, -0.4, -0.5, 1.0, -1.5, 2.1] {
            let one = [turned([-2.0, 5.0], [2.0, 10.0], turns)];
            let what = format!("{name}, {turns} turns");
            let e = CylinderEmboss {
                regions: &one,
                plane: sketch(true),
                at: None,
                depth: 1.0,
            };
            let found = with_cx(|cx| infer_cylinder_emboss(b, &e, cx));
            if !on.contains(&turns) {
                assert!(!matches!(found, Ok(Some(_))), "{what}: {found:?}");
                // built there all the same only whole turns round a wall that is no rectangle: the
                // search looks no further round than half a turn
                let built = with_cx(|cx| emboss_cylinder(b, &e, cx)).is_ok();
                assert_eq!(built, *name == "slanted" && turns.abs() > 0.5, "{what}");
                continue;
            }
            let (face, at) = found.unwrap().unwrap_or_else(|| panic!("{what}: no wall"));
            let near = scx_bodyq::closest_to_point(
                b,
                &[face],
                &[],
                at,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
            assert!(near.distance.mm() < 1e-9, "{what}: {at:?}");
            // the middle of the profile's lower side
            let (s, c) = fmath::sin_cos(TAU * turns);
            let middle = Point3::new(-R * s, R * c, 5.0);
            assert!(at.distance(middle) < 1e-9, "{what}: {at:?}");
            let picked = CylinderEmboss { at: Some(at), ..e };
            let [a, c] = [&e, &picked].map(|e| {
                let made = with_cx(|cx| emboss_cylinder(b, e, cx));
                volume(made.unwrap_or_else(|e| panic!("{what}: {e}")).body.body())
            });
            close(a, c, 1e-12, &what);
        }
    }
}
