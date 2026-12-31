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
use std::sync::Arc;

use scx_bodyq::{BodyqError, PointClass, classify_point};
use scx_boolean::{BooleanOp, Imprint, boolean, imprint};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId};
use scx_curve::Curve;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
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
    polygon_at(points, doc().resolution())
}

fn polygon_at(points: &[[f64; 2]], res: Resolution) -> Region {
    let n = points.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    Region::new(segs, Vec::new(), res).unwrap()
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
    // nor are two less than a turn apart taken by one wrap, the side cut off between them
    let near = [0.1, 1.0].map(|at| turned([-2.0, 5.0], [2.0, 7.0], at));
    let got = wrap(&body, &near, sketch(true), 1.0).unwrap_err();
    assert_eq!(got, EmbossCause::OtherTurn { profile: 2 });
    // on one turn, both are built
    let v0 = volume(&body);
    let both = [badge(), turned([-2.0, 12.0], [2.0, 14.0], 0.0)];
    let out = wrap(&body, &both, sketch(true), 1.0).unwrap();
    close(volume(&out) - v0, wrapped(28.0, R, R + 1.0), 1e-7, "both");
}

/// The rod with its seam `degrees` round from the sketch's line of contact.
fn seamed(degrees: f64) -> Brep {
    let (s, c) = fmath::sin_cos(degrees.to_radians());
    let at = frame([0.0; 3], [0.0, 0.0, 1.0], [-s, c, 0.0]);
    cylinder(&at, Length::from_mm(R), Length::from_mm(H), &doc())
        .unwrap()
        .body
}

/// So does one drawn round a wall that is a rectangle in angle and height, whole or half, outside or in a
/// bore, wherever its seam is; and round the upper of two walls that differ in height alone.
#[test]
fn a_profile_any_number_of_turns_round_a_plain_wall_lands_on_it() {
    let half = cut_box(&rod(), [-20.0, -20.0, -1.0], [20.0, 0.0, H + 1.0]);
    let places = [0.0, 0.2, 0.4, -0.2, -0.4];
    for (name, body, outward, at) in [
        ("seam at -90", seamed(-90.0), true, &places[..]),
        ("seam at 30", seamed(30.0), true, &places),
        ("seam at 180", seamed(180.0), true, &places),
        ("half", half, true, &[0.0, 0.1, -0.1]),
        ("bore", sleeve(), false, &places),
        ("upper of two", grooved(), true, &places),
    ] {
        let v0 = volume(&body);
        let up = |turns| turned([-2.0, 22.0], [2.0, 27.0], turns);
        for place in at {
            for whole in [0.0, 1.0, -1.0, 3.0, -10.0] {
                let one = [up(place + whole)];
                for depth in [1.0, -1.0] {
                    let what = format!("{name}, {place} + {whole} turns, depth {depth}");
                    let out = wrap(&body, &one, sketch(outward), depth)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let rr = if outward { R + depth } else { R - depth };
                    close((volume(&out) - v0).abs(), wrapped(20.0, R, rr), 1e-7, &what);
                    if outward && depth > 0.0 {
                        assert_cap(&out, *place, [22.0, 27.0], &what);
                    }
                }
            }
        }
    }
}

/// A profile all but as wide as the wall is long round, and a round one, are moved by whole turns as well.
#[test]
fn a_wide_and_a_round_profile_are_wrapped_on_every_turn() {
    let body = seamed(180.0);
    let v0 = volume(&body);
    let half = 0.5 * TAU * R - 0.01;
    for whole in [0.0, 1.0, -2.0] {
        let wide = turned([-half, 5.0], [half, 7.0], whole);
        let round = disc([whole * TAU * R + 3.0, 8.0], 2.0);
        for (region, area, corners) in [
            (wide, 4.0 * half, (&[-half, half][..], &[5.0, 7.0][..])),
            // where its circle starts
            (round, 4.0 * PI, (&[5.0], &[8.0])),
        ] {
            let what = format!("{whole} turns, area {area}");
            let out = wrap(&body, &[region], sketch(true), 1.0)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            close(volume(&out) - v0, wrapped(area, R, R + 1.0), 1e-6, &what);
            assert_corners(&out, 0.0, corners.0, corners.1, &what);
        }
    }
}

/// A profile more than half a turn long has one turn to lie on, that of the wall's middle, on a rod whose
/// seam stands 0.6131 rad from the line of contact and on three quarters of one. One exactly half a turn from
/// that middle has two nearest turns and is on neither; one of a whole turn or longer fits on none.
#[test]
fn a_long_profile_is_wrapped_on_the_one_turn_it_fits() {
    let seam = 0.6131_f64;
    let whole_wall = seamed(seam.to_degrees());
    // from half a turn one way round to a quarter the other
    let part = cut_box(&seamed(180.0), [-20.0, -20.0, -1.0], [0.0, 0.0, H + 1.0]);
    let long = |middle: f64, long: f64| {
        let half = 0.5 * long * TAU * R;
        turned([-half, 5.0], [half, 7.0], middle)
    };
    for (body, middle, fit, not) in [
        (whole_wall, seam / TAU - 0.5, [0.6, 0.99], [1.0, 1.5]),
        (part, -0.125, [0.6, 0.74], [0.76, 1.5]),
    ] {
        let v0 = volume(&body);
        for turn in [0.0, 1.0, -1.0, 3.0] {
            for turns in fit {
                let what = format!("{turns} long at {middle} + {turn}");
                let out = wrap(&body, &[long(middle + turn, turns)], sketch(true), 1.0)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let want = wrapped(2.0 * turns * TAU * R, R, R + 1.0);
                close(volume(&out) - v0, want, 1e-6, &what);
            }
            let opposite = long(middle + 0.5 + turn, 0.1);
            for off in [
                long(middle + turn, not[0]),
                long(middle + turn, not[1]),
                opposite,
            ] {
                let got = wrap(&body, &[off], sketch(true), 1.0).err();
                let crosses = Some(EmbossCause::CrossesEdge { profile: 1 });
                assert_eq!(got, crosses, "{not:?} at {middle} + {turn}");
            }
        }
    }
}

/// A profile over the seam of a whole wall or past the side of a half one is refused on every turn. Two that
/// lie on the wall on different turns are more than one wrap takes, whichever comes first.
#[test]
fn a_plain_wall_keeps_its_seam_and_its_sides_on_every_turn() {
    let half = cut_box(&rod(), [-20.0, -20.0, -1.0], [20.0, 0.0, H + 1.0]);
    let crosses = Some(EmbossCause::CrossesEdge { profile: 1 });
    for (body, edge) in [(rod(), -0.25), (half, 0.25)] {
        for whole in [0.0, 1.0, -2.0] {
            let over = [turned([-2.0, 5.0], [2.0, 10.0], edge + whole)];
            let got = wrap(&body, &over, sketch(true), 1.0).err();
            assert_eq!(got, crosses, "{edge} + {whole}");
        }
        for turns in [1.0, -1.0, 10.0] {
            let above = turned([-2.0, 12.0], [2.0, 14.0], turns);
            for two in [[badge(), above.clone()], [above, badge()]] {
                let got = wrap(&body, &two, sketch(true), 1.0).err();
                assert_eq!(got, Some(EmbossCause::OtherTurn { profile: 2 }), "{turns}");
            }
        }
        // on one turn, both are built
        let v0 = volume(&body);
        let both = [[-2.0, 5.0], [-2.0, 12.0]].map(|lo| turned(lo, [2.0, lo[1] + 2.0], -1.0));
        let out = wrap(&body, &both, sketch(true), 1.0).unwrap();
        close(volume(&out) - v0, wrapped(16.0, R, R + 1.0), 1e-7, "both");
    }
    // half a rod is a partial wall, which takes one turn of a sketch, though these two are less than one apart
    let half = cut_box(&rod(), [-20.0, -20.0, -1.0], [20.0, 0.0, H + 1.0]);
    for (one, other) in [(0.1, 0.9), (-0.1, -0.9)] {
        let two = [(one, 5.0), (other, 12.0)].map(|(at, z)| turned([-2.0, z], [2.0, z + 2.0], at));
        let got = wrap(&half, &two, sketch(true), 1.0).err();
        assert_eq!(
            got,
            Some(EmbossCause::OtherTurn { profile: 2 }),
            "{one} {other}"
        );
    }
}

/// Two profiles either side of the seam lie side by side, though the wall is cut open between them: they are
/// built wherever the seam is, as long as the two are less than a turn apart.
#[test]
fn profiles_either_side_of_the_seam_are_built_wherever_it_is() {
    for seam in [-90.0, 180.0, 30.0, 95.0] {
        let body = seamed(seam);
        let v0 = volume(&body);
        for (one, other) in [(-0.2, -0.3), (0.2, 0.3), (0.45, -0.4), (0.05, 0.12)] {
            for whole in [0.0, 1.0] {
                let what = format!("seam at {seam}, {one} and {other} + {whole} turns");
                let two = [(one, 5.0), (other, 12.0)]
                    .map(|(at, z)| turned([-2.0, z], [2.0, z + 2.0], at + whole));
                let out = wrap(&body, &two, sketch(true), 1.0)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                close(volume(&out) - v0, wrapped(16.0, R, R + 1.0), 1e-7, &what);
                for (at, z) in [(one, 5.0), (other, 12.0)] {
                    assert_cap(&out, at, [z, z + 2.0], &what);
                }
            }
        }
    }
}

/// The raised patch of a 4 wide profile at `turns` round the wall from the line of contact, between the
/// heights `z`, has its four corners there.
fn assert_cap(out: &Brep, turns: f64, z: [f64; 2], what: &str) {
    let at = turns * TAU * R;
    assert_corners(out, 0.0, &[at - 2.0, at + 2.0], &z, what);
}

/// On the rod about `(axis, 0)`, raised by 1, there is a corner at each arc length of `round` from the line of
/// contact and each height of `up`.
fn assert_corners(out: &Brep, axis: f64, round: &[f64], up: &[f64], what: &str) {
    for x in round {
        // the sketch's x runs from +y towards -x
        let (s, c) = fmath::sin_cos(x / R);
        for &z in up {
            let want = Point3::new(axis - s * (R + 1.0), c * (R + 1.0), z);
            let there = out.vertices().any(|v| (v.point() - want).length() < 1e-6);
            assert!(there, "{what}: no corner at {want:?}");
        }
    }
}

/// Two rods side by side in one body, the second's axis at `(x, y)`: a profile drawn beside one of them stays
/// with it, however the other lies further round; and one that reaches neither is not taken round to either.
#[test]
fn a_profile_beside_one_rod_is_not_taken_round_to_another() {
    let short_rod_at = |x: f64| {
        let at = frame([x, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let size = [R, 20.0].map(Length::from_mm);
        cylinder(&at, size[0], size[1], &doc()).unwrap().body
    };
    let two = |x: f64, y: f64, h: f64| {
        let at = frame([x, y, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let other = cylinder(&at, Length::from_mm(R), Length::from_mm(h), &doc()).unwrap();
        with_cx(|cx| boolean(&short_rod(R), &other.body, BooleanOp::Union, cx))
            .unwrap()
            .body
    };
    // the sketch's x runs along -x
    let on = |x: f64, z: f64| turned([-x - 2.0, z], [-x + 2.0, z + 5.0], 0.0);
    let find = |body: &Brep, region: Region| {
        let e = CylinderEmboss {
            regions: &[region],
            plane: sketch(true),
            at: None,
            depth: 1.0,
        };
        with_cx(|cx| infer_cylinder_emboss(body, &e, cx)).map(|found| found.map(|(_, at)| at))
    };
    for apart in [30.0, 60.0, 100.0, -30.0, -100.0] {
        let body = two(apart, 0.0, 20.0);
        let v0 = volume(&body);
        for x in [0.0, apart] {
            let what = format!("{apart} apart, beside {x}");
            // the arc length at which it is drawn on the other rod, whose wall goes from -15.7 to 47.1
            let other = if x == 0.0 { apart } else { -apart };
            if other == 30.0 {
                let got = wrap(&body, &[on(x, 5.0)], sketch(true), 1.0).err();
                assert_eq!(got, Some(EmbossCause::AmbiguousWall), "{what}");
                continue;
            }
            let out = wrap(&body, &[on(x, 5.0)], sketch(true), 1.0)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            close(volume(&out) - v0, wrapped(20.0, R, R + 1.0), 1e-7, &what);
            assert_corners(&out, x, &[-2.0, 2.0], &[5.0, 10.0], &what);
            let at = find(&body, on(x, 5.0)).unwrap().unwrap();
            assert!((at.x - x).abs() < 3.0, "{what}: {at:?}");
        }
    }
    // half a turn either way round the one it is drawn beside, wherever that one's seam is
    let other = short_rod_at(100.0);
    for seam in [-90.0, 180.0, 30.0] {
        let body = with_cx(|cx| boolean(&seamed(seam), &other, BooleanOp::Union, cx))
            .unwrap()
            .body;
        let v0 = volume(&body);
        for turns in [0.4, -0.4] {
            let what = format!("seam at {seam}, {turns} turns");
            let region = || turned([-2.0, 5.0], [2.0, 10.0], turns);
            let out = wrap(&body, &[region()], sketch(true), 1.0)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            close(volume(&out) - v0, wrapped(20.0, R, R + 1.0), 1e-7, &what);
            assert_cap(&out, turns, [5.0, 10.0], &what);
            let at = find(&body, region()).unwrap().unwrap();
            assert!(at.x.hypot(at.y) < R + 1.0, "{what}: {at:?}");
        }
    }
    // above the first rod, and as high as the second
    let body = two(100.0, 0.0, 40.0);
    let got = wrap(&body, &[on(0.0, 25.0)], sketch(true), 1.0).err();
    assert_eq!(got, Some(EmbossCause::NoWall));
    // the second on the sketch's other side, which it faces
    let body = two(-30.0, 20.0, 20.0);
    let at = find(&body, on(0.0, 5.0)).unwrap().unwrap();
    assert!(at.x.abs() < 3.0, "{at:?}");
}

/// How far round a profile may be drawn ends where its place is too large a number to be read to the
/// tolerance: ten million turns at 1e-5, not at 1e-6.
#[test]
fn a_profile_too_many_turns_round_for_the_tolerance_is_not_placed() {
    for (res, turns, placed) in [(1e-5, 1e7, true), (1e-6, 1e6, true), (1e-6, 1e7, false)] {
        let d = Document::with_resolution(Resolution::new(Length::from_mm(res)).unwrap());
        let world = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let size = [R, 20.0].map(Length::from_mm);
        let body = cylinder(&world, size[0], size[1], &d).unwrap().body;
        let [a, b] = [-2.0, 2.0].map(|x| x + turns * TAU * R);
        let corners = [[a, 5.0], [b, 5.0], [b, 10.0], [a, 10.0]];
        let far = polygon_at(&corners, d.resolution());
        let e = CylinderEmboss {
            regions: &[far],
            plane: sketch(true),
            at: None,
            depth: 1.0,
        };
        let settings = Settings::default();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let what = format!("{turns} turns at {res}");
        match emboss_cylinder(&body, &e, &mut cx) {
            Ok(out) if placed => {
                let raised = volume(out.body.body()) - volume(&body);
                close(raised, wrapped(20.0, R, R + 1.0), 1e-6, &what);
            }
            Err(FeatureError::Op { cause, .. }) if !placed => {
                let (profile, at) = (1, None);
                assert_eq!(cause, EmbossCause::Unsettled { profile, at }, "{what}");
            }
            other => panic!("{what}: {:?}", other.err()),
        }
    }
}

/// The search looks half a turn either way from the line of contact, and further where the wall goes on from
/// there without its seam: here to three quarters of a turn one way.
#[test]
fn the_search_goes_half_a_turn_either_way_and_as_far_as_the_wall() {
    let body = short_rod(R);
    for (turns, found) in [
        (0.5, true),
        (0.6, true),
        (0.8, false),
        (-0.5, true),
        (-0.6, false),
    ] {
        let e = CylinderEmboss {
            regions: &[turned([-2.0, 5.0], [2.0, 10.0], turns)],
            plane: sketch(true),
            at: None,
            depth: 1.0,
        };
        let got = with_cx(|cx| infer_cylinder_emboss(&body, &e, cx));
        assert_eq!(matches!(got, Ok(Some(_))), found, "{turns}: {got:?}");
        assert!(got.is_ok(), "{turns}: {got:?}");
    }
}

/// A sketch that looks into the wall it touches is said to, whichever way round its profile is drawn.
#[test]
fn a_sketch_facing_a_wall_is_told_either_way_round() {
    let body = short_rod(R);
    for turns in [0.0, 0.1, -0.1, 0.4, -0.4, 0.5, -0.5] {
        let e = CylinderEmboss {
            regions: &[turned([-2.0, 5.0], [2.0, 10.0], turns)],
            plane: sketch(false),
            at: None,
            depth: 1.0,
        };
        let got = with_cx(|cx| infer_cylinder_emboss(&body, &e, cx));
        let Err(FeatureError::Op { cause, .. }) = got else {
            panic!("{turns}: {got:?}");
        };
        assert_eq!(cause, EmbossCause::Facing, "{turns}");
    }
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

/// Stopped, or out of work, while it reads the wall or looks for where a profile lies off it, the wrap says so
/// at whatever grant, and does not call the profile off the wall. So does the search for a wall alone.
#[test]
fn an_interrupted_search_for_a_miss_is_no_miss() {
    let body = slanted_flat();
    let past = polygon(&[[-14.0, 8.0], [-10.0, 8.0], [-10.0, 12.0], [-14.0, 12.0]]);
    for (regions, infer) in [
        (vec![past.clone()], false),
        (vec![badge(), past.clone()], false),
        (vec![past.clone()], true),
        (vec![badge(), past], true),
    ] {
        let profile = regions.len();
        let e = CylinderEmboss {
            regions: &regions,
            plane: sketch(true),
            at: None,
            depth: 1.0,
        };
        let d = doc();
        let ask = |limit: u64, stop: &Stop| {
            let mut plain = PlainCx::with_budget(limit);
            let mut cx = plain.cx_stopping(&d, stop);
            let got = if infer {
                infer_cylinder_emboss(&body, &e, &cx).map(|at| at.is_some())
            } else {
                emboss_cylinder(&body, &e, &mut cx).map(|_| true)
            };
            got.map_err(|e| match e {
                FeatureError::Op { cause, .. } => cause,
                other => panic!("{other:?}"),
            })
        };
        let stop = Stop::new();
        stop.set();
        assert_eq!(
            ask(u64::MAX, &stop),
            Err(EmbossCause::Fit(BodyqError::Cancelled))
        );
        // the reading of the wall runs out first, then the search for the place of the miss
        let (mut reading, mut placing) = (0, 0);
        let done = (0..100_000).find_map(|limit| {
            let out = BodyqError::Exhausted { limit };
            match ask(limit, &Stop::new()) {
                Err(EmbossCause::Fit(why)) if why == out && placing == 0 => reading += 1,
                Err(EmbossCause::Interrupted {
                    profile: of, why, ..
                }) if why == out && of == profile => placing += 1,
                other => return Some(other),
            }
            None
        });
        assert!(reading > 4, "{reading}");
        if infer && profile == 1 {
            // no profile reaches the wall
            assert_eq!((done, placing), (Some(Ok(false)), 0));
            continue;
        }
        assert!(placing > 0);
        assert!(
            matches!(&done, Some(Err(EmbossCause::NotFitting { profiles }))
                if matches!(profiles[..], [Missed { profile: of, why: Miss::Off, .. }] if of == profile)),
            "{done:?}"
        );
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
fn pocket_floor(pocket: &Brep, r: f64, rho: f64, depth: f64) -> Vec<EdgeId> {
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
/// places, in turns from the line of contact, where the search finds the wall, and those further
/// round than the half turn it looks where the profile is built all the same; at the others it is
/// neither.
#[test]
fn an_inferred_pick_is_on_the_wall_and_names_it() {
    let half = cut_box(&short_rod(R), [-20.0, -20.0, -1.0], [20.0, 0.0, 21.0]);
    let bodies = [
        (
            "slanted",
            slanted_flat(),
            &[0.0, 0.1, 0.25, 0.4, 0.5, -0.5][..],
            &[1.0, -1.5, 2.1][..],
        ),
        (
            "slotted",
            two_slotted_walls(),
            &[0.0, 0.5, -0.5],
            &[1.0, -1.5],
        ),
        ("half", half, &[0.0, 0.1, -0.1], &[1.0, 2.1]),
        (
            "whole",
            short_rod(R),
            &[0.0, 0.1, 0.25, 0.4, 0.5, -0.1, -0.4, -0.5],
            &[1.0, -1.5, 2.1],
        ),
    ];
    for (name, b, on, further) in &bodies {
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
                let built = with_cx(|cx| emboss_cylinder(b, &e, cx)).is_ok();
                assert_eq!(built, further.contains(&turns), "{what}");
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

/// A band all round has a cut where its edges start, here at `+x`, and a pick on that cut is on neither of
/// its sides: with one wall in reach it is no pick on that wall, with two it names neither. A ten-thousandth
/// of a millimetre to either side it is on the band.
#[test]
fn a_pick_on_the_cut_of_a_whole_band_names_no_wall() {
    let b = grooved();
    let v0 = volume(&b);
    for y in [0.0, 1e-7, 1e-4, -1e-4] {
        let at = Some(Point3::new(R, y, 7.0));
        let one = wrap_at(&b, upright(2.0, 5.0, 10.0), at);
        let two = wrap_at(&b, upright(2.0, 10.0, 22.0), at).err();
        if y.abs() < 1e-5 {
            assert_eq!(one.err(), Some(EmbossCause::Pick), "{y}");
            assert_eq!(two, Some(EmbossCause::NoWall), "{y}");
        } else {
            let raised = volume(&one.unwrap()) - v0;
            close(raised, wrapped(20.0, R, R + 1.0), 1e-7, &format!("{y}"));
            assert_eq!(two, Some(EmbossCause::CrossesEdge { profile: 1 }), "{y}");
        }
    }
}

/// The wall opposite has a round hole across it, whose edge is of no shape an outline is read of: whether a
/// profile or a pick is on that wall is not known. It stays in the running until the pick is on the other, and
/// is not called missed.
#[test]
fn a_wall_whose_outline_is_not_read_is_not_missed() {
    let bore = cylinder(
        &frame([0.0, -20.0, 7.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        Length::from_mm(2.0),
        Length::from_mm(15.0),
        &doc(),
    )
    .unwrap()
    .body;
    let b = with_cx(|cx| boolean(&two_slotted_walls(), &bore, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let v0 = volume(&b);
    let near = Point3::new(0.0, R, 7.0);
    let out = wrap_at(&b, badge(), Some(near)).unwrap();
    close(volume(&out) - v0, wrapped(20.0, R, R + 1.0), 1e-7, "near");
    // on the wall that is not read, in the hole of it, and on the flat between the two
    let (far, hole) = (Point3::new(0.0, -R, 2.0), Point3::new(0.0, -R, 7.0));
    let beside = Point3::new(R, 0.0, 7.0);
    for (at, want) in [
        (None, EmbossCause::AmbiguousWall),
        (Some(far), EmbossCause::WallShape),
        (Some(hole), EmbossCause::WallShape),
        (Some(beside), EmbossCause::WallShape),
    ] {
        assert_eq!(wrap_at(&b, badge(), at).err(), Some(want.clone()), "{at:?}");
        let regions = [badge()];
        let e = CylinderEmboss {
            regions: &regions,
            plane: sketch(true),
            at,
            depth: 1.0,
        };
        let Err(FeatureError::Op { cause, .. }) = with_cx(|cx| infer_cylinder_emboss(&b, &e, cx))
        else {
            panic!("{at:?}");
        };
        assert_eq!(cause, want, "{at:?}");
    }
}

/// A slanted cut across the top gives each wall a peak between the ends of its edge. A pick just under that peak is
/// on the wall, though it is above every fourth part of the edge; one above the peak is on none.
#[test]
fn a_pick_under_the_peak_of_a_slanted_cut_is_on_the_wall() {
    let s = 0.4_f64;
    // the plane z = 14 + s (x sin t + y cos t): the wall about +y is highest at t, off the middle of its edge
    let (t, n) = (0.1_f64, s.hypot(1.0));
    let (sin, cos) = t.sin_cos();
    let over = block(
        &frame(
            [
                40.0 * (-cos - sin / n),
                40.0 * (sin - cos / n),
                14.0 - 40.0 * s / n,
            ],
            [-s * sin, -s * cos, 1.0],
            [cos, -sin, 0.0],
        ),
        [80.0, 80.0, 30.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    let mut b = short_rod(R);
    for (lo, hi) in [
        ([6.0, -20.0, -1.0], [20.0, 20.0, 21.0]),
        ([-20.0, -20.0, -1.0], [-6.0, 20.0, 21.0]),
    ] {
        b = cut_box(&b, lo, hi);
    }
    b = with_cx(|cx| boolean(&b, &over, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let long = || upright(HALF_TURN, 5.0, 8.0);
    let at = |z: f64| Some(Point3::new(R * sin, R * cos, z));
    for (z, want) in [
        (18.0 - 1e-4, EmbossCause::CrossesEdge { profile: 1 }),
        (18.0 + 1e-4, EmbossCause::NoWall),
    ] {
        assert_eq!(wrap_at(&b, long(), at(z)).err(), Some(want), "{z}");
    }
}

/// The tip of a notch cut into the wall's end by two leaning planes points straight up it. A pick is clear of the
/// tip or it is not on the wall: one just inside the notch, and one just past the tip too, though the wall is there
/// and at the four points a tolerance off it both ways.
#[test]
fn a_pick_beside_the_tip_of_a_notch_is_off_the_wall() {
    let c = std::f64::consts::FRAC_1_SQRT_2;
    let tool = block(
        &frame([0.0, -20.0, 3.0], [0.0, 1.0, 0.0], [c, 0.0, -c]),
        [10.0, 10.0, 12.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap()
    .body;
    let b = with_cx(|cx| boolean(&short_rod(R), &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    for (up, on) in [(-5e-6, false), (5e-6, false), (5e-5, true)] {
        let got = wrap_at(&b, badge(), Some(Point3::new(0.0, -R, 3.0 + up)));
        if on {
            let (more, want) = (
                volume(&got.unwrap()) - volume(&b),
                wrapped(20.0, R, R + 1.0),
            );
            close(more, want, 1e-7, "clear of the tip");
        } else {
            assert_eq!(got.err(), Some(EmbossCause::Pick), "{up}");
        }
    }
}

/// Which of the rims' pieces is a circle still, by its place in the wall's loop.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Kept {
    First,
    Last,
    None,
}

/// The arc of `c` from `lo` to `hi` as a cubic spline that is at each parameter where the arc is, to 1e-7.
fn at_its_angle(c: &Curve, lo: f64, hi: f64) -> Curve {
    let spans = 24;
    let h = (hi - lo) / f64::from(spans);
    let (mut knots, mut points) = (vec![lo; 4], vec![c.point(lo)]);
    for k in 0..spans {
        let [a, b] = [k, k + 1].map(|k| {
            if k == spans {
                hi
            } else {
                lo + h * f64::from(k)
            }
        });
        let [at_a, at_b] = [a, b].map(|t| c.jet::<1>(t, Approach::Above));
        points.push(at_a.point + at_a.d[0] * (h / 3.0));
        points.push(at_b.point - at_b.d[0] * (h / 3.0));
        knots.extend([b; 2]);
    }
    points.push(c.point(hi));
    knots.extend([hi; 2]);
    let knots = KnotVector::new(3, knots).unwrap();
    let points = points.iter().map(|p| [p.x, p.y, p.z]).collect();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// The rod, each rim in `n` pieces, every one a spline but the one `kept`.
fn splined(n: u32, kept: Kept) -> Brep {
    let rod = rod();
    let wall = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
    let wall = rod.faces().find(wall).unwrap().id();
    let circle = |e: &scx_brep::Edge<'_>| {
        matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            }
        )
    };
    let rims: Vec<EdgeId> = rod.edges().filter(circle).map(|e| e.id()).collect();
    assert_eq!(rims.len(), 2);
    let mut draft = rod.edit();
    let mut pieces = Vec::new();
    for rim in rims {
        let EdgeShape::Curve { interval, .. } = rod.edge(rim).unwrap().shape().clone() else {
            panic!("no curve");
        };
        let at = |k| interval.min() + interval.length() * f64::from(k) / f64::from(n);
        let cuts: Vec<f64> = (1..n).map(at).collect();
        let made = draft.split_edge_at(rim, &cuts).unwrap();
        pieces.extend([rim].into_iter().chain(made.into_iter().map(|(_, e)| e)));
    }
    let circle = (kept != Kept::None).then_some(pieces[0]);
    for &e in pieces.iter().filter(|&&e| Some(e) != circle) {
        let shape = &mut draft.edge_mut(e).unwrap().shape;
        if let EdgeShape::Curve { curve, interval } = shape {
            *curve = at_its_angle(curve, interval.min(), interval.max());
        }
    }
    let uses = &mut draft.face_mut(wall).unwrap().loops[0].uses;
    if let Some(at) = uses.iter().position(|u| Some(u.edge) == circle) {
        uses.rotate_left(if kept == Kept::First { at } else { at + 1 });
    }
    let out = draft.finish(&doc()).map_err(|u| u.cause).unwrap().0;
    let read: Vec<bool> = out
        .face(wall)
        .unwrap()
        .uses()
        .map(|u| circle.is_some_and(|c| u.record().edge == c))
        .collect();
    assert_eq!(read.len(), 2 * n as usize + 2);
    assert_eq!(read[0], kept == Kept::First);
    assert_eq!(read[read.len() - 1], kept == Kept::Last);
    out
}

/// Every step of the search for a wall is paid for before it is made, from the first: a body with no round wall at
/// all, and a wall whose edges are read to the last for a circle, there or not. At no grant short of the work,
/// nothing at all included, and under no stop is the answer that there is no wall.
#[test]
fn a_search_that_finds_no_wall_is_paid_for_from_its_first_step() {
    let regions = [badge()];
    let e = CylinderEmboss {
        regions: &regions,
        plane: sketch(true),
        at: None,
        depth: 1.0,
    };
    let d = doc();
    let ask = |body: &Brep, infer: bool, limit: u64, stop: &Stop| {
        let mut plain = PlainCx::with_budget(limit);
        let mut cx = plain.cx_stopping(&d, stop);
        let got = if infer {
            infer_cylinder_emboss(body, &e, &cx).map(|at| at.is_some())
        } else {
            emboss_cylinder(body, &e, &mut cx).map(|_| true)
        };
        got.map_err(|e| match e {
            FeatureError::Op { cause, .. } => cause,
            other => panic!("{other:?}"),
        })
    };
    // the least grant that gives the answer, every one below it said to be too small
    let price = |body: &Brep, infer: bool, want: &Result<bool, EmbossCause>| {
        let set = Stop::new();
        set.set();
        let stopped = Err(EmbossCause::Fit(BodyqError::Cancelled));
        assert_eq!(ask(body, infer, u64::MAX, &set), stopped);
        let short = |limit: &u64| {
            let got = ask(body, infer, *limit, &Stop::new());
            let out = EmbossCause::Fit(BodyqError::Exhausted { limit: *limit });
            if got == Err(out) {
                return false;
            }
            assert_eq!(&got, want, "{limit}");
            true
        };
        (0..100_000).find(short).unwrap()
    };
    let block = box_of([-10.0, -10.0, 0.0], [10.0, 10.0, 20.0]);
    for infer in [false, true] {
        let missed = if infer {
            Ok(false)
        } else {
            Err(EmbossCause::NoWall)
        };
        assert!(price(&block, infer, &missed) > 2 * 6);
        // the wall is found, and refused as its outline has splines
        let found = Err(EmbossCause::WallShape);
        for n in [6, 12] {
            let [first, last] =
                [Kept::First, Kept::Last].map(|k| price(&splined(n, k), infer, &found));
            // every use before the only circle is what it costs more, less the circle's own as the outline is
            // read, up to the first spline
            let before = 2 * u64::from(n) + 1;
            assert_eq!(last - first, before - 1, "{n}, infer {infer}");
            let none = price(&splined(n, Kept::None), infer, &missed);
            assert!(none > 4 * u64::from(n), "{n}, infer {infer}: {none}");
        }
    }
}
