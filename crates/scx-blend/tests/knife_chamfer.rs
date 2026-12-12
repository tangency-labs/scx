// Written for solidcorex. Apache-2.0.
//! A knife edge chamfered at equal distances `d` (the pin's
//! `chamfer_knife_edge_equal_distances.rs`, #2793 and #15250; the fillets corpus's
//! `851-chamfer-knife-edge-tip-*`). The part is a plate whose corner a circle of radius
//! `R` about `(TIP, -R)` cuts, so its wall runs out tangent into the back face `y = 0` at the
//! tip, extruded `H`. The faces fold back on each other along the edge, so there is no wedge:
//! the chamfer is the chord between the contacts of the ball of radius `d` that touches both
//! faces.
//!
//! In the profile from the tip (`x` back along the plane, `y` out of it), with `s = sqrt(R d)`,
//! the contacts are `(-2s, 0)` and `(-2R²s / (R² + s²), -2Rs² / (R² + s²))`, and every chord
//! passes through `A = (0, -2R)`. Past `R` the wall's contact lies past the wall's foot and
//! past `TIP² / 4R` the plane's lies past the far side: the chamfer runs on past its faces
//! and is trimmed where it meets the body's other faces (the crease trim on a wall), keeping
//! what lies on the far side of the chord. Past `TIP² / R` the chord takes all the part:
//! refused, naming that distance less the fit margin.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, InsertError, PlanError, Size, SizeError, TraceError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const R: f64 = 21.0;
const TIP: f64 = 62.0 + 1.0 / 6.0;
const H: f64 = 10.0;

/// The chamfer's largest distance: the part's far bottom corner `(0, -R)` lies at `x = -TIP`,
/// `y = -R` from the tip, and the chord through it, `d = R (TIP / (2R - R))² = TIP² / R`,
/// takes all the part.
const KEEPS_NOTHING: f64 = TIP * TIP / R;

/// The pin's fit margin, a thousand of the edge's accuracy (the resolution's zone, 1e-5).
const MARGIN: f64 = 0.01;

fn extrude(segs: Vec<Segment>) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(H));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// The part, its wall one arc, or two arcs split at 45 degrees (`split`).
fn part(split: bool) -> Brep {
    let p = Point2::new;
    let c = p(TIP, -R);
    let mut segs = vec![Segment::line(p(0.0, -R), p(TIP - R, -R))];
    if split {
        let h = core::f64::consts::FRAC_1_SQRT_2 * R;
        let mid = p(TIP - h, -R + h);
        segs.push(Segment::arc(c, p(TIP - R, -R), mid, Sense::Reversed));
        segs.push(Segment::arc(c, mid, p(TIP, 0.0), Sense::Reversed));
    } else {
        segs.push(Segment::arc(
            c,
            p(TIP - R, -R),
            p(TIP, 0.0),
            Sense::Reversed,
        ));
    }
    segs.push(Segment::line(p(TIP, 0.0), p(0.0, 0.0)));
    segs.push(Segment::line(p(0.0, 0.0), p(0.0, -R)));
    extrude(segs)
}

/// The knife edge: the upright edge at the tip.
fn knife(b: &Brep) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
                (p - Point3::new(TIP, 0.0, p.z)).length() < 1e-6
                    && (q - Point3::new(TIP, 0.0, q.z)).length() < 1e-6
                    && (p.z - q.z).abs() > H / 2.0
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// `b`'s knife edge chamfered `size`: the checked solid's volume and face count, or the
/// refusal.
fn chamfer_with(b: &Brep, size: Size) -> Result<(f64, usize), InsertError> {
    let ask = BlendAsk {
        edges: vec![knife(b)],
        size,
        section: Section::Chord,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = blend(b, &[ask], &mut cx)?.done.body;
    let report = scx_check::check(&body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&body, &mut cx, Contacts::Refused).unwrap();
    let v = volume(
        &body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    Ok((v, body.faces().count()))
}

fn chamfer(d: f64) -> Result<(f64, usize), InsertError> {
    chamfer_with(
        &part(false),
        Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
    )
}

/// The part before the chamfer.
fn before() -> f64 {
    (TIP - R) * R * H + R * R * (1.0 - core::f64::consts::PI / 4.0) * H
}

/// What the chord takes off while both contacts are on their faces (`d <= R`): the triangle
/// back contact, tip, wall contact, less the wall's circular segment, over the height.
fn removed(d: f64) -> f64 {
    let flat = TIP - (4.0 * R * d).sqrt();
    let wy = -R + (R - d) * R / (R + d);
    let triangle = 0.5 * ((TIP - flat) * wy).abs();
    let b = fmath::acos((R - d) / (R + d));
    (triangle - 0.5 * R * R * (b - fmath::sin(b))) * H
}

/// What the chord of distance `d` keeps, past `R` (its wall contact past the wall's foot,
/// the chord clear of the arc, through `(-2s, 0)` on the top and `(-s, -R)` on the bottom)
/// and short of `TIP² / 4R` (its flat contact on the top): the trapezoid beyond it.
fn kept_on_top(d: f64) -> f64 {
    let s = (R * d).sqrt();
    0.5 * R * ((TIP - 2.0 * s) + (TIP - s)) * H
}

/// What the chord of distance `d` keeps past `TIP² / 4R` and short of `KEEPS_NOTHING`: the
/// triangle at the far bottom corner cut off by the chord through `A` and `(-2s, 0)`, which
/// meets the far side at `y = R TIP / s - 2R` and the bottom at `x = -s`.
fn kept(d: f64) -> f64 {
    let s = (R * d).sqrt();
    0.5 * (R * TIP / s - R) * (TIP - s) * H
}

fn assert_near(v: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (v - want).abs() <= rel * want,
        "{what}: volume {v}, expected {want}"
    );
}

/// The pin's `equal_distances_are_the_chord_between_the_balls_contacts`: d 0.5, 2 and 5,
/// both contacts on their faces, at the closed form to 1e-9.
#[test]
fn equal_distances_are_the_chord_between_the_balls_contacts() {
    // the rig's values: 9432.157649 at d 2, 9027.684392 at d 5
    assert!((before() - removed(2.0) - 9_432.157_648_674_35).abs() < 1e-6);
    assert!((before() - removed(5.0) - 9_027.684_392_451_565).abs() < 1e-6);
    for d in [0.5, 2.0, 5.0] {
        let (v, _) = chamfer(d).unwrap_or_else(|e| panic!("d {d}: {e}"));
        assert_near(v, before() - removed(d), 1e-9, &format!("d {d}"));
    }
}

/// Past the wall's foot (d 30, 40) the chamfer runs on past the wall and is trimmed on the
/// bottom: the trapezoid beyond the chord, 6 faces (the wall taken).
#[test]
fn a_chamfer_past_the_wall_s_foot_is_trimmed_on_the_bottom() {
    for d in [30.0, 40.0] {
        let (v, faces) = chamfer(d).unwrap_or_else(|e| panic!("d {d}: {e}"));
        assert_near(v, kept_on_top(d), 1e-9, &format!("d {d}"));
        assert_eq!(faces, 6, "d {d}");
    }
}

/// The pin's `the_distance_named_builds_the_sliver_the_chord_keeps`: past the far side
/// (d 100, where the issue's part kept 611.83) the chord keeps the triangle at the far
/// bottom corner, 5 faces, to 1e-9; the distance named builds the sliver (4.8e-6) the chord
/// keeps there. The sliver's volume goes as the square of what the distance falls short of
/// `KEEPS_NOTHING`, so contact noise is amplified: it is judged to 1e-6 of itself.
#[test]
fn the_distance_named_builds_the_sliver_the_chord_keeps() {
    let (v, faces) = chamfer(100.0).unwrap_or_else(|e| panic!("d 100: {e}"));
    assert_near(v, kept(100.0), 1e-9, "d 100");
    assert_eq!(faces, 5);
    assert!((kept(100.0) - 611.83).abs() < 0.01);
    let named = KEEPS_NOTHING - MARGIN;
    let (v, _) = chamfer(named).unwrap_or_else(|e| panic!("d {named}: {e}"));
    assert_near(v, kept(named), 1e-6, "named");
}

/// The fit the pin names: `TIP² / R` less the margin, on the knife edge.
fn assert_named(refused: &InsertError, e: EdgeId, closed: f64) {
    let InsertError::TooLarge { edge, fits, .. } = *refused else {
        panic!("{refused}");
    };
    assert_eq!(edge, e);
    assert!((fits - closed).abs() <= 1e-9 * closed, "{fits} vs {closed}");
}

/// The pin's `a_chamfer_wider_than_the_part_names_where_it_keeps_nothing` and
/// `a_chamfer_just_past_the_distance_named_is_refused`: 200, and 184.04 just past 184.033,
/// are refused naming `TIP² / R` less the margin.
#[test]
fn a_chamfer_wider_than_the_part_names_where_it_keeps_nothing() {
    assert!((KEEPS_NOTHING - 184.033_068_783_068_8).abs() < 1e-9);
    let e = knife(&part(false));
    for d in [200.0, 184.04] {
        let refused = chamfer(d).expect_err("refused");
        assert_named(&refused, e, KEEPS_NOTHING - MARGIN);
    }
}

/// The pin's `the_limit_holds_with_the_wall_split_along_its_length`: the wall split along
/// its length into two faces of one cylinder, the edge between them a line along the axis;
/// the limit is still read, and 200 is refused as too large on the knife edge. The limit less
/// the margin is built once and is refused there (the rail rolls over onto the split's other
/// face), so no size is named (row `PF3038`, the pin's #27797). The pin's test reads the
/// limit alone, `TIP² / R`.
#[test]
fn the_limit_holds_with_the_wall_split_along_its_length() {
    let b = part(true);
    let refused = chamfer_with(&b, Size::Chamfer(Chamfer::Equal(Length::from_mm(200.0))))
        .expect_err("refused");
    assert_named(&refused, knife(&b), 0.0);
    let named = KEEPS_NOTHING - MARGIN;
    let at = chamfer_with(&b, Size::Chamfer(Chamfer::Equal(Length::from_mm(named))));
    assert!(
        matches!(at, Err(InsertError::Unrolled { .. })),
        "{named}: {at:?}"
    );
}

/// The pin's `a_knife_edge_the_limit_is_not_read_off_names_its_faces_bound`: a spherical
/// dimple in the bottom, far from the knife edge, is no plane or cylinder, so the limit is
/// not read off the geometry; the chamfer that then keeps nothing is refused naming the
/// size at which its rails stay on their faces, the arc's radius less the margin.
#[test]
fn a_knife_edge_the_limit_is_not_read_off_names_its_faces_bound() {
    let doc = Document::default();
    let plain = part(false);
    let dimple = made::sphere(
        &Frame::new(
            Point3::new(10.0, -10.0, 0.0),
            scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
            scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(3.0),
        &doc,
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = boolean(&plain, &dimple, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let refused = chamfer_with(&b, Size::Chamfer(Chamfer::Equal(Length::from_mm(200.0))))
        .expect_err("refused");
    assert_named(&refused, knife(&b), R - MARGIN);
}

/// The pin's `other_sizes_stay_refused`: unequal distances, a distance and angle, and a
/// chord width have no definition in a cusp.
#[test]
fn other_sizes_stay_refused() {
    let b = part(false);
    let back = b
        .edge(knife(&b))
        .unwrap()
        .fins()
        .map(|f| f.face)
        .next()
        .unwrap();
    for size in [
        Size::Chamfer(Chamfer::Distances {
            first: Length::from_mm(2.0),
            second: Length::from_mm(3.0),
            along: back,
        }),
        Size::Chamfer(Chamfer::DistanceAngle {
            distance: Length::from_mm(2.0),
            angle: 0.5,
            along: back,
        }),
        Size::ChordWidth(Length::from_mm(2.0)),
    ] {
        assert!(chamfer_with(&b, size.clone()).is_err(), "{size:?} built");
    }
}

/// The pin's `a_distance_below_resolution_is_refused_on_a_knife_edge` (#21004): equal
/// distances at the body's zone, below eight zones, are refused as too small, naming the edge
/// and the distance, as any other chamfer's setbacks are.
#[test]
fn a_distance_below_resolution_is_refused_on_a_knife_edge() {
    let b = part(false);
    let e = knife(&b);
    let zone = Document::default().resolution().zone();
    let err = chamfer_with(&b, Size::Chamfer(Chamfer::Equal(zone))).unwrap_err();
    let InsertError::Plan(PlanError::Trace {
        cause:
            TraceError::Size {
                edge,
                cause: SizeError::BelowResolution { size, zone: z },
            },
        ..
    }) = err
    else {
        panic!("{err:?}");
    };
    assert_eq!(edge, e);
    assert_eq!(size, zone);
    assert_eq!(z, zone);
}
