// Written for solidcorex. Apache-2.0.
//! One weld across several parts (the pin's `beads_among`, #25238), ported from the pin's
//! `blend_bead_section.rs` `mod among`: a gusset standing on a plate against a square post,
//! three separate bodies, with a bead on each pair (gusset and plate, gusset and post, post
//! and plate) meeting in the inside corner at the gusset's foot. The corner is found where
//! the joints' ends meet, not at a vertex the parts share (they share none), and joined as it
//! is at 90 degrees. Every part is the same after, in its bytes.
//!
//! The volume: each flat bead is a prism of the right triangle of legs `L`; two of them meet
//! in `{a, b, c >= 0: a + b <= L, b + c <= L}` (`L^3 / 3`), all three in
//! `{a + b, b + c, a + c <= L}` (`L^3 / 4`), so the union is
//! `L^2 / 2 (45 + 35 + 12) - 3 L^3 / 3 + L^3 / 4` = 1494 for `L` 6.
//!
//! The pin's `a_part_not_given_is_refused` is `beads.rs`'s `faces_joints_refuse_typed`
//! (`NoPart`). The pin's rebuild test also compares the section faces' foot blend records;
//! scx's records of a bead's faces are a separate row, so here the whole weld's bytes are
//! compared instead (stronger where it holds).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, Outcome, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_weld::{
    BeadEnd, BeadJoint, BeadRun, BeadsError, CornerWhy, Crown, FaceJoint, Legs, OutsideCorner,
    OutsideCorners, Weld, beads_at, beads_with, between_angle, meet_angle,
};

const L: f64 = 6.0;

/// The parts' places in the list given to `beads`.
const PLATE: usize = 0;
const POST: usize = 1;
const GUSSET: usize = 2;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

/// A box with a corner at `o`, sized `s`.
fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    let d = doc();
    let seg = |a: [f64; 2], b: [f64; 2]| Segment::Line {
        start: Point2::new(a[0], a[1]),
        end: Point2::new(b[0], b[1]),
    };
    let r = [[0.0, 0.0], [s[0], 0.0], [s[0], s[1]], [0.0, s[1]]];
    let outer = (0..4).map(|i| seg(r[i], r[(i + 1) % 4])).collect();
    let region = Region::new(outer, Vec::new(), d.resolution()).unwrap();
    let frame = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
    extrude(
        &region,
        &frame,
        Span::new(Length::ZERO, mm(s[2])),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

/// The plate (top at `z = 0`), the post (its face `x = 15` toward the gusset) and the
/// gusset (`y` from -3 to 3, its end on the post's face, its foot on the plate).
fn parts() -> Vec<Brep> {
    vec![
        block([-40.0, -40.0, -6.0], [110.0, 80.0, 6.0]),
        block([-15.0, -15.0, 0.0], [30.0, 30.0, 50.0]),
        block([15.0, -3.0, 0.0], [45.0, 6.0, 35.0]),
    ]
}

/// The plane face of `body` through `q` with normal `±n`.
fn face_at(body: &Brep, q: [f64; 3], n: Vec3) -> FaceId {
    let q = Point3::new(q[0], q[1], q[2]);
    body.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                (q - p.frame().origin()).dot(z).abs() < 1e-9 && z.cross(n).length() < 1e-12
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

fn line(a: [f64; 3], b: [f64; 3]) -> (Curve, Extent1d) {
    let (a, b) = (Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]));
    (
        Curve::Line(scx_curve::Line::through(a, b).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

fn joint(parts: [usize; 2], faces: [FaceId; 2], at: (Curve, Extent1d)) -> BeadJoint {
    BeadJoint::Faces {
        parts,
        faces,
        legs: Legs::Distances([mm(L), mm(L)]),
        curve: at.0,
        interval: at.1,
    }
}

/// The three joints on the gusset's `+y` side, all starting at the corner `(15, 3, 0)`.
fn joints(parts: &[Brep]) -> Vec<BeadJoint> {
    let top = face_at(&parts[PLATE], [0.0, 0.0, 0.0], Vec3::Z);
    let post = face_at(&parts[POST], [15.0, 0.0, 0.0], Vec3::X);
    let side = face_at(&parts[GUSSET], [0.0, 3.0, 0.0], Vec3::Y);
    vec![
        joint(
            [GUSSET, PLATE],
            [side, top],
            line([15.0, 3.0, 0.0], [60.0, 3.0, 0.0]),
        ),
        joint(
            [GUSSET, POST],
            [side, post],
            line([15.0, 3.0, 0.0], [15.0, 3.0, 35.0]),
        ),
        joint(
            [POST, PLATE],
            [post, top],
            line([15.0, 3.0, 0.0], [15.0, 15.0, 0.0]),
        ),
    ]
}

fn crown(h: f64) -> Crown {
    if h > 0.0 {
        Crown::Convex(mm(h))
    } else if h < 0.0 {
        Crown::Concave(mm(-h))
    } else {
        Crown::Flat
    }
}

/// The welds of `joints` on `parts` at crown `h`, every part's bytes unchanged.
fn welds(parts: &[Brep], joints: &[BeadJoint], h: f64) -> Result<Vec<Weld>, BeadsError> {
    welds_as(parts, joints, h, OutsideCorner::default())
}

/// [`welds`] with an outside pair met as `outside` asks.
fn welds_as(
    parts: &[Brep],
    joints: &[BeadJoint],
    h: f64,
    outside: OutsideCorner,
) -> Result<Vec<Weld>, BeadsError> {
    welds_run(parts, joints, h, &BeadRun::whole(), outside)
}

/// [`welds_as`] along `run`.
fn welds_run(
    parts: &[Brep],
    joints: &[BeadJoint],
    h: f64,
    run: &BeadRun,
    outside: OutsideCorner,
) -> Result<Vec<Weld>, BeadsError> {
    let before: Vec<Vec<u8>> = parts
        .iter()
        .map(|p| scx_record::encode(p).unwrap())
        .collect();
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let refs: Vec<&Brep> = parts.iter().collect();
    let r = beads_with(&refs, joints, crown(h), run, outside, &mut cx);
    let after: Vec<Vec<u8>> = parts
        .iter()
        .map(|p| scx_record::encode(p).unwrap())
        .collect();
    assert!(before == after, "a part changed");
    r
}

/// The one weld of the three joints.
fn weld(parts: &[Brep], h: f64) -> Brep {
    let ws = welds(parts, &joints(parts), h).unwrap();
    let [w] = &ws[..] else {
        panic!("{} welds", ws.len())
    };
    assert_eq!(&w.joints()[..], &[0, 1, 2]);
    w.body().clone()
}

fn class(b: &Brep) -> Class {
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Import).unwrap().class
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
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

/// One weld across a plate, a post and a gusset (three bodies): the three beads meet in the
/// inside corner at the gusset's foot, joined as they are; the flat weld's volume is the
/// closed form 1494, and no part changes.
#[test]
fn a_gusset_on_a_plate_against_a_post_is_one_weld_across_three_parts() {
    let parts = parts();
    let body = weld(&parts, 0.0);
    assert_eq!(class(&body), Class::Solid);
    let want = L * L / 2.0 * (45.0 + 35.0 + 12.0) - L * L * L + L * L * L / 4.0;
    let v = volume(&body);
    assert!((v - want).abs() <= 1e-8 * want, "{v} {want}");
}

/// The weld built again on the parts saved and read back is the same, at a flat, a convex
/// and a concave crown: as many faces, the same volume, and the same bytes.
#[test]
fn a_weld_across_parts_rebuilds_the_same_on_the_parts_read_back() {
    for h in [0.0, 1.0, -0.5] {
        let parts = parts();
        let first = weld(&parts, h);
        let back: Vec<Brep> = parts
            .iter()
            .map(|p| {
                let bytes = scx_record::encode(p).unwrap();
                scx_record::decode(&bytes, &doc(), scx_record::Limits::default()).unwrap()
            })
            .collect();
        let again = weld(&back, h);
        assert_eq!(class(&first), Class::Solid, "h {h}");
        assert_eq!(
            first.faces().count(),
            again.faces().count(),
            "h {h}: the faces"
        );
        let (v1, v2) = (volume(&first), volume(&again));
        assert!((v1 - v2).abs() <= 1e-8 * v1, "h {h}: {v1} {v2}");
        assert!(
            scx_record::encode(&first).unwrap() == scx_record::encode(&again).unwrap(),
            "h {h}: the welds' bytes differ"
        );
    }
}

/// Joint ends chained within the weld's fit (0.009 apart, the outer two 0.0127 apart) are
/// one group whatever the joints' order, and refused there as not all within the fit of
/// each other: listed any way round, the same refusal at the corner, before any bead.
#[test]
fn ends_linked_within_the_tolerance_are_grouped_whatever_their_order() {
    let parts = parts();
    let mut js = joints(&parts);
    // the gusset-and-plate joint starts 0.009 along +x, the post-and-plate one 0.009 along -y
    if let BeadJoint::Faces {
        curve, interval, ..
    } = &mut js[0]
    {
        (*curve, *interval) = line([15.009, 3.0, 0.0], [60.0, 3.0, 0.0]);
    }
    if let BeadJoint::Faces {
        curve, interval, ..
    } = &mut js[2]
    {
        (*curve, *interval) = line([15.0, 2.991, 0.0], [15.0, 15.0, 0.0]);
    }
    for order in [[0, 1, 2], [2, 0, 1], [1, 2, 0]] {
        let listed: Vec<BeadJoint> = order.iter().map(|&i| js[i].clone()).collect();
        match welds(&parts, &listed, 0.0) {
            Err(BeadsError::Corner { joints, why, .. }) => {
                assert_eq!(joints, vec![0, 1, 2], "{order:?}");
                assert_eq!(why, CornerWhy::Spread, "{order:?}");
            }
            other => panic!("{order:?}: {other:?}"),
        }
    }
}

/// A weld between two parts sized by its throat (the pin's `weld_among` with `Size::Throat`
/// in `a_weld_between_two_parts_turned_and_read_back_is_the_weld_in_place`): the gusset's side
/// meets the plate's top at 90 degrees ([`between_angle`] on the line where they meet, and
/// [`meet_angle`] on the joint [`joints_between`] finds), a throat of `L / sqrt 2` gives the
/// legs `L`, and the bead is the right triangle of legs `L` along the gusset's 45 mm foot.
#[test]
fn a_weld_between_two_parts_sized_by_its_throat_takes_the_legs_of_their_angle() {
    let parts = parts();
    let top = face_at(&parts[PLATE], [0.0, 0.0, 0.0], Vec3::Z);
    let side = face_at(&parts[GUSSET], [0.0, 3.0, 0.0], Vec3::Y);
    let (curve, interval) = line([15.0, 3.0, 0.0], [60.0, 3.0, 0.0]);
    let d = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let pair = [&parts[GUSSET], &parts[PLATE]];
    let at = FaceJoint {
        curve: curve.clone(),
        interval,
    };
    let angle = between_angle(pair, [side, top], &at, &cx).unwrap();
    assert!(
        (angle - core::f64::consts::FRAC_PI_2).abs() <= 1e-12,
        "{angle}"
    );
    let met = meet_angle(pair, [side, top], &cx).unwrap().unwrap();
    assert!((met - angle).abs() <= 1e-12, "{met} {angle}");
    let legs = Legs::for_throat(mm(L / core::f64::consts::SQRT_2), angle, Crown::Flat).unwrap();
    let joint = BeadJoint::Faces {
        parts: [GUSSET, PLATE],
        faces: [side, top],
        legs,
        curve,
        interval,
    };
    let ws = welds(&parts, &[joint], 0.0).unwrap();
    let [w] = &ws[..] else {
        panic!("{} welds", ws.len())
    };
    assert_eq!(class(w.body()), Class::Solid);
    let want = L * L / 2.0 * 45.0;
    let v = volume(w.body());
    assert!((v - want).abs() <= 1e-8 * want, "{v} {want}");
}

/// Pin T31 `two_beads_round_a_post_on_a_plate_wrap_by_default_and_mitre_when_asked`: two
/// beads round the outside corner of a post on a plate, two parts, wrapped round it by
/// default and mitred to a sharp point when asked; sound, both parts unchanged. Flat, the
/// volume is the closed form: the beads along the post's 30 mm faces and the wrap (the
/// section turned a quarter, Pappus) or the mitre (`L³ / 6` past the corner per bead).
/// Mitred, convex and concave beads build too. A crowned wrap is the ignored
/// `beads_wrap_round_outside_corners_at_any_angle`'s open gap, so it is not asked here.
#[test]
fn two_beads_round_a_post_on_a_plate_wrap_by_default_and_mitre_when_asked() {
    let parts = vec![
        block([-40.0, -40.0, -6.0], [80.0, 80.0, 6.0]),
        block([-15.0, -15.0, 0.0], [30.0, 30.0, 50.0]),
    ];
    let top = face_at(&parts[PLATE], [0.0, 0.0, 0.0], Vec3::Z);
    let back = face_at(&parts[POST], [0.0, 15.0, 0.0], Vec3::Y);
    let side = face_at(&parts[POST], [15.0, 0.0, 0.0], Vec3::X);
    let joints = vec![
        joint(
            [POST, PLATE],
            [back, top],
            line([-15.0, 15.0, 0.0], [15.0, 15.0, 0.0]),
        ),
        joint(
            [POST, PLATE],
            [side, top],
            line([15.0, 15.0, 0.0], [15.0, -15.0, 0.0]),
        ),
    ];
    let flat = L * L / 2.0;
    for (outside, hs) in [
        (OutsideCorner::Wrap, &[0.0][..]),
        (OutsideCorner::Mitre, &[0.0, 1.0, -0.5][..]),
    ] {
        for &h in hs {
            let ws = welds_as(&parts, &joints, h, outside)
                .unwrap_or_else(|e| panic!("{outside:?} h {h}: {e:?}"));
            let [w] = &ws[..] else {
                panic!("{outside:?} h {h}: {} welds", ws.len())
            };
            assert_eq!(&w.joints()[..], &[0, 1], "{outside:?} h {h}");
            assert_eq!(class(w.body()), Class::Solid, "{outside:?} h {h}");
            let v = volume(w.body());
            if h == 0.0 {
                let at_corner = match outside {
                    OutsideCorner::Mitre => L * L * L / 3.0,
                    _ => flat * (L / 3.0) * core::f64::consts::FRAC_PI_2,
                };
                let want = 2.0 * flat * 30.0 + at_corner;
                assert!((v - want).abs() < 1e-6 * want, "{outside:?} {v} {want}");
            } else {
                assert!(v > 0.0, "{outside:?} h {h}");
            }
        }
    }
}

/// An L of sheets standing on the plate: the faces `y = 0` (x from -25 to 0) and `x = 0`
/// (y from 0 to 25), 30 high, cut from a box; with `turned` the same sheet turned over (the
/// pin's `l_of_sheets`).
fn l_sheet(turned: bool) -> Brep {
    let d = doc();
    let b = block([-25.0, 0.0, 0.0], [25.0, 25.0, 30.0]);
    let keep = [
        face_at(&b, [-12.0, 0.0, 0.0], Vec3::Y),
        face_at(&b, [0.0, 12.0, 0.0], Vec3::X),
    ];
    let others: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !keep.contains(f))
        .collect();
    let mut body = scx_local::remove_faces(&b, &others, &mut PlainCx::new().cx(&d))
        .unwrap()
        .done
        .body;
    if turned {
        let mut e = body.edit();
        e.reverse_sheet(&d).unwrap();
        body = e.finish(&d).unwrap().0;
    }
    body
}

/// A plate and an L of sheets on it, a part per side, with a joint on both sides of each sheet:
/// four beads at the L's corner.
fn l_of_sheets() -> (Vec<Brep>, Vec<BeadJoint>) {
    let parts = vec![
        block([-40.0, -40.0, -6.0], [80.0, 80.0, 6.0]),
        l_sheet(false),
        l_sheet(true),
    ];
    let top = face_at(&parts[PLATE], [0.0, 0.0, 0.0], Vec3::Z);
    let mut joints = Vec::new();
    for side in [1, 2] {
        let a = face_at(&parts[side], [-12.0, 0.0, 0.0], Vec3::Y);
        let b = face_at(&parts[side], [0.0, 12.0, 0.0], Vec3::X);
        joints.push(joint(
            [side, PLATE],
            [a, top],
            line([-25.0, 0.0, 0.0], [0.0, 0.0, 0.0]),
        ));
        joints.push(joint(
            [side, PLATE],
            [b, top],
            line([0.0, 25.0, 0.0], [0.0, 0.0, 0.0]),
        ));
    }
    (parts, joints)
}

/// Pin T26 `an_l_of_sheets_welded_on_both_sides_mitres_outside_and_joins_inside` (Q285 C):
/// an L of sheets on a plate welded on both sides, four beads at the L's corner (a part per
/// side: the sheet and its turned copy). The inside pair is joined as it is (90 degrees); the
/// outside pair is mitred to a sharp point, each bead carried past the corner and cut on the
/// plane between the two; beads on the two sides of one sheet touch along it. Sound, every
/// part unchanged; flat, the volume is the closed form `4 · 25 · L² / 2`: the inside pair's
/// overlap at the corner (`L³ / 3`) is what the mitre adds.
#[test]
fn an_l_of_sheets_welded_on_both_sides_mitres_outside_and_joins_inside() {
    let (parts, joints) = l_of_sheets();
    for h in [0.0, 1.0, -0.5] {
        let ws = welds(&parts, &joints, h).unwrap_or_else(|e| panic!("h {h}: {e:?}"));
        let [w] = &ws[..] else {
            panic!("h {h}: {} welds", ws.len())
        };
        assert_eq!(&w.joints()[..], &[0, 1, 2, 3], "h {h}");
        assert_eq!(class(w.body()), Class::Solid, "h {h}");
        let v = volume(w.body());
        if h == 0.0 {
            let want = 4.0 * 25.0 * L * L / 2.0;
            assert!((v - want).abs() < 1e-6 * want, "{v} {want}");
        } else {
            assert!(v > 0.0, "h {h}");
        }
    }
}

/// The flat welds along `joints` on the three parts over `spans` with `ends`: every weld
/// sound, no part changed ([`welds_run`]); their volumes together.
fn spanned(parts: &[Brep], joints: &[BeadJoint], spans: &[(f64, f64)], ends: [BeadEnd; 2]) -> f64 {
    let run = BeadRun::new(spans, ends).unwrap();
    let ws = welds_run(parts, joints, 0.0, &run, OutsideCorner::default())
        .unwrap_or_else(|e| panic!("{ends:?}: {e:?}"));
    ws.iter()
        .map(|w| {
            assert_eq!(class(w.body()), Class::Solid, "{ends:?}");
            volume(w.body())
        })
        .sum()
}

/// The pin's `spans_that_reach_the_gusset_s_corner_join_it_square_across_three_parts`
/// (Q286): every joint starts at the gusset's corner and runs over its first nine tenths, so
/// all three spans reach the corner. It is joined square as without spans (`L^2 / 2` along
/// each span, less the overlaps), and a shaped end goes on each span's free end only: three
/// ends' loss, read off the gusset-and-plate bead alone over its middle eight tenths (two free
/// ends), and that loss is a taper's closed form, two thirds of the section over the bead's
/// height `L / sqrt 2`. Each tapered end's zone (4.24) lies clear of the others' beads.
/// Rounded ends, whose zone (a bead reach) on the post-and-plate bead reaches into the
/// gusset-and-post one, give a sound weld smaller than the square one.
#[test]
fn spans_that_reach_the_gusset_s_corner_join_it_square_across_three_parts() {
    let parts = parts();
    let joints = joints(&parts);
    let reach = [(0.0, 0.9)];
    let square = L * L / 2.0 * (45.0 + 35.0 + 12.0) * 0.9 - L * L * L + L * L * L / 4.0;
    let got = spanned(&parts, &joints, &reach, [BeadEnd::Square; 2]);
    assert!((got - square).abs() <= 1e-8 * square, "{got} {square}");
    let lone = &joints[..1];
    let middle = [(0.1, 0.9)];
    let loss = (spanned(&parts, lone, &middle, [BeadEnd::Square; 2])
        - spanned(&parts, lone, &middle, [BeadEnd::Taper; 2]))
        / 2.0;
    let taper = L * L / 2.0 * (2.0 / 3.0) * L / f64::sqrt(2.0);
    assert!((loss - taper).abs() <= 1e-5 * taper, "{loss} {taper}");
    let got = spanned(&parts, &joints, &reach, [BeadEnd::Taper; 2]);
    let want = square - 3.0 * loss;
    assert!((got - want).abs() <= 1e-6 * want, "{got} {want}");
    let got = spanned(&parts, &joints, &reach, [BeadEnd::Round; 2]);
    assert!(got > 0.0 && got < square, "{got} {square}");
}

/// The pin's `a_span_short_of_the_corner_leaves_that_bead_out_of_it` (Q286): the
/// post-and-plate joint is given from its far end, so its span over the first nine tenths
/// stops 1.2 short of the corner. The corner joins the two beads whose spans reach it,
/// square; the third bead's end there is a free end with the run's shape, and it is united
/// with the others as it is (one weld, as the pin's one body). Built sound, below the sum of
/// the beads (they still overlap near the post), and smaller again tapered; no part changed.
#[test]
fn a_span_short_of_the_corner_leaves_that_bead_out_of_it() {
    let parts = parts();
    let mut joints = joints(&parts);
    let top = face_at(&parts[PLATE], [0.0, 0.0, 0.0], Vec3::Z);
    let post = face_at(&parts[POST], [15.0, 0.0, 0.0], Vec3::X);
    joints[2] = joint(
        [POST, PLATE],
        [post, top],
        line([15.0, 15.0, 0.0], [15.0, 3.0, 0.0]),
    );
    let run = BeadRun::new(&[(0.0, 0.9)], [BeadEnd::Square; 2]).unwrap();
    let ws = welds_run(&parts, &joints, 0.0, &run, OutsideCorner::default()).unwrap();
    let [w] = &ws[..] else {
        panic!("{} welds", ws.len())
    };
    assert_eq!(&w.joints()[..], &[0, 1, 2]);
    let square = spanned(&parts, &joints, &[(0.0, 0.9)], [BeadEnd::Square; 2]);
    let beads = L * L / 2.0 * (45.0 + 35.0 + 12.0) * 0.9;
    assert!(square > 0.0 && square < beads, "{square} {beads}");
    let tapered = spanned(&parts, &joints, &[(0.0, 0.9)], [BeadEnd::Taper; 2]);
    assert!(tapered > 0.0 && tapered < square, "{tapered} {square}");
}

/// Four beads at an L of sheets' corner are mitred whichever is asked for the whole weld, and
/// the corner is read back once, mitred. A wrap asked for that one corner is refused by name; a
/// mitre asked for it is what it gets.
#[test]
fn a_wrap_picked_for_a_corner_of_four_beads_is_refused() {
    let (parts, joints) = l_of_sheets();
    let list: Vec<&Brep> = parts.iter().collect();
    let run = BeadRun::whole();
    let made = |outside: &OutsideCorners| {
        let d = doc();
        beads_at(
            &list,
            &joints,
            Crown::Flat,
            &run,
            outside,
            &mut PlainCx::new().cx(&d),
        )
    };
    let picked = |how| OutsideCorners {
        all: OutsideCorner::Wrap,
        at: vec![(Point3::new(0.0, 0.0, 0.0), how)],
    };
    for outside in [
        OutsideCorner::Wrap.into(),
        OutsideCorner::Mitre.into(),
        picked(OutsideCorner::Mitre),
    ] {
        let got = made(&outside).unwrap();
        let [read] = got.corners[..] else {
            panic!("{outside:?}: {} corners", got.corners.len())
        };
        assert!(read.at.distance(Point3::new(0.0, 0.0, 0.0)) < 1e-9);
        assert_eq!(read.how, OutsideCorner::Mitre, "{outside:?}");
        assert!(read.mitre_builds, "{outside:?}");
    }
    match made(&picked(OutsideCorner::Wrap)) {
        Err(BeadsError::Corner { why, .. }) => assert_eq!(why, CornerWhy::WrapOfMany),
        other => panic!("{other:?}"),
    }
}
