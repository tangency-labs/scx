// Written for solidcorex. Apache-2.0.
//! A round along a ruling of a cone, past the cone's face: the cone wall (the pin's
//! `continued_surface` continuing a cone as itself, row `PT17`).
//!
//! The trapezoid (0, 0) (5, 0) (10, 10) (0, 10) turned 0.4 rad about y: the slanted side is
//! a cone (apex (0, -10, 0), radius `5 + y / 2`, half-angle `a` with `tan a = 1/2`), the
//! side at angle 0 the plane z = 0 through the axis, and the edge between them the ruling
//! (5, 0, 0)-(10, 10, 0). A round of radius `r` on that edge has its ball's centre `r` off
//! the plane (z = r) and `r` inside the cone: on the offset cone, radius `a0 + y'/2` with
//! `a0 = 5 - r sqrt(5) / 2`. Their meet is the hyperbola `x^2 + r^2 = (a0 + y'/2)^2`, and the
//! station along the edge of its point (the plane square to the edge through it),
//! `125 t = 5 (x - 5) + 10 y'`, is least at `x = -r / sqrt(15)`:
//! `t* = ((5 sqrt(15) + 10 sqrt(5)) r - 125) / 125`. Before `t*` no ball touches both faces:
//! the centres fold back along the edge.
//! The round past the cone's face is a pipe about that hyperbola, not built: the refusal is
//! [`RollWhy::ConeWall`], with the fold as its cause, decided in closed form before any
//! march (a trace marching down the edge stalls just short of it).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, InsertError, Overflow, RollWhy, Size, WallCause, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Turn, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The trapezoid turned 0.4 rad, its ruling edge and the cone's face.
fn wedge(doc: Document) -> (Brep, EdgeId, FaceId) {
    wedge_turned(doc, 0.4)
}

/// The trapezoid turned `turn` rad, its ruling edge and the cone's face.
fn wedge_turned(doc: Document, turn: f64) -> (Brep, EdgeId, FaceId) {
    let c = [(0.0, 0.0), (5.0, 0.0), (10.0, 10.0), (0.0, 10.0)];
    let segs = c
        .iter()
        .zip(c.iter().cycle().skip(1))
        .map(|(&(ax, ay), &(bx, by))| Segment::line(Point2::new(ax, ay), Point2::new(bx, by)))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let turn = Turn::Partial {
        from: 0.0,
        to: turn,
    };
    let body = revolve(&region, &Frame::WORLD, turn, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let q = Point3::new(7.5, 5.0, 0.0);
    let edge = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap();
    let cone = edge
        .fins()
        .map(|f| f.face)
        .find(|f| matches!(body.face(*f).unwrap().surface(), Surface::Cone(_)))
        .unwrap();
    (body.clone(), edge.id(), cone)
}

/// The station along the edge where the ball's centres fold back.
fn fold(r: f64) -> f64 {
    ((5.0 * 15.0f64.sqrt() + 10.0 * 5.0f64.sqrt()) * r - 125.0) / 125.0
}

fn round(doc: Document, body: &Brep, edge: EdgeId, r: f64) -> Result<(), InsertError> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut cx).map(|_| ())
}

#[test]
fn the_fold_lies_where_its_tangent_turns_square_to_the_edge() {
    // the station 5 (x - 5) + 10 y' along the hyperbola, sampled: least at the closed form
    for r in [2.0, 4.0] {
        let a0 = 5.0 - r * 5.0f64.sqrt() / 2.0;
        let station = |x: f64| (5.0 * (x - 5.0) + 20.0 * ((x * x + r * r).sqrt() - a0)) / 125.0;
        let least = (-4000..=4000)
            .map(|i| station(f64::from(i) * 1e-3))
            .fold(f64::INFINITY, f64::min);
        assert!(
            (least - fold(r)).abs() < 1e-6,
            "r {r}: {least} against {}",
            fold(r)
        );
    }
}

#[test]
fn a_round_too_large_for_the_cone_wall_is_refused_where_its_centres_fold() {
    let doc = Document::default();
    let (body, edge, cone) = wedge(doc);
    let EdgeShape::Curve { interval, .. } = body.edge(edge).unwrap().shape() else {
        panic!("the ruling has a curve");
    };
    let (t0, t1) = (interval.min(), interval.max());
    // r 4 folds on the edge itself, r 3 at its start, r 2.5 in the reach past its start;
    // smaller balls leave the cone partway over its far side edge (`Overflow::Leaves`), not
    // this refusal
    for r in [4.0, 3.0, 2.5] {
        let got = round(doc, &body, edge, r).unwrap_err();
        let InsertError::Unrolled { overflow, why } = &got else {
            panic!("r {r}: {got:?}");
        };
        assert!(
            matches!(**overflow, Overflow::Off { face, .. } if face == cone),
            "r {r}: {got:?}"
        );
        let RollWhy::ConeWall {
            face,
            cause: Some(WallCause::Folds { t, centre }),
        } = *why
        else {
            panic!("r {r}: {got:?}");
        };
        assert_eq!(face, cone);
        // r 2.5's fold lies past the edge's start but its centre still above the end face
        // (y = 0): no ball covers the body by that face, so the region refuses at once
        if r == 2.5 {
            assert!(centre.y > 0.0, "r {r}: {centre:?}");
        }
        // decided in closed form before any march, at the fold itself
        let station = (t - t0) / (t1 - t0);
        assert!(
            (station - fold(r)).abs() < 1e-9,
            "r {r}: folds at {station}, the closed form {}",
            fold(r)
        );
    }
}

#[test]
fn smaller_rounds_on_the_cone_wall_keep_their_answers() {
    let doc = Document::default();
    let (body, edge, _) = wedge(doc);
    // r 1 stays within the cone's face, and r 1.5, 1.8 and 2 leave it partway over its far
    // side edge (r 1.8's and r 2's centres folding back in the reach past the edge's start):
    // all build (their volumes: `rounds_on_the_cone_wall_take_the_quadrature_s_volume` and
    // `radius_two_rounds_touch_the_bottom_edge_once_and_take_the_quadrature_s_volume`)
    for r in [1.0, 1.5, 1.8, 2.0] {
        round(doc, &body, edge, r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
    }
}

/// The body less the round of radius `r` on the trapezoid turned `turn`, its volume, after
/// the check passes it as a solid.
fn rounded_volume(turn: f64, r: f64) -> f64 {
    let doc = Document::default();
    let (body, edge, _) = wedge_turned(doc, turn);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let done = blend(&body, &[ask], &mut cx)
        .unwrap_or_else(|e| panic!("turn {turn} r {r}: {e:?}"))
        .done
        .body;
    let report = scx_check::check(&done, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "turn {turn} r {r}: {report:?}");
    scx_mass::volume(
        &done,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The rounds on the cone wall whose rail leaves the cone partway (or, at 0.1 rad, from the
/// start): each builds as the body less the solid between the round and the edge
/// (`scx_blend::cone_wall`), and its volume is the independent quadrature's (the trapezoid
/// by Pappus less the removed volume, integrated over slices square to the axis along rays
/// from it, the ray's crossing of the balls' envelope found by bisection; converged to 1e-12
/// by 32 points a side). The pin builds the 0.2 and 0.4 rounds 1.5e-5 to 1.4e-4 off these
/// and refuses the 0.1 one (docs/12 `cone-wall-round-curves-fail-check`).
#[test]
fn rounds_on_the_cone_wall_take_the_quadrature_s_volume() {
    for (turn, r, truth) in [
        (0.1, 1.0, 26.351_034_664_216),
        (0.2, 1.0, 55.352_017_191_729),
        (0.2, 1.5, 50.877_663_605_566),
        (0.4, 1.0, 113.684_503_545_424),
        (0.4, 1.5, 108.993_095_140_019),
        (0.4, 1.8, 104.558_254_806_233),
    ] {
        let v = rounded_volume(turn, r);
        assert!(
            (v - truth).abs() < 1e-7,
            "turn {turn} r {r}: {v} against {truth}"
        );
    }
}

/// The rounds whose Boolean `B \ W` cuts across the round's Blend face: its new edges there
/// take a pcurve fitted on the face's exact net (PF1217). Volumes from the same quadrature;
/// the pin builds both.
#[test]
fn rounds_cut_across_their_blend_face_take_the_quadrature_s_volume() {
    for (turn, r, truth) in [
        (0.2, 1.2, 53.834_856_549_726),
        (0.3, 1.5, 79.840_188_673_045),
    ] {
        let v = rounded_volume(turn, r);
        assert!(
            (v - truth).abs() < 1e-7,
            "turn {turn} r {r}: {v} against {truth}"
        );
    }
}

/// The radius 2 rounds, whose `W` meets the body's bottom edge at its corner, where the cap's
/// arc is tangent to that edge: the edge's tangent hit inside the stretch the two share is
/// the corner's own touch (PF1229), and the round builds at the quadrature's volume. The pin
/// builds all four.
#[test]
fn radius_two_rounds_touch_the_bottom_edge_once_and_take_the_quadrature_s_volume() {
    for (turn, truth) in [
        (0.2, 44.251_632_009_625),
        (0.3, 71.993_652_206_145),
        (0.4, 100.739_468_883_027),
        (0.6, 158.953_939_370_177),
    ] {
        let v = rounded_volume(turn, 2.0);
        assert!(
            (v - truth).abs() < 1e-7,
            "turn {turn} r 2: {v} against {truth}"
        );
    }
}

/// The body less the equal chamfer `d` on the trapezoid turned `turn`, after the check
/// passes it as a solid, or the refusal.
fn chamfered(turn: f64, d: f64) -> Result<f64, InsertError> {
    let doc = Document::default();
    let (body, edge, _) = wedge_turned(doc, turn);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    };
    let done = blend(&body, &[ask], &mut cx)?.done.body;
    let report = scx_check::check(&done, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "turn {turn} d {d}: {report:?}");
    Ok(scx_mass::volume(
        &done,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value)
}

/// Row PF1290: a chamfer on the cone wall's ruling, its rail leaving the cone partway over
/// the far side edge, is the cone wall's region with the chord for its face (the pin's
/// `trim_sheet_into` trims its sheet as a round's; scx refused it `NotPlane`). Its chord
/// joins the feet of the ball at the chamfer's offsets, here `d tan(wedge / 2)`, the wedge a
/// right angle all along the ruling. Each builds valid at the pin's volume (pin 303f928276,
/// `blend` with `Blend::Chamfer`, every SolidCraft fix) within 1e-9 of it (scx takes off
/// 2e-8 to 6e-8 less). The pin's own check
/// fails some of these bodies (docs/12 `cone-wall-round-curves-fail-check`): those marked.
#[test]
fn chamfers_on_the_cone_wall_take_the_pin_s_volume() {
    for (turn, d, pin, pin_valid) in [
        (0.2, 1.0, 51.299_025_210_270, true),
        (0.2, 1.5, 41.908_704_499_381, false),
        (0.3, 0.5, 85.941_041_694_347, true),
        (0.3, 1.5, 69.432_566_645_322, false),
        (0.4, 0.5, 115.107_708_361_013, false),
        (0.4, 1.0, 109.609_847_832_629, true),
        (0.4, 1.5, 98.338_571_099_306, true),
        (0.4, 2.0, 79.664_758_226_997, false),
        (0.6, 1.5, 156.670_384_722_546, true),
    ] {
        let v = chamfered(turn, d).unwrap_or_else(|e| panic!("turn {turn} d {d}: {e:?}"));
        assert!(
            (v - pin).abs() < 1e-9 * pin,
            "turn {turn} d {d} (pin valid {pin_valid}): {v} against {pin}"
        );
    }
}

/// A chamfer whose ball's centres fold back on the edge or at its start is refused there, as
/// the round of the same offset is: at a right-angled wedge the chamfer 2.5's offset is 2.5,
/// and its centres fold at the round 2.5's station (the pin builds both with 4 or 5 faces
/// and fails its check on them).
#[test]
fn a_chamfer_whose_centres_fold_is_refused_where_the_round_of_its_offset_is() {
    for d in [2.5, 3.0] {
        let got = chamfered(0.4, d).unwrap_err();
        let InsertError::Unrolled { why, .. } = &got else {
            panic!("d {d}: {got:?}");
        };
        let RollWhy::ConeWall {
            cause: Some(WallCause::Folds { t, .. }),
            ..
        } = why
        else {
            panic!("d {d}: {why:?}");
        };
        let (body, edge, _) = wedge(Document::default());
        let EdgeShape::Curve { interval, .. } = body.edge(edge).unwrap().shape() else {
            panic!("the ruling has a curve");
        };
        let station = (t - interval.min()) / (interval.max() - interval.min());
        assert!(
            (station - fold(d)).abs() < 1e-9,
            "d {d}: folds at {station}, the closed form {}",
            fold(d)
        );
    }
}

/// The trapezoid with its slanted side in two collinear pieces, turned 0.4 rad: two faces on
/// one cone (two cone records of one apex and half-angle, a revolve's own), the arc between
/// them, and the ruling edge in two pieces on the start plane.
fn split_wedge(doc: Document) -> (Brep, Vec<EdgeId>) {
    let c = [
        (0.0, 0.0),
        (5.0, 0.0),
        (7.5, 5.0),
        (10.0, 10.0),
        (0.0, 10.0),
    ];
    let segs = c
        .iter()
        .zip(c.iter().cycle().skip(1))
        .map(|(&(ax, ay), &(bx, by))| Segment::line(Point2::new(ax, ay), Point2::new(bx, by)))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let turn = Turn::Partial { from: 0.0, to: 0.4 };
    let body = revolve(&region, &Frame::WORLD, turn, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let pick = |q: Point3| {
        body.edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - q).length() < 1e-9
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    };
    let edges = vec![
        pick(Point3::new(6.25, 2.5, 0.0)),
        pick(Point3::new(8.75, 7.5, 0.0)),
    ];
    (body, edges)
}

/// Row PF1290: the blend on both pieces of the split ruling is the blend on the whole one
/// (`wedge`), as in the pin (303f928276, every SolidCraft fix), which builds these at the
/// one-ruling volumes. A round takes the split out first (`own_splits`, the two cone records
/// read as one surface and the two pieces joined as one line), so it is the whole ruling's
/// round at every size; its volume is the quadrature's
/// (`rounds_on_the_cone_wall_take_the_quadrature_s_volume`, and the r 2 one). An equal
/// chamfer on this ruling takes the split out the same way (ruling 12-07; the pin keeps it for
/// chamfers, docs/12 `split-ruling-chamfer-one-cone-face`) and builds at the pin's volume;
/// the larger ones are `chamfers_leaving_a_split_ruling_build_the_whole_ruling_s`.
#[test]
fn a_blend_on_a_cone_wall_ruling_split_in_two_is_the_blend_on_the_whole_ruling() {
    let doc = Document::default();
    let (body, edges) = split_wedge(doc);
    for (size, section, truth) in [
        (
            Size::Radius(Length::from_mm(1.0)),
            Section::Circle,
            113.684_503_545_424,
        ),
        (
            Size::Radius(Length::from_mm(1.5)),
            Section::Circle,
            108.993_095_140_019,
        ),
        (
            Size::Radius(Length::from_mm(2.0)),
            Section::Circle,
            100.739_468_883_027,
        ),
        (
            Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(1.0))),
            Section::Chord,
            109.609_847_832_629,
        ),
    ] {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let what = format!("{size:?}");
        let ask = BlendAsk {
            edges: edges.clone(),
            size,
            section,
        };
        let done = blend(&body, &[ask], &mut cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let report = scx_check::check(&done, &mut cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
        let v = scx_mass::volume(
            &done,
            scx_mass::RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!((v - truth).abs() < 1e-7, "{what}: {v} against {truth}");
    }
}

/// Ruling 12-07 (PF1290's chamfer leaving the face): equal chamfers 1.5 and 2 on both pieces
/// of the split ruling, whose rails leave the cone over the far side edge, take the split out
/// up front as the round does (`own_splits`, the pieces collinear on one plane face, the two
/// cone records one surface) and build the one-ruling chamfer: the pin's volumes on the whole
/// ruling (`chamfers_on_the_cone_wall_take_the_pin_s_volume`, turn 0.4; the pin builds the split
/// ones too, keeping two cone faces: docs/12 `split-ruling-chamfer-one-cone-face`), one cone
/// face left, and a full check (`Scope::Full`) Solid. Before, both were refused (`ConeWall`:
/// the region takes one edge).
#[test]
fn chamfers_leaving_a_split_ruling_build_the_whole_ruling_s() {
    let doc = Document::default();
    let (body, edges) = split_wedge(doc);
    let cones = |b: &Brep| {
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Cone(_)))
            .count()
    };
    assert_eq!(cones(&body), 2);
    for (d, pin) in [(1.5, 98.338_571_099_306), (2.0, 79.664_758_226_997)] {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: edges.clone(),
            size: Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(d))),
            section: Section::Chord,
        };
        let done = blend(&body, &[ask], &mut cx)
            .unwrap_or_else(|e| panic!("d {d}: {e:?}"))
            .done
            .body;
        let report = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "d {d}: {report:?}");
        assert_eq!(cones(&done), 1, "d {d}");
        let v = scx_mass::volume(
            &done,
            scx_mass::RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let whole = chamfered(0.4, d).unwrap();
        assert!(
            (v - pin).abs() < 1e-9 * pin,
            "d {d}: {v} against the pin's {pin}"
        );
        assert!(
            (v - whole).abs() < 1e-9 * pin,
            "d {d}: {v} against the whole ruling's {whole}"
        );
    }
}

/// `ledger-blend-54`'s probe (b): the trapezoid turned `-0.4` to `0.4` rad, less a cylinder of
/// radius `rod` tangent to `z = 0` along the cone wall's ruling (its axis through `(5, 0,
/// rod)` along the ruling, 30 long from 10 before it), so the ruling is the edge between the
/// cone and the cylinder; that edge.
fn wedge_less_rod(doc: Document, rod: f64) -> (Brep, EdgeId) {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::vector3d::Vec3;
    let c = [(0.0, 0.0), (5.0, 0.0), (10.0, 10.0), (0.0, 10.0)];
    let segs = c
        .iter()
        .zip(c.iter().cycle().skip(1))
        .map(|(&(ax, ay), &(bx, by))| Segment::line(Point2::new(ax, ay), Point2::new(bx, by)))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let turn = Turn::Partial {
        from: -0.4,
        to: 0.4,
    };
    let w = revolve(&region, &Frame::WORLD, turn, cx).unwrap().body;
    let u = Vec3::new(1.0, 2.0, 0.0) * (1.0 / 5.0f64.sqrt());
    let o = Point3::new(5.0, 0.0, rod) - u * 10.0;
    let f = Frame::new(o, u, Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let cyl = scx_make::cylinder(&f, Length::from_mm(rod), Length::from_mm(30.0), cx)
        .unwrap()
        .body;
    let body = boolean(&w, &cyl, BooleanOp::Subtract, cx).unwrap().body;
    let q = Point3::new(7.5, 5.0, 0.0);
    let edge = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    (body, edge)
}

/// Row PF1996: the probe's ruling between the cone and the cylinder comes out of the Boolean as
/// the exact line (`scx-ssi`'s shared generator), so the blend reads the cone as a wall along
/// it, and rounds and chamfers of 0.5, 1 and 1.5 on it build valid, taking off the pin's
/// volumes (pin 303f928276, `blend` with every SolidCraft fix, all valid there) within 1e-9 of
/// the body's (the chamfers at 1.5 take off 1.1e-8 less, as the plane's chamfers do in
/// `chamfers_on_the_cone_wall_take_the_pin_s_volume`). Before, the
/// edge was a cubic NURBS, which `crease::ruling` did not read, and 1.5 refused
/// `Unrolled { Leaves }` (0.5 and 1 already matched).
#[test]
fn blends_on_a_ruling_shared_with_a_cylinder_take_the_pin_s_volumes() {
    for (rod, rounds, chamfers) in [
        (
            20.0,
            [0.638_171_942_697, 2.744_216_319_628, 6.726_551_181_385],
            [1.494_491_755_520, 6.473_022_717_083, 16.025_848_030_871],
        ),
        (
            60.0,
            [0.655_299_727_228, 2.898_511_246_247, 7.330_050_200_467],
            [1.536_919_417_646, 6.851_893_568_237, 17.496_464_046_219],
        ),
    ] {
        let doc = Document::default();
        let (body, edge) = wedge_less_rod(doc, rod);
        let EdgeShape::Curve { curve, .. } = body.edge(edge).unwrap().shape() else {
            panic!("rod {rod}: a collapsed edge");
        };
        assert!(
            matches!(curve, scx_curve::Curve::Line(_)),
            "rod {rod}: {curve:?}"
        );
        let volume = |b: &Brep| {
            scx_mass::volume(
                b,
                scx_mass::RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        };
        let before = volume(&body);
        for (i, r) in [0.5, 1.0, 1.5].into_iter().enumerate() {
            for (chamfer, pin) in [(false, rounds[i]), (true, chamfers[i])] {
                let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let ask = BlendAsk {
                    edges: vec![edge],
                    size: if chamfer {
                        Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(r)))
                    } else {
                        Size::Radius(Length::from_mm(r))
                    },
                    section: if chamfer {
                        Section::Chord
                    } else {
                        Section::Circle
                    },
                };
                let what = format!("rod {rod} r {r} chamfer {chamfer}");
                let done = blend(&body, &[ask], &mut cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .done
                    .body;
                let report = scx_check::check(&done, &mut cx, Scope::Import).unwrap();
                assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
                let removed = before - volume(&done);
                assert!(
                    (removed - pin).abs() < 1e-9 * before,
                    "{what}: {removed} against the pin's {pin}"
                );
            }
        }
    }
}

/// The trapezoid's slanted side run on by a tangent arc of radius 3 into an upright side,
/// turned 0.4 rad: the start plane's edge chain is the ruling (on the cone), the arc (on a
/// torus) and the upright line (on a cylinder), each G1 into the next.
fn arc_wedge(doc: Document) -> (Brep, Vec<EdgeId>) {
    use scx_num::frame::Sense;
    let s5 = 5.0f64.sqrt();
    let ra = 3.0;
    let c = Point2::new(7.5 - 2.0 * ra / s5, 5.0 + ra / s5);
    let top = Point2::new(c.x + ra, c.y);
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(5.0, 0.0)),
        Segment::line(p(5.0, 0.0), p(7.5, 5.0)),
        Segment::arc(c, p(7.5, 5.0), top, Sense::Forward),
        Segment::line(top, p(top.x, 10.0)),
        Segment::line(p(top.x, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let turn = Turn::Partial { from: 0.0, to: 0.4 };
    let body = revolve(&region, &Frame::WORLD, turn, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    // the arc's middle: half way between its end directions from the centre, (2, -1) / sqrt 5
    // and (1, 0)
    let (mx, my) = (2.0 / s5 + 1.0, -1.0 / s5);
    let ml = (mx * mx + my * my).sqrt();
    let pts = [
        Point3::new(6.25, 2.5, 0.0),
        Point3::new(c.x + ra * mx / ml, c.y + ra * my / ml, 0.0),
        Point3::new(top.x, 0.5 * (c.y + 10.0), 0.0),
    ];
    let edges = pts
        .iter()
        .map(|q| {
            body.edges()
                .find(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        (curve.point(interval.mid()) - *q).length() < 1e-9
                    }
                    EdgeShape::Collapsed => false,
                })
                .unwrap()
                .id()
        })
        .collect();
    (body, edges)
}

/// Row PF1290 (blend-trim-sheet-1): blends on a chain whose first link is a cone wall's ruling
/// (`arc_wedge`, the ruling and the arc, or all three links), at the pin's volumes (pin
/// ba1011fe0d, `blend` with every SolidCraft fix, all valid there) within 1e-9 relative, Solid.
/// None of these leaves the cone. The pin's equal chamfers 1.45, 1.5 and 1.55 on these chains
/// leave it over the far side and are trimmed at their creases (`trim_sheet_into`): row
/// PF2558, `a_chamfer_on_a_chain_from_a_cone_wall_ruling_past_the_far_side_is_trimmed_at_its_creases`.
#[test]
fn blends_on_a_chain_from_a_cone_wall_ruling_take_the_pin_s_volumes() {
    let doc = Document::default();
    let (body, edges) = arc_wedge(doc);
    let volume = |b: &Brep| {
        scx_mass::volume(
            b,
            scx_mass::RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    let before = volume(&body);
    assert!(
        (before - 100.256_561_562_336).abs() < 1e-9 * before,
        "{before}"
    );
    // (links, chamfer, size, the pin's volume)
    for (links, chamfer, d, pin) in [
        (3, false, 0.5, 99.617_687_759_915),
        (3, false, 1.1, 96.644_765_750_828),
        (3, false, 1.4, 93.863_392_134_221),
        (3, true, 0.5, 98.755_938_939_967),
        (3, true, 1.1, 91.685_845_395_209),
        (3, true, 1.4, 85.003_559_897_140),
        (2, false, 1.1, 97.858_377_976_521),
        (2, false, 1.4, 95.989_433_453_192),
        (2, true, 1.1, 94.556_802_854_425),
        (2, true, 1.4, 90.050_948_356_601),
    ] {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: edges[..links].to_vec(),
            size: if chamfer {
                Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(d)))
            } else {
                Size::Radius(Length::from_mm(d))
            },
            section: if chamfer {
                Section::Chord
            } else {
                Section::Circle
            },
        };
        let what = format!("links {links} chamfer {chamfer} {d}");
        let done = blend(&body, &[ask], &mut cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let report = scx_check::check(&done, &mut cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
        let v = volume(&done);
        assert!(
            (v - pin).abs() < 1e-9 * before,
            "{what}: {v} against the pin's {pin}"
        );
    }
}

/// Row PF2558 (cone-wall-chain-1): equal chamfers 1.45, 1.5 and 1.55 on `arc_wedge`'s three
/// links (the ruling, the arc and the upright) leave the cone over its far side (the plane
/// at 0.4 rad) by the chain's start: the cone wall over a chain, which the pin trims at its
/// creases (`trim_sheet_into`, `cliff_overflow` set). Here by the same route
/// (`crease_sheet::sheet_trim`): the sheet traced past the faces, its pieces in the material
/// kept, their free edges imprinted on the faces they lie on (the far side among them), the
/// faces between taken off, the pieces sewn in. At the pin's volumes (pin ba1011fe0d,
/// `blend` with every SolidCraft fix, all valid there) within 1e-9 relative, Solid under the
/// full check.
///
/// The same chamfers on the first two links (cone-wall-chain-2 slice 2): the arc's edge runs
/// on tangentially into the upright's (the torus face into the cylinder), an end the chain
/// does not ask (`EndKind::AtSmooth`), which the pin cuts by the chain's section through the
/// vertex and closes by a flat face (WR-674 `section_end`, `section_end_face`). Before, scx
/// refused it (that end has no end face), and an earlier draft that ran the sheet on past
/// the vertex gave the three-link volume.
#[test]
fn a_chamfer_on_a_chain_from_a_cone_wall_ruling_past_the_far_side_is_trimmed_at_its_creases() {
    let doc = Document::default();
    let (body, edges) = arc_wedge(doc);
    let volume = |b: &Brep| {
        scx_mass::volume(
            b,
            scx_mass::RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    let before = volume(&body);
    for (links, d, pin) in [
        (3, 1.45, 83.620_567_186_233),
        (3, 1.5, 82.151_436_122_785),
        (3, 1.55, 80.597_403_609_715),
        (2, 1.45, 89.112_481_409_796),
        (2, 1.5, 88.113_873_496_501),
        (2, 1.55, 87.057_470_433_576),
    ] {
        let d_links = format!("{links} links {d}");
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: edges[..links].to_vec(),
            size: Size::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(d))),
            section: Section::Chord,
        };
        let done = blend(&body, &[ask], &mut cx)
            .unwrap_or_else(|e| panic!("{d_links}: {e:?}"))
            .done
            .body;
        let report = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{d_links}: {report:?}");
        // nothing found; at 1.45 the rail on the cone crosses the far side 0.04 above the
        // bottom, and the full check leaves the sliver of cone face there against the chamfer
        // undecided at that tip (one pair, `SsiRefused`; row PF2629), which 1.5 and 1.55
        // decide
        assert!(report.list.is_empty(), "{d_links}: {report:?}");
        assert!(
            report.undecided.is_empty()
                || (d == 1.45
                    && matches!(
                        report.undecided.as_slice(),
                        [scx_check::Undecided::SsiRefused { .. }]
                    )),
            "{d_links}: {report:?}"
        );
        // no edge between two pieces of one plane: a section end cuts its planar support
        // only from the vertex to the rail (row PF2659), as the pin's section face meets it
        for e in done.edges() {
            let sides: Vec<_> = e
                .fins()
                .filter_map(|f| done.face(f.face).map(|x| x.surface().clone()))
                .collect();
            assert!(
                !(sides.len() == 2
                    && matches!(sides[0], Surface::Plane(_))
                    && sides[0] == sides[1]),
                "{d_links}: {:?} between two pieces of one plane",
                e.id()
            );
        }
        let v = volume(&done);
        assert!(
            (v - pin).abs() < 1e-9 * before,
            "{d_links}: {v} against the pin's {pin}"
        );
    }
}

/// Row PF2559 (blend-ribtrace-1): the round of `arc_wedge`'s ruling alone, ending at the
/// arc's start (7.5, 5) where the torus face meets the cone tangentially, at the pin's
/// volumes (pin ba1011fe0d, `blend` with every SolidCraft fix) within 1e-9 relative, Solid
/// under the full check. The rail on the cone ends on the seam with the torus face within
/// the march's reach, its foot just short of the face's uv box, and the marched rib was
/// refused there (`RibTrace` `Uncertified`, the general intersector's loose piece standing).
/// At r 1.3 the pin's body fails its own check only on a near-cusp in one of its 2D B-spline
/// pcurves (`SmBSplineCurve` test 13, offset 1.13e-4 against 1.17e-4); scx's passes, at the
/// pin's volume.
#[test]
fn the_round_of_a_cone_wall_ruling_alone_ends_on_the_tangent_torus_at_the_pin_s_volume() {
    let doc = Document::default();
    let (body, edges) = arc_wedge(doc);
    let volume = |b: &Brep| {
        scx_mass::volume(
            b,
            scx_mass::RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    let before = volume(&body);
    for (r, pin) in [
        (1.1, 97.913_501_682_191),
        (1.2, 97.355_522_748_269),
        (1.3, 96.711_670_316_587),
    ] {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: edges[..1].to_vec(),
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let done = blend(&body, &[ask], &mut cx)
            .unwrap_or_else(|e| panic!("r {r}: {e:?}"))
            .done
            .body;
        let report = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "r {r}: {report:?}");
        let v = volume(&done);
        assert!(
            (v - pin).abs() < 1e-9 * before,
            "r {r}: {v} against the pin's {pin}"
        );
    }
}
