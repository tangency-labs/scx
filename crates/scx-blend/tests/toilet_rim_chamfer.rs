// Written for solidcorex. Apache-2.0.
//! A hole's rim chamfered where the hole cuts through a round (row `PF4992`, a SolidCraft user
//! case): a block `[0, 50] x [0, 50] x [0, 10]`, its top edge at `x = 0` rounded r 10 (the
//! round's axis `x = 10, z = 0` along y, so for `x < 10` the top is
//! `z = sqrt(100 - (x - 10)^2)`), a through hole r 5 about the vertical axis at `(10, 25)`,
//! then an equal chamfer 8 on the hole's whole rim: a closed tangent chain of three edges, two
//! arcs on the top plane (`x >= 10`) and the arc where the hole meets the round.
//!
//! The smallest solid that shows the user design's failure, built here from plain values: the
//! chamfer is held at every station only on a closed chain with no link between two planes
//! whose links' own wedges differ (pin #30528), so it needs the hole's whole rim, part on the
//! plane and part on the round; one edge on the round alone is not held. The setback over the
//! round's radius, 8/10, is past the 1/2 at which a held link is held from the edge (ruling D50).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EdgeOverflow, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{SewEdge, SewFace, SewSurface, block, cylinder, sew};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn up(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edges every sample of which `on` holds for.
fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4)
                .map(|k| interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0)
                .all(|t| on(curve.point(t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn blended(body: &Brep, asks: &[BlendAsk]) -> (Brep, Vec<Warning>) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(body, asks, &BlendOptions::default(), &mut cx)
        .unwrap()
        .done;
    (done.body, done.report.warnings)
}

/// The block with its round and its hole, and the hole's top rim (three edges).
fn toilet() -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let b = block(
        &up(Point3::ORIGIN),
        [mm(50.0), mm(50.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let top_edge = edges(&b, |q| q.x.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
    assert_eq!(top_edge.len(), 1);
    let (rounded, _) = blended(
        &b,
        &[BlendAsk {
            edges: top_edge,
            size: Size::Radius(mm(10.0)),
            section: Section::Circle,
        }],
    );
    let hole = cylinder(
        &up(Point3::new(10.0, 25.0, -1.0)),
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let holed = boolean(&rounded, &hole, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let rim = edges(&holed, |q| {
        (((q.x - 10.0) * (q.x - 10.0) + (q.y - 25.0) * (q.y - 25.0)).sqrt() - 5.0).abs() < 1e-7
            && q.z > 1.0
    });
    (holed, rim)
}

/// The least distance from `p` to any edge of `body` (each edge sampled, then the best sample
/// refined by golden section on its parameter).
fn off_edges(body: &Brep, p: Point3) -> f64 {
    let mut least = f64::INFINITY;
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let (a, b) = (interval.min(), interval.max());
        let at = |t: f64| (curve.point(t) - p).length();
        let n = 400;
        let step = (b - a) / f64::from(n);
        let best = (0..=n)
            .map(|k| a + step * f64::from(k))
            .min_by(|x, y| at(*x).total_cmp(&at(*y)))
            .unwrap();
        let (mut lo, mut hi) = ((best - step).max(a), (best + step).min(b));
        for _ in 0..100 {
            let m1 = lo + (hi - lo) * 0.382;
            let m2 = lo + (hi - lo) * 0.618;
            if at(m1) < at(m2) {
                hi = m2;
            } else {
                lo = m1;
            }
        }
        least = least.min(at(0.5 * (lo + hi)));
    }
    least
}

/// The chamfer as asked (rows `PF4992`, `PF5145`, Brett's ruling D59): at every station, in
/// the plane square to the rim, each foot lies 8 along its face's section from the rim's
/// point, and the chord runs between the feet. Truth: the block, less the round, the hole and
/// the chamfer's ruled wedge, integrated independently (research 88, "PF5145 slice 3": the
/// block less the round and the hole 23154.281738, the wedge 1455.3237 by sections in the
/// rim's normal planes, Richardson over two section and station counts; the same integrator
/// with each foot 8 straight from the rim gives 1464.5593 against that law's 21689.722394,
/// 6e-5 off), 21698.958. At `y = 25` (the rim's point `(5, 25, 8.660)` on the round, angle
/// `2 pi / 3` about its axis) the feet are `(5, 25, 0.660)` on the hole's wall and, 8 along the
/// round's circle, at angle `2 pi / 3 + 0.8`: `(0.304, 25, 2.447)`. Held 8 straight from the
/// rim (row `PF4992`) the round's foot was `(0.250, 25, 2.223)`, 8.24 along the round,
/// 21689.722. The pin (and main before `PF4992`) held the 8 in the tangent planes at the
/// feet: offsets 2.021 there, 21705.537. The runs are sampled (the rim's seam,
/// `Owed::TraceAtSeam`; the section's length, `Owed::ChamferAlong`): only sampled warnings.
/// The two pieces on the top plane have straight sections at one wedge and run over arcs of one
/// circle, so they are one face on the exact 45 degree cone about the hole's axis (row `PF1992`);
/// held by the pin's law they were one net keeping that cone (rows `PF4993`, `PF5146`, the pin's
/// `keep_circle_chord`).
#[test]
fn the_toilet_rim_chamfer_is_8_from_the_rim() {
    let (b, rim) = toilet();
    assert_eq!(rim.len(), 3);
    let (made, warnings) = blended(
        &b,
        &[BlendAsk {
            edges: rim,
            size: Size::Chamfer(Chamfer::Equal(mm(8.0))),
            section: Section::Chord,
        }],
    );
    assert!(
        warnings
            .iter()
            .all(|w| matches!(w.kind, WarningKind::Sampled { .. })),
        "{warnings:?}"
    );
    // the curve the hole and the round meet in is measured between its places, not bounded (row
    // PF5548), and the body keeps what was measured, within the aim
    let kept: Vec<_> = (b.edges())
        .filter_map(|e| {
            let EdgeShape::Curve { interval, .. } = e.shape() else {
                return None;
            };
            b.edge_meeting(e.id(), [interval.min(), interval.max()], 8.0)?
                .off
        })
        .collect();
    assert!(!kept.is_empty());
    assert!(kept.iter().all(|off| !off.missed), "{kept:?}");
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    let v = vol(&made);
    // the one netted (fitted) chamfer face is within the resolution 1e-5 of the asked surface
    // over its area (under 700), which bounds the volume's error by 7e-3; held tighter here
    assert!((v - 21_698.958).abs() < 1e-3, "{v}");
    let z_rim = 75.0_f64.sqrt();
    let wall = Point3::new(5.0, 25.0, z_rim - 8.0);
    // the round's foot: 8 along the circle `(x - 10)^2 + z^2 = 100` from the rim's point
    let round = {
        let a = 2.0 * std::f64::consts::FRAC_PI_3 + 0.8;
        Point3::new(
            10.0 + 10.0 * scx_num::fmath::cos(a),
            25.0,
            10.0 * scx_num::fmath::sin(a),
        )
    };
    assert!(
        (round.x - 0.304).abs() < 1e-3 && (round.z - 2.447).abs() < 1e-3,
        "{round:?}"
    );
    for foot in [wall, round] {
        let off = off_edges(&made, foot);
        assert!(off < 1e-6, "{foot:?} {off}");
    }
    // the two arcs on the top plane, one exact cone from the circle r 13 on the top, over `y` from
    // 12 to 38, at both ends to where it meets the round at `x = 10`
    let arcs = cones(&made, &cx);
    let [(over, off, netted)] = arcs[..] else {
        panic!("{arcs:?}");
    };
    let (lo, hi) = (over.min(), over.max());
    assert!(!netted && off <= 0.0, "{arcs:?}");
    assert!(
        (lo.x - 10.0).abs() < 1e-4
            && (lo.y - 12.0).abs() < 1e-4
            && (hi.y - 38.0).abs() < 1e-4
            && (hi.x - 23.0).abs() < 1e-4,
        "{arcs:?}"
    );
}

/// Row `PF7288`: the same rim, each spline edge of it with a double knot `1.3e-8` inside both its
/// ends (inserted, so no point of it moves), as a Boolean's section curve has beside a vertex. The
/// chamfer is held from the rim's own points: the same volume, and no inner pole left in the body.
#[test]
fn the_toilet_rim_chamfer_is_the_same_with_knots_beside_its_edges_ends() {
    let (b, rim) = toilet();
    let mut draft = b.into_draft();
    let mut knotted = 0;
    for &e in &rim {
        let geom = draft.edge_mut(e).unwrap();
        let EdgeShape::Curve { curve, interval } = &mut geom.shape else {
            continue;
        };
        if let scx_curve::Curve::Nurbs(n) = curve {
            let mut with = n.as_ref().clone();
            for t in [interval.min() + 1.3e-8, interval.max() - 1.3e-8] {
                with = with.insert_knot(t, 2).unwrap();
            }
            *curve = scx_curve::Curve::Nurbs(std::sync::Arc::new(with));
            knotted += 1;
        }
    }
    assert!(knotted > 0);
    let doc = Document::default();
    let (b, _) = draft.finish(&doc).map_err(|u| u.cause).unwrap();
    let (made, _) = blended(
        &b,
        &[BlendAsk {
            edges: rim,
            size: Size::Chamfer(Chamfer::Equal(mm(8.0))),
            section: Section::Chord,
        }],
    );
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    let v = vol(&made);
    assert!((v - 21_698.958).abs() < 1e-3, "{v}");
}

/// `body` moved by each of `by` in turn.
fn moved(body: &Brep, by: &[Affine]) -> Brep {
    let doc = Document::default();
    by.iter().fold(body.clone(), |b, a| {
        let mut draft = b.edit();
        draft.transform(a, &doc).unwrap();
        draft.finish(&doc).unwrap().0
    })
}

/// A turn moves the chamfer with its body (row `PF6215`, t2 1221zzWB). The law of a link is
/// read from its faces' stored directions, square only where they are exactly so
/// (`chamfer_section::straight_along`), and an oblique turn rounds those: a link may then be
/// held from the edge instead of by its setbacks, whose feet are the same on faces straight in
/// the section. So the body turned 37 degrees about (1, 2, 3), and turned and brought back,
/// takes the 8 chamfer with the feet of [`the_toilet_rim_chamfer_is_8_from_the_rim`], and loses
/// the same volume: 1455.323656, the block less the round and the hole 23154.281738 less the
/// chamfered 21698.958082 (research 88, the section integral).
#[test]
fn the_toilet_rim_chamfer_turns_with_its_body() {
    let (b, rim) = toilet();
    let turn = Affine::rotation(
        Point3::ORIGIN,
        Vec3::new(1.0, 2.0, 3.0),
        37_f64.to_radians(),
    )
    .unwrap();
    let back = turn.inverse().unwrap();
    let a = 2.0 * std::f64::consts::FRAC_PI_3 + 0.8;
    let round = Point3::new(
        10.0 + 10.0 * scx_num::fmath::cos(a),
        25.0,
        10.0 * scx_num::fmath::sin(a),
    );
    let feet = [
        // on the hole's wall and on the round, from the rim's point at y = 25
        Point3::new(5.0, 25.0, 75.0_f64.sqrt() - 8.0),
        round,
        // on the top, from the rim's far point
        Point3::new(23.0, 25.0, 10.0),
    ];
    for (name, by) in [("turned", vec![turn]), ("returned", vec![turn, back])] {
        let at = moved(&b, &by);
        let (made, _) = blended(
            &at,
            &[BlendAsk {
                edges: rim.clone(),
                size: Size::Chamfer(Chamfer::Equal(mm(8.0))),
                section: Section::Chord,
            }],
        );
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{name}: {report:?}");
        assert!(report.list.is_empty(), "{name}: {:?}", report.list);
        let removed = vol(&at) - vol(&made);
        // as tight as the unturned chamfer's volume is held
        assert!(
            (removed - 1_455.323_656).abs() < 1e-3,
            "{name}: removed {removed}"
        );
        for foot in feet {
            let foot = by.iter().fold(foot, |p, a| a.apply(p));
            let off = off_edges(&made, foot);
            assert!(off < 1e-6, "{name}: {foot:?} {off}");
        }
    }
}

/// The faces of `body` on a 45 degree cone about the hole's axis, the vertical line through
/// `(10, 25)`: as their surface, or as the closed form their net keeps ([`scx_blend::kept`],
/// a held chamfer's, built and met as its net). Each with its box, the proved bound of its
/// distance from the cone (0 on it) and whether it is a net keeping it.
fn cones(body: &Brep, cx: &Cx<'_>) -> Vec<(Extent3d, f64, bool)> {
    body.faces()
        .filter_map(|f| {
            let (k, bound, kept) = match f.surface() {
                Surface::Cone(k) => (*k, 0.0, false),
                _ => match scx_blend::kept(f, cx)? {
                    (Surface::Cone(k), bound) => (k, bound.mm(), true),
                    _ => return None,
                },
            };
            let (o, z) = (k.frame().origin(), *k.frame().z());
            ((k.half_angle().abs() - std::f64::consts::FRAC_PI_4).abs() < 1e-9
                && z.cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-9
                && (o.x - 10.0).abs() < 1e-9
                && (o.y - 25.0).abs() < 1e-9)
                .then(|| Some((f.bounding_box()?, bound, kept)))
                .flatten()
        })
        .collect()
}

/// Row `PF4993`'s smallest case: a plate `[0, 50] x [0, 50] x [0, 10]` with a through hole r 5
/// about the vertical axis at `(10, 25)`, its top rim chamfered 2 equal, one edge on a plane and
/// a cylinder. The chamfer is the 45 degree cone about the hole's axis from the circle r 7 on the
/// top to the circle r 5 at `z = 8`. Truth: the plate less the hole, `25000 - 250 pi`, less the
/// chamfer's ring, the triangle `(2 x 2) / 2` revolved about the axis at its centroid's radius
/// `5 + 2/3`: `2 pi (17/3) 2`.
#[test]
fn a_plate_hole_rim_chamfer_is_a_cone() {
    let doc = Document::default();
    let plate = block(
        &up(Point3::ORIGIN),
        [mm(50.0), mm(50.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let hole = cylinder(
        &up(Point3::new(10.0, 25.0, -1.0)),
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let holed = boolean(&plate, &hole, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let rim = edges(&holed, |q| {
        (((q.x - 10.0) * (q.x - 10.0) + (q.y - 25.0) * (q.y - 25.0)).sqrt() - 5.0).abs() < 1e-7
            && (q.z - 10.0).abs() < 1e-9
    });
    assert!(!rim.is_empty());
    let (made, warnings) = blended(
        &holed,
        &[BlendAsk {
            edges: rim,
            size: Size::Chamfer(Chamfer::Equal(mm(2.0))),
            section: Section::Chord,
        }],
    );
    assert!(warnings.is_empty(), "{warnings:?}");
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    let pi = std::f64::consts::PI;
    let truth = 25_000.0 - 250.0 * pi - 2.0 * pi * (17.0 / 3.0) * 2.0;
    // the chamfer is one face, the cone or a net keeping it; every other face is the plate's
    // or the hole's own plane or cylinder
    let kept = cones(&made, &cx);
    assert_eq!(kept.len(), 1, "{kept:?}");
    // the face lies within its proved bound of the cone over the cone's band, of area
    // `pi (7 + 5) 2 sqrt 2`, which bounds the volume's gap from the truth (and 1e-6 for the
    // volume's own accuracy)
    let v = vol(&made);
    let off = pi * 12.0 * 2.0 * std::f64::consts::SQRT_2 * kept[0].1 + 1e-6;
    assert!((v - truth).abs() < off, "{v} {truth} {off}");
    assert!(
        made.faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_)))
            .count()
            <= usize::from(kept[0].2),
        "only the chamfer may be a net"
    );
}

/// The chamfer of size `d` on the toilet's rim, as [`blended`] asks it but keeping the refusal.
fn rim_chamfer(d: f64) -> Result<Brep, scx_blend::InsertError> {
    let (b, rim) = toilet();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(
        &b,
        &[BlendAsk {
            edges: rim,
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        }],
        &BlendOptions::default(),
        &mut cx,
    )
    .map(|done| done.done.body)
}

/// Row `PF5366` (Brett's `the_toilet`): the rim chamfer past the foot of the hole's wall. Under
/// the round the wall is `sqrt(100 - (x - 10)^2)` tall, least at `(5, 25)`: `sqrt(75)` =
/// 8.660. A chamfer of 8.7 keeps its definition (each foot 8.7 along its face's section, D59)
/// on the wall continued below the bottom, and the bottom face trims it: the pin's crease trim
/// of the sheet traced past the wall (`trim_at_creases`), here round the closed rim. The rail
/// on the wall leaves it at two points of the bottom circle either side of `y = 25`, and the
/// chamfer meets the bottom face along a short crease between them, outside the hole. Truth:
/// the body less the round and the hole, 23154.281761, less the chamfer's wedge cut at `z = 0`,
/// by the toilet's section integrator with each section's polygon clipped to the material
/// (research 88, "PF5366 as built"). The pin builds to 8.05 only.
#[test]
fn the_toilet_rim_chamfer_past_the_wall_foot_is_trimmed_by_the_bottom() {
    let made = rim_chamfer(8.7).unwrap();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    let v = vol(&made);
    assert!((v - TRUTH_8_7).abs() < 2e-3, "{v} {TRUTH_8_7}");
    // the crease: an edge on the bottom face outside the hole, near the wall's foot at
    // `(5, 25, 0)`, between the two points where the wall's rail leaves the wall
    let crease = edges(&made, |q| {
        q.z.abs() < 1e-6
            && off_axis(q) > 5.0 - 1e-6
            && (q.x - 5.0).abs() < 1.0
            && (q.y - 25.0).abs() < 2.0
    });
    assert!(
        crease.iter().any(|&e| {
            let EdgeShape::Curve { curve, interval } = made.edge(e).unwrap().shape() else {
                return false;
            };
            let q = curve.point(interval.mid());
            off_axis(q) > 5.0 + 1e-3
        }),
        "no crease on the bottom face"
    );
}

/// The distance of `q` from the hole's axis, the vertical line through `(10, 25)`.
fn off_axis(q: Point3) -> f64 {
    ((q.x - 10.0) * (q.x - 10.0) + (q.y - 25.0) * (q.y - 25.0)).sqrt()
}

/// [`the_toilet_rim_chamfer_past_the_wall_foot_is_trimmed_by_the_bottom`]'s truth.
/// Sections at 20 and 40 Gauss intervals per quarter with 32 and 64 chords per face section
/// removed 1762.170037 and 1762.226461; Richardson (second order, as at d 8) 1762.245269, so
/// the body 23154.281761 less that.
const TRUTH_8_7: f64 = 21_392.036_492;

/// A chamfer of `d` past the wall's foot, built Full clean at `truth` (within 1e-3, the
/// truths' Richardson step about 3e-5) with `faces` faces, its trim's edges recorded sampled
/// (`Owed::ChamferAlong`: the feet's lengths along their sections have no enclosure, so the
/// sheet's pieces are the blend's sampled net in every mode, row `PF5366`).
fn past_the_foot(d: f64, truth: f64, faces: usize) {
    let made = rim_chamfer(d).unwrap();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{d} {report:?}");
    assert!(report.list.is_empty(), "{d} {:?}", report.list);
    let v = vol(&made);
    assert!((v - truth).abs() < 1e-3, "{d}: {v} {truth}");
    assert_eq!(made.faces().count(), faces, "{d}");
    assert!(
        made.edges().any(|e| e.accuracy().is_some_and(|r| r.basis
            == scx_num::cert::Basis::Sampled {
                owed: Owed::ChamferAlong
            })),
        "{d}: no edge recorded sampled"
    );
}

/// Row `PF5366`: a chamfer of 9, the wall's rail leaving it at two points of the bottom circle
/// (at `(6.177, 28.223, 0)` and its mirror in `y = 25`), as at 8.7 with a longer crease. The
/// rail on the round was laid 1.006e-5 off it (past the zone, so the imprint refused it off
/// the face) while the certified net claimed 2.1e-6: the net's series held the feet's
/// lengths along their sections still along the spine. The sheet's piece is now the blend's
/// sampled net, as a run's net of a held chamfer is, and its rail lies within 6.4e-7 of the
/// round. Truth 21250.6032: sections at 20 / 40 Gauss intervals per quarter with 32 / 64
/// chords per face section removed 1903.593519 / 1903.657298; Richardson 1903.678557.
/// The pin builds to 8.05 only.
#[test]
fn the_toilet_rim_chamfer_of_9_past_the_wall_foot_is_built() {
    past_the_foot(9.0, 21_250.603_204, 11);
}

/// Row `PF5366`: a chamfer of 10.2, past the wall's whole height on the plane (10): there the
/// chamfer's foot on the wall is under the bottom all the way round the top plane's two arcs,
/// so the bottom face trims the chamfer along a crease outside the hole, the wall is left only
/// under the round, and the body has 9 faces. Truth 20645.4264 (removed 2508.720190 /
/// 2508.821565, Richardson 2508.855356). The hole breaks out of the round at 10*pi/3 = 10.472.
/// At exactly 10, where the wall's rail on the plane lies on the bottom circle, the wall goes
/// whole (row `PF5548`, scx-step's `hole_rim_chamfer_step`).
#[test]
fn the_toilet_rim_chamfer_of_10_2_past_the_wall_height_is_built() {
    past_the_foot(10.2, 20_645.426_405, 9);
}

/// The chamfer of size `d` on the rim of [`toilet_holed_first`] (`holed_first`) or [`toilet`]
/// in proofs mode `proofs`, checked in the same mode: Full clean, at `truth` within 1e-3, with
/// `faces` faces. A net between two marched rails is owed in either mode.
fn built_at(holed_first: bool, d: f64, truth: f64, faces: usize, proofs: Proofs) -> Brep {
    let (b, rim) = if holed_first {
        toilet_holed_first()
    } else {
        toilet()
    };
    let what = format!("{d} holed first {holed_first} {proofs:?}");
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: rim,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let made = blend_with(&b, &[ask], &BlendOptions::default(), &mut cx);
    let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}")).done.body;
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{what} {report:?}");
    assert!(report.is_clean(), "{what} {:?}", report.list);
    let v = vol(&made);
    assert!((v - truth).abs() < 1e-3, "{what}: {v} {truth}");
    assert_eq!(made.faces().count(), faces, "{what}");
    made
}

/// The pieces of the block's bottom-left edge, `x = z = 0`, left on `body`: their ends' `y`.
fn bottom_left(body: &Brep) -> Vec<[f64; 2]> {
    let on = |q: Point3| q.x.abs() < 1e-5 && q.z.abs() < 1e-5;
    let mut left: Vec<[f64; 2]> = edges(body, on)
        .into_iter()
        .map(|e| {
            let e = body.edge(e).unwrap();
            let [a, b] = [e.start(), e.end()].map(|v| v.point().y);
            [a.min(b), a.max(b)]
        })
        .collect();
    left.sort_by(|a, b| a[0].total_cmp(&b[0]));
    left
}

/// Row `PF6216` (Brett's case-lab report 4a7dfb07, `hole_rim_over_round`): past `10 pi / 3` =
/// 10.472 the foot on the round runs out at the round's lower end `(0, 25, 0)` and the hole
/// breaks out through the block's left edge. The chamfer keeps its law on the round and the
/// wall carried on below the bottom (D59, as past the wall's foot, row `PF5366`), the bottom
/// trims it, and the block's bottom-left edge stops at the cut on either side: one closed solid. At the
/// break-out itself, just past it and far past it. The pin refuses every one.
///
/// Truth: a section integrator apart from the kernel (each section traced along both faces by
/// arc length, its polygon clipped at `z = 0`, Gauss-Legendre round the rim split where a foot
/// passes `z = 0`, Richardson of 200 and 400 steps), 23154.281738 less the removed 2650.879229,
/// 2665.541899, 2717.933749 and 3472.056190. It gives the older truths of this file at 9.8
/// and 10.42 to 3e-5.
///
/// The bottom-left edge is cut where the round's foot reaches `z = 0`, so at the station whose
/// section of the round, the ellipse cut by the plane square to the rim, is `d` long from the rim
/// to the round's lower end: its `y` there, from the ellipse's arc length by 40 point
/// Gauss-Legendre and by the traced section, which agree to 1e-9. The two pieces mirror each other
/// about `y = 25`.
#[test]
fn the_toilet_rim_chamfer_past_the_break_out_cuts_the_bottom_edge_in_two() {
    use Proofs::{Prove, Sample};
    built_at(
        true,
        core::f64::consts::PI * 10.0 / 3.0,
        20_503.402_509,
        11,
        Sample,
    );
    for (holed_first, d, truth, y, proofs) in [
        (true, 10.5, 20_488.739_840, 24.101_621_870, Prove),
        (false, 10.5, 20_488.739_840, 24.101_621_870, Sample),
        (false, 10.6, 20_436.347_990, 23.076_314_774, Prove),
        (true, 12.0, 19_682.225_548, 18.188_262_543, Sample),
    ] {
        let made = built_at(holed_first, d, truth, 11, proofs);
        let left = bottom_left(&made);
        assert_eq!(left.len(), 2, "{d} {left:?}");
        let wanted = [[0.0, y], [50.0 - y, 50.0]];
        for (got, wanted) in left.iter().flatten().zip(wanted.iter().flatten()) {
            // the vertices stand within the resolution of the edge's true ends
            assert!((got - wanted).abs() < 1e-5, "{d} {left:?} {wanted}");
        }
    }
}

/// Row `PF6853` (Brett's D109: the break-through is built): past the break-out the chamfer says
/// that it took a stretch out of the block's bottom-left edge, which nobody picked, and where
/// the edge stops on either side; short of it (10.4), and at the first contact itself
/// (`10 pi / 3`), where nothing is missing, it says nothing. The round first or the hole first.
#[test]
fn the_toilet_rim_chamfer_past_the_break_out_names_the_edge_it_cuts() {
    let contact = core::f64::consts::PI * 10.0 / 3.0;
    for (holed_first, d, stops) in [
        (true, 10.4, None),
        (false, 10.4, None),
        (true, contact, None),
        (true, 10.5, Some([24.101_621_870, 25.898_378_130])),
        (false, 10.5, Some([24.101_621_870, 25.898_378_130])),
    ] {
        let (b, rim) = if holed_first {
            toilet_holed_first()
        } else {
            toilet()
        };
        let lower = edges(&b, |q| q.x.abs() < 1e-9 && q.z.abs() < 1e-9);
        assert_eq!(lower.len(), 1);
        let (_, warnings) = blended(
            &b,
            &[BlendAsk {
                edges: rim,
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            }],
        );
        let told: Vec<_> = warnings
            .iter()
            .filter_map(|w| match w.kind {
                WarningKind::BlendCutEdge { edge, at } => Some((edge, at)),
                _ => None,
            })
            .collect();
        let Some(stops) = stops else {
            assert!(told.is_empty(), "{holed_first} {d} {told:?}");
            continue;
        };
        assert_eq!(told.len(), 1, "{holed_first} {d} {told:?}");
        assert_eq!(told[0].0, lower[0]);
        let mut at = told[0].1.map(|p| p.map(scx_brep::op::Mm::mm));
        at.sort_by(|a, b| a[1].total_cmp(&b[1]));
        for (p, y) in at.iter().zip(stops) {
            // the vertices stand within the resolution of the edge's true ends
            assert!(
                p[0].abs() < 1e-5 && (p[1] - y).abs() < 1e-5 && p[2].abs() < 1e-5,
                "{holed_first} {d} {at:?}"
            );
        }
    }
}

/// The nets of the held chamfers (`Size::Chords`) on `body`'s faces.
pub(crate) fn held_nets(body: &Brep) -> Vec<scx_surface::blend::BlendNet> {
    body.faces()
        .filter_map(|f| match f.surface() {
            Surface::Procedural(p) => match p.definition() {
                scx_surface::Definition::Blend(b) => Some(b.base().clone()),
                _ => None,
            },
            _ => None,
        })
        .filter(|n| matches!(n.blend().size(), scx_surface::blend::Size::Chords(_)))
        .collect()
}

/// The largest distance of `net`'s two end rows from its blend's feet at the same spine
/// parameter (each station solved), read at 25 points of each span: what a span's bound
/// claims of its rows (`SpanProof::Certified`, "within the bound of the blend's surface at
/// the same `(t, tau)`").
pub(crate) fn rows_off_feet(net: &scx_surface::blend::BlendNet) -> f64 {
    let blend = net.blend();
    let d = net.net().domain();
    let (v0, v1) = (d.y_interval().min(), d.y_interval().max());
    let row = |u: f64, v: f64| {
        let q = net
            .net()
            .point([u, v], [scx_nurbs::Approach::Above; 2])
            .unwrap();
        Point3::new(q[0], q[1], q[2])
    };
    let mut off = 0.0_f64;
    for span in net.spans() {
        let run = span.along();
        for k in 0..=24 {
            let t = run.min() + run.length() * f64::from(k) / 24.0;
            let u = net.leader().u(t);
            let [a, b] = [row(u, v0), row(u, v1)];
            let s = blend
                .station_in(t, &mut scx_surface::blend::StationCache::new())
                .unwrap();
            let [f0, f1] = s.feet();
            let here = ((a - f0).length().max((b - f1).length()))
                .min((a - f1).length().max((b - f0).length()));
            off = off.max(here);
        }
    }
    off
}

/// Holds a held net read back from a record to the one written, by the feet of its stations and not
/// by the equality of the two definitions: a blend read back does not know which way its
/// sections leave the edge (`Blend::opening`), which refuses the other root behind both faces,
/// and compares equal all the same. Its stations are found from its stored rails. At 25 places of
/// each span, and close either side of each lead's joints, each is the station of the blend
/// written, and the stored net's rows stand at its feet within the net's tolerance. How many
/// places were read.
pub(crate) fn feet_hold_reopened(
    written: &scx_surface::blend::BlendNet,
    read: &scx_surface::blend::BlendNet,
    what: &str,
) -> usize {
    use scx_surface::blend::{StationCache, Support};
    let along = read.along();
    let mut ts: Vec<f64> = Vec::new();
    for span in read.spans() {
        let run = span.along();
        ts.extend((0..=24).map(|k| run.min() + run.length() * f64::from(k) / 24.0));
    }
    let joints = read.blend().supports().iter().flat_map(Support::leads);
    for t in joints.flat_map(|l| l.on.into_iter().flatten()) {
        ts.extend([-1e-2, -1e-4, -1e-7, 1e-7, 1e-4, 1e-2].map(|by| t + by * along.length()));
    }
    ts.retain(|t| along.min() <= *t && *t <= along.max());
    let d = read.net().domain();
    let rows = [d.y_interval().min(), d.y_interval().max()];
    for &t in &ts {
        let [was, now] = [written, read].map(|n| {
            let s = n.blend().station_in(t, &mut StationCache::new());
            s.unwrap_or_else(|e| panic!("{what} at {t}: {e:?}")).feet()
        });
        assert_eq!(was, now, "{what} at {t}");
        let [a, b] = rows.map(|v| {
            let u = read.leader().u(t);
            let q = read
                .net()
                .point([u, v], [scx_nurbs::Approach::Above; 2])
                .unwrap();
            Point3::new(q[0], q[1], q[2])
        });
        let off = |f: [Point3; 2]| (a - f[0]).length().max((b - f[1]).length());
        let off = off(now).min(off([now[1], now[0]]));
        assert!(
            off <= read.tolerance(),
            "{what} at {t}: the net is {off} off"
        );
    }
    ts.len()
}

/// Row `PF5550`: a chamfer held along its faces' sections has no certified net. On the
/// toilet rim at 9 the round link's chamfer (both supports cylinders) certified by the
/// station's series held each foot's length still along the spine: 155 of its 211 spans
/// claimed bounds their rows missed, the rows up to 6.7e-4 from the feet under a net bound
/// of 2.1e-6. Any certified net of it ([`scx_surface::blend::Blend::to_nurbs`]) is now the
/// sampled fit, every span unproven and its rows within the tolerance of the feet; a record
/// claiming a span of it certified is not a net a build gives.
#[test]
fn a_held_chamfers_net_on_the_toilet_round_claims_no_bound() {
    let body = rim_chamfer(9.0).unwrap();
    let nets = held_nets(&body);
    let round = nets
        .iter()
        .find(|n| {
            n.blend()
                .supports()
                .iter()
                .all(|s| matches!(s.surface(), Surface::Cylinder(_)))
        })
        .unwrap();
    let (along, tol) = (round.along(), round.tolerance());
    let net = round
        .blend()
        .to_nurbs(
            along,
            tol,
            scx_surface::blend::NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    assert!(
        net.spans()
            .iter()
            .all(|s| !matches!(s.proof(), scx_surface::blend::SpanProof::Certified { .. })),
        "{:?}",
        net.bound()
    );
    let off = rows_off_feet(&net);
    assert!(off <= tol, "rows {off} off the feet, over {tol}");
    let parts = scx_surface::blend::NetParts {
        blend: net.blend().clone(),
        tolerance: tol,
        fit: net.fit(),
        joints: net.joints().to_vec(),
        claims: vec![scx_surface::blend::SpanClaim::Certified; net.spans().len()],
        net: net.hermite().clone(),
        revolved: None,
        reserve: None,
    };
    assert_eq!(
        scx_surface::blend::BlendNet::from_parts(parts).err(),
        Some(scx_surface::blend::NetError::Parts(
            scx_surface::blend::PartsCause::Proof
        ))
    );
}

/// Row `PF5550` (review 1218zz4's edit regression): a record of a held chamfer's net whose
/// spans are all unproven for a certified build's reason (budget, floor, no series, a break)
/// decides the net certified, and an edit cuts its new spans by that method, restarting the
/// certified fitter on the series that holds the feet's lengths still: on the toilet rim's
/// round link at 9, the middle 80% of span 2 re-edited claimed 8.1e-8 with its rows 1.5e-7
/// from the feet. Such a record is no build's and is refused; the same net with its spans
/// sampled, as built, reads back and edits as the sampled fit, its rows within the tolerance.
#[test]
fn a_held_chamfers_net_decided_certified_is_refused_and_a_sampled_one_edits_sampled() {
    use scx_surface::blend::{BlendNet, NetError, NetParts, PartsCause, SpanClaim, Undecided};
    let body = rim_chamfer(9.0).unwrap();
    let nets = held_nets(&body);
    let round = nets
        .iter()
        .find(|n| {
            n.blend()
                .supports()
                .iter()
                .all(|s| matches!(s.surface(), Surface::Cylinder(_)))
        })
        .unwrap();
    let (along, tol) = (round.along(), round.tolerance());
    let net = round
        .blend()
        .to_nurbs(
            along,
            tol,
            scx_surface::blend::NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let parts = |why: Option<Undecided>| NetParts {
        blend: net.blend().clone(),
        tolerance: tol,
        fit: net.fit(),
        joints: net.joints().to_vec(),
        claims: net
            .spans()
            .iter()
            .map(|s| match (SpanClaim::from(s.proof()), why) {
                (SpanClaim::Unproven { sampled, .. }, Some(why)) => {
                    SpanClaim::Unproven { sampled, why }
                }
                (c, _) => c,
            })
            .collect(),
        net: net.hermite().clone(),
        revolved: None,
        reserve: None,
    };
    for why in [
        Undecided::Budget,
        Undecided::Floor,
        Undecided::NoSeries,
        Undecided::Break,
    ] {
        assert_eq!(
            BlendNet::from_parts(parts(Some(why))).err(),
            Some(NetError::Parts(PartsCause::Proof)),
            "{why:?}"
        );
    }
    let read = BlendNet::from_parts(parts(None)).unwrap();
    let span = read.spans()[2].along();
    let cut = scx_num::extent1d::Extent1d::new(
        span.min() + 0.1 * span.length(),
        span.max() - 0.1 * span.length(),
    )
    .unwrap();
    let edited = read
        .edited(cut, &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    assert!(
        edited
            .spans()
            .iter()
            .all(|s| !matches!(s.proof(), scx_surface::blend::SpanProof::Certified { .. })),
        "{:?}",
        edited.bound()
    );
    let off = rows_off_feet(&edited);
    assert!(off <= tol, "rows {off} off the feet, over {tol}");
}

/// The round of radius `r` on the toilet's rim, keeping the refusal.
fn rim_round(r: f64) -> Result<Brep, scx_blend::InsertError> {
    let (b, rim) = toilet();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(
        &b,
        &[BlendAsk {
            edges: rim,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }],
        &BlendOptions::default(),
        &mut cx,
    )
    .map(|done| done.done.body)
}

/// The case lab's `hole_rim_over_round` at its defaults, the rim rounded 2.3 (row
/// hole-rim-range-1): the ball rolls between the hole's wall and the top, then the round.
/// At `y = 25` its centre is `(5 - r, 25, sqrt(75 - 30 r))` (`r` from the wall, `10 - r` from
/// the round's axis), so two-point contact holds to 2.5, but the regular envelope folds first:
/// at the leftmost station the centre curve's radius of curvature is `b h / a` (`b = 5 + r`,
/// `a = 10 - r`, `h = sqrt(75 - 30 r)`), which equals `r` at about 2.3036; at 2.3 it is
/// 2.322, so 2.3 is the largest of the sweep's sizes the envelope reaches unfolded. Truth: the
/// divergence theorem with `F = (0, y - 25, 0)` (divergence one), the end planes giving the
/// unholed rounded block and only the hole's wall and the round's face giving the correction,
/// each section of the face the arc between the two contact normals about the ball's centre,
/// Gauss at 24 / 48 / 96 nodes a direction: 23062.731629476 (the same at `r` 0 and 2 gives
/// 23154.281738245 and 23092.689126413). An independent rolling-ball section integral in radial
/// planes of the hole agrees to 2e-3 (23062.730680 / .731637 / .733803 at 12 / 16 / 20 nodes).
#[test]
fn the_toilet_rim_round_of_2_3_is_built_at_its_truth() {
    let made = rim_round(2.3).unwrap();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert!(report.undecided.is_empty(), "{:?}", report.undecided);
    let v = vol(&made);
    assert!((v - TRUTH_ROUND_2_3).abs() < 1e-5, "{v} {TRUTH_ROUND_2_3}");
    // the round is one face across the hole's seam (row PF7072)
    assert_eq!(made.faces().count(), 9);
}

const TRUTH_ROUND_2_3: f64 = 23_062.731_629_476;

/// Past 2.5 no ball of the size touches both the wall and the round at `y = 25` (its centre's
/// height there would be `sqrt(75 - 30 r)`, not real): the round is refused as asked, not left
/// unsupported.
#[test]
fn the_toilet_rim_round_past_its_room_is_refused() {
    let got = rim_round(2.6);
    let Err(e) = got else {
        panic!("built");
    };
    assert_eq!(e.kind(), ErrorKind::Refused, "{e:?}");
}

/// The toilet as the case lab builds it (`hole_rim_over_round`): the hole cut before the
/// block's top-left edge is rounded, and the hole's top rim (three edges).
fn toilet_holed_first() -> (Brep, Vec<EdgeId>) {
    holed_beside_round(10.0, 10.0)
}

/// The block 50 x 50 x 10 with a hole of radius 5 about `(hx, 25)`, then its top-left edge
/// rounded `big`, and the hole's top rim.
fn holed_beside_round(big: f64, hx: f64) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let b = block(
        &up(Point3::ORIGIN),
        [mm(50.0), mm(50.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let hole = cylinder(
        &up(Point3::new(hx, 25.0, -1.0)),
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let holed = boolean(&b, &hole, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let top_edge = edges(&holed, |q| q.x.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
    assert_eq!(top_edge.len(), 1);
    let (rounded, _) = blended(
        &holed,
        &[BlendAsk {
            edges: top_edge,
            size: Size::Radius(mm(big)),
            section: Section::Circle,
        }],
    );
    let rim = edges(&rounded, |q| {
        (scx_num::fmath::hypot(q.x - hx, q.y - 25.0) - 5.0).abs() < 1e-7 && q.z > 1.0
    });
    (rounded, rim)
}

/// Row `PF6115`: the chamfers past the wall's foot (9.8) and past the break-out (10.5) on the
/// same body with every face stored as its NURBS form, geometry promotion disabled, as on the
/// analytic faces: the same solid, so the same chamfer. The crease has no closed form for the
/// rim's arcs there and names the first face it reads, here the hole's wall, as no plane. Under
/// Sample, as the case lab runs its twins (`hole_rim_over_round`, where the crease names
/// another face of the rim). The block met from three boxes in this file is still refused at 9.8
/// by the trim itself, and is not tested. At 9.9 the round's last section stands on the seam it
/// rolls over next to a rounding, on either side of it (row `PF6126`). Truths as above. The pin
/// refuses all three.
#[test]
fn the_toilet_rim_chamfer_builds_on_nurbs_faces() {
    let doc = Document::default();
    let (b, rim) = toilet_holed_first();
    assert_eq!(rim.len(), 3);
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    for (d, truth) in [
        (9.8, 20_852.627_392),
        (9.9, TRUTH_9_9),
        (10.5, 20_488.739_840),
    ] {
        let settings = Settings::new()
            .with_proofs(Proofs::Sample)
            .with_geometry_promotion_disabled(true);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: rim.clone(),
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        };
        let made = blend_with(&twin, &[ask], &BlendOptions::default(), &mut cx);
        let made = made.unwrap_or_else(|e| panic!("{d}: {e:?}")).done.body;
        let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{d} {report:?}");
        assert!(report.is_clean(), "{d} {:?}", report.list);
        let v = vol(&made);
        assert!((v - truth).abs() < 1e-3, "{d}: {v} {truth}");
    }
}

/// The held chamfer's faces of `body`: each face's blend surface.
fn held_faces(body: &Brep) -> Vec<(Surface, scx_surface::BlendSurface)> {
    body.faces()
        .filter_map(|f| match f.surface() {
            Surface::Procedural(p) => match p.definition() {
                scx_surface::Definition::Blend(b)
                    if matches!(b.base().blend().size(), scx_surface::blend::Size::Chords(_)) =>
                {
                    Some((f.surface().clone(), b.clone()))
                }
                _ => None,
            },
            _ => None,
        })
        .collect()
}

/// Row `PF6214` (Brett's case-lab report 4a7dfb07, `hole_rim_over_round`; t2 1221zzPC
/// ruled A): a chamfer past the wall's whole height on the plane, on the toilet built as the
/// lab builds it (the hole cut before the round), was built at its truth and then failed its
/// own check, `SurfaceFlaw` `Folds` on the round link's face (10.05 and 10.1 in both proof
/// modes, 10.2 to 10.42 under `Sample`). The face was regular; its surface was not, where
/// the face does not reach: on the round link the section plane tilts with the rim, so the
/// chamfer's foot on the wall, continued below the bottom, runs back round the hole from the
/// link's end (to `x - 10 = 0.0076` at d 10.2, about 6.6 degrees along the rim) and turns
/// there, and the net's control line on the wall doubles back. The bottom (`z = 0`) cuts the
/// section at `t = (d - 10) / d` (the wall's foot at `z = 10 - d`, the section straight to
/// the top's at `z = 10`), and each sheet face now carries its blend over that part only:
/// the net restricted on the same parameters. At each d, in both modes: Full clean at the
/// truth with 9 faces, each held face over `[(d - 10) / d, 1]` with no fold on its whole
/// surface, and extended back across the cut to its whole section (which folds at 10.05)
/// on the same points.
#[test]
fn the_toilet_rim_chamfer_cut_first_past_the_wall_height_is_clean() {
    let (b, rim) = toilet_holed_first();
    for (d, truth) in [
        (10.05, 20_723.477_569),
        (10.1, 20_697.487_174),
        (10.2, 20_645.426_405),
        (10.4, 20_541.038_213),
        (10.42, TRUTH_10_42),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = blend_with(
                &b,
                &[BlendAsk {
                    edges: rim.clone(),
                    size: Size::Chamfer(Chamfer::Equal(mm(d))),
                    section: Section::Chord,
                }],
                &BlendOptions::default(),
                &mut cx,
            )
            .unwrap()
            .done
            .body;
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
            assert_eq!(report.class, Class::Solid, "{d} {proofs:?} {report:?}");
            assert!(report.is_clean(), "{d} {proofs:?} {:?}", report.list);
            let v = vol(&made);
            assert!((v - truth).abs() < 1e-3, "{d} {proofs:?}: {v} {truth}");
            assert_eq!(made.faces().count(), 9, "{d} {proofs:?}");
            let held = held_faces(&made);
            assert!(!held.is_empty(), "{d} {proofs:?}");
            let cut = (d - 10.0) / d;
            let mut folds = false;
            for (s, b) in held {
                let across = b.across().expect("restricted to its part");
                assert!(
                    (across.min() - cut).abs() < 1e-6 && across.max() == 1.0,
                    "{d} {proofs:?}: {across:?} vs {cut}"
                );
                assert!(
                    !scx_surface::nurbs_health(b.net())
                        .flaws
                        .iter()
                        .any(|f| matches!(f, scx_surface::Flaw::Folds)),
                    "{d} {proofs:?}: a held face's surface folds"
                );
                // extended back across the cut: the whole section, on the same points
                let whole =
                    scx_surface::BlendSurface::placed(b.base().clone(), b.place(), b.flip())
                        .unwrap();
                let wd = whole.net().domain();
                let ws = Surface::Procedural(std::sync::Arc::new(
                    scx_surface::Procedural::new(scx_surface::Definition::Blend(whole.clone()))
                        .unwrap(),
                ));
                let back = scx_surface::extend(&s, wd).unwrap().surface;
                let fd = b.net().domain();
                for i in 0..=8 {
                    for j in 0..=4 {
                        let u = wd.x_min() + (wd.x_max() - wd.x_min()) * f64::from(i) / 8.0;
                        let v = wd.y_min() + (wd.y_max() - wd.y_min()) * f64::from(j) / 4.0;
                        let uv = scx_num::vector2d::Point2::new(u, v);
                        let p = back.point(uv);
                        assert!((p - ws.point(uv)).length() < 1e-9, "{d}: {uv:?}");
                        if fd.y_min() <= v && v <= fd.y_max() {
                            assert!((s.point(uv) - p).length() < 1e-9, "{d}: {uv:?}");
                        }
                    }
                }
                folds |= scx_surface::nurbs_health(whole.net())
                    .flaws
                    .iter()
                    .any(|f| matches!(f, scx_surface::Flaw::Folds));
            }
            if d == 10.05 {
                assert!(folds, "{proofs:?}: no whole section folds at 10.05");
            }
        }
    }
}

/// [`the_toilet_rim_chamfer_cut_first_past_the_wall_height_is_clean`] short of 10, the
/// wall's foot above the bottom all round: no face is cut across its section, so each keeps
/// its whole section. Built at its truth in both modes.
#[test]
fn the_toilet_rim_chamfer_cut_first_short_of_the_wall_height_keeps_its_sections() {
    let (b, rim) = toilet_holed_first();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = blend_with(
            &b,
            &[BlendAsk {
                edges: rim.clone(),
                size: Size::Chamfer(Chamfer::Equal(mm(9.7))),
                section: Section::Chord,
            }],
            &BlendOptions::default(),
            &mut cx,
        )
        .unwrap()
        .done
        .body;
        let v = vol(&made);
        assert!((v - TRUTH_9_7).abs() < 1e-3, "{proofs:?}: {v} {TRUTH_9_7}");
        let held = held_faces(&made);
        assert!(!held.is_empty(), "{proofs:?}");
        assert!(held.iter().all(|(_, b)| b.across().is_none()), "{proofs:?}");
    }
}

/// [`the_toilet_rim_chamfer_cut_first_past_the_wall_height_is_clean`]'s truth at 10.42, the
/// section integrator of row `PF5366` at 20 / 40 Gauss intervals per quarter and 32 / 64
/// chords per face section: removed 2623.551901 / 2623.661760, Richardson 2623.698380.
const TRUTH_10_42: f64 = 20_530.583_381;

/// [`the_toilet_rim_chamfer_cut_first_short_of_the_wall_height_keeps_its_sections`]'s truth,
/// as [`TRUTH_10_42`]: removed 2250.426569 / 2250.510546, Richardson 2250.538538.
const TRUTH_9_7: f64 = 20_903.743_223;

/// Row `PF6215` (Brett's case-lab report 4a7dfb07, `hole_rim_over_round` chamfer 9.8 and 9.9,
/// "any larger d value fails"): between 9.7 and 10 the wall's foot runs under the bottom
/// near the round link's ends too, where the rim stands almost 10 tall, so the trace of the
/// round link starts again at its joint with a top arc. Its law is decided up front from the
/// kinds of its faces and edge, no station read (a round cut by the hole's wall is not proved
/// straight in the section: held from the edge, D59); read at the joint instead, where the
/// round's section runs along its axis and is straight, the link was held by setbacks, its foot on the round thrown to the round's
/// far edge (`(0, 39.4, 0)` at 9.8), and the plan refused (`blend_unrolled`). Every chamfer up
/// to 10 keeps its foot on the round, so each builds: Full clean in both modes, 11 faces as
/// at 9.7, at the truth of the section integrator of row `PF5366`, in the lab's order (the
/// hole cut first) and in [`toilet`]'s.
#[test]
fn the_toilet_rim_chamfer_short_of_the_wall_height_by_a_little_is_built() {
    use Proofs::{Prove, Sample};
    let cases = [
        (toilet_holed_first(), 9.8, TRUTH_9_8, Prove),
        (toilet_holed_first(), 9.8, TRUTH_9_8, Sample),
        (toilet_holed_first(), 9.9, TRUTH_9_9, Prove),
        (toilet_holed_first(), 9.9, TRUTH_9_9, Sample),
        (toilet(), 9.9, TRUTH_9_9, Sample),
    ];
    for ((b, rim), d, truth, proofs) in cases {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = blend_with(
            &b,
            &[BlendAsk {
                edges: rim,
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            }],
            &BlendOptions::default(),
            &mut cx,
        )
        .unwrap()
        .done
        .body;
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{d} {proofs:?} {report:?}");
        assert!(report.is_clean(), "{d} {proofs:?} {:?}", report.list);
        let v = vol(&made);
        assert!((v - truth).abs() < 1e-3, "{d} {proofs:?}: {v} {truth}");
        assert_eq!(made.faces().count(), 11, "{d} {proofs:?}");
        assert!(!held_faces(&made).is_empty(), "{d} {proofs:?}: none held");
    }
}

/// [`the_toilet_rim_chamfer_short_of_the_wall_height_by_a_little_is_built`]'s truth at 9.8, as
/// [`TRUTH_10_42`]: removed 2301.538014 / 2301.625260, Richardson 2301.654343.
const TRUTH_9_8: f64 = 20_852.627_418;

/// The same at 9.9: removed 2352.975388 / 2353.066011, Richardson 2353.096218.
const TRUTH_9_9: f64 = 20_801.185_543;

/// The rim of the hole at `(20, 25)` beside a round `big` of the block's edge, rounded `d`.
fn rim_round_beside(
    big: f64,
    d: f64,
    proofs: Proofs,
    edge_overflow: EdgeOverflow,
) -> Result<Brep, scx_blend::InsertError> {
    let (b, rim) = holed_beside_round(big, 20.0);
    assert_eq!(rim.len(), 1, "the rim lies whole on the flat top");
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        edge_overflow,
        ..BlendOptions::default()
    };
    blend_with(
        &b,
        &[BlendAsk {
            edges: rim,
            size: Size::Radius(mm(d)),
            section: Section::Circle,
        }],
        &opts,
        &mut cx,
    )
    .map(|done| done.done.body)
}

/// Row PF6114: a round of a hole's rim larger than the block is thick touches the hole's
/// bottom edge and the flat top, `w = sqrt(20 d - 100)` from the rim. The flat is `15 - big`
/// wide on the side of the earlier round, and past it the ball would roll inside a round
/// smaller than itself: no ball fits, and the torus only cuts that round at a crease. Refused
/// as too large. The size named is the largest whose contact stays on the flat, not the
/// largest ball (at `big` 10 one can roll on from 5, row PF6888): `15 - big` up
/// to the thickness 10 (`w = d` there), else `(w^2 + 100) / 20` at `w = 15 - big`, which for
/// `big` 4 is 11.05.
#[test]
fn a_hole_rim_round_whose_ball_leaves_the_flat_onto_a_smaller_round_is_refused() {
    for (big, ds, room) in [
        (10.0, &[10.5, 11.0, 12.0][..], 5.0),
        (8.0, &[10.5, 11.0], 7.0),
        (6.0, &[10.5, 12.0], 9.0),
        (4.0, &[11.06, 11.1, 12.0], 11.05),
    ] {
        for &d in ds {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let e = rim_round_beside(big, d, proofs, EdgeOverflow::KeepEdges)
                    .map(|b| vol(&b))
                    .unwrap_err();
                assert_eq!(e.kind(), ErrorKind::Refused, "{big} {d} {proofs:?}: {e:?}");
                let scx_blend::InsertError::TooLarge { fits, .. } = e else {
                    panic!("{big} {d} {proofs:?}: {e:?}");
                };
                assert!((fits - room).abs() < 1e-6, "{big} {d} {proofs:?}: {fits}");
            }
            // rolled past the bottom edge the ball leaves the flat all the more
            let past = rim_round_beside(big, d, Proofs::Sample, EdgeOverflow::RollPast);
            assert!(
                past.is_err(),
                "{big} {d}: rolled past, {:?}",
                past.map(|b| vol(&b))
            );
        }
    }
}

/// The sizes up to that room build, Full clean, to the volume of the ring the ball takes
/// away: the rounded block less `pi rho(z)^2` over its height, `rho(z) = c - sqrt(d^2 - (z -
/// 10 + d)^2)`, `c = 5 + sqrt(20 d - 100)`, in closed form.
#[test]
fn a_hole_rim_round_past_the_thickness_builds_while_its_ball_stays_on_the_flat() {
    for d in [10.5_f64, 11.0, 11.04, 11.05] {
        let c = 5.0 + (20.0 * d - 100.0).sqrt();
        // the integral of rho^2 = c^2 - 2 c sqrt(d^2 - y^2) + d^2 - y^2 over y = z - 10 + d,
        // from d - 10 to d
        let from = d - 10.0;
        let under = |y: f64| {
            0.5 * (y * (d * d - y * y).max(0.0).sqrt() + d * d * scx_num::fmath::asin(y / d))
        };
        let rho2 = 10.0 * (c * c + d * d)
            - 2.0 * c * (under(d) - under(from))
            - (d * d * d - from * from * from) / 3.0;
        let pi = core::f64::consts::PI;
        let truth = 25_000.0 - (1.0 - pi / 4.0) * 16.0 * 50.0 - pi * rho2;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let made = rim_round_beside(4.0, d, proofs, EdgeOverflow::KeepEdges).unwrap();
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
            assert_eq!(report.class, Class::Solid, "{d} {proofs:?}: {report:?}");
            assert!(report.list.is_empty(), "{d} {proofs:?}: {:?}", report.list);
            let v = vol(&made);
            assert!((v - truth).abs() < 1e-6, "{d} {proofs:?}: {v} {truth}");
        }
    }
}

/// `body` with the vertices of edge `x` moved by `by`, a few 1e-6, within an accuracy of 5e-6
/// recorded on them: its curves stay, so they end off their vertices. Full clean.
fn off_its_vertices(body: &Brep, x: EdgeId, by: impl Fn(Point3) -> Vec3) -> Brep {
    let e = body.edge(x).unwrap();
    let ends = std::collections::BTreeSet::from([e.start().id(), e.end().id()]);
    let mut d = body.edit();
    for v in ends {
        let v = d.vertex_mut(v).unwrap();
        v.point += by(v.point);
        v.accuracy = Some(std::sync::Arc::new(scx_num::cert::Recorded {
            acc: scx_num::units::Accuracy::new(mm(5e-6)).unwrap(),
            basis: scx_num::cert::Basis::Measured,
        }));
    }
    let doc = Document::default();
    let b = d.finish(&doc).unwrap().0;
    let report = scx_check::check(&b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    b
}

/// Row PF6114 (t2 1222oK): the edge is asked where its curve runs, not where its vertices
/// stand. The flat beside the round of 4 ends on the smooth line `x = 4`, 16 from the hole's
/// axis. A contact 2e-6 further than that and the zone is past it, all along the middle, though
/// both the line's vertices, moved 4e-6 off it, stand past the contact: refused, and the size
/// named is no more than the one asked. A contact on the line builds, its vertices moved
/// either way.
#[test]
fn a_hole_rim_round_past_a_line_whose_vertices_stand_off_it_is_refused() {
    let (b, rim) = holed_beside_round(4.0, 20.0);
    let line = edges(&b, |q| {
        (q.x - 4.0).abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9
    });
    assert_eq!((rim.len(), line.len()), (1, 1));
    let zone = b.resolution().zone().mm();
    // the ball's contact `w` from the rim: d = (w^2 + 100) / 20
    let size = |w: f64| (w * w + 100.0) / 20.0;
    let round = |b: &Brep, d: f64, proofs: Proofs| {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let opts = BlendOptions {
            edge_overflow: EdgeOverflow::KeepEdges,
            ..BlendOptions::default()
        };
        let ask = BlendAsk {
            edges: rim.clone(),
            size: Size::Radius(mm(d)),
            section: Section::Circle,
        };
        blend_with(b, &[ask], &opts, &mut cx).map(|m| vol(&m.done.body))
    };
    let plain = round(&b, size(11.0), Proofs::Sample).unwrap();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for off in [-4e-6, 4e-6] {
            let moved = off_its_vertices(&b, line[0], |_| Vec3::new(off, 0.0, 0.0));
            let past = size(11.0 + zone + 2e-6);
            let e = round(&moved, past, proofs).unwrap_err();
            let scx_blend::InsertError::TooLarge { fits, .. } = e else {
                panic!("{off} {proofs:?}: {e:?}");
            };
            assert!(
                fits < past && (fits - size(11.0)).abs() < 1e-5,
                "{off} {proofs:?}: {fits} {past}"
            );
            let v = round(&moved, size(11.0), proofs).unwrap();
            assert!((v - plain).abs() < 1e-3, "{off} {proofs:?}: {v} {plain}");
        }
    }
}

/// The same of an arc, whose distance from the axis is one all along, its ends' too: the boss's
/// foot ends on the flat in the circle of radius 15 about the disc's axis. A contact swept
/// inward to 2e-6 and the zone short of it is past the arc, though its vertex, moved 4e-6
/// inward, is not: a roll-over. One well short of the arc builds.
#[test]
fn a_disc_rim_round_past_an_arc_whose_vertex_stands_off_it_is_a_roll_over() {
    let b = disc_with_boss(false);
    let arc = edges(&b, |q| {
        (scx_num::fmath::hypot(q.x, q.y) - 15.0).abs() < 1e-7 && (q.z - 10.0).abs() < 1e-7
    });
    assert_eq!(arc.len(), 1);
    let w = 15.0 + b.resolution().zone().mm() + 2e-6;
    let past = (w * w + 100.0) / 20.0;
    for off in [-4e-6, 4e-6] {
        let moved = off_its_vertices(&b, arc[0], |p| {
            Vec3::new(p.x, p.y, 0.0) * (off / scx_num::fmath::hypot(p.x, p.y))
        });
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let e = disc_rim_round(&moved, past, proofs).unwrap_err();
            assert!(rolls_over(&e), "{off} {proofs:?}: {e:?}");
            let took = disc_rim_round(&moved, 11.0, proofs).unwrap();
            let want = off_the_disc(11.0);
            assert!(
                (took - want).abs() < 1e-3,
                "{off} {proofs:?}: {took} {want}"
            );
        }
    }
}

/// The outer top rim of `b`, a body with a wall of radius 30 up to the flat `z = 10`, rounded
/// `d`: what is taken off, Full clean, or the refusal.
fn disc_rim_round(b: &Brep, d: f64, proofs: Proofs) -> Result<f64, scx_blend::InsertError> {
    let rim = edges(b, |q| {
        (scx_num::fmath::hypot(q.x, q.y) - 30.0).abs() < 1e-7 && (q.z - 10.0).abs() < 1e-7
    });
    assert_eq!(rim.len(), 1);
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        edge_overflow: EdgeOverflow::KeepEdges,
        ..BlendOptions::default()
    };
    let made = blend_with(
        b,
        &[BlendAsk {
            edges: rim,
            size: Size::Radius(mm(d)),
            section: Section::Circle,
        }],
        &opts,
        &mut cx,
    )?
    .done
    .body;
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{d} {proofs:?}: {report:?}");
    assert!(report.list.is_empty(), "{d} {proofs:?}: {:?}", report.list);
    Ok(vol(b) - vol(&made))
}

/// What a ball of radius `d` past the disc's thickness 10 takes off its rim of radius 30:
/// `pi (30^2 - rho(z)^2)` over the height, `rho(z) = c + sqrt(d^2 - (z - 10 + d)^2)`, `c = 30 -
/// sqrt(20 d - 100)`, in closed form.
fn off_the_disc(d: f64) -> f64 {
    let c = 30.0 - (20.0 * d - 100.0).sqrt();
    let from = d - 10.0;
    let under =
        |y: f64| 0.5 * (y * (d * d - y * y).max(0.0).sqrt() + d * d * scx_num::fmath::asin(y / d));
    let rho2 = 10.0 * (c * c + d * d) + 2.0 * c * (under(d) - under(from))
        - (d * d * d - from * from * from) / 3.0;
    core::f64::consts::PI * (9_000.0 - rho2)
}

/// Row PF6114, the contact running inward (t2 1222jZ): a disc 30 round and 10 thick with a
/// boss of radius 10 on it, its foot rounded 5, so the flat's inner boundary is a smooth circle
/// of radius 15. A round 11 of the disc's rim touches the flat at `30 - sqrt(120) = 19.05`,
/// short of it: it builds. The boundary in arcs, and as the fitted curves the foot's round on a
/// boss of four Bezier walls ends on, whose boxes reach out to 21.2. At 17 the contact, 14.5,
/// is past it, and the foot's round, bent away from the ball, would carry it on: a roll-over
/// not made, which names no size.
#[test]
fn a_disc_rim_round_short_of_a_smooth_circle_inside_the_flat_builds() {
    for nets in [false, true] {
        let b = disc_with_boss(nets);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let took = disc_rim_round(&b, 11.0, proofs).unwrap();
            let want = off_the_disc(11.0);
            assert!(
                (took - want).abs() < 1e-6,
                "{nets} {proofs:?}: {took} {want}"
            );
            let e = disc_rim_round(&b, 17.0, proofs).unwrap_err();
            assert!(rolls_over(&e), "{nets} {proofs:?}: {e:?}");
        }
    }
}

/// Whether `e` is the roll-over over a smooth edge that is not made.
fn rolls_over(e: &scx_blend::InsertError) -> bool {
    e.kind() == ErrorKind::Unsupported
        && matches!(
            e,
            scx_blend::InsertError::Unrolled {
                why: scx_blend::RollWhy::Rollover { .. },
                ..
            }
        )
}

/// The disc of radius 30, 10 thick, with a boss of radius 10 up to 30, its foot rounded 5;
/// `nets`: the boss's wall four cubic Bezier quarters.
fn disc_with_boss(nets: bool) -> Brep {
    let doc = Document::default();
    let disc = cylinder(
        &up(Point3::ORIGIN),
        mm(30.0),
        mm(10.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let boss = if nets {
        let k = 10.0 * 4.0 / 3.0 * (core::f64::consts::SQRT_2 - 1.0);
        let p = scx_num::vector2d::Point2::new;
        let quarter = |start, c1, c2, end| scx_planar::Segment::Cubic { start, c1, c2, end };
        let ring = vec![
            quarter(p(10.0, 0.0), p(10.0, k), p(k, 10.0), p(0.0, 10.0)),
            quarter(p(0.0, 10.0), p(-k, 10.0), p(-10.0, k), p(-10.0, 0.0)),
            quarter(p(-10.0, 0.0), p(-10.0, -k), p(-k, -10.0), p(0.0, -10.0)),
            quarter(p(0.0, -10.0), p(k, -10.0), p(10.0, -k), p(10.0, 0.0)),
        ];
        let region = scx_planar::Region::new(ring, vec![], doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(5.0), mm(30.0));
        scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    } else {
        cylinder(
            &up(Point3::new(0.0, 0.0, 5.0)),
            mm(10.0),
            mm(25.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let b = boolean(&disc, &boss, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let foot = edges(&b, |q| {
        scx_num::fmath::hypot(q.x, q.y) < 10.1 && (q.z - 10.0).abs() < 1e-7
    });
    assert_eq!(foot.len(), if nets { 4 } else { 1 });
    blended(
        &b,
        &[BlendAsk {
            edges: foot,
            size: Size::Radius(mm(5.0)),
            section: Section::Circle,
        }],
    )
    .0
}

/// Row PF6114 (t2 1222jZ): the face beyond read where the contact crosses, not at the edge's
/// middle. A block 60 x 70 x 30, its top-left edge rounded from 2 at `y = 0` to 18 at 70 (10
/// at the middle), and a hole of radius 5 at `(27, 50)` through the web 10 thick over a pocket.
/// A round 11 of the hole's rim touches the top `sqrt(120) = 10.95` from it and runs off the
/// flat between `y = 44` and 62, where the earlier round is 12 to 16, wider than the ball: the
/// ball would roll on. Not made, and not called too large, as the middle's 10 would have it.
#[test]
fn a_rim_round_onto_a_round_wider_where_it_is_met_than_at_its_middle_is_a_roll_over() {
    let doc = Document::default();
    let b = block(
        &up(Point3::ORIGIN),
        [mm(60.0), mm(70.0), mm(30.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let edge = edges(&b, |q| q.x.abs() < 1e-7 && (q.z - 30.0).abs() < 1e-7);
    assert_eq!(edge.len(), 1);
    let e = b.edge(edge[0]).unwrap();
    let (start, end) = (e.start(), e.end());
    let from = if start.point().y < end.point().y {
        start.id()
    } else {
        end.id()
    };
    let law = scx_blend::EdgeLaw::new(
        scx_surface::blend::Measure::Radius,
        scx_surface::blend::LawRound::CrossSection,
        &[mm(2.0), mm(18.0)],
        from,
    )
    .unwrap();
    let (b, _) = blended(
        &b,
        &[BlendAsk {
            edges: edge,
            size: Size::law(law),
            section: Section::Circle,
        }],
    );
    let pocket = block(
        &up(Point3::new(18.0, 41.0, -1.0)),
        [mm(18.0), mm(18.0), mm(21.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let hole = cylinder(
        &up(Point3::new(27.0, 50.0, 10.0)),
        mm(5.0),
        mm(30.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let mut cut = b;
    for tool in [&pocket, &hole] {
        cut = boolean(
            &cut,
            tool,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
    }
    let rim = edges(&cut, |q| {
        (scx_num::fmath::hypot(q.x - 27.0, q.y - 50.0) - 5.0).abs() < 1e-7
            && (q.z - 30.0).abs() < 1e-7
    });
    assert_eq!(rim.len(), 1);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let e = blend_with(
            &cut,
            &[BlendAsk {
                edges: rim.clone(),
                size: Size::Radius(mm(11.0)),
                section: Section::Circle,
            }],
            &BlendOptions::default(),
            &mut cx,
        )
        .map(|m| vol(&m.done.body))
        .unwrap_err();
        assert!(rolls_over(&e), "{proofs:?}: {e:?}");
    }
}

/// A quadratic `k (x - from)^2 + at`, the slope a wall falls away at along its edge.
#[derive(Clone, Copy)]
struct Fall {
    k: f64,
    from: f64,
    at: f64,
}

impl Fall {
    /// The slope at `x`.
    fn slope(self, x: f64) -> f64 {
        self.blossom(x, x)
    }

    /// The quadratic's middle control value over `[a, b]`.
    fn blossom(self, a: f64, b: f64) -> f64 {
        self.k * (a - self.from) * (b - self.from) + self.at
    }
}

/// A slab from `y = -40` to 20 with its flat top `z = 10` up to `y = 0` and, past it, the wall
/// `z = 10 - y f(x)`: its edge with the flat is one spline over the three spans `xs`, `f` of
/// each span its own quadratic. A hole of radius 5 goes through at `(0, -8)`.
fn falling_slab(xs: [f64; 4], falls: [Fall; 3]) -> (Brep, Vec<EdgeId>) {
    let (front, back) = (-40.0, 20.0);
    let p = Point3::new;
    let row = |y: f64| {
        let mut ctrl = vec![p(xs[0], y, 10.0 - y * falls[0].slope(xs[0]))];
        for (k, f) in falls.iter().enumerate() {
            let (a, b) = (xs[k], xs[k + 1]);
            ctrl.push(p(0.5 * (a + b), y, 10.0 - y * f.blossom(a, b)));
            ctrl.push(p(b, y, 10.0 - y * f.slope(b)));
        }
        SewEdge::Chain {
            degree: 2,
            ctrl: ctrl.into(),
        }
    };
    let (near, far) = (row(0.0), row(back));
    let (x0, x1) = (xs[0], xs[3]);
    let (z0, z1) = (
        10.0 - back * falls[0].slope(x0),
        10.0 - back * falls[2].slope(x1),
    );
    let line = |a: Point3, b: Point3| SewEdge::Line { a, b };
    let ring = |ps: &[Point3]| -> Vec<SewEdge> {
        (0..ps.len())
            .map(|k| line(ps[k], ps[(k + 1) % ps.len()]))
            .collect()
    };
    let flat = |edges: Vec<SewEdge>| SewFace {
        loops: vec![edges],
        surface: SewSurface::Plane,
        probe: None,
    };
    let mid = 0.5 * (xs[1] + xs[2]);
    let fall = falls[1].slope(mid);
    let faces = [
        flat(vec![
            line(p(x0, front, 10.0), p(x1, front, 10.0)),
            line(p(x1, front, 10.0), p(x1, 0.0, 10.0)),
            near.reversed(),
            line(p(x0, 0.0, 10.0), p(x0, front, 10.0)),
        ]),
        SewFace {
            loops: vec![vec![
                near.clone(),
                line(p(x1, 0.0, 10.0), p(x1, back, z1)),
                far.reversed(),
                line(p(x0, back, z0), p(x0, 0.0, 10.0)),
            ]],
            surface: SewSurface::Ruled {
                a: near,
                b: far.clone(),
            },
            probe: Some((p(mid, 10.0, 10.0 - 10.0 * fall), Vec3::new(0.0, fall, 1.0))),
        },
        flat(ring(&[
            p(x1, front, 0.0),
            p(x1, back, 0.0),
            p(x1, back, z1),
            p(x1, 0.0, 10.0),
            p(x1, front, 10.0),
        ])),
        flat(ring(&[
            p(x0, front, 10.0),
            p(x0, 0.0, 10.0),
            p(x0, back, z0),
            p(x0, back, 0.0),
            p(x0, front, 0.0),
        ])),
        flat(ring(&[
            p(x0, front, 0.0),
            p(x1, front, 0.0),
            p(x1, front, 10.0),
            p(x0, front, 10.0),
        ])),
        flat(vec![
            line(p(x1, back, 0.0), p(x0, back, 0.0)),
            line(p(x0, back, 0.0), p(x0, back, z0)),
            far,
            line(p(x1, back, z1), p(x1, back, 0.0)),
        ]),
        flat(ring(&[
            p(x0, front, 0.0),
            p(x0, back, 0.0),
            p(x1, back, 0.0),
            p(x1, front, 0.0),
        ])),
    ];
    let doc = Document::default();
    let slab = sew(&faces, mm(1e-6), &PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let hole = cylinder(
        &up(Point3::new(0.0, -8.0, -1.0)),
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let b = boolean(
        &slab,
        &hole,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let rim = edges(&b, |q| {
        (scx_num::fmath::hypot(q.x, q.y + 8.0) - 5.0).abs() < 1e-7 && q.z > 9.0
    });
    assert_eq!(rim.len(), 1);
    (b, rim)
}

/// What a ball of 10.5 past the slab's thickness takes off the hole's rim there, the round cut
/// at the slab's own faces: its column height over the ring from the hole to the contact,
/// summed by midpoints over `n` steps of the ball's own angle and `2 n` round the hole.
fn off_the_slab(xs: [f64; 4], falls: [Fall; 3], n: u32) -> f64 {
    let (d, w) = (10.5_f64, 110.0_f64.sqrt());
    let (dq, da) = (
        scx_num::fmath::asin(w / d) / f64::from(n),
        core::f64::consts::PI / f64::from(n),
    );
    let mut sum = 0.0;
    for i in 0..n {
        let q = (f64::from(i) + 0.5) * dq;
        let rho = 5.0 + w - d * scx_num::fmath::sin(q);
        let round = 10.0 - d + d * scx_num::fmath::cos(q);
        let ring = rho * d * scx_num::fmath::cos(q) * dq * da;
        for j in 0..2 * n {
            let t = (f64::from(j) + 0.5) * da;
            let (x, y) = (
                rho * scx_num::fmath::cos(t),
                rho * scx_num::fmath::sin(t) - 8.0,
            );
            if x < xs[0] || x > xs[3] {
                continue;
            }
            let k = usize::from(x > xs[1]) + usize::from(x > xs[2]);
            let top = 10.0 - y.max(0.0) * falls[k].slope(x);
            sum += (top - round).max(0.0) * ring;
        }
    }
    sum
}

/// The hole's rim of a [`falling_slab`] rounded 10.5, whose contact circle, 15.49 about the
/// hole, crosses the line `y = 0` at `x = -13.27` and `13.27`.
fn falling_rim_round(
    xs: [f64; 4],
    falls: [Fall; 3],
    proofs: Proofs,
) -> Result<f64, scx_blend::InsertError> {
    let (b, rim) = falling_slab(xs, falls);
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = blend_with(
        &b,
        &[BlendAsk {
            edges: rim,
            size: Size::Radius(mm(10.5)),
            section: Section::Circle,
        }],
        &BlendOptions {
            edge_overflow: EdgeOverflow::KeepEdges,
            ..BlendOptions::default()
        },
        &mut cx,
    )?
    .done
    .body;
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{proofs:?}: {report:?}");
    assert!(report.list.is_empty(), "{proofs:?}: {:?}", report.list);
    Ok(vol(&b) - vol(&made))
}

/// No fall: the wall runs straight on from the flat.
const LEVEL: Fall = Fall {
    k: 0.0,
    from: 0.0,
    at: 0.0,
};

/// A fall from nothing at `from` to 0.4 at `to`, running smoothly out of [`LEVEL`].
fn growing(from: f64, to: f64) -> Fall {
    Fall {
        k: 0.4 / ((to - from) * (to - from)),
        from,
        at: 0.0,
    }
}

/// Row PF6114 (t2 1222mB): an edge smooth where the ball meets it and sharp at its middle. The
/// flat runs on into the wall over the edge's first span and folds past it, so a ball whose
/// contact crosses that span would roll on: not made, whether the edge's ends lie past the
/// contact, one of them short of it, or the whole edge (the middle's fold 0.1 rad there).
#[test]
fn a_rim_round_onto_a_wall_smooth_where_it_is_met_and_sharp_at_its_middle_is_a_roll_over() {
    for (what, xs) in [
        ("ends out", [-30.0, 14.0, 42.0, 70.0]),
        ("one end in", [-9.0, 14.0, 42.0, 70.0]),
        ("whole edge in", [-12.0, -4.0, 4.0, 12.0]),
    ] {
        let fall = growing(xs[1], xs[3]);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let e = falling_rim_round(xs, [LEVEL, fall, fall], proofs).unwrap_err();
            assert!(rolls_over(&e), "{what} {proofs:?}: {e:?}");
        }
    }
}

/// The controls: an edge sharp all along the part the ball reaches builds, cut at its crease,
/// Full clean and to the volume summed from the ball's own shape: folded alike all along or by
/// a fold that varies, its ends past the contact or the whole edge inside; and one whose smooth
/// span lies past the contact, folded by 3e-3 rad where that crosses it. The varying edge past
/// the contact has spans of 10, 10 and 20, so its net's speed jumps at a knot in the band.
#[test]
fn a_rim_round_over_an_edge_sharp_wherever_it_is_met_is_cut_at_its_crease() {
    let even = Fall { at: 0.3, ..LEVEL };
    let varying = Fall {
        k: 4e-5,
        from: -80.0,
        at: 0.0,
    };
    let late = growing(-20.0, 60.0);
    for (what, xs, falls) in [
        ("even, ends out", [-30.0, 0.0, 30.0, 60.0], [even; 3]),
        ("even, edge in", [-12.0, -4.0, 4.0, 12.0], [even; 3]),
        ("varying, ends out", [-20.0, -10.0, 0.0, 20.0], [varying; 3]),
        ("varying, edge in", [-12.0, -4.0, 4.0, 12.0], [varying; 3]),
        (
            "smooth past the contact",
            [-60.0, -20.0, 20.0, 60.0],
            [LEVEL, late, late],
        ),
    ] {
        let want = off_the_slab(xs, falls, 1500);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let took = falling_rim_round(xs, falls, proofs).unwrap();
            assert!(
                (took - want).abs() < 5e-3,
                "{what} {proofs:?}: {took} {want}"
            );
        }
    }
}

/// The same at 10.001 (row `PF5548`: the foot on the wall 0.001 under the bottom round the top's
/// half, refused until the wall taken whole was out before the cut), at 40 / 80 intervals and
/// 64 / 128 chords: removed 2405.330555 / 2405.354092, Richardson 2405.361937.
const TRUTH_10_001: f64 = 20_748.919_824;

/// The chamfer of the toilet's rim by `d`, and its Full check, under `proofs`.
fn chamfered(body: &(Brep, Vec<EdgeId>), d: f64, proofs: Proofs) -> (Brep, scx_check::Findings) {
    asked(body, d, proofs).unwrap_or_else(|e| panic!("{d} {proofs:?}: {e:?}"))
}

/// As [`chamfered`], or why it is refused.
fn asked(
    (b, rim): &(Brep, Vec<EdgeId>),
    d: f64,
    proofs: Proofs,
) -> Result<(Brep, scx_check::Findings), scx_blend::InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = blend_with(
        b,
        &[BlendAsk {
            edges: rim.clone(),
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        }],
        &BlendOptions::default(),
        &mut cx,
    )?
    .done
    .body;
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    Ok((made, report))
}

/// Where the chamfer leaves the wall 5e-6 to 2e-5 tall round the top's half (rows `PF5548` and
/// `PF7665`). A wall taller than the resolution stands, in two pieces beside the round's (11
/// faces); one no taller is none, and the chamfer ends on the bottom (9). Whichever way the body
/// lies, the whole chamfer, clean and at its volume (519 mm3 a millimetre from 10's truth):
/// 9.999985, 9.99999 and 9.99998 turned were refused, and before that 9.999985 came out with a
/// chamfer that folds.
#[test]
fn the_toilet_rim_chamfer_a_sliver_short_of_the_wall_is_built_hole_first() {
    a_sliver_short(&toilet_holed_first());
}

/// As [`the_toilet_rim_chamfer_a_sliver_short_of_the_wall_is_built_hole_first`], the round cut
/// first.
#[test]
fn the_toilet_rim_chamfer_a_sliver_short_of_the_wall_is_built_round_first() {
    a_sliver_short(&toilet());
}

fn a_sliver_short((b, rim): &(Brep, Vec<EdgeId>)) {
    let turn = Affine::rotation(
        Point3::ORIGIN,
        Vec3::new(1.0, 2.0, 3.0),
        37_f64.to_radians(),
    )
    .unwrap();
    for by in [vec![], vec![turn]] {
        let at = (moved(b, &by), rim.clone());
        for (d, faces) in [
            (9.99998, 11),
            (9.999_985, 11),
            (9.999_991, 9),
            (9.999_995, 9),
        ] {
            let (made, report) = chamfered(&at, d, Proofs::Sample);
            assert!(report.is_clean(), "{d}: {report:?}");
            assert_eq!(made.faces().count(), faces, "{d}");
            let (v, truth) = (vol(&made), 20_749.438_749 + 518.93 * (10.0 - d));
            assert!((v - truth).abs() < 1e-3, "{d}: {v} {truth}");
        }
        // the wall as tall as the resolution: either answer, or the refusal by its name
        match asked(&at, 9.99999, Proofs::Sample) {
            Ok((made, report)) => {
                assert!(report.is_clean(), "{report:?}");
                assert!((vol(&made) - 20_749.443_938).abs() < 1e-3);
            }
            Err(e) => assert!(
                matches!(e, scx_blend::InsertError::Unrolled { .. }),
                "{e:?}"
            ),
        }
    }
}

/// Row `PF5548`: the chamfer of the hole's rim at the wall's whole height, 10, and just to
/// either side of it. The round's radius and the wall's height are both 10, so on the round
/// the rim curves by `1/10` where it leaves the top, and there the chamfer's foot at 10 stands
/// still as the section turns: just short of 10 a sliver of the wall is left and the foot all
/// but stops on it; at 10 and past it the wall is gone and the chamfer ends on the bottom,
/// which its foot leaves the hole's old circle along tangentially. 10 was refused (naming 4.32
/// as the largest size under `Prove`), 9.999 came out with an edge that stops and a face that
/// folds, and 10.001 was refused.
///
/// Truth: the block less the round, the hole and the chamfer's wedge, integrated by sections
/// without the kernel (20 749.957 653 at 9.999, 20 749.438 749 at 10, Richardson over two
/// counts), 519 mm3 a millimetre. In both modes, whichever of the hole and the round was cut
/// first: no finding of the Full check, at the truth, and under `Sample` nothing undecided. Past 10 the wall and its circle are gone
/// (9 faces); short of it the sliver of the wall stands in two pieces (11).
#[test]
fn the_toilet_rim_chamfer_at_the_wall_height_is_built() {
    for (name, body) in [
        ("hole first", toilet_holed_first()),
        ("round first", toilet()),
    ] {
        for (d, truth, faces) in [
            (9.999, 20_749.957_653, 11),
            (10.0, 20_749.438_749, 9),
            (10.0001, 20_749.386_857, 9),
            (10.001, TRUTH_10_001, 9),
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let (made, report) = chamfered(&body, d, proofs);
                let at = format!("{name} {d} {proofs:?}");
                assert_eq!(report.class, Class::Solid, "{at}: {report:?}");
                assert!(report.list.is_empty(), "{at}: {:?}", report.list);
                // under `Prove` whether the chamfer's faces meet elsewhere than along their
                // shared edges is not decided beside the still foot, where the net's rate along
                // the rim is a ten-thousandth of the rim's; nothing else is left open
                let open = report.undecided.iter().filter(|u| {
                    proofs == Proofs::Sample
                        || !matches!(
                            u,
                            scx_check::Undecided::SsiRefused { .. }
                                | scx_check::Undecided::FacesCross { .. }
                        )
                });
                assert_eq!(open.count(), 0, "{at}: {:?}", report.undecided);
                let v = vol(&made);
                assert!((v - truth).abs() < 1e-3, "{at}: {v} {truth}");
                assert_eq!(made.faces().count(), faces, "{at}");
            }
        }
    }
}

/// The same chamfer at 10 and just past it (row `PF5548`, t2 1228K), the body where it is,
/// turned and moved off: at 10 the foot stands still where the round leaves the top, and past it
/// the row the face ends at, on the floor, is the one that stands still while the foot below it
/// goes back. Each builds clean at its truth wherever it lies, and is the same body, to the bit,
/// read back from its record. The chamfer on the round is stored over the part of its section
/// above the floor, `1 - 10 / d` of the way from the foot, and turned back over the whole of it
/// has the foot below the floor again.
#[test]
fn the_toilet_rim_chamfer_at_the_wall_height_lies_anywhere_and_reads_back() {
    let turn = Affine::rotation(
        Point3::ORIGIN,
        Vec3::new(1.0, 2.0, 3.0),
        37_f64.to_radians(),
    )
    .unwrap();
    let off = Affine::translation(Vec3::new(2_000.0, 0.0, 0.0));
    for (first, (b, rim)) in [("hole", toilet_holed_first()), ("round", toilet())] {
        for (name, by) in [("turned", vec![turn]), ("moved off", vec![off])] {
            let at = (moved(&b, &by), rim.clone());
            for (d, truth) in [
                (10.0, 20_749.438_749),
                (10.0001, 20_749.386_857),
                (10.001, TRUTH_10_001),
            ] {
                let what = format!("{first} first, {name}, {d}");
                let (made, report) = chamfered(&at, d, Proofs::Sample);
                assert!(report.is_clean(), "{what}: {report:?}");
                assert_eq!(report.class, Class::Solid, "{what}");
                let v = vol(&made);
                assert!((v - truth).abs() < 1e-3, "{what}: {v} {truth}");
                let record = scx_record::encode(&made).unwrap();
                let read = scx_record::decode(
                    &record,
                    &Document::default(),
                    scx_record::Limits::default(),
                )
                .unwrap();
                assert_eq!(scx_record::encode(&read).unwrap(), record, "{what}");
                let cut: Vec<_> = held_faces(&read)
                    .into_iter()
                    .filter_map(|(s, b)| b.across().map(|a| (s, b, a)))
                    .collect();
                assert_eq!(cut.is_empty(), d == 10.0, "{what}");
                for (s, b, a) in cut {
                    // the foot is at either end of the section's parameter
                    let short = a.min().max(1.0 - a.max());
                    assert!((short - (1.0 - 10.0 / d)).abs() < 1e-8, "{what}: {a:?}");
                    let n = b.net().domain();
                    let whole = b.base().net().domain().y_interval();
                    let whole = if b.flip()[1] {
                        scx_num::extent1d::Extent1d::new(-whole.max(), -whole.min()).unwrap()
                    } else {
                        whole
                    };
                    let back = scx_surface::extend(&s, n.with_y_interval(whole)).unwrap();
                    let Surface::Procedural(p) = &back.surface else {
                        panic!("{what}: {:?}", back.surface);
                    };
                    assert_eq!(p.net().domain().y_interval(), whole, "{what}");
                }
            }
        }
    }
}

/// The chamfer at the wall's height and just past it cut across where it still stands
/// (row `PF5548`, t2 1228K): the body is parted by the plane through the round's tangent line and
/// the hole's axis, `x = 10`, which passes the two joints of the chamfer's faces where the foot's
/// rate is nothing, and beside them, at `x = 9`, through the face on the round. Each half is
/// clean, and the two halves hold the whole.
#[test]
fn the_toilet_rim_chamfer_at_the_wall_height_is_cut_at_its_joints() {
    let body = toilet_holed_first();
    for d in [10.0, 10.0001] {
        let (made, _) = chamfered(&body, d, Proofs::Sample);
        let whole = vol(&made);
        for x in [10.0, 9.0] {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(Proofs::Sample);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let knife = block(
                &up(Point3::new(x, -10.0, -10.0)),
                [mm(70.0), mm(70.0), mm(30.0)],
                &mut cx,
            )
            .unwrap()
            .body;
            let mut sum = 0.0;
            for op in [BooleanOp::Subtract, BooleanOp::Intersect] {
                let half = boolean(&made, &knife, op, &mut cx)
                    .unwrap_or_else(|e| panic!("{d} {x} {op:?}: {e:?}"))
                    .body;
                let report = scx_check::check(&half, &mut cx, Scope::Full).unwrap();
                assert_eq!(report.class, Class::Solid, "{d} {x} {op:?}");
                assert!(report.list.is_empty(), "{d} {x} {op:?}: {:?}", report.list);
                sum += vol(&half);
            }
            assert!((sum - whole).abs() < 1e-3, "{d} {x}: {sum} {whole}");
        }
    }
}

/// Rows `PF1992`, `PF5548`: which curve the rim's chamfer runs on turns at 4.330127, the rim's
/// least radius of curvature (at `(5, 25, 8.660)`; it varies along the rim): its edge's below, the
/// one its two faces meet in from there on. The solid is right on either side: 1 % and
/// 0.001 mm away from it, it is at the volume integrated apart from the kernel (each foot along
/// its face's section in the plane square to the rim, by Gauss-Legendre over 48 and 96 stations,
/// equal to the last digit given), to 1e-5.
#[test]
fn the_toilet_rim_chamfer_is_right_on_either_side_of_the_rims_radius_of_curvature() {
    let (b, rim) = toilet();
    for (d, removed, on_meeting) in [
        (4.286_8, 359.676_546_15, false),
        (4.329, 367.512_725_47, false),
        (4.331, 367.886_512_35, true),
        (4.373_4, 375.862_115_94, true),
    ] {
        let size = Size::Chamfer(Chamfer::Equal(mm(d)));
        let t = scx_blend::trace(
            &b,
            &scx_blend::Chain::new(&b, &rim).unwrap(),
            &size,
            Section::Chord,
            mm(1e-6),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(
            t.runs().iter().any(|r| r.rim().is_some()),
            on_meeting,
            "{d}"
        );
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let ask = BlendAsk {
                edges: rim.clone(),
                size: size.clone(),
                section: Section::Chord,
            };
            let made = blend_with(&b, &[ask], &BlendOptions::default(), &mut cx)
                .unwrap_or_else(|e| panic!("{d} {proofs:?}: {e:?}"))
                .done
                .body;
            let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
            assert!(report.is_clean(), "{d} {proofs:?}: {:?}", report.list);
            let off = vol(&b) - vol(&made) - removed;
            println!("{d} {proofs:?}: {off:e} off");
            assert!(off.abs() < 1e-5, "{d} {proofs:?}: {off}");
        }
    }
}

/// Row `PF5548`: every run of the rim's chamfer that is held from the curve the hole and the round
/// meet in, or runs on along it past a joint, says that the curve is measured and not bounded
/// (`Owed::RimBetween`), whichever debt its faces come to name. 8 is past the rim's own radius of
/// curvature, 4.33 where it is tightest; a chamfer short of that keeps its edge's curve and says
/// nothing.
#[test]
fn the_rims_runs_say_their_spine_is_measured() {
    let (b, rim) = toilet();
    let traced = |d: f64| {
        scx_blend::trace(
            &b,
            &scx_blend::Chain::new(&b, &rim).unwrap(),
            &Size::Chamfer(Chamfer::Equal(mm(d))),
            Section::Chord,
            mm(1e-6),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    assert!(traced(1.0).runs().iter().all(|r| r.rim().is_none()));
    let t = traced(8.0);
    let marks: Vec<_> = t.runs().iter().map(scx_blend::Run::rim).collect();
    let over_round = b.faces().find(
        |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 10.0).abs() < 1e-9),
    );
    let over_round = over_round.unwrap().id();
    let mut on_round = t.runs().iter().filter(|r| r.faces().contains(&over_round));
    assert!(
        on_round.all(|r| r.rim() == Some(Owed::RimBetween)),
        "{marks:?}"
    );
    assert!(marks.contains(&Some(Owed::RimBetween)), "{marks:?}");
}

/// Row `PF1992`: the rim's half on either side of its plane of symmetry `y = 25`, its arc on the
/// round in three pieces, chamfered 4.4. Only the piece that ends at the plane bends more tightly
/// than that, at the plane (4.33); the other two (4.47 and up) keep their edges' curve. The three
/// pieces are one face on one net, whichever end its march starts from, and both its rails say that
/// the net's spine is measured (`Owed::RimBetween`). The plane is square to the rim, so each half
/// loses half of the 380.91581606 the whole rim's chamfer takes off, integrated as in
/// [`the_toilet_rim_chamfer_is_right_on_either_side_of_the_rims_radius_of_curvature`].
#[test]
fn a_rim_held_from_its_faces_meeting_on_one_piece_says_so_on_both_rails() {
    let (whole, _) = toilet();
    let on_rim =
        |q: Point3| (scx_num::fmath::hypot(q.x - 10.0, q.y - 25.0) - 5.0).abs() < 1e-7 && q.z > 1.0;
    for op in [BooleanOp::Subtract, BooleanOp::Intersect] {
        let doc = Document::default();
        let knife = block(
            &up(Point3::new(-10.0, 25.0, -10.0)),
            [mm(70.0), mm(70.0), mm(30.0)],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let half = boolean(&whole, &knife, op, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let arc = edges(&half, |q| on_rim(q) && q.x < 10.0 + 1e-7);
        assert_eq!(arc.len(), 1, "{op:?}");
        let Some(EdgeShape::Curve { interval, .. }) = half.edge(arc[0]).map(scx_brep::Edge::shape)
        else {
            panic!("{op:?}: the rim on the round is not a curve");
        };
        let at = |k: f64| interval.min() + (interval.max() - interval.min()) * k / 3.0;
        // the piece the first cut leaves in place is cut again, or the one it adds
        for again in [false, true] {
            let what = format!("{op:?} {again}");
            let mut draft = half.edit();
            if again {
                let (_, rest) = draft.split_edge(arc[0], at(1.0)).unwrap();
                draft.split_edge(rest, at(2.0)).unwrap();
            } else {
                draft.split_edge(arc[0], at(2.0)).unwrap();
                draft.split_edge(arc[0], at(1.0)).unwrap();
            }
            let body = draft.finish(&doc).unwrap().0;
            let rim = edges(&body, on_rim);
            let pieces = edges(&body, |q| on_rim(q) && q.x < 10.0 + 1e-7);
            assert_eq!(pieces.len(), 3, "{what}");
            let own = |e: EdgeId| {
                let size = Size::Chamfer(Chamfer::Equal(mm(4.4)));
                let chain = scx_blend::Chain::new(&body, &[e]).unwrap();
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                scx_blend::trace(
                    &body,
                    &chain,
                    &size,
                    Section::Chord,
                    mm(1e-6),
                    &mut budget,
                    &stop,
                )
                .unwrap()
                .runs()[0]
                    .rim()
                    .is_some()
            };
            assert_eq!(pieces.iter().filter(|e| own(**e)).count(), 1, "{what}");
            let made = chamfered(&(body.clone(), rim), 4.4, Proofs::Sample).0;
            // the pieces' faces are merged into one over the net: what its two rails record
            let rails: Vec<Vec<Owed>> = made
                .edges()
                .filter(|e| {
                    let [a, b] = e.ends().map(|v| made.vertex(v).unwrap().point());
                    let band =
                        |f| matches!(made.face(f).unwrap().surface(), Surface::Procedural(_));
                    e.fins().any(|x| band(x.face)) && a.x.min(b.x) < 9.0 && (a.y - b.y).abs() > 4.0
                })
                .map(|e| {
                    let uses = e.uses().filter_map(scx_brep::Use::bound);
                    let kept = e.accuracy().into_iter().chain(uses);
                    kept.flat_map(|r| r.basis.debts().sampled().collect::<Vec<_>>())
                        .collect()
                })
                .collect();
            println!("{what}: {rails:?}");
            assert_eq!(rails.len(), 2, "{what}");
            assert!(
                rails.iter().all(|d| d.contains(&Owed::RimBetween)),
                "{what}: {rails:?}"
            );
            let off = vol(&body) - vol(&made) - 380.915_816_06 / 2.0;
            assert!(off.abs() < 1e-5, "{what}: {off}");
        }
    }
}
