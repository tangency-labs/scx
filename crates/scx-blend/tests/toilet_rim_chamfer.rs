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

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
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
/// The two pieces on the top plane (one face),
/// held by the pin's law, are built and met as their net, which keeps its closed form, the 45
/// degree cone about the hole's axis (rows `PF4993`, `PF5146`, the pin's `keep_circle_chord`).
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
    // the two pieces on the top plane are built on one net and are one face, which keeps the
    // cone as its definition whole: from the circle r 13 on the top, `y` from 12 to 38 where
    // it meets the round at `x = 10`
    let kept = cones(&made, &cx);
    assert!(kept.len() == 1 && kept[0].2, "{kept:?}");
    let (lo, hi) = (kept[0].0.min(), kept[0].0.max());
    assert!(
        (lo.y - 12.0).abs() < 1e-4 && (hi.y - 38.0).abs() < 1e-4 && (hi.x - 23.0).abs() < 1e-4,
        "{kept:?}"
    );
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
                owed: scx_num::cert::Owed::ChamferAlong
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
/// At exactly 10 the wall's rail on the plane lies on the bottom circle and leaves it tangent
/// under the round (the split refuses that contact as undecided: a later row).
#[test]
fn the_toilet_rim_chamfer_of_10_2_past_the_wall_height_is_built() {
    past_the_foot(10.2, 20_645.426_405, 9);
}

/// Row `PF5366`: a chamfer of 10.6, past 10*pi/3 = 10.472 where the foot on the round reaches
/// the round's bottom edge `(0, 25, 0)` and the hole breaks out: refused, naming the face the
/// rails run off (the hole's wall, a cylinder r 5), not "the edge is not a line".
#[test]
fn the_toilet_rim_chamfer_past_the_break_out_names_the_wall() {
    let got = rim_chamfer(10.6);
    let Err(scx_blend::InsertError::Unrolled {
        why: scx_blend::RollWhy::RunsOff { face, .. },
        ..
    }) = got
    else {
        panic!("{got:?}");
    };
    let (b, _) = toilet();
    let Some(Surface::Cylinder(c)) = b.face(face).map(scx_brep::Face::surface) else {
        panic!("{face:?}");
    };
    assert!((c.radius().mm() - 5.0).abs() < 1e-9, "{c:?}");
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
    assert_eq!(made.faces().count(), 10);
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
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Refused, "{e:?}");
}

/// The toilet as the case lab builds it (`hole_rim_over_round`): the hole cut before the
/// block's top-left edge is rounded, and the hole's top rim (three edges).
fn toilet_holed_first() -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let b = block(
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
    let holed = boolean(&b, &hole, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let top_edge = edges(&holed, |q| q.x.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
    assert_eq!(top_edge.len(), 1);
    let (rounded, _) = blended(
        &holed,
        &[BlendAsk {
            edges: top_edge,
            size: Size::Radius(mm(10.0)),
            section: Section::Circle,
        }],
    );
    let rim = edges(&rounded, |q| (off_axis(q) - 5.0).abs() < 1e-7 && q.z > 1.0);
    (rounded, rim)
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
        for proofs in [scx_num::cert::Proofs::Prove, scx_num::cert::Proofs::Sample] {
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
    for proofs in [scx_num::cert::Proofs::Prove, scx_num::cert::Proofs::Sample] {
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
