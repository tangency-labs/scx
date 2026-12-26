// Written for solidcorex. Apache-2.0.
//! A round pocket debossed into a cylinder by the exact wrap, its floor chamfered as deep as
//! the pocket (row PF6410, SolidCraft #29753's sleeve before its band is cut).
//!
//! The cylinder has radius 30 and height 2. The pocket is a circle of radius 0.36 about
//! (0, 1), sunk 0.2 with radial walls; its floor's edge gets an equal chamfer of 0.2 with a
//! chord section.
//!
//! Truth (ruling D59: the size is held from the edge, along each face in the plane square to
//! the edge): the floor's edge lies on the cylinder of radius 29.8, so the plane square to it
//! at any point holds the radial line there, which is the wall's own ruling. The wall's section
//! is that ruling, 0.2 long from the edge to the rim, so the foot 0.2 up the wall is on the rim
//! all the way round and the wall is used up: no strip is left. The floor's foot is where the
//! plane's section of the floor, a cylinder of radius 29.8, has run 0.2 from the edge, measured
//! along it (0.2 straight gives 0.044416201611). The pocket's volume, 0.0444162217196, is the
//! divergence theorem's integral over the rim's patch, the ruled chamfer and the floor (Fourier
//! derivatives round the outline, Gauss-Legendre along the chords; 32 x 8 and 128 x 16 agree to
//! 2e-15). A chamfer 0.2 off both faces instead (its spine at radius 30) would stop up to
//! 6.67e-4 short of the rim at the sides and leave a strip there, 0.044571833959.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic
)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Scope, check};
use scx_mass::{MassSpec, RelAccuracy, face_area, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_plastic::emboss::{CylinderEmboss, emboss_cylinder};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::cylinder;

const R: f64 = 30.0;
const DEPTH: f64 = 0.2;
const RADIUS: f64 = 0.36;
const HEIGHT: f64 = 2.0;
/// The chamfered pocket's volume (module doc).
const POCKET: f64 = 0.044_416_221_719_623;

/// A document at the resolution `res`, in mm.
fn doc(res: f64) -> Document {
    Document::with_resolution(Resolution::new(Length::from_mm(res)).unwrap())
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn with_cx<T>(res: f64, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc(res);
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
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

/// How far the kernel's own claims let the volume of `out` lie from that of its exact faces:
/// each face the blend made (one `body` lacks) off by its claimed distance over its area.
fn claimed_off(out: &Brep, body: &Brep) -> f64 {
    let zone = out.resolution().zone().mm();
    out.faces()
        .filter(|f| body.face(f.id()).is_none())
        .map(|f| {
            let claim = f.accuracy().map_or(zone, |a| a.length().mm().max(zone));
            let (mut s, mut b, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
            let accuracy = RelAccuracy::new(1e-11).unwrap();
            claim * face_area(f, accuracy, &mut s, &mut b, &stop).unwrap().value
        })
        .sum()
}

/// The cylinder with the pocket sunk into it, its outline split at `a` and the point across.
fn pocket(a: [f64; 2], res: f64) -> Brep {
    let base = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(R),
        Length::from_mm(HEIGHT),
        &doc(res),
    )
    .unwrap()
    .body;
    let c = Point2::new(0.0, 0.5 * HEIGHT);
    let at = |s: f64| Point2::new(c.x + s * RADIUS * a[0], c.y + s * RADIUS * a[1]);
    let segs = vec![
        Segment::arc(c, at(1.0), at(-1.0), Sense::Forward),
        Segment::arc(c, at(-1.0), at(1.0), Sense::Forward),
    ];
    let region = Region::new(segs, vec![], doc(res).resolution()).unwrap();
    let e = CylinderEmboss {
        regions: &[region],
        plane: frame([0.0, R, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]),
        at: None,
        depth: -DEPTH,
    };
    with_cx(res, |cx| emboss_cylinder(&base, &e, cx))
        .unwrap()
        .body
        .body()
        .clone()
}

/// The floor's edges: every point at radius `R - DEPTH`, on the pocket's side.
fn floor_edges(b: &Brep) -> Vec<scx_brep::EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|k| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 8.0;
                let q = curve.point(t);
                ((q.x * q.x + q.y * q.y).sqrt() - (R - DEPTH)).abs() < 1e-5 && q.y > 0.0
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The area of the chamfer's nets: the chord between the feet (the rim's point and the floor's
/// foot 0.2 along the floor) times the edge's speed, once round, from the primitives alone.
const NETS: f64 = 0.638_18;

/// The pocket split at `a`, chamfered as deep as it is: no wall left (the cylinder's three
/// faces, the floor and a chamfer for each half of its edge), no finding of the Full check, and
/// the exact volume removed. The chamfer is a traced net, each point of it within the accuracy
/// asked of the exact surface, so the volume is owed to that accuracy times the nets' area
/// ([`NETS`]). The miss is the trace's alone where it falls with the accuracy: at 1e-6 it is
/// at most a quarter of the one at 1e-5 (between two near accuracies the trace may take the
/// same knots and miss alike).
fn uses_the_wall_up(a: [f64; 2]) {
    // the mass's own accuracy, 1e-12 of the whole cylinder
    let mass = 1e-12 * PI * R * R * HEIGHT;
    let misses = [1e-5, 5e-6, 1e-6, 2e-7].map(|res| {
        let miss = (removed(a, res) - POCKET).abs();
        assert!(miss <= res * NETS + mass, "{a:?} to {res}: off {miss:e}");
        miss
    });
    assert!(
        misses[2] <= 0.25 * misses[0] + mass,
        "{a:?}: the misses do not fall: {misses:?}"
    );
}

/// The volume the chamfered pocket split at `a` takes at the resolution `res`, its faces
/// and the Full check held.
fn removed(a: [f64; 2], res: f64) -> f64 {
    let pocket = pocket(a, res);
    let edges = floor_edges(&pocket);
    assert_eq!(edges.len(), 2, "{a:?}");
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(DEPTH))),
        section: Section::Chord,
    };
    let body = with_cx(res, |cx| blend(&pocket, &[ask], cx))
        .unwrap()
        .done
        .body
        .clone();
    let found = with_cx(res, |cx| check(&body, cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{a:?}: {:?}", found.list);
    assert_eq!(body.faces().len(), 6, "{a:?}");
    PI * R * R * HEIGHT - volume(&body)
}

/// PF6410: the outline split at the pocket's sides.
#[test]
fn a_round_pocket_split_at_its_sides_chamfered_as_deep_as_it_is_loses_its_wall() {
    uses_the_wall_up([1.0, 0.0]);
}

/// PF6410: the outline split at the pocket's top and bottom.
#[test]
fn a_round_pocket_split_at_its_top_chamfered_as_deep_as_it_is_loses_its_wall() {
    uses_the_wall_up([0.0, 1.0]);
}

/// Row PF1992: the same chamfer at finer resolutions, both splits. The rail on the wall lies on
/// the rim all the way round, its feet a rounding error either side of it, so whether the wall
/// is used up may not depend on them: each builds six faces, a clean body, and a volume off
/// by no more than its faces' claimed distances.
#[test]
fn a_round_pocket_chamfered_as_deep_as_it_is_loses_its_wall_at_every_resolution() {
    let whole = PI * R * R * HEIGHT;
    let mut failed = Vec::new();
    for a in [[0.0, 1.0], [1.0, 0.0]] {
        for res in [1e-5, 5e-6, 2e-6, 1e-6] {
            let pocket = pocket(a, res);
            let ask = BlendAsk {
                edges: floor_edges(&pocket),
                size: Size::Chamfer(Chamfer::Equal(Length::from_mm(DEPTH))),
                section: Section::Chord,
            };
            let body = match with_cx(res, |cx| blend(&pocket, &[ask], cx)) {
                Ok(b) => b.done.body.clone(),
                Err(e) => {
                    failed.push(format!("{a:?} at {res:e}: {e:?}"));
                    continue;
                }
            };
            let found = with_cx(res, |cx| check(&body, cx, Scope::Full)).unwrap();
            let miss = whole - volume(&body) - POCKET;
            let fit = claimed_off(&body, &pocket) + 1e-12 * whole;
            let faces = body.faces().len();
            if faces != 6 || !found.list.is_empty() || miss.abs() > fit {
                let list = &found.list;
                failed.push(format!(
                    "{a:?} at {res:e}: {faces} faces, off {miss:e} of {fit:e}, {list:?}"
                ));
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// PF6410: a chamfer 5e-4 short of the pocket's depth leaves a wall all round. Held 0.1995 up
/// the wall's ruling the strip is 5e-4 high at every point, 1.130973e-3 in area (the rim's
/// length round the outline times that). It is lower than one span's loose bound, not than the
/// rail's own error, so it stays, one strip to each half of the outline. The pocket's volume
/// under it is the module doc's by another integral, the wedge's section in the plane square to
/// the edge swept round the outline (Runge-Kutta along the floor), which gives the chamfer as
/// deep as the pocket's own 0.0444162217197 too.
#[test]
fn a_chamfer_just_short_of_a_round_pockets_depth_keeps_the_wall_all_round() {
    const SHORT: f64 = 0.1995;
    const POCKET_SHORT: f64 = 0.044_578_961_060;
    const STRIP: f64 = 1.130_973_355e-3;
    let res = Resolution::default().zone().mm();
    let pocket = pocket([1.0, 0.0], res);
    let ask = BlendAsk {
        edges: floor_edges(&pocket),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(SHORT))),
        section: Section::Chord,
    };
    let body = with_cx(res, |cx| blend(&pocket, &[ask], cx))
        .unwrap()
        .done
        .body
        .clone();
    let found = with_cx(res, |cx| check(&body, cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
    let whole = PI * R * R * HEIGHT;
    let miss = (whole - volume(&body) - POCKET_SHORT).abs();
    assert!(miss <= res * NETS + 1e-12 * whole, "off {miss:e}");
    let acc = RelAccuracy::new(1e-9).unwrap();
    let strip: f64 = body
        .faces()
        .map(|f| {
            let (mut s, mut b) = (Scratch::new(), Budget::unlimited());
            face_area(f, acc, &mut s, &mut b, &Stop::new())
                .unwrap()
                .value
        })
        .filter(|a| *a < 0.01)
        .sum();
    // the rail stands within the blend's tolerance, 5e-6, of its place all along the outline
    assert!(
        (strip - STRIP).abs() <= 5e-6 * 2.0 * PI * RADIUS,
        "strip {strip}"
    );
    assert_eq!(body.faces().len(), 8);
}
