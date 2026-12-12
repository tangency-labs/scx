// Written for solidcorex. Apache-2.0.
//! An equal chamfer of a rim a modelled thread's groove crosses (row `PF2588`, SolidCraft's
//! solidcore after the pin, tangency-labs/solidcraft#12993): the blend refuses it (the flat
//! face narrows to a point where the groove's curves leave the crest's arc, row `BL10`), so it
//! is the cut by the chamfer's cone, the countersink of the bore (or the shaft's chamfer) as it
//! was before it was threaded.
//!
//! The truth each test holds the cut to is the other order of the two cuts, which commute: the
//! plain bore (or rod) chamfered by the blend, in closed form, then threaded. Every result is
//! held to the full check (`scx_check`), and a chamfer whose cone would cut more than the ring it takes
//! off the bore is refused, the body untouched.
//!
//! The fixtures are the pin's: `threaded_rod` (`solidcore-ops` `blend/rim_cone.rs`), an M12 x
//! 1.75 groove screw-swept through a rod of radius 6, 2P long, and the same groove turned
//! inwards through a bore of the thread's minor radius in a block.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, InsertError, RimConeError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_make::{Screw, ScrewAxis, screw};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const PITCH: f64 = 1.75;

/// M12's internal minor radius, D1 / 2 = (12 - 1.082532 P) / 2: the bore's crest.
const MINOR: f64 = 5.052_784_714_610_770_5;

/// The rod's height and the block's: two pitches, the groove through both rims.
const HEIGHT: f64 = 2.0 * PITCH;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn doc() -> Document {
    Document::default()
}

fn upright(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

/// A 60-degree groove, its flat P/4 wide at radius `root`, its flanks out (or in) to `out`
/// past the crest, screw-swept 3.5 turns about the z axis from z = -P: through both rims of a
/// part 2P high (the pin's `threaded_rod` groove).
fn groove(root: f64, out: f64) -> Brep {
    let doc = doc();
    let flank = (out - root).abs() * (1.0 / 3.0_f64.sqrt()); // tan 30 degrees
    let (low, high) = (-PITCH - PITCH / 8.0, -PITCH + PITCH / 8.0);
    let c = [
        [root, low],
        [out, low - flank],
        [out, high + flank],
        [root, high],
    ];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // the meridian half plane: the region's x is the radius (world x), its y world z
    let plane = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let axis = ScrewAxis {
        origin: Point3::ORIGIN,
        direction: Vec3::Z,
    };
    let motion = Screw {
        pitch: PITCH,
        turns: 3.5,
        law: vec![],
    };
    screw(&region, &plane, axis, &motion, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The groove that threads a rod of radius 6 (its root at the minor radius).
fn rod_groove() -> Brep {
    groove(MINOR, 6.0875)
}

/// The groove that threads a bore of the minor radius (its root at 6).
fn bore_groove() -> Brep {
    groove(6.0, MINOR - 0.1)
}

/// The rod of radius 6, 2P high.
fn plain_rod() -> Brep {
    made::cylinder(&upright([0.0; 3]), mm(6.0), mm(HEIGHT), &doc())
        .unwrap()
        .body
}

/// A block 30 x 30 x 2P with a bore of the minor radius through it, its sides `half` from
/// the axis.
fn plain_block(half: f64) -> Brep {
    let doc = doc();
    let block = made::block(
        &upright([-half, -half, 0.0]),
        [mm(2.0 * half), mm(2.0 * half), mm(HEIGHT)],
        &doc,
    )
    .unwrap()
    .body;
    let drill = made::cylinder(
        &upright([0.0, 0.0, -1.0]),
        mm(MINOR),
        mm(HEIGHT + 2.0),
        &doc,
    )
    .unwrap()
    .body;
    cut(&block, &drill)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The arc of the circle of `radius` about the z axis at height `z`, on the top or bottom rim:
/// the crest's arc (the whole circle on a plain part).
fn crest(b: &Brep, radius: f64, z: f64) -> EdgeId {
    let arcs: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } = e.shape()
            else {
                return false;
            };
            (c.radius().mm() - radius).abs() < 1e-9 && (c.frame().origin().z - z).abs() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(arcs.len(), 1, "the crest's arcs at z = {z}: {arcs:?}");
    arcs[0]
}

fn chamfer(b: &Brep, edges: Vec<EdgeId>, d: f64) -> Result<scx_blend::Blended, InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    blend(b, &[ask], &mut PlainCx::new().cx(&doc()))
}

/// The body passes the full check: no finding and no pair undecided (the thread's flanks
/// against the chamfer's cone decided in closed form, row `PF2616`).
fn whole(b: &Brep, what: &str) {
    let doc = doc();
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{what}: {:?} undecided {:?}",
        found.list,
        found.undecided
    );
}

/// The cone faces of `b`.
fn cones(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Cone(_)))
        .count()
}

/// The chamfer of the threaded rod's top rim, d, is the plain rod's chamfer (the blend's, in
/// closed form `pi d^2 (6 - d/3)` off it) then threaded: the two cuts commute. Its cone faces
/// are the blend's made faces, each named by the crest's arc picked.
#[test]
fn a_threaded_rods_rim_chamfer_is_the_plain_rods_chamfer_threaded() {
    let threaded = cut(&plain_rod(), &rod_groove());
    for d in [0.3, 0.6] {
        let picked = crest(&threaded, 6.0, HEIGHT);
        let made = chamfer(&threaded, vec![picked], d).unwrap();
        let got = &made.done.body;
        whole(got, &format!("d {d}"));
        assert!(!made.made.is_empty(), "d {d}: no face made");
        for m in &made.made {
            assert_eq!(m.edge(), picked, "d {d}");
            assert!(matches!(
                got.face(m.face()).unwrap().surface(),
                Surface::Cone(_)
            ));
        }
        // the truth: the plain rod chamfered by the blend, then threaded
        let plain = plain_rod();
        let rim = crest(&plain, 6.0, HEIGHT);
        let chamfered = chamfer(&plain, vec![rim], d).unwrap().done.body;
        let ring = core::f64::consts::PI * d * d * (6.0 - d / 3.0);
        assert!(
            (vol(&plain) - vol(&chamfered) - ring).abs() < 1e-9 * ring,
            "d {d}: the plain chamfer"
        );
        let truth = cut(&chamfered, &rod_groove());
        let (v, t) = (vol(got), vol(&truth));
        assert!((v - t).abs() < 1e-9 * t, "d {d}: {v} against {t}");
        // some material, no more than the ring
        let taken = vol(&threaded) - v;
        assert!(
            taken > 0.0 && taken <= ring * (1.0 + 1e-9),
            "d {d}: took {taken} of {ring}"
        );
        assert_eq!(cones(got), cones(&truth), "d {d}: the cone faces");
    }
}

/// The same on a tapped bore in a block (#12993's countersink): the bore's rim chamfered after
/// its thread is the plain bore's chamfer (`pi d^2 (r + d/3)` off it) threaded.
#[test]
fn a_tapped_bores_rim_chamfer_is_the_plain_bores_countersink_threaded() {
    let threaded = cut(&plain_block(15.0), &bore_groove());
    let d = 0.5;
    let picked = crest(&threaded, MINOR, HEIGHT);
    let made = chamfer(&threaded, vec![picked], d).unwrap();
    let got = &made.done.body;
    whole(got, "bore");
    let plain = plain_block(15.0);
    let rim = crest(&plain, MINOR, HEIGHT);
    let chamfered = chamfer(&plain, vec![rim], d).unwrap().done.body;
    let ring = core::f64::consts::PI * d * d * (MINOR + d / 3.0);
    assert!((vol(&plain) - vol(&chamfered) - ring).abs() < 1e-9 * ring);
    let truth = cut(&chamfered, &bore_groove());
    let (v, t) = (vol(got), vol(&truth));
    assert!((v - t).abs() < 1e-9 * t, "{v} against {t}");
    assert_eq!(cones(got), cones(&truth));
}

/// A tapped bore's chamfer too large for the top face (its foot past the block's sides) is
/// refused, the block untouched: the cone would cut through the sides, so the material within
/// it is not the ring alone (SolidCraft's
/// `a_threaded_rims_chamfer_that_runs_off_the_top_face_is_refused`).
#[test]
fn a_threaded_rims_chamfer_that_runs_off_the_top_face_is_refused() {
    let threaded = cut(&plain_block(8.0), &bore_groove());
    let picked = crest(&threaded, MINOR, HEIGHT);
    let err = chamfer(&threaded, vec![picked], 3.2).unwrap_err();
    assert!(
        matches!(
            err,
            InsertError::RimCone {
                cause: RimConeError::RunsIntoMaterial { .. },
                ..
            }
        ),
        "{err}"
    );
    assert!(
        err.to_string()
            .contains("runs off a face into the material")
    );
}

/// A rim's edge picked twice is one pick (07 §12 rule 5, row `PF3132`): it builds as picked
/// once. The pin refuses the repeat (`a_threaded_rims_edge_picked_twice_is_refused`); scx
/// differs on purpose (docs/12 `edge-picked-twice-refused`).
#[test]
fn a_threaded_rims_edge_picked_twice_is_one_pick() {
    let threaded = cut(&plain_rod(), &rod_groove());
    let picked = crest(&threaded, 6.0, HEIGHT);
    let twice = chamfer(&threaded, vec![picked, picked], 0.3).unwrap();
    let once = chamfer(&threaded, vec![picked], 0.3).unwrap();
    assert_eq!(
        twice.done.body.faces().count(),
        once.done.body.faces().count()
    );
    assert_eq!(twice.done.report.warnings, once.done.report.warnings);
    assert_eq!(vol(&twice.done.body), vol(&once.done.body));
}

/// A plain rod's rim and a plain bore's are each one whole circle that no thread crosses: no
/// cone, the blend's own chamfer (its exact ring, as before the row).
#[test]
fn a_plain_rim_is_the_blends_own_chamfer() {
    let plain = plain_rod();
    let rim = crest(&plain, 6.0, HEIGHT);
    let made = chamfer(&plain, vec![rim], 0.5).unwrap();
    assert!(made.made.iter().all(|m| m.blend().rolled().is_some()));
    let ring = core::f64::consts::PI * 0.25 * (6.0 - 0.5 / 3.0);
    assert!((vol(&plain) - vol(&made.done.body) - ring).abs() < 1e-9 * ring);
}

/// The edges of the rim on the flat face at height `z`: its one loop.
fn rim(b: &Brep, z: f64) -> Vec<EdgeId> {
    let face = b
        .faces()
        .find(
            |f| matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - z).abs() < 1e-9),
        )
        .unwrap();
    let edges: Vec<EdgeId> = face
        .loops()
        .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .collect();
    assert!(edges.len() > 1, "a threaded rim is a chain: {edges:?}");
    edges
}

/// Whichever edge of the threaded rod's top rim is picked (the crest's arc, a groove's curve
/// that leaves it, before the row refused at the corner or stalled in its march, row
/// `PF2589`), the chamfer is the rim's one cut by its cone; the bottom rim's is the same cut
/// turned over, the same volume.
#[test]
fn any_edge_of_a_threaded_rim_picked_is_the_rims_chamfer() {
    let threaded = cut(&plain_rod(), &rod_groove());
    let d = 0.3;
    let once = chamfer(&threaded, vec![crest(&threaded, 6.0, HEIGHT)], d).unwrap();
    let want = vol(&once.done.body);
    for e in rim(&threaded, HEIGHT) {
        let got = chamfer(&threaded, vec![e], d).unwrap_or_else(|err| panic!("{e:?}: {err}"));
        let v = vol(&got.done.body);
        assert!((v - want).abs() < 1e-9 * want, "{e:?}: {v} against {want}");
    }
    let bottom = chamfer(&threaded, vec![crest(&threaded, 6.0, 0.0)], d).unwrap();
    whole(&bottom.done.body, "the bottom rim");
    let taken = vol(&threaded) - vol(&bottom.done.body);
    let ring = core::f64::consts::PI * d * d * (6.0 - d / 3.0);
    assert!(
        taken > 0.0 && taken <= ring * (1.0 + 1e-9),
        "took {taken} of {ring}"
    );
}

/// A deliberately crossing thread is found (row `PF2616`): a countersink (its seat the cone
/// from radius 5 at its floor to 8 at its top, 3 high) set apart above the threaded rod and
/// joined to it as a second lump, then moved down onto the rod's top so the seat runs through
/// the thread's crest, radius 6, for its lowest unit of height. The flanks there cross the seat
/// (each flank meets the seat's cone along one curve that runs into both faces), and the full
/// check finds such a crossing, not an undecided pair.
#[test]
fn a_thread_through_a_countersinks_seat_is_found_crossing() {
    let doc = doc();
    let threaded = cut(&plain_rod(), &rod_groove());
    let lift = 10.0;
    let sink = made::countersink(
        &upright([0.0, 0.0, lift]),
        [mm(5.0), mm(8.0)],
        mm(3.0),
        mm(12.0),
        &doc,
    )
    .unwrap()
    .body;
    let joined = boolean(
        &threaded,
        &sink,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    assert_eq!(
        joined.faces().count(),
        10,
        "the rod's six faces and the countersink's four"
    );
    // The countersink's lump: every vertex, edge and face above the rod's top.
    let mut d = joined.edit();
    let down = Vec3::new(0.0, 0.0, -lift);
    let above = |p: Point3| p.z > HEIGHT + 1.0;
    let lifted: Vec<_> = d
        .vertices()
        .filter(|v| above(v.point()))
        .map(scx_brep::Vertex::id)
        .collect();
    for v in &lifted {
        let r = d.vertex_mut(*v).unwrap();
        r.point += down;
    }
    let edges: Vec<EdgeId> = d
        .edges()
        .filter(|e| e.ends().iter().all(|v| lifted.contains(v)))
        .map(scx_brep::Edge::id)
        .collect();
    let map = scx_num::math::Affine::translation(down);
    for e in &edges {
        let g = d.edge_mut(*e).unwrap();
        let EdgeShape::Curve { curve, .. } = &mut g.shape else {
            panic!("a countersink's edge is a curve");
        };
        let (moved, shift) = curve.transformed(&map).unwrap();
        assert_eq!(shift, scx_curve::ParamShift::NONE);
        *curve = moved;
    }
    let faces: Vec<_> = d
        .faces()
        .filter(|f| {
            f.record()
                .loops
                .iter()
                .all(|lp| lp.uses.iter().all(|u| edges.contains(&u.edge)))
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(faces.len(), 4, "the countersink's four faces");
    for f in &faces {
        let rec = d.face_mut(*f).unwrap();
        let (moved, uv) = rec.surface.transformed(&map).unwrap();
        assert_eq!(uv, scx_surface::UvMap::IDENTITY);
        rec.surface = moved;
    }
    let crossed = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let found = scx_check::check(
        &crossed,
        &mut PlainCx::new().cx(&doc),
        scx_check::Scope::Full,
    )
    .unwrap();
    let kind = |f: scx_brep::FaceId| crossed.face(f).unwrap().surface().clone();
    let flank_on_seat = found.list.iter().any(|x| match x {
        scx_check::Finding::FacesCross { a, b, .. } => {
            let (ka, kb) = (kind(*a), kind(*b));
            matches!(
                (&ka, &kb),
                (Surface::Procedural(_), Surface::Cone(_))
                    | (Surface::Cone(_), Surface::Procedural(_))
            )
        }
        _ => false,
    });
    assert!(
        flank_on_seat,
        "{:?} undecided {:?}",
        found.list, found.undecided
    );
    // Every pair of a flank and the seat is decided.
    assert!(
        !found.undecided.iter().any(|u| matches!(
            u,
            scx_check::Undecided::SsiRefused { a, b, .. }
                if [*a, *b].iter().any(|f| matches!(kind(*f), Surface::Cone(_)))
        )),
        "{:?}",
        found.undecided
    );
}
