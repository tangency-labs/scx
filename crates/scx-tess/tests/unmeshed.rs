// Written for solidcorex. Apache-2.0.
//! A face the mesher cannot mesh is never dropped unnamed (PF1688): the display plan names it,
//! with why, beside the faces it draws. And the face SolidCraft found left out: an R 21 arc's
//! top edge chamfered 0.5 and 1, the cone running out to the knife edge's tip (`tests/data`):
//! its triangles were held to a bound along the radius, past the distance from a 45 degree cone
//! by its slant, and failed in a wave of added points.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::hypot;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_record::{Limits, read_text};
use scx_surface::Surface;
use scx_tess::{MeshTolerance, TessPlan, TessSpec, display_plan, extent, face_id, face_index};

fn body(text: &str) -> Brep {
    read_text(text, &Document::default(), Limits::default()).unwrap()
}

fn display(b: &Brep, chord: f64) -> TessPlan {
    let spec = TessSpec::new(Length::from_mm(chord), b.resolution()).unwrap();
    let (p, stats) = display_plan(
        b,
        &spec,
        scx_num::cert::Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(p.unmeshed, stats.unmeshed);
    p
}

/// Every live face is drawn or named left out, once.
fn accounted(b: &Brep, p: &TessPlan) {
    let mut seen: Vec<_> = p
        .faces
        .iter()
        .map(|f| f.face)
        .chain(p.unmeshed.iter().map(|r| r.face))
        .collect();
    seen.sort_unstable();
    let mut live: Vec<_> = b.faces().map(|f| face_index(f.id())).collect();
    live.sort_unstable();
    assert_eq!(seen, live);
}

/// The part's arc: its axis's place in `x, y`, its radius, and the top's height.
const AXIS: (f64, f64) = (62.0 + 1.0 / 6.0, -21.0);
const R: f64 = 21.0;
const TOP: f64 = 10.0;

/// The largest distance from the chamfer's cone (axis upright through [`AXIS`], at 45 degrees,
/// radius `R` at `TOP - d`) of points spread over each of its triangles in the plan's mesh.
fn off_the_cone(b: &Brep, p: &TessPlan, d: f64) -> f64 {
    let m = p.mesh();
    let mut worst: f64 = 0.0;
    for (t, f) in m.triangles.iter().zip(&m.face_of) {
        let face = b.face(face_id(*f)).unwrap();
        if !matches!(face.surface(), Surface::Cone(_)) {
            continue;
        }
        let c = t.map(|i| m.positions[i as usize]);
        let n = 16;
        for i in 0..=n {
            for j in 0..=n - i {
                let (u, v) = (f64::from(i) / f64::from(n), f64::from(j) / f64::from(n));
                let w = 1.0 - u - v;
                let at = |k: fn(&Point3) -> f64| k(&c[0]) * u + k(&c[1]) * v + k(&c[2]) * w;
                let (x, y, z) = (at(|p| p.x), at(|p| p.y), at(|p| p.z));
                let across = hypot(x - AXIS.0, y - AXIS.1);
                let rho = R + z - (TOP - d);
                worst = worst.max((rho - across).abs() / 2f64.sqrt());
            }
        }
    }
    worst
}

/// The edge chamfered 0.5 and 1 at the display chord SolidCraft asked, 2e-4, and coarser: every
/// face is drawn, the cone within the chord.
#[test]
fn a_chamfer_running_out_at_a_knife_edge_is_drawn_whole() {
    for (text, d) in [
        (include_str!("data/chamfer_on_an_arc_top_edge.txt"), 0.5),
        (include_str!("data/chamfer_1_on_an_arc_top_edge.txt"), 1.0),
    ] {
        let b = body(text);
        for chord in [2e-4, 1e-3, 1e-2] {
            let p = display(&b, chord);
            accounted(&b, &p);
            assert!(p.is_whole(), "d {d} chord {chord}: {:?}", p.unmeshed);
            let off = off_the_cone(&b, &p, d);
            assert!(off <= chord, "d {d} chord {chord}: {off} off the cone");
        }
    }
}

/// Two-face sheets, an L, a flat and a line then an arc, extruded 10 mm, with the first face
/// turned over (`Draft::turn_over`, the pin's `turn_over_listed`): the fins of the edge between
/// the faces run the same way, and so do the faces' triangles along it. That is the sheet as
/// it is, not a crack (PF1698): every face is drawn.
#[test]
fn a_sheet_turned_over_on_one_face_is_drawn_whole() {
    for text in [
        include_str!("data/sheet_turned_over_l.txt"),
        include_str!("data/sheet_turned_over_flat.txt"),
        include_str!("data/sheet_turned_over_arc.txt"),
    ] {
        let b = body(text);
        for chord in [0.05, 1e-3] {
            let p = display(&b, chord);
            accounted(&b, &p);
            assert!(p.is_whole(), "chord {chord}: {:?}", p.unmeshed);
        }
    }
}

/// The same edge chamfered 0.01 and 0.1 at SolidCraft's display tolerance (PF1714), chord
/// about 0.068 with its angle. The 0.01 cone is a band narrower than its rims' chords dip:
/// every triangle on such a rim side is turned over, whatever refining puts inside, so the
/// side is cut. The 0.1 cone meets the side plane in a hyperbola starting a hair before its
/// apex, which was cut there into a sample at the start's vertex: two points at one on the
/// plane. The part joined from a plate and a corner first has its rim met a hair off by the
/// edge the cone runs on along it. Every face is drawn, the cone within the chord.
#[test]
fn narrow_chamfers_at_the_display_tolerance_are_drawn_whole() {
    for (text, d) in [
        (
            include_str!("data/chamfer_0_01_on_an_arc_top_edge.txt"),
            0.01,
        ),
        (include_str!("data/chamfer_0_1_on_an_arc_top_edge.txt"), 0.1),
        (
            include_str!("data/chamfer_0_01_on_an_arc_top_edge_joined.txt"),
            0.01,
        ),
    ] {
        let b = body(text);
        let size = extent(&b);
        let spec = MeshTolerance::display_of(size)
            .spec(size, b.resolution())
            .unwrap();
        let (p, stats) = display_plan(
            &b,
            &spec,
            scx_num::cert::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(p.unmeshed, stats.unmeshed);
        accounted(&b, &p);
        assert!(p.is_whole(), "d {d}: {:?}", p.unmeshed);
        let chord = spec.chord().mm();
        let off = off_the_cone(&b, &p, d);
        assert!(off <= chord, "d {d}: {off} off the cone, chord {chord}");
    }
}

/// A base disc r 20 with a boss r 10 inside it touching its rim at one point, the pinch, turned
/// 30 degrees about the axis, and the same with a hole r 5 cut through the boss (PF1786,
/// SolidCraft's `hole_tangent_inside_a_stepped_boss_cuts_exactly`). At the body's coarse chord
/// (about a hundredth of its size, and coarser) both circles were sampled at the same turn from
/// the pinch, so the boss's node fell on the rim's chord, a hair across; read as a crossing, it
/// was cut on both at the node, two points at one, and the base cylinder and the step plane were
/// left out. Every face is drawn at every chord.
#[test]
fn faces_meeting_at_a_tangent_pinch_are_drawn_whole() {
    for text in [
        include_str!("data/stepped_boss_turned_30.txt"),
        include_str!("data/stepped_boss_hole_turned_30.txt"),
    ] {
        let b = body(text);
        let size = extent(&b);
        for chord in [
            0.585_235_320_191_906_4,
            0.666,
            1.0,
            2.0,
            0.058_523_532_019_190_64,
            0.01,
        ] {
            let p = display(&b, chord);
            accounted(&b, &p);
            assert!(
                p.is_whole(),
                "size {size:?} chord {chord}: {:?}",
                p.unmeshed
            );
        }
    }
}
