// Written for solidcorex. Apache-2.0.
//! Row PF3476 on real geometry: the sampled decisions and retries an operation's inner
//! operations take reach the outermost result exactly once, through every op family.
//!
//! The body is the rig's `shell/cov-shell-plate-with-a-hole-through-its-arc-side` (call 3,
//! on its recorded plate): a 42.5 x 20 x 27.5 plate closed by a half-round side (r10) with a
//! blind r5 hole drilled in through that side, shelled 2 mm open at the far end, under
//! Sample. Inside the shell, the trace where the hole's offset wall meets the arc side is
//! decided by the march's sampled arm (`Decided` `MarchCert`), a trace's margin is read at samples
//! (`Sampled` `TraceMargin`), the offset gate's crossing search reads
//! the arc side's trim lifts at the pin's samples (`Decided` `GateLiftSampled`, row PF4905; this
//! whole-body note records first, on the seam line at `x = 0, y = 20`),
//! and a foot the shell's inner steps read on an edge they did not keep is stated at body
//! level (`Sampled` `NurbsEdgeFoot`). Each family's op then runs on that body under Sample, and
//! where it can, through the noted seam and the decided arc side, so the edges carrying the
//! inner notes are rebuilt or cut away: the face offset, the draft, the hole, the pattern of
//! holes and the path sweep's cut. Each result must state every note it holds once: on each
//! entity whose record shows it, or once at body level where none does
//! ([`reported_once`]), and keep the shell's three. Until row PF14087 the shell was scx's retry
//! after a refused splice (`Sampled` `ScxRetry`); the hole, whose wall comes out of the arc side, is
//! now split off up front.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use serde_json::Value as Json;

use super::pin_record::tree;
use super::t_booleans::records;
use scx_bodyq::closest_to_point;
use scx_brep::op::{
    Cx, NoTrace, Outcome, PlainCx, Proofs, Scratch, Settings, Warning, WarningKind,
};
use scx_brep::{Brep, Document, Entity, FaceId, RegionId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_rig::Operand;

const OUTSIDE: Entity = Entity::Region(RegionId::OUTSIDE);
const CASE: &str = "shell/cov-shell-plate-with-a-hole-through-its-arc-side.json";

/// The shell's three notes: its inner march's decision, a trace's margin, and the foot it read on
/// an edge it did not keep.
const SHELL: [Basis; 3] = [
    Basis::Decided {
        owed: Owed::MarchCert,
    },
    Basis::Sampled {
        owed: Owed::TraceMargin,
    },
    Basis::Sampled {
        owed: Owed::NurbsEdgeFoot,
    },
];

/// Runs `f` as the outermost operation under Sample, on a large budget.
fn sample<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_budget(1_000_000_000)
        .with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The rig's shell of the plate (module docs), under Sample.
fn shelled() -> Brep {
    let path = crate::pin_cases::kernel_cases().join(CASE);
    let case: Json = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let recs = records(path.parent().unwrap(), &case);
    let doc = Document::default();
    let plate = scx_rig::record::open(&tree(&recs["b12"]).unwrap(), &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|l| panic!("the plate opens: {}", l.why()));
    let call = &case["calls"][3];
    assert_eq!(call["op"], "shell");
    let params = tree(&call["params"]).unwrap();
    let made = sample(|cx| {
        scx_rig::ops::run_all(
            "shell",
            &params,
            &[Operand::opened(&plate.body, &plate.index)],
            cx,
        )
    })
    .unwrap_or_else(|l| panic!("the shell builds: {}", l.why()));
    let [body] = <[Brep; 1]>::try_from(made.bodies).unwrap();
    body
}

/// Each Sampled and Decided note of `body` reported exactly once in `warnings`: listed once
/// in [`Brep::noted`]; warned on every entity whose record shows it and then not at body
/// level, or, where no record shows it, warned once on the outside region; and no warning
/// names a note the body does not list. Returns the notes.
fn reported_once(what: &str, body: &Brep, warnings: &[Warning]) -> Vec<Basis> {
    let noted = body.noted().to_vec();
    for (i, n) in noted.iter().enumerate() {
        assert!(
            !noted[..i].contains(n),
            "{what}: {n:?} noted twice: {noted:?}"
        );
    }
    let kind = |n: &Basis| match *n {
        Basis::Sampled { owed } => WarningKind::Sampled { owed },
        Basis::Decided { owed } => WarningKind::Decided { owed },
        other => panic!("{what}: {other:?} is not a note"),
    };
    let marks: Vec<(Entity, WarningKind)> = warnings
        .iter()
        .filter(|w| {
            matches!(
                w.kind,
                WarningKind::Sampled { .. } | WarningKind::Decided { .. }
            )
        })
        .map(|w| (w.entity, w.kind))
        .collect();
    for (i, m) in marks.iter().enumerate() {
        assert!(!marks[..i].contains(m), "{what}: {m:?} warned twice");
        assert!(
            noted.iter().any(|n| kind(n) == m.1),
            "{what}: {m:?} warned, not noted: {noted:?}"
        );
    }
    for n in &noted {
        let k = kind(n);
        let on = marks.iter().filter(|m| m.1 == k && m.0 != OUTSIDE).count();
        let at_body = marks.iter().filter(|m| m.1 == k && m.0 == OUTSIDE).count();
        assert_eq!(
            at_body,
            usize::from(on == 0),
            "{what}: {n:?} warned on {on} entities and {at_body} times at body level"
        );
    }
    noted
}

/// [`reported_once`] on an op's outcome, which must keep the shell's notes; the notes.
fn keeps_the_shell_s(what: &str, out: &impl Outcome) -> Vec<Basis> {
    let noted = reported_once(what, out.body(), &out.warnings());
    // the report's warnings are the ones the body's records and list give
    let read = scx_brep::op::marked(Vec::new(), out.body());
    reported_once(what, out.body(), &read);
    for n in SHELL {
        assert!(noted.contains(&n), "{what}: {n:?} lost: {noted:?}");
    }
    noted
}

/// How many entities `out` warns `n` on.
fn warned_on(out: &impl Outcome, n: Basis) -> usize {
    let kind = match n {
        Basis::Sampled { owed } => WarningKind::Sampled { owed },
        Basis::Decided { owed } => WarningKind::Decided { owed },
        other => panic!("{other:?} is not a note"),
    };
    out.warnings()
        .iter()
        .filter(|w| w.kind == kind && w.entity != OUTSIDE)
        .count()
}

/// Whether any edge of `b` carries `n` in its record.
fn on_an_edge(b: &Brep, n: Basis) -> bool {
    b.edges()
        .any(|e| e.accuracy().is_some_and(|a| a.basis == n))
}

fn p3(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

/// The face of `b` through `q` (within 1e-6).
fn face_at(b: &Brep, q: [f64; 3]) -> FaceId {
    let fs: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let near = closest_to_point(b, &fs, &[], p3(q), &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!(near.distance.mm() < 1e-6, "no face at {q:?}: {near:?}");
    match near.member {
        Entity::Face(f) => f,
        other => panic!("{q:?}: {other:?}"),
    }
}

/// The note the shell's seam carries: its gate's (row PF4905), the first of its whole-body
/// notes to record, on its first edge (the seam).
const SEAM: Basis = Basis::Decided {
    owed: Owed::GateLiftSampled,
};

/// A cut across the noted seam: the seam split in two, each piece still marked; the cut's
/// own Boolean decides traces of its own beside the shell's, all under the one note.
fn cuts_the_seam(out: &impl Outcome) {
    assert_eq!(warned_on(out, SEAM), 2, "the seam in two pieces");
    assert!(warned_on(out, SHELL[0]) > 1, "the cut's own decisions");
}

/// The hole of diameter 2 through the plate along `-y` at `x`, `z = 24` (between the cavity's
/// roof and the bore): at `x = 0` it crosses the noted seam and the arc side.
fn hole_at(x: f64) -> scx_prismatic::Hole {
    scx_prismatic::Hole {
        at: Frame::new(p3([x, 20.0, 24.0]), -Vec3::Y, Vec3::X).unwrap(),
        shape: scx_prismatic::Shape::Simple { diameter: 2.0 },
        depth: scx_prismatic::Depth::Through,
    }
}

/// The shell itself: its inner decision and the trace's margin, and the foot read on an edge it did not
/// keep, each stated once; the foot at body level.
#[test]
fn the_shell_states_its_inner_notes_once() {
    let s = shelled();
    let warnings = scx_brep::op::marked(Vec::new(), &s);
    let noted = reported_once("shell", &s, &warnings);
    for n in SHELL {
        assert!(noted.contains(&n), "{n:?} lost: {noted:?}");
    }
    let foot = WarningKind::Sampled {
        owed: Owed::NurbsEdgeFoot,
    };
    assert!(
        warnings
            .iter()
            .any(|w| w.kind == foot && w.entity == OUTSIDE)
    );
    assert!(on_an_edge(&s, SEAM), "the gate's note on the seam");
}

/// The face offset: the top raised 1 mm, the seam carrying the gate's note rebuilt to the new top.
#[test]
fn the_face_offset_keeps_the_inner_notes_once() {
    let s = shelled();
    let top = face_at(&s, [20.0, 10.0, 27.5]);
    let done = sample(|cx| {
        scx_offset::offset_faces(
            &s,
            &[(top, Length::from_mm(1.0))],
            scx_offset::Join::Extend,
            cx,
        )
    })
    .unwrap();
    keeps_the_shell_s("offset", &done);
    // the seam and the decided trace are kept, each still marked once
    assert_eq!(warned_on(&done, SHELL[0]), 1);
    assert_eq!(warned_on(&done, SHELL[1]), 1);
}

/// The draft: the half-round side and the two flat sides tangent to it (one tangent chain;
/// the side alone leaves a gap) drafted 2 degrees about their trace on the floor, pulled up:
/// the cylinder becomes a cone, so the noted seam and the decided trace where the bore
/// meets the side are made again.
#[test]
fn the_draft_keeps_the_inner_notes_once() {
    let s = shelled();
    let sides: Vec<FaceId> = [[-10.0, 10.0, 24.0], [20.0, 0.0, 24.0], [20.0, 20.0, 24.0]]
        .iter()
        .map(|&q| face_at(&s, q))
        .collect();
    let floor = scx_surface::Plane::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap());
    let done = sample(|cx| {
        scx_offset::draft_faces(
            &s,
            &sides,
            &floor,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(2.0_f64.to_radians()),
            cx,
        )
    })
    .unwrap();
    keeps_the_shell_s("draft", &done);
    // the draft's own march decides a trace it makes, beside the shell's: one note
    assert!(warned_on(&done, SHELL[0]) > 1);
}

/// The hole: drilled through the noted seam, which it cuts in two; the hole's own Boolean
/// meets the arc side and the seam's plane.
#[test]
fn the_hole_keeps_the_inner_notes_once() {
    let s = shelled();
    let done = sample(|cx| scx_prismatic::hole(&s, &hole_at(0.0), cx)).unwrap();
    keeps_the_shell_s("hole", &done);
    cuts_the_seam(&done);
}

/// The pattern: the same hole and a copy 10 mm along `x` in one n-ary cut.
#[test]
fn the_pattern_keeps_the_inner_notes_once() {
    let s = shelled();
    let pattern = scx_prismatic::Pattern {
        seed: scx_prismatic::Seed::Hole(hole_at(0.0)),
        layout: scx_prismatic::Layout::Linear {
            step: Vec3::new(10.0, 0.0, 0.0),
            count: 2,
        },
    };
    let done = sample(|cx| scx_prismatic::pattern(&s, &pattern, cx)).unwrap();
    keeps_the_shell_s("pattern", &done);
    cuts_the_seam(&done);
}

/// The path sweep's cut: a circle of radius 1 swept along a straight cubic span across the
/// plate at `x = 0`, `z = 24` and subtracted: the cut crosses the noted seam and the arc
/// side.
#[test]
fn the_sweep_cut_keeps_the_inner_notes_once() {
    let s = shelled();
    let doc = Document::default();
    let circle = scx_planar::Region::new(
        vec![scx_planar::Segment::circle(
            Point2::new(0.0, 0.0),
            1.0,
            Sense::Forward,
        )],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let ends = [
        [0.0, 25.0, 24.0],
        [0.0, 15.0, 24.0],
        [0.0, 5.0, 24.0],
        [0.0, -5.0, 24.0],
    ];
    let path = scx_paths::PointPath {
        pieces: vec![scx_paths::PathPiece::Segs(vec![
            scx_paths::PathSeg::Bezier(scx_paths::SpaceBezier::cubic(ends.map(p3)).unwrap()),
        ])],
    };
    let plane = Frame::new(p3(ends[0]), -Vec3::Y, Vec3::X).unwrap();
    let done = sample(|cx| {
        let tool = scx_paths::sweep_point_path(
            &circle,
            &plane,
            &path,
            &scx_make::PathFrame::Shaped(scx_make::Shape::PLAIN),
            cx,
            &mut Budget::unlimited(),
        )
        .unwrap();
        scx_paths::combine_folded(&s, &tool, scx_boolean::BooleanOp::Subtract, cx)
    })
    .unwrap();
    keeps_the_shell_s("sweep", &done);
    cuts_the_seam(&done);
}
