// Written for solidcorex. Apache-2.0.
//! Delete Face on the blend round a boss's foot where it runs out over the plate's rounded corner.
//! The boss runs on to the plate's top, a whole circle there, and the top gets its corner back: the
//! plate and the boss, whose volumes are known by hand.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_local::delete_faces;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The plate's sides, its thickness, its corner's radius, the boss's radius and its height.
const SIDE: f64 = 40.0;
const THICK: f64 = 10.0;
const CORNER: f64 = 8.0;
const BOSS: f64 = 5.0;
const HIGH: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    with_proofs(Proofs::Prove, f)
}

fn with_proofs<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let to = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The frame at `p`, its x axis `turn` radians round z: where a boss has its seam.
fn frame(p: [f64; 3], turn: f64) -> Frame {
    let x = Vec3::new(cos(turn), sin(turn), 0.0);
    Frame::new(Point3::new(p[0], p[1], p[2]), Vec3::Z, x).unwrap()
}

/// The edge whose middle is nearest `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let off = |e: &scx_brep::Edge<'_>| {
        let x = e.bounding_box().unwrap();
        x.min().midpoint(x.max()).distance(p)
    };
    b.edges()
        .min_by(|a, b| off(a).total_cmp(&off(b)))
        .unwrap()
        .id()
}

fn blended(what: &str, b: &Brep, edge: EdgeId, size: Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges: vec![edge],
        size,
        section,
    };
    let done = with_cx(|cx| blend(b, &[ask], cx));
    done.unwrap_or_else(|e| panic!("{what}: {e:?}")).done.body
}

/// The plate with its corner at (`SIDE`, `SIDE`) rounded.
fn plate() -> Brep {
    let size = [SIDE, SIDE, THICK].map(mm);
    let b = with_cx(|cx| scx_make::block(&frame([0.0; 3], 0.0), size, cx))
        .unwrap()
        .body;
    let corner = edge_at(&b, [SIDE, SIDE, THICK / 2.0]);
    blended(
        "corner",
        &b,
        corner,
        Size::Radius(mm(CORNER)),
        Section::Circle,
    )
}

/// The boss on the plate `off` from the middle of its corner's round, `way` radians round it, its
/// seam `seam` radians round. Its wall leans in by `lean` for each mm up: a cone, or a cylinder at 0.
fn with_boss(off: f64, way: f64, seam: f64, lean: f64) -> (Brep, [f64; 2]) {
    let c = SIDE - CORNER;
    let at = [c + off * cos(way), c + off * sin(way)];
    let boss = frame([at[0], at[1], THICK - 1.0], seam);
    let boss = with_cx(|cx| {
        if lean == 0.0 {
            let made = scx_make::cylinder(&boss, mm(BOSS), mm(HIGH + 1.0), cx);
            return made.unwrap().body;
        }
        let ends = [BOSS + lean, BOSS - lean * HIGH].map(mm);
        let made = scx_make::cone(&boss, ends, mm(HIGH + 1.0), cx);
        made.unwrap().body
    });
    let b = with_cx(|cx| boolean(&plate(), &boss, BooleanOp::Union, cx)).unwrap();
    (b.body, at)
}

/// The blend at the foot: the one torus or cone that ends far below the boss's top.
fn foot(b: &Brep) -> FaceId {
    let low = |f: &scx_brep::Face<'_>| {
        f.uses()
            .all(|u| u.edge().bounding_box().unwrap().max().z < THICK + HIGH / 2.0)
    };
    let mut found = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_) | Surface::Cone(_)) && low(f));
    let foot = found.next().unwrap().id();
    assert!(found.next().is_none());
    foot
}

fn sound(what: &str, b: &Brep) {
    let r = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

fn close(what: &str, got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-10 * want,
        "{what}: {got} != {want}"
    );
}

/// The plate and the boss, leaning in by `lean`, without its foot.
fn sharp(lean: f64) -> f64 {
    let corner = CORNER * CORNER * (1.0 - PI / 4.0);
    let top = BOSS - lean * HIGH;
    let boss = PI * HIGH * (BOSS * BOSS + BOSS * top + top * top) / 3.0;
    (SIDE * SIDE - corner) * THICK + boss
}

/// The foot of the boss at `off`, `way`, `seam` and `lean`, rounded or chamfered `wide`, taken off
/// and put on again: the plate and the boss, then the body before.
fn off_and_on([off, way, seam]: [f64; 3], lean: f64, wide: f64, round: bool) {
    let what = format!("off {off} way {way} wide {wide} seam {seam} lean {lean} round {round}");
    let (b, at) = with_boss(off, f64::to_radians(way), f64::to_radians(seam), lean);
    close(&what, vol(&b), sharp(lean));
    let rim = [at[0], at[1], THICK];
    let put = |when: &str, b: &Brep| {
        let (size, section) = if round {
            (Size::Radius(mm(wide)), Section::Circle)
        } else {
            (Size::Chamfer(Chamfer::Equal(mm(wide))), Section::Chord)
        };
        let when = format!("{what}, {when}");
        blended(&when, b, edge_at(b, rim), size, section)
    };
    let footed = put("first", &b);
    let before = vol(&footed);
    assert!(before > sharp(lean) + 1.0, "{what}: {before}");
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let what = format!("{what}, {proofs:?}");
        let done = with_proofs(proofs, |cx| delete_faces(&footed, &[foot(&footed)], cx));
        let back = done.unwrap_or_else(|e| panic!("{what}: {e:?}")).body;
        close(&what, vol(&back), sharp(lean));
        assert_eq!(back.faces().len(), b.faces().len(), "{what}");
        sound(&what, &back);
        close(&what, vol(&put("again", &back)), before);
    }
}

/// A foot round and a foot chamfer over the corner alone, the boss in the middle of the corner and
/// to either side, its seam under the corner, away from it, and where the blend leaves the plate.
/// Off, the volume is the plate's and the boss's; put on again, it is the one before. A seam at 90
/// is left out: the Fillet refuses the first round there on the last of the three bosses.
#[test]
fn a_foot_blend_over_a_rounded_corner_comes_off_and_goes_back() {
    for (off, way, wide) in [(2.0, 45.0, 1.3), (2.2, 25.0, 0.95), (2.2, 70.0, 0.9)] {
        for seam in [0.0, 45.0, 100.0, 225.0] {
            for round in [true, false] {
                off_and_on([off, way, seam], 0.0, wide, round);
            }
        }
    }
}

/// The same on a boss that is a cone, narrower or wider at its top.
#[test]
fn a_foot_blend_on_a_cone_over_a_rounded_corner_comes_off_and_goes_back() {
    for lean in [0.2, -0.2] {
        for round in [true, false] {
            off_and_on([2.0, 45.0, 0.0], lean, 1.3, round);
        }
    }
}
