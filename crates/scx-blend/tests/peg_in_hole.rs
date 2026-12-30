// Written for solidcorex. Apache-2.0.
//! What stands in a hole stays whole where a wall's foot round or chamfer reaches over the hole (row
//! `PF12377`): the body is the one the blend makes of the plate before the hole was cut and the peg set in.
//!
//! A plate 60 x 30 x 12 with a wall 10 deep and 14 high along its back; the hole's axis stands 5 before
//! the wall. A round r fills `h(d) = r - sqrt(r^2 - (r - d)^2)` over the plate at `d` before the wall, a
//! chamfer c `c - d`, and nothing of it over the hole: what that is, is the integral of `h` over the hole's
//! disc, by Simpson's rule here. A peg in the hole counts with all it is, whatever of it the fill would cover.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, KeepError, Size, blend};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], turn: f64) -> Frame {
    let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::new(0.0, 0.0, 1.0), x).unwrap()
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    made::block(&frame(o, 0.0), size.map(mm), &doc)
        .unwrap()
        .body
}

/// An upright rod about (`x`, `y`) between the heights `z`, its seam at the angle `turn`.
fn rod([x, y]: [f64; 2], z: [f64; 2], r: f64, turn: f64) -> Brep {
    let doc = Document::default();
    made::cylinder(&frame([x, y, z[0]], turn), mm(r), mm(z[1] - z[0]), &doc)
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    boolean(a, b, op, &mut plain.cx(&doc)).unwrap().body
}

fn with(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Union)
}

fn less(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}

fn pick(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (curve.point(interval.mid()) - q).length() < 0.1
        })
        .expect("an edge there")
        .id()
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Way {
    Round,
    Chamfer,
}

fn blended(b: &Brep, edge: EdgeId, way: Way, size: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let ask = BlendAsk {
        edges: vec![edge],
        size: match way {
            Way::Round => Size::Radius(mm(size)),
            Way::Chamfer => Size::Chamfer(Chamfer::Equal(mm(size))),
        },
        section: match way {
            Way::Round => Section::Circle,
            Way::Chamfer => Section::Chord,
        },
    };
    blend(b, &[ask], &mut plain.cx(&doc))
}

fn volume_of(b: &Brep) -> f64 {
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

fn sound(b: &Brep) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let report = scx_check::check(b, &mut plain.cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
}

const HOLE: [f64; 2] = [24.0, -5.0];
const R: f64 = 4.0;

/// The plate and its wall: 60 x 30 x 12, and 60 x 10 x 14 on it from y = 0 back.
fn stand() -> Brep {
    with(
        &block([0.0, -20.0, 0.0], [60.0, 30.0, 12.0]),
        &block([0.0, 0.0, 12.0], [60.0, 10.0, 14.0]),
    )
}

/// What the blend of the foot adds to [`stand`] with the hole in it.
fn added(way: Way, size: f64) -> f64 {
    let section = match way {
        Way::Round => (1.0 - PI / 4.0) * size * size,
        Way::Chamfer => 0.5 * size * size,
    };
    let height = |d: f64| match way {
        Way::Round => size - (size * size - (size - d) * (size - d)).max(0.0).sqrt(),
        Way::Chamfer => size - d,
    };
    let (near, far) = (-HOLE[1] - R, size.min(-HOLE[1] + R));
    if far <= near {
        return 60.0 * section;
    }
    // d = near + (far - near) sin^2 t: smooth at both ends of the chord's square root
    let over = |t: f64| {
        let (s, c) = (fmath::sin(t), fmath::cos(t));
        let d = near + (far - near) * s * s;
        let off = d + HOLE[1];
        2.0 * (R * R - off * off).max(0.0).sqrt() * height(d) * (far - near) * 2.0 * s * c
    };
    let (n, step) = (4000_u32, FRAC_PI_2 / 4000.0);
    let inner: f64 = (1..n)
        .map(|i| over(step * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    60.0 * section - (over(0.0) + inner + over(FRAC_PI_2)) * step / 3.0
}

/// `body`'s foot blended so: one sound solid, with all the body had and what the blend adds.
fn stands(what: &str, body: &Brep, way: Way, size: f64) {
    let out = blended(body, pick(body, [30.0, 0.0, 12.0]), way, size)
        .unwrap_or_else(|e| panic!("{what}, {way:?} {size}: {e}"))
        .done
        .body;
    sound(&out);
    let (v, want) = (volume_of(&out), volume_of(body) + added(way, size));
    assert!(
        (v - want).abs() <= 1e-9 * want,
        "{what}, {way:?} {size}: {v:.9} for {want:.9}"
    );
    assert_eq!(
        out.regions().filter(|r| r.is_solid()).count(),
        1,
        "{what}, {way:?} {size}"
    );
}

/// The stand with a blind hole 5 deep and `peg` on its floor.
fn blind(peg: &Brep, turn: f64) -> Brep {
    with(&less(&stand(), &rod(HOLE, [7.0, 20.0], R, turn)), peg)
}

#[test]
fn a_peg_stands_through_the_round_and_the_chamfer_at_any_height() {
    // short of the mouth, level with it, out of it, and out of the wall's top
    for top in [10.0, 12.0, 13.5, 30.0] {
        let body = blind(&rod(HOLE, [5.0, top], 2.5, 0.0), 0.0);
        // short of the hole, over it, and with 4.5 over the peg too
        for size in [0.8, 2.0, 4.5] {
            for way in [Way::Round, Way::Chamfer] {
                stands(&format!("a peg up to {top}"), &body, way, size);
            }
        }
    }
}

/// Out of the mouth by less than the resolution counts as level with it; by more it stays. By exactly the
/// resolution the Boolean does not establish that the step is as thick, and the blend is refused by name.
#[test]
fn a_peg_out_by_a_hair_is_level_with_the_mouth() {
    // the mouth at height 0, so that the steps are what they say
    let stand = with(
        &block([0.0, -20.0, -12.0], [60.0, 30.0, 12.0]),
        &block([0.0, 0.0, 0.0], [60.0, 10.0, 14.0]),
    );
    let hollow = less(&stand, &rod(HOLE, [-5.0, 8.0], R, 0.0));
    for (step, kept) in [(2e-6, 0.0), (8e-6, 0.0), (1.2e-5, 1.2e-5), (2e-5, 2e-5)] {
        let body = with(&hollow, &rod(HOLE, [-7.0, step], 2.5, 0.0));
        let out = blended(&body, pick(&body, [30.0, 0.0, 0.0]), Way::Round, 2.0)
            .unwrap_or_else(|e| panic!("{step}: {e}"))
            .done
            .body;
        sound(&out);
        let want = volume_of(&hollow) + added(Way::Round, 2.0) + PI * 6.25 * (5.0 + kept);
        let v = volume_of(&out);
        assert!((v - want).abs() <= 2e-5, "{step}: {v:.9} for {want:.9}");
    }
}

#[test]
fn a_pegs_seam_may_lie_anywhere() {
    for turn in [0.6131, FRAC_PI_2, PI] {
        let body = blind(&rod(HOLE, [5.0, 15.0], 2.5, turn), turn);
        stands(&format!("seams at {turn}"), &body, Way::Round, 4.5);
    }
}

#[test]
fn whatever_stands_in_the_hole_stays() {
    let two = with(
        &rod([22.5, -5.0], [5.0, 15.0], 1.0, 0.0),
        &rod([25.5, -5.0], [5.0, 18.0], 1.0, 0.0),
    );
    let tube = less(
        &rod(HOLE, [5.0, 15.0], 2.5, 0.0),
        &rod(HOLE, [7.0, 16.0], 1.5, 0.0),
    );
    let headed = with(
        &rod(HOLE, [5.0, 17.0], 2.0, 0.0),
        &rod(HOLE, [16.0, 18.0], 4.8, 0.0),
    );
    for (what, peg) in [
        ("two pegs", two),
        ("a tube", tube),
        ("a headed peg", headed),
    ] {
        stands(what, &blind(&peg, 0.0), Way::Round, 2.0);
    }
}

#[test]
fn a_boss_beside_the_hole_stays_as_it_is() {
    let peg = with(
        &rod(HOLE, [5.0, 15.0], 2.5, 0.0),
        &rod([45.0, -12.0], [11.0, 15.0], 3.0, 0.0),
    );
    stands("a peg and a boss", &blind(&peg, 0.0), Way::Round, 2.0);
}

/// A boss that the fill runs into, beside the hole: the boss is put back by itself and the peg by itself, so the peg adds to the
/// blended plate with the boss what it adds to the plate.
#[test]
fn a_peg_stands_beside_a_boss_the_fill_reaches() {
    let boss = rod([45.0, -5.0], [11.0, 16.0], 3.0, 0.0);
    let plate = with(&blind(&rod(HOLE, [6.0, 8.0], 1.0, 0.0), 0.0), &boss);
    let adds = |b: &Brep, way| {
        let out = blended(b, pick(b, [30.0, 0.0, 12.0]), way, 3.5);
        let out = out.unwrap().done.body;
        sound(&out);
        assert_eq!(out.regions().filter(|r| r.is_solid()).count(), 1);
        volume_of(&out) - volume_of(b)
    };
    for way in [Way::Round, Way::Chamfer] {
        let alone = adds(&plate, way);
        // the boss takes some of the fill's room
        assert!(alone > 0.0 && alone < added(way, 3.5) - 1e-3, "{way:?}");
        for top in [14.0, 18.0] {
            let both = adds(&with(&plate, &rod(HOLE, [5.0, top], 2.5, 0.0)), way);
            assert!(
                (both - alone).abs() < 1e-6,
                "{way:?} {top}: {both}, {alone}"
            );
        }
    }
}

/// A boss and a peg grown together by a bridge over the fill: what stands out of the hole is one solid with the boss, and the
/// fill adds what it adds without the bridge. By hand 154.20396174: the round's height at each depth before the wall, over the
/// plate less the chords of the hole and of the boss.
#[test]
fn a_peg_joined_to_a_boss_by_a_bridge_stays_with_it() {
    let apart = with(
        &blind(&rod(HOLE, [5.0, 16.0], 2.5, 0.0), 0.0),
        &rod([37.0, -5.0], [11.0, 16.0], 3.0, 0.0),
    );
    let bridge = |long| block([24.0, -5.5, 14.0], [long, 1.0, 1.0]);
    for body in [
        &apart,
        &with(&apart, &bridge(13.0)),
        &with(&apart, &bridge(14.0)),
    ] {
        let out = blended(body, pick(body, [30.0, 0.0, 12.0]), Way::Round, 3.5);
        let out = out.unwrap().done.body;
        sound(&out);
        assert_eq!(out.regions().filter(|r| r.is_solid()).count(), 1);
        let adds = volume_of(&out) - volume_of(body);
        assert!((adds - 154.203_961_74).abs() < 2e-6, "{adds}");
    }
}

/// A boss in the band of a round of the plate's front edge, which takes material away, and in the same call the foot's round
/// over a hole with a peg out of it: the boss is there again already and is no peg in reach, so the peg is joined.
#[test]
fn a_boss_beside_a_round_that_takes_away_does_not_stand_for_the_peg() {
    let boss = rod([45.0, -17.5], [11.0, 16.0], 1.0, 0.0);
    let adds = |b: &Brep| {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let ask = |at, size| BlendAsk {
            edges: vec![pick(b, at)],
            size: Size::Radius(mm(size)),
            section: Section::Circle,
        };
        let asks = [ask([30.0, 0.0, 12.0], 2.0), ask([30.0, -20.0, 12.0], 4.0)];
        let out = blend(b, &asks, &mut plain.cx(&doc)).unwrap().done.body;
        sound(&out);
        assert_eq!(out.regions().filter(|r| r.is_solid()).count(), 1);
        volume_of(&out) - volume_of(b)
    };
    let short = with(&blind(&rod(HOLE, [5.0, 10.0], 2.5, 0.0), 0.0), &boss);
    let tall = with(&blind(&rod(HOLE, [5.0, 16.0], 2.5, 0.0), 0.0), &boss);
    let (short, tall) = (adds(&short), adds(&tall));
    assert!((short - tall).abs() < 1e-6, "{short}, {tall}");
}

/// On any budget short of the whole the blend over a peg ends for want of it, and on the whole it is the same.
/// Its last 26 steps look for the edges it cut: a budget that ends in them leaves the blend made, and is told of.
#[test]
fn a_blend_over_a_peg_ends_where_its_budget_does() {
    let body = blind(&rod(HOLE, [5.0, 16.0], 2.5, 0.0), 0.0);
    let edge = pick(&body, [30.0, 0.0, 12.0]);
    let run = |limit: u64| {
        let doc = Document::default();
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        blend(&body, &[ask], cx)
    };
    let whole = run(u64::MAX).unwrap().done;
    let all = whole.report.work;
    let again = run(all).unwrap().done;
    assert_eq!(volume_of(&whole.body), volume_of(&again.body));
    let made_by = all - 26;
    for limit in (0..24)
        .map(|k| all * k / 24)
        .chain([made_by - 1, made_by, all - 1])
    {
        match run(limit) {
            Err(short) => {
                assert_eq!(short.kind(), ErrorKind::Exhausted, "{limit}: {short}");
                assert!(limit < made_by, "{limit}");
            }
            Ok(made) => {
                assert!(limit >= made_by, "{limit}");
                assert_eq!(volume_of(&whole.body), volume_of(&made.done.body));
                let unread = |w: &Warning| w.kind == WarningKind::BlendCutsUnread;
                assert!(made.done.report.warnings.iter().any(unread), "{limit}");
            }
        }
    }
}

/// A peg held by a rib in a hole right through the plate, out of either end or of both.
#[test]
fn a_peg_out_of_the_far_end_of_a_hole_stays() {
    let open = less(&stand(), &rod(HOLE, [-1.0, 20.0], R, 0.0));
    let rib = op(
        &rod(HOLE, [4.0, 7.0], R + 0.5, 0.0),
        &block([15.0, -5.6, 0.0], [18.0, 1.2, 12.0]),
        BooleanOp::Intersect,
    );
    for z in [[2.0, 15.0], [-3.0, 10.0], [-3.0, 15.0]] {
        let body = with(&with(&open, &rib), &rod(HOLE, z, 2.0, 0.0));
        stands(&format!("a peg from {z:?}"), &body, Way::Round, 2.0);
    }
}

/// A round of the plate's own front edge, wider than the hole beside it is far: it would cut the peg off
/// its foot. That is named, not built without the peg's upper part.
#[test]
fn a_round_that_takes_the_plate_away_about_a_tall_peg_is_refused_by_name() {
    let at = [24.0, -15.5];
    let plate = less(&stand(), &rod(at, [5.0, 20.0], 1.5, 0.0));
    let body = with(&plate, &rod(at, [4.0, 14.0], 0.8, 0.0));
    let edge = pick(&body, [30.0, -20.0, 12.0]);
    match blended(&body, edge, Way::Round, 7.0) {
        Err(InsertError::Kept {
            cause: KeepError::StandsInCut { .. },
            ..
        }) => {}
        other => panic!("{:?}", other.map(|b| volume_of(&b.done.body))),
    }
}

/// A line drawn on a face far from an opening stays, though it lies level with the end of the fill that
/// one picked piece of a parted edge is blended on (row `PF12375`): there the fill of the bore ended at
/// one and a half times the round below the edge.
#[test]
fn a_line_drawn_level_with_a_fills_end_stays() {
    let doc = Document::default();
    let bored = less(
        &block([0.0; 3], [54.0, 26.0, 32.0]),
        &rod([28.0, 1.0], [-1.0, 40.0], 3.0, 0.0),
    );
    let side: FaceId = bored
        .faces()
        .find(|f| {
            f.bounding_box()
                .is_some_and(|b| b.max().x < 1e-3 && b.min().x > -1e-3)
        })
        .expect("the end face")
        .id();
    let plain = {
        let e = pick(&bored, [12.586, 0.0, 32.0]);
        blended(&bored, e, Way::Round, 6.0).unwrap().done.body
    };
    // level with the fill's end, and off it
    for z in [32.0 - 9.0, 32.0 - 8.0] {
        let cut = Surface::Plane(Plane::new(frame([0.0, 0.0, z], 0.0)));
        let mut cx = PlainCx::new();
        let lined = split_faces(&bored, &[side], &[Tool::Surface(&cut)], &mut cx.cx(&doc))
            .unwrap()
            .body;
        assert_eq!(lined.faces().count(), bored.faces().count() + 1);
        let e = pick(&lined, [12.586, 0.0, 32.0]);
        let out = blended(&lined, e, Way::Round, 6.0).unwrap().done.body;
        sound(&out);
        assert_eq!(out.faces().count(), plain.faces().count() + 1, "at {z}");
        assert!((volume_of(&out) - volume_of(&plain)).abs() <= 1e-9 * volume_of(&plain));
    }
}
