// Written for solidcorex. Apache-2.0.
//! A small block with rounded uprights and a rounded top, hollowed through its bottom, far from
//! the origin (row PF10281, #803). A wall thicker than the top's round leaves no round inside:
//! the round's rails are tangent as far as the coordinates' rounding lets them be read.
#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size};
use scx_brep::op::{PlainCx, Scratch, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::{Surface, blend::Section};

/// The volume of the block of 0.6 x 0.4 x 0.25, `t` off its sides and top: its uprights' rounds of
/// `upright` and its top's of 0.02 are smaller by `t`, the top's a corner from 0.02 on.
fn crowned(upright: f64, t: f64) -> f64 {
    let (a, b, big, r) = (
        0.6 - 2.0 * t,
        0.4 - 2.0 * t,
        upright - t,
        (0.02_f64 - t).max(0.0),
    );
    // a level `s` inside the walls: its area is `a b - (4 - pi) big^2` less `q s` and with `k s^2`
    let (area, k) = (a * b - (4.0 - PI) * big * big, PI);
    let q = 2.0 * (a + b) - (8.0 - 2.0 * PI) * big;
    // over the round `s = r (1 - cos w)`, `dz = r cos w dw`, `w` from 0 to a right angle
    let (one, two) = (1.0 - PI / 4.0, 5.0 / 3.0 - PI / 2.0);
    area * (0.25 - t) - q * r * r * one + k * r * r * r * two
}

fn rounded(body: &Brep, r: f64, edges: Vec<EdgeId>) -> Brep {
    let doc = Document::default();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let done = scx_blend::blend(body, &[ask], &mut PlainCx::new().cx(&doc));
    done.unwrap().done.body
}

/// The block at `o`, its uprights rounded by `upright` and then its top's rim by 0.02.
fn crowned_block(o: Point3, upright: f64) -> Brep {
    let doc = Document::default();
    let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
    let sides = [0.6, 0.4, 0.25].map(Length::from_mm);
    let made = scx_make::block(&frame, sides, &mut PlainCx::new().cx(&doc));
    let block = made.unwrap().body;
    let high = |p: Point3| p.z - o.z > 0.24;
    let picked = |b: &Brep, of: fn(bool, bool) -> bool| -> Vec<EdgeId> {
        b.edges()
            .filter(|e| of(high(e.start().point()), high(e.end().point())))
            .map(scx_brep::Edge::id)
            .collect()
    };
    let uprights = rounded(&block, upright, picked(&block, |s, e| s != e));
    rounded(&uprights, 0.02, picked(&uprights, |s, e| s && e))
}

/// The height turns no normal at the top's own rails, however far up the block is, and every rail
/// of the rim is one whose turn is known.
#[test]
fn a_height_allows_the_top_s_rails_nothing() {
    for up in [0.0, 1e5, -1e5] {
        let body = crowned_block(Point3::new(0.0, 0.0, up), 0.08);
        let high = |p: Point3| p.z - up > 0.2299;
        let top = |e: &scx_brep::Edge<'_>| {
            [e.start(), e.end()]
                .iter()
                .all(|v| (v.point().z - up - 0.25).abs() < 1e-6)
        };
        let mut told = [0; 2];
        for e in body.edges() {
            if !(high(e.start().point()) && high(e.end().point())) {
                continue;
            }
            let turn = scx_bodyq::rounding_turn(&body, e.id());
            let turn = turn.unwrap_or_else(|| panic!("{up}: {e:?}"));
            assert!(!top(&e) || turn < 1e-12, "{up}: {turn} {e:?}");
            told[usize::from(top(&e))] += 1;
        }
        // eight rails about the top, eight on the sides and eight between the rim's pieces
        assert_eq!(told, [16, 8], "{up}");
    }
}

#[test]
fn a_wall_past_the_top_s_round_hollows_a_small_block_anywhere() {
    let doc = Document::default();
    for at in [
        [0.0; 3],
        [2e4, 2e4, 2e4],
        [1e5, -2e5, 5e4],
        [-1e5, -1e5, 1e5],
        [1e6, -2e6, 5e5],
    ] {
        let o = Point3::new(at[0], at[1], at[2]);
        let body = crowned_block(o, 0.08);
        let bottom = body.faces().find(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses().all(|u| (u.start().point().z - o.z).abs() < 1e-6)
        });
        let bottom = bottom.unwrap().id();
        for t in [0.021, 0.03, 0.04] {
            let cx = &mut PlainCx::new();
            let cx = &mut cx.cx(&doc);
            let made = shell(&body, &[bottom], Length::from_mm(-t), Join::Extend, cx);
            let made = made.unwrap_or_else(|e| panic!("{at:?} {t}: {e}")).body;
            let found = scx_check::check(&made, cx, scx_check::Scope::Full).unwrap();
            assert!(found.is_clean(), "{at:?} {t}: {found:?}");
            assert_eq!(made.faces().len(), 27, "{at:?} {t}");
            let tight = scx_mass::RelAccuracy::new(1e-9).unwrap();
            let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
            let v = scx_mass::volume(&made, tight, &mut scratch, &mut budget, &Stop::new());
            let (v, want) = (v.unwrap().value, crowned(0.08, 0.0) - crowned(0.08, t));
            // the coordinates' own rounding there, over the walls' area
            let off = 1e-9 + 4e-16 * o.x.abs().max(o.y.abs());
            assert!((v - want).abs() < off, "{at:?} {t}: {v} for {want}");
        }
    }
}

/// How many faces `body` hollowed through `bottom` has, checked, and how many features the
/// shell says it left out.
fn hollowed(body: &Brep, bottom: impl Fn(Point3) -> bool, t: f64) -> Result<(Brep, usize), String> {
    let doc = Document::default();
    let open = body.faces().find(|f| {
        matches!(f.surface(), Surface::Plane(_)) && f.uses().all(|u| bottom(u.start().point()))
    });
    let open = open.unwrap().id();
    let cx = &mut PlainCx::new();
    let cx = &mut cx.cx(&doc);
    let done = shell(body, &[open], Length::from_mm(-t), Join::Extend, cx);
    let done = done.map_err(|e| e.to_string())?;
    let found = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
    assert!(found.is_clean(), "{t}: {found:?}");
    let removed = |w: &&Warning| matches!(w.kind, WarningKind::FeatureRemoved { .. });
    let said = done.report.warnings.iter().filter(removed).count() + done.body.removed().len();
    Ok((done.body, said))
}

/// The walls about the top's round of 0.02: one short of it, one that leaves 1e-5 of it, the
/// radius itself, and one past it. Used up, the round goes at both places. Of 0.01999 something is
/// left, and far out, where its rails are not proved tangent within 1e-8, it stays. The origin
/// takes it off and does not say so (row PF10996).
#[test]
fn a_round_of_which_something_is_left_stays_far_out() {
    for (at, left) in [([0.0; 3], 27), ([1e5, -2e5, 5e4], 35)] {
        let o = Point3::new(at[0], at[1], at[2]);
        let body = crowned_block(o, 0.08);
        for (t, faces) in [(0.019, 35), (0.01999, left), (0.02, 27), (0.021, 27)] {
            let low = |p: Point3| (p.z - o.z).abs() < 1e-6;
            let (made, said) = hollowed(&body, low, t).unwrap();
            assert_eq!((made.faces().len(), said), (faces, 0), "{at:?} {t}");
        }
    }
}

/// The block with uprights of 0.02091. Where they and the top's round are used up, or enough of
/// them is left, it is hollowed far out as at the origin. By 0.0209, where 1e-5 of the uprights is
/// left and stays (D190), it is hollowed at the origin alone.
#[test]
fn rounds_used_up_together_go_far_out_as_at_the_origin() {
    for at in [[0.0; 3], [1e5, -2e5, 5e4]] {
        let o = Point3::new(at[0], at[1], at[2]);
        let body = crowned_block(o, 0.02091);
        let low = |p: Point3| (p.z - o.z).abs() < 1e-6;
        for (t, faces) in [(0.0205, 27), (0.02091, 23), (0.022, 23)] {
            let (made, said) = hollowed(&body, low, t).unwrap();
            assert_eq!((made.faces().len(), said), (faces, 0), "{at:?} {t}");
        }
        let left = hollowed(&body, low, 0.0209);
        if at == [0.0; 3] {
            let (made, said) = left.unwrap();
            assert_eq!((made.faces().len(), said), (27, 0));
            let tight = scx_mass::RelAccuracy::new(1e-12).unwrap();
            let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
            let v = scx_mass::volume(&made, tight, &mut scratch, &mut budget, &Stop::new());
            let v = v.unwrap().value;
            // the crown less a straight prism 0.2291 high with corners of 1e-5
            let want = crowned(0.02091, 0.0) - crowned(0.02091, 0.0209);
            assert!((want - 0.013_932_066_959_340_184).abs() < 1e-16, "{want}");
            assert!((v - want).abs() < 1e-13, "{v} for {want}");
        } else {
            assert!(left.is_err(), "{at:?}");
        }
    }
}
