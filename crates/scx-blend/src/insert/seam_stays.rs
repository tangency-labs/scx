// Written for solidcorex. Apache-2.0.
//! The rows `PF5718` and `PF5806` routes where a sphere's seam meets a box's rounded foot
//! inside a side near the Turn's mitre, with the seam left where the union put it (t2 review
//! 1221zzNY). Since row `PF6154` [`blend_seams`](super::blend_seams) turns such a seam to the
//! box's corner before the blend (`tests/sphere_box_seam_corner.rs`), so these placements no
//! longer reach the routes that blend across it; the seam stays where that turn is not taken
//! (a pick at the seam's foot, or a corner that is no target), and those routes still
//! decide such a seam. Each case is blended here past the turn
//! ([`blend_run_on`](super::blend_run_on), what `blend_seams` runs when it turns nothing),
//! with the expectations it had before `PF6154`.
//!
//! The sphere has radius 10 about the origin, its seam the meridian through +x; the box `w`
//! by `d` stands from 1 below the junction's lowest point to 3 above the sphere's top,
//! turned about z. The seam's vertex on the foot parts no round (row `PF7072`): the
//! seam-free solid's 10 faces, 27 edges and 18 vertices where the seam crosses a rail at the
//! Turn, 26 and 17 where it ends at the mitre's rail end. The volume
//! is the same box's square to x (seam through a face's middle), which scx and the pin build
//! alike.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Scope, Undecided};
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs, Recorded};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::{BlendOptions, Blended, blend_run_on};
use crate::{BlendAsk, Size};

const R: f64 = 10.0;

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The sphere united with the `w` by `d` box, turned by `turn` radians about z.
fn joined(w: f64, d: f64, turn: f64, proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let ball = sphere(&Frame::WORLD, Length::from_mm(R), cx).unwrap().body;
        let hd = fmath::hypot(w, d) / 2.0;
        let bottom = (R * R - hd * hd).sqrt() - 1.0;
        let (s, c) = fmath::sin_cos(turn);
        let at = Point3::new(
            -0.5 * w * c + 0.5 * d * s,
            -0.5 * w * s - 0.5 * d * c,
            bottom,
        );
        let f = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let size = [w, d, R + 3.0 - bottom].map(Length::from_mm);
        let b = block(&f, size, cx).unwrap().body;
        boolean(&ball, &b, BooleanOp::Union, cx).unwrap().body
    })
}

/// The edges between the sphere and a plane.
fn junction(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let sphere: Vec<bool> = e
                .fins()
                .map(|f| matches!(body.face(f.face).unwrap().surface(), Surface::Sphere(_)))
                .collect();
            matches!(sphere[..], [true, false] | [false, true])
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The junction rounded with `fillet`, the seam left in place, asked in the body's order or
/// `reversed`.
fn blended((w, d, turn): (f64, f64, f64), fillet: f64, proofs: Proofs, reversed: bool) -> Brep {
    let body = joined(w, d, turn, proofs);
    let mut edges = junction(&body);
    if reversed {
        edges.reverse();
    }
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(fillet)),
        section: Section::Circle,
    }];
    with_cx(proofs, |cx| {
        let Blended { done, .. } = blend_run_on(
            &body,
            &asks,
            &BlendOptions::default(),
            crate::plan::Earlier::default(),
            cx,
        )
        .unwrap_or_else(|e| panic!("{w} x {d} turned {turn}, reversed {reversed}: {e}"));
        done.body
    })
}

/// [`blended`]: built, Full-clean, its counts, volume, whether it owes a rail end (row PF853's
/// `RailEnd`), and the record of the vertex the seam ends at on the blend.
fn rounded(
    size: (f64, f64, f64),
    fillet: f64,
    proofs: Proofs,
    reversed: bool,
) -> ([usize; 3], f64, bool, Option<Recorded>) {
    let at = format!("{size:?}, {proofs:?}, reversed {reversed}");
    let out = blended(size, fillet, proofs, reversed);
    let found = with_cx(proofs, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{at}: {found:?}"
    );
    let owed = sampled_warnings(&out).iter().any(|x| {
        matches!(
            x.kind,
            WarningKind::Sampled {
                owed: Owed::RailEnd
            }
        )
    });
    (counts(&out), volume_of(&out), owed, seam_end(&out).1)
}

fn counts(out: &Brep) -> [usize; 3] {
    [out.faces().len(), out.edges().len(), out.vertices().len()]
}

fn volume_of(out: &Brep) -> f64 {
    volume(
        out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Where the seam ends on the blend, and the accuracy recorded there.
fn seam_end(out: &Brep) -> (Point3, Option<Recorded>) {
    let seam = out
        .edges()
        .find(|e| {
            let on: Vec<_> = e.fins().map(|f| f.face).collect();
            matches!(on[..], [a, b] if a == b
                && matches!(out.face(a).unwrap().surface(), Surface::Sphere(_)))
        })
        .expect("the sphere's seam");
    // the seam's other end is the sphere's lower pole
    let end = [seam.start(), seam.end()]
        .into_iter()
        .max_by(|a, b| a.point().z.total_cmp(&b.point().z))
        .unwrap();
    (end.point(), end.accuracy().copied())
}

/// How far the rails' common end at the corner is from the seam, in closed form. The ball of
/// the fillet `r` at the mitre stands at `c = (w / 2 + r, d / 2 + r)` from the sphere's axis, so
/// it touches the sphere at `c R / (R + r)`; the seam's plane holds the axis and the point
/// `(w / 2, a d / 2)` of the box's side.
fn off_the_mitre(w: f64, d: f64, a: f64, r: f64) -> f64 {
    let (c, s) = ([w / 2.0 + r, d / 2.0 + r], [w / 2.0, a * d / 2.0]);
    let cross = c[0] * s[1] - c[1] * s[0];
    (cross / fmath::hypot(s[0], s[1])).abs() * R / (R + r)
}

/// The record at the mitre is the seam's distance from it: to a thousandth, the rail's end
/// being on the sphere to far less than that of the zone. It is certified, or owes `other`
/// alone, a proof of something else the same vertex carries: of all it states (row `PF7569`),
/// none hides another.
fn records_the_mitre(record: Option<Recorded>, truth: f64, other: Option<Owed>, at: &str) {
    let record = record.unwrap_or_else(|| panic!("{at}: no record at the seam's end"));
    let owes = other.map(|owed| Basis::Sampled { owed });
    assert!(
        record.basis.debts().iter().eq(owes)
            && (owes.is_some() || matches!(record.basis, Basis::Certified(_))),
        "{at}: {:?}",
        record.basis
    );
    let got = record.acc.length().mm();
    assert!(
        (got - truth).abs() <= 1e-3 * truth,
        "{at}: {got} vs {truth}"
    );
}

/// Within what two builds may differ by: the resolution (1e-5) over the rounds' faces, each
/// side, their area under the loop's length (at most 20) times a quarter turn of the fillet
/// (pi/2 x 1): 2 x 1e-5 x 32.
fn same_solid(v: f64, truth: f64) {
    assert!((v - truth).abs() <= 2.0 * 1e-5 * 32.0, "{v} vs {truth}");
}

/// The turn putting the 2 x 8 box's +x face's point `a` of the way from its middle to a
/// corner (`sign` picks which) on the seam: the Turn's mitre lies on the seam at `a = 0.75`.
fn on_face(a: f64, sign: f64) -> f64 {
    sign * fmath::atan2(a * 8.0, 2.0)
}

/// Row `PF5718`: on the 2 x 8 box the seam meets the 2-wide face 0.9 of the way to a corner,
/// past the Turn's mitre. The round on that face crosses the seam there; its rail is cut and
/// the seam carried across it, in both modes. The pin refuses it (`NoRoom`).
#[test]
fn a_seam_beside_a_box_corner_left_in_place_crosses_the_next_round() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (counts, v, _, _) = rounded((2.0, 8.0, -fmath::atan2(7.2, 2.0)), 0.5, proofs, false);
        assert_eq!(counts, [10, 27, 18], "{proofs:?}");
        same_solid(v, 4_242.176_211_169_4);
    }
}

/// Row `PF5718`: either side of the mitre beyond the reach, the seam crosses the join's own
/// short rail (`a = 0.6`) or the next round's past the mitre (`a = 0.91`), in either pick
/// order. The next round's search for the seam accounts for every place where its rail
/// comes within reach of it, so the Prove build owes no rail end.
#[test]
fn a_seam_left_in_place_beside_the_mitre_crosses_one_rail_proved() {
    for a in [0.6, 0.91] {
        for reversed in [false, true] {
            let (counts, v, owed, _) =
                rounded((2.0, 8.0, on_face(a, 1.0)), 0.5, Proofs::Prove, reversed);
            assert_eq!(counts, [10, 27, 18], "a {a}, reversed {reversed}");
            same_solid(v, 4_242.176_211_169_4);
            assert!(!owed, "a {a}, reversed {reversed}: a rail end owed");
        }
    }
}

/// t2 review 1218zzEP: on the 0.5 x 12 box, round 0.04, the seam within the zone of the
/// Turn's mitre (9.0e-6 off its rail end) but crossing the join's own short rail at a slant
/// 2.3e-4 from it ends at the mitre's vertex. The rail between the two is proved within the
/// zone of the seam (row `PF7074`), so nothing is owed, and the vertex records the seam's
/// certified distance from it. The same for the 2 x 8 box's round of 0.5 with the seam 9.0e-6
/// from the mitre on its other side.
#[test]
fn a_seam_left_in_place_at_the_mitre_is_read_by_the_turn() {
    let (w, d, a) = (0.5, 12.0, 0.867_789_020_852_308_5);
    let (counts, v, owed, record) =
        rounded((w, d, -fmath::atan2(d * a, w)), 0.04, Proofs::Prove, true);
    assert_eq!(counts, [10, 26, 17]);
    same_solid(v, 4_210.630_201_480_22);
    assert!(!owed, "0.5 x 12: a rail end owed");
    records_the_mitre(record, off_the_mitre(w, d, a, 0.04), None, "0.5 x 12");
    let (counts, v, owed, record) = rounded(
        (2.0, 8.0, on_face(0.749_995, 1.0)),
        0.5,
        Proofs::Prove,
        true,
    );
    assert_eq!(counts, [10, 26, 17]);
    same_solid(v, 4_242.176_211_169_4);
    assert!(!owed, "one proved place at the mitre");
    records_the_mitre(
        record,
        off_the_mitre(2.0, 8.0, 0.749_995, 0.5),
        None,
        "2 x 8",
    );
}

/// Row `PF5806` (t2 review 1218zzEY): on the 0.5 x 14 box, round 0.1, the seam 9.0e-6 off the
/// Turn's mitre at its rail end ends there, recorded so, no longer as an owed rail end
/// (row `PF7074`). That vertex, at (7.03824, -9.0e-6, 7.10374), is also the first of a rail whose
/// `RailBand` is still owed (row `PF7568`), alone: it owed both, which row `PF7569` made it
/// state, until the rail's end was proved (two debts of one vertex: `tests/touching_rails.rs`). The band of the
/// mitre's edge between the two rounds is laid on the rounds' trims (4.6e-6 and 5.4e-6 from
/// it), not the vertex's record, and the pair is decided in either pick order. The record is
/// kept.
#[test]
fn a_mitre_ending_where_a_seam_left_in_place_was_carried_is_decided() {
    let (w, d, a) = (0.5, 14.0, 0.724_470_957_035_081_2);
    for reversed in [false, true] {
        let (counts, v, owed, record) =
            rounded((w, d, fmath::atan2(d * a, w)), 0.1, Proofs::Prove, reversed);
        assert_eq!(counts, [10, 26, 17], "reversed {reversed}");
        same_solid(v, 4_216.095_492_983_03);
        assert!(!owed, "reversed {reversed}: a rail end owed");
        records_the_mitre(
            record,
            off_the_mitre(w, d, a, 0.1),
            Some(Owed::RailBand),
            &format!("reversed {reversed}"),
        );
    }
}

/// Review of row `PF7074`: the seam between the zone (1e-5) and the insert's reach for one
/// vertex (four times that) off the Turn's mitre, on either side of it. The rails' end is not on
/// the seam, so the seam ends at its own crossing of the rail there, a vertex of its own beside
/// the mitre's, and is never moved to it: the counts are those of a seam farther off
/// ([`a_seam_left_in_place_beside_the_mitre_crosses_one_rail_proved`]). In both pick orders and
/// on both sides of the box's face, where the rails run the other way.
#[test]
fn a_seam_between_the_zone_and_the_reach_of_the_mitre_ends_at_its_own_crossing() {
    let (w, d, r) = (2.0, 8.0, 0.5);
    // how far off the mitre a step of `a` puts the seam, all but linear so near it
    let per = off_the_mitre(w, d, 0.751, r) / 0.001;
    for off in [1.5e-5, 3e-5] {
        for a in [0.75 - off / per, 0.75 + off / per] {
            let truly = off_the_mitre(w, d, a, r);
            assert!((truly - off).abs() < 0.01 * off, "{truly}");
            for (sign, reversed) in [(1.0, false), (1.0, true), (-1.0, false), (-1.0, true)] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    // the check leaves the two rounds beside the mitre undecided there (row
                    // PF8108, held by the next test)
                    if reversed && proofs == Proofs::Prove {
                        continue;
                    }
                    let at =
                        format!("{off} off, a {a}, sign {sign}, reversed {reversed}, {proofs:?}");
                    let (counts, v, owed, record) =
                        rounded((w, d, on_face(a, sign)), r, proofs, reversed);
                    assert_eq!(counts, [10, 27, 18], "{at}");
                    same_solid(v, 4_242.176_211_169_4);
                    assert!(!owed, "{at}: a rail end owed");
                    // on the seam to within the zone, not the distance to the mitre
                    let far = record.map_or(0.0, |x| x.acc.length().mm());
                    assert!(far <= 1e-5, "{at}: {far}");
                }
            }
        }
    }
}

/// Row `PF8108`: under Prove with the picks reversed, the seam 1.2e-5 and 1.5e-5 past the
/// mitre, built since row `PF7074`: the seam-free solid's volume and the counts of a seam
/// farther off, and nothing found. The check may leave open only whether the two rounds that
/// meet at the mitre cross, and need not.
#[test]
fn a_seam_just_past_the_mitre_leaves_at_most_the_two_rounds_there_undecided() {
    let (w, d, r) = (2.0, 8.0, 0.5);
    let per = off_the_mitre(w, d, 0.751, r) / 0.001;
    for off in [1.2e-5, 1.5e-5] {
        let turn = on_face(0.75 + off / per, 1.0);
        let out = blended((w, d, turn), r, Proofs::Prove, true);
        assert_eq!(counts(&out), [10, 27, 18], "{off}");
        same_solid(volume_of(&out), 4_242.176_211_169_4);
        let found = with_cx(Proofs::Prove, |cx| {
            scx_check::check(&out, cx, Scope::Full).unwrap()
        });
        assert!(found.list.is_empty(), "{off}: {found:?}");
        assert!(found.undecided.len() <= 1, "{off}: {found:?}");
        // the seam ends `off` from the mitre
        let (at, _) = seam_end(&out);
        for u in &found.undecided {
            let Undecided::FacesCross { a, b, .. } = u else {
                panic!("{off}: {u:?}");
            };
            for f in [*a, *b] {
                let kind = out.face(f).unwrap().surface();
                assert!(
                    !matches!(kind, Surface::Plane(_) | Surface::Sphere(_)),
                    "{off}: not a round, {u:?}"
                );
            }
            let meet_there = out.edges().any(|e| {
                let on: Vec<_> = e.fins().map(|x| x.face).collect();
                let near = |p: Point3| (p - at).length() < 1e-4;
                on.contains(a)
                    && on.contains(b)
                    && (near(e.start().point()) || near(e.end().point()))
            });
            assert!(meet_there, "{off}: not the two at the mitre, {u:?}");
        }
    }
}
