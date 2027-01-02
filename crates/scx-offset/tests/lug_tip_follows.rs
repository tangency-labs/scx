// Written for solidcorex. Apache-2.0.
//! A lug's round tip follows a side that moves, however slight the sides' lean (issue 1415, row
//! PF9592). Where it would not be whole there, the side moved in cuts it and the result says so.
//! Every volume is a closed form worked out here.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_local::delete_faces;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, cos, sin, tan};
use scx_num::frame::{Frame, Sense};
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported, TipWhy, offset_faces};
use scx_planar::Segment;

use crate::sc_b12::{
    at, common, cut, cylinder, extrude_in, face_at, frame, mm, p2, polygon, rel, union, vol,
};

/// The lugs' thickness.
const T: f64 = 8.0;

fn under<R>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace))
}

fn proofs(p: Proofs) -> Settings {
    Settings::new().with_proofs(p)
}

/// A lug on `f`: its flat base on x = 0, its tip of `r` about (`l`, 0), each side at `h` to the x axis
/// and tangent to the tip, with a bore of `bore` about the tip's centre.
#[derive(Clone, Copy, Debug)]
struct Lug {
    f: Frame,
    r: f64,
    l: f64,
    h: f64,
    bore: f64,
}

impl Lug {
    fn new(r: f64, l: f64, degrees: f64, bore: f64) -> Self {
        let (f, h) = (at([0.0; 3]), degrees.to_radians());
        Self { f, r, l, h, bore }
    }

    /// The point (`x`, `y`) at the height `z` over the lug's frame.
    fn point(&self, [x, y, z]: [f64; 3]) -> [f64; 3] {
        let p = self.f.origin()
            + self.f.x().as_vec() * x
            + self.f.y().as_vec() * y
            + self.f.z().as_vec() * z;
        [p.x, p.y, p.z]
    }

    /// The corners: base, tangent points, base, going round.
    fn corners(&self) -> [[f64; 2]; 4] {
        let base = (sin(self.h) * self.l + self.r) / cos(self.h);
        let (x, y) = (self.l + self.r * sin(self.h), self.r * cos(self.h));
        [[0.0, -base], [x, -y], [x, y], [0.0, base]]
    }

    /// A point in the middle of the side at `+y` (`up`) or `-y`.
    fn side(&self, up: bool) -> [f64; 3] {
        let [_, _, [x, y], [_, base]] = self.corners();
        let y = f64::midpoint(base, y);
        self.point([x / 2.0, if up { y } else { -y }, T / 2.0])
    }

    fn drawn(&self) -> Brep {
        let p = self.corners();
        let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
        let tip = Segment::arc(
            p2(self.l, 0.0),
            p2(p[1][0], p[1][1]),
            p2(p[2][0], p[2][1]),
            Sense::Forward,
        );
        let outline = vec![line(p[0], p[1]), tip, line(p[2], p[3]), line(p[3], p[0])];
        self.bored(extrude_in(&self.f, outline, Vec::new(), 0.0, T))
    }

    fn joined(&self) -> Brep {
        let body = extrude_in(&self.f, polygon(&self.corners()), Vec::new(), 0.0, T);
        self.bored(union(&body, &self.rod([self.l, 0.0], self.r)))
    }

    fn rod(&self, [x, y]: [f64; 2], r: f64) -> Brep {
        let z = self.f.z().as_vec();
        cylinder(self.point([x, y, 0.0]), [z.x, z.y, z.z], r, T)
    }

    fn bored(&self, b: Brep) -> Brep {
        if self.bore > 0.0 {
            cut(&b, &self.rod([self.l, 0.0], self.bore))
        } else {
            b
        }
    }

    /// The area of the sharp lug less what its tip takes off the corner, its sides `w` further apart
    /// than they are at rest.
    fn area(&self, w: f64) -> f64 {
        let h = self.h;
        let across = 2.0 * (sin(h) * self.l + self.r) + w;
        let corner = self.r * self.r * (1.0 / tan(h) - (FRAC_PI_2 - h));
        across * across / (4.0 * sin(h) * cos(h)) - corner
    }

    /// The volume with the tip gone along with a side moved `d`, out positive.
    fn follows(&self, d: f64) -> f64 {
        T * (self.area(d) - PI * self.bore * self.bore)
    }

    /// The volume with the tip where it was and a side moved in by `d`: less the strip along the side,
    /// cut slanting at the base, half a segment of the tip, and what of the bore lay there.
    fn stays(&self, d: f64) -> f64 {
        let (r, h, b) = (self.r, self.h, self.bore);
        let strip = d * (self.l + r * sin(h)) / cos(h) - d * d * tan(h) / 2.0;
        let hole = PI * b * b - segment(b, d - (r - b));
        T * (self.area(0.0) - strip - segment(r, d) / 2.0 - hole)
    }

    /// Whether the tip is whole where it goes with a side moved `d`: both its rails, `r sin h` ahead of its
    /// centre, short of the base,
    /// and the bore within it.
    fn has_room(&self, d: f64) -> bool {
        let back = -d / sin(2.0 * self.h);
        d > 0.0
            || self.l - back * cos(self.h) + self.r * sin(self.h) > 0.0
                && (self.bore == 0.0 || back + self.bore < self.r)
    }
}

/// The area a chord `d` deep cuts off a circle of `r`; the whole circle from `2 r` on.
fn segment(r: f64, d: f64) -> f64 {
    if d <= 0.0 {
        return 0.0;
    }
    let d = d.min(2.0 * r);
    r * r * acos(1.0 - d / r) - (r - d) * (2.0 * r * d - d * d).sqrt()
}

/// `part` with the faces of `asks` moved: the body and what is said of its tip (owed proofs, and an end of
/// the side at the bore it cuts open that was not told, are not of it).
fn moved(
    part: &Brep,
    asks: &[(FaceId, f64)],
    settings: &Settings,
) -> Result<(Brep, Vec<Warning>), OffsetError> {
    let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    under(settings, |cx| offset_faces(part, &asks, Join::Extend, cx)).map(|done| {
        let owed = |w: &Warning| {
            matches!(
                w.kind,
                WarningKind::Sampled { .. }
                    | WarningKind::Decided { .. }
                    | WarningKind::EndNotDecided
            )
        };
        let told = done.report.warnings.into_iter().filter(|w| !owed(w));
        (done.body, told.collect())
    })
}

/// What is wrong with the lug once a side is moved by `d`.
fn fault(lug: &Lug, part: &Brep, up: bool, d: f64, settings: &Settings) -> Option<String> {
    let side = face_at(part, lug.side(up));
    let tip = face_at(part, lug.point([lug.l + lug.r, 0.0, T / 2.0]));
    let (b, told) = match moved(part, &[(side, d)], settings) {
        Ok(made) => made,
        Err(e) => return Some(format!("{e:?}")),
    };
    let (want, says) = if lug.has_room(d) {
        (lug.follows(d), Vec::new())
    } else {
        let cut = Warning {
            entity: Entity::Face(tip),
            kind: WarningKind::RoundCutBySide { side },
        };
        (lug.stays(-d), vec![cut])
    };
    let report = under(settings, |cx| {
        scx_check::check(&b, cx, Scope::Full).unwrap()
    });
    if !(report.is_clean() && report.class == Class::Solid) {
        return Some(format!("{report:?}"));
    }
    // (places are stored to some 1e-14 mm, and the tip's place along the lug takes that over sin 2h)
    if rel(vol(&b), want) > 1e-9 + 1e-14 / sin(2.0 * lug.h) {
        return Some(format!("{} against {want}", vol(&b)));
    }
    (told != says).then(|| format!("says {told:?}, not {says:?}"))
}

#[track_caller]
fn none(wrong: &[String]) {
    assert!(wrong.is_empty(), "{} wrong: {wrong:#?}", wrong.len());
}

const LEANS: [f64; 11] = [0.01, 0.3, 0.5, 1.0, 1.001, 1.01, 1.1, 1.25, 1.5, 2.0, 5.0];
const MOVES: [f64; 10] = [-5.0, -2.5, -1.5, -0.3, -0.1, 0.1, 0.3, 1.5, 2.5, 5.0];

/// Every lean and every move, in both proof modes.
#[test]
fn a_tip_follows_its_side_at_every_lean_or_is_cut_and_told() {
    let mut bad = Vec::new();
    for mode in [Proofs::Prove, Proofs::Sample] {
        for lean in LEANS {
            for bore in [0.0, 2.0] {
                let lug = Lug::new(5.0, 56.0, lean, bore);
                let part = lug.drawn();
                for d in MOVES {
                    if let Some(e) = fault(&lug, &part, true, d, &proofs(mode)) {
                        bad.push(format!(
                            "{mode:?}, {lean} degrees, bore {bore}, by {d}: {e}"
                        ));
                    }
                }
            }
        }
    }
    none(&bad);
}

/// A spline copy of the lug answers as the lug does, whole or in any part of it that the move reads: the
/// side asked, the other one, the tip, the two ends.
#[test]
fn a_spline_copy_of_a_lug_answers_as_the_lug() {
    let mut bad = Vec::new();
    for lean in [0.01, 0.5, 1.0, 1.001, 1.25, 2.0, 5.0] {
        for bore in [0.0, 2.0] {
            let lug = Lug::new(5.0, 56.0, lean, bore);
            let part = lug.drawn();
            let side = |up| face_at(&part, lug.side(up));
            let tip = face_at(&part, [61.0, 0.0, T / 2.0]);
            let ends = [0.0, T].map(|z| face_at(&part, [20.0, 0.0, z]));
            for (what, nets) in [
                ("all", part.faces().map(scx_brep::Face::id).collect()),
                ("asked side", vec![side(true)]),
                ("other side", vec![side(false)]),
                ("tip", vec![tip]),
                ("ends", ends.to_vec()),
            ] {
                let twin = scx_bodyq::nurbs_twin_of(&part, &nets).unwrap();
                assert!(twin.kept.iter().all(|(f, _)| !nets.contains(f)), "{what}");
                let modes: &[Proofs] = if what == "all" {
                    &[Proofs::Prove, Proofs::Sample]
                } else {
                    &[Proofs::Prove]
                };
                for &mode in modes {
                    for d in [-5.0, -1.5, -0.3, 0.3, 1.5] {
                        if let Some(e) = fault(&lug, &twin.body, true, d, &proofs(mode)) {
                            bad.push(format!(
                                "{mode:?}, {what}, {lean} degrees, bore {bore}, by {d}: {e}"
                            ));
                        }
                    }
                }
            }
        }
    }
    none(&bad);
}

/// Spline copies of lugs in other places, made by joining, of a small tip and of sides a hair off parallel.
#[test]
fn spline_copies_of_other_lugs_answer_as_the_lugs() {
    let turned = frame([300.0, -200.0, 90.0], [2.0, -1.0, 2.0], [1.0, 2.0, 0.0]);
    let mut bad = Vec::new();
    for (lug, moves) in [
        (
            Lug {
                f: turned,
                ..Lug::new(5.0, 56.0, 1.0, 2.0)
            },
            [-1.5, -0.3, 0.3],
        ),
        (Lug::new(5.0, 400.0, 0.5, 0.0), [-1.5, -0.3, 0.3]),
        (Lug::new(0.02, 56.0, 0.01, 0.0), [-0.019, -0.01, 0.1]),
        (Lug::new(5.0, 56.0, 0.000_04, 0.0), [-1.5, -0.00002, 0.0002]),
    ] {
        for (how, part) in [("drawn", lug.drawn()), ("joined", lug.joined())] {
            let twin = scx_bodyq::nurbs_twin(&part, &[]).unwrap();
            for up in [true, false] {
                for d in moves {
                    if let Some(e) = fault(&lug, &twin.body, up, d, &Settings::new()) {
                        bad.push(format!("{lug:?}, {how}, up {up}, by {d}: {e}"));
                    }
                }
            }
        }
    }
    none(&bad);
}

/// Long, thin and short lugs, made by joining a cylinder: the size of the part decides nothing.
#[test]
fn a_tip_follows_on_long_and_short_lugs() {
    let mut bad = Vec::new();
    for (r, l) in [(1.0, 56.0), (5.0, 400.0), (5.0, 12.0), (2.0, 20.0)] {
        for lean in [0.5, 1.0, 2.0] {
            let lug = Lug::new(r, l, lean, 0.0);
            let part = lug.joined();
            for share in [-0.3, -0.06, -0.02, 0.02, 0.06, 0.3] {
                let d = share * r;
                if let Some(e) = fault(&lug, &part, true, d, &Settings::new()) {
                    bad.push(format!("r {r}, l {l}, {lean} degrees, by {d}: {e}"));
                }
            }
        }
    }
    none(&bad);
}

/// Turned in space and far from the origin, either side asked.
#[test]
fn a_tip_follows_wherever_the_lug_stands() {
    let mut bad = Vec::new();
    let places = [
        ([0.0; 3], [0.0, 0.0, -1.0], [0.6, 0.8, 0.0]),
        ([300.0, -200.0, 90.0], [2.0, -1.0, 2.0], [1.0, 2.0, 0.0]),
        ([0.0, 0.0, 7.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
    ];
    for (k, (o, z, x)) in places.into_iter().enumerate() {
        for (lean, bore) in [(0.5, 0.0), (1.0, 2.0), (1.5, 2.0), (5.0, 2.0)] {
            let lug = Lug {
                f: frame(o, z, x),
                ..Lug::new(5.0, 56.0, lean, bore)
            };
            for (how, part) in [("drawn", lug.drawn()), ("joined", lug.joined())] {
                for up in [true, false] {
                    for d in [-1.5, -0.3, 0.3, 1.5] {
                        if let Some(e) = fault(&lug, &part, up, d, &Settings::new()) {
                            bad.push(format!(
                                "place {k}, {how}, {lean} degrees, bore {bore}, up {up}, by {d}: {e}"
                            ));
                        }
                    }
                }
            }
        }
    }
    none(&bad);
}

/// Both sides moved at once, in either order: the tip goes straight back or out, and a cut names both
/// sides.
#[test]
fn a_tip_follows_both_sides() {
    let mut bad = Vec::new();
    for (lean, d) in [(1.0, 0.3), (1.0, -0.3), (0.5, -1.5)] {
        let lug = Lug::new(5.0, 56.0, lean, 0.0);
        let part = lug.drawn();
        let [a, b] = [true, false].map(|up| face_at(&part, lug.side(up)));
        let tip = face_at(&part, lug.point([61.0, 0.0, 4.0]));
        // along the axis by d / sin h
        let follows = lug.l + d / sin(lug.h) + lug.r * sin(lug.h) > 0.0;
        let (want, says) = if follows {
            (T * lug.area(2.0 * d), Vec::new())
        } else {
            let both = [a.min(b), a.max(b)].map(|side| Warning {
                entity: Entity::Face(tip),
                kind: WarningKind::RoundCutBySide { side },
            });
            // the two strips overlap nowhere: each side stays on its own half
            let once = T * lug.area(0.0) - lug.stays(-d);
            (T * lug.area(0.0) - 2.0 * once, both.to_vec())
        };
        for asks in [[(a, d), (b, d)], [(b, d), (a, d)]] {
            match moved(&part, &asks, &Settings::new()) {
                Ok((body, told)) => {
                    if rel(vol(&body), want) > 1e-9 || told != says {
                        bad.push(format!("{lean} {d}: {} for {want}, {told:?}", vol(&body)));
                    }
                }
                Err(e) => bad.push(format!("{lean} {d}: {e:?}")),
            }
        }
    }
    none(&bad);
}

/// Parallel sides, and sides that come less than the resolution nearer over the lug's length, meet
/// nowhere: the tip stays, a side moved out leaves a step and one moved in cuts it, and nothing is said.
#[test]
fn a_half_round_tip_stays_where_it_is() {
    let mut bad = Vec::new();
    // 2 sin h times 3 mm is 9e-6 at the second lean
    for (l, h) in [(56.0, 0.0), (3.0, 1.5e-6)] {
        let (r, base) = (5.0, sin(h) * l + 5.0);
        let f = at([0.0; 3]);
        let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
        let (x, y) = (l + r * sin(h), r * cos(h));
        let tip = Segment::arc(p2(l, 0.0), p2(x, -y), p2(x, y), Sense::Forward);
        let outline = vec![
            line([0.0, -base], [x, -y]),
            tip,
            line([x, y], [0.0, base]),
            line([0.0, base], [0.0, -base]),
        ];
        let part = extrude_in(&f, outline, Vec::new(), 0.0, T);
        let side = face_at(&part, [x / 2.0, f64::midpoint(base, y), T / 2.0]);
        let whole = T * (2.0 * r * l + PI * r * r / 2.0);
        for (d, want) in [
            (1.5, whole + T * 1.5 * l),
            (-1.5, whole - T * (1.5 * l + segment(r, 1.5) / 2.0)),
        ] {
            match moved(&part, &[(side, d)], &Settings::new()) {
                Ok((b, told)) => {
                    // (the lean itself is worth under 1e-5 mm2)
                    if rel(vol(&b), want) > 1e-6 || !told.is_empty() {
                        bad.push(format!("{h} {d}: {} for {want}, {told:?}", vol(&b)));
                    }
                }
                Err(e) => bad.push(format!("{h} {d}: {e:?}")),
            }
        }
    }
    none(&bad);
}

/// Small tips, and sides a hair off parallel: the tip is told from a link's half round by what the sides
/// close up over the lug's length, not by the tip's size. The lengths to go are `d / sin(2 h)`: 286 mm for
/// 0.1 at 0.01 degrees, 143 for 0.0002 at 0.00004.
#[test]
fn a_small_tip_and_a_slight_lean_follow_too() {
    let mut bad = Vec::new();
    for mode in [Proofs::Prove, Proofs::Sample] {
        for (r, lean, moves) in [
            (0.02, 0.01, [0.1, -0.01, 0.01, -0.019]),
            (0.0286, 0.01, [0.1, -0.01, 0.01, -0.025]),
            (0.0287, 0.01, [0.1, -0.01, 0.01, -0.025]),
            (0.03, 0.01, [0.1, -0.01, 0.01, -0.025]),
            (0.1, 0.001, [0.01, -0.001, 0.001, -0.05]),
            (5.0, 0.000_04, [0.0002, -0.00002, -0.5, -1.5]),
        ] {
            let lug = Lug::new(r, 56.0, lean, 0.0);
            let part = lug.drawn();
            for up in [true, false] {
                for d in moves {
                    if let Some(e) = fault(&lug, &part, up, d, &proofs(mode)) {
                        bad.push(format!(
                            "{mode:?}, r {r}, {lean} degrees, up {up}, by {d}: {e}"
                        ));
                    }
                }
            }
        }
    }
    none(&bad);
    // the volumes an outside reader worked out for three of them
    for (r, lean, d, want) in [
        (0.02, 0.01, 0.1, 273.368_520_011),
        (0.02, 0.01, -0.01, 9.802_299_530),
        (5.0, 0.000_04, 0.0002, 16_253.536_874_267),
    ] {
        let lug = Lug::new(r, 56.0, lean, 0.0);
        assert!(
            rel(lug.follows(d), want) < 1e-8,
            "{} {want}",
            lug.follows(d)
        );
    }
}

/// A tip whose centre comes to lie behind the lug's base is whole as long as its rails, `r sin h` ahead of
/// the centre, are not: 0.22 mm ahead here. A little further in there is no side left, and the side cuts it.
#[test]
fn a_tip_is_whole_up_to_its_rails() {
    let lug = Lug::new(5.0, 12.0, 5.0, 0.0);
    let part = lug.drawn();
    let mut bad = Vec::new();
    for (d, follows) in [
        (-2.05, true),
        (-2.129_718_443_413_276, true),
        (-2.16, true),
        (-2.175, false),
        (-2.3, false),
    ] {
        assert_eq!(lug.has_room(d), follows, "{d}");
        bad.extend(fault(&lug, &part, true, d, &Settings::new()).map(|e| format!("{d}: {e}")));
    }
    none(&bad);
    assert!(rel(lug.follows(-2.129_718_443_413_276), 296.739_201_574) < 1e-9);
}

/// Sides under 1e-6 radians off parallel that still close up by 2e-5 or 5.6e-5 over the lug are no link's:
/// a side moved in cuts the tip, which has nowhere near the room to follow, and that is told. Moved out,
/// the tip goes along, kilometres off, or the move is refused by the tip's name; no step is left.
#[test]
fn sides_that_close_up_over_a_long_lug_are_not_parallel() {
    let mut bad = Vec::new();
    for (l, h) in [(56.0, 5e-7), (100.0, 1e-7), (400.0, 7e-8)] {
        let lug = Lug {
            h,
            ..Lug::new(5.0, l, 0.0, 0.0)
        };
        let part = lug.drawn();
        let side = face_at(&part, lug.side(true));
        let tip = face_at(&part, [l + 5.0, 0.0, T / 2.0]);
        // (the lean makes the base 2 l h wider)
        let whole = T * (10.0 * l + PI * 12.5 + h * l * l);
        let want = whole - T * (1.5 * l + segment(5.0, 1.5) / 2.0);
        let says = vec![Warning {
            entity: Entity::Face(tip),
            kind: WarningKind::RoundCutBySide { side },
        }];
        match moved(&part, &[(side, -1.5)], &Settings::new()) {
            Ok((b, told)) if rel(vol(&b), want) < 1e-8 && told == says => {}
            Ok((b, told)) => bad.push(format!("{l} {h} in: {} for {want}, {told:?}", vol(&b))),
            Err(e) => bad.push(format!("{l} {h} in: {e:?}")),
        }
        match moved(&part, &[(side, 1.5)], &Settings::new()) {
            Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
                face,
                why: BlendWhy::TipCannotFollow { .. },
            })) if face == tip => {}
            Ok((b, told)) if rel(vol(&b), lug.follows(1.5)) < 1e-6 && told.is_empty() => {}
            Ok((b, told)) => bad.push(format!("{l} {h} out: {}, {told:?}", vol(&b))),
            Err(e) => bad.push(format!("{l} {h} out: {e:?}")),
        }
    }
    none(&bad);
}

/// The lug's base moved with its side: the tip has the room there is once both are moved, in either order of
/// the picks. Moved out, the base makes room for a tip that had none; what is left is the lug as long as that.
#[test]
fn a_base_moved_in_the_same_call_gives_the_tip_its_room() {
    let lug = Lug::new(5.0, 12.0, 5.0, 0.0);
    let drawn = lug.drawn();
    let back = face_at(&drawn, [0.0, 0.0, T / 2.0]);
    // the lug, a spline copy of it, and one of its base alone
    let whole = scx_bodyq::nurbs_twin(&drawn, &[]).unwrap().body;
    let behind = scx_bodyq::nurbs_twin_of(&drawn, &[back]).unwrap().body;
    let mut bad = Vec::new();
    for (what, part) in [("lug", &drawn), ("copy", &whole), ("base", &behind)] {
        let [side, base, tip] =
            [lug.side(true), [0.0, 0.0, T / 2.0], [17.0, 0.0, T / 2.0]].map(|p| face_at(part, p));
        for (d, out) in [
            (-2.129_718_443_413_276, 1.0),
            (-2.2, 1.0),
            (-2.2, 2.0),
            (-2.2, 3.0),
            (-2.3, 1.0),
            (-2.3, 2.0),
            (-2.3, 3.0),
            (-1.5, -1.0),
            // no room with the base moved in, though there would be where it stood
            (-2.1, -1.0),
        ] {
            // the same tip and sides on a base `out` further back
            let longer = Lug::new(5.0, 12.0 + out, 5.0, 0.0);
            let (want, says) = if longer.has_room(d) {
                (longer.follows(d), Vec::new())
            } else {
                let cut = Warning {
                    entity: Entity::Face(tip),
                    kind: WarningKind::RoundCutBySide { side },
                };
                (longer.stays(-d), vec![cut])
            };
            for mode in [Proofs::Prove, Proofs::Sample] {
                for asks in [[(side, d), (base, out)], [(base, out), (side, d)]] {
                    match moved(part, &asks, &proofs(mode)) {
                        Ok((b, told)) if rel(vol(&b), want) < 1e-9 && told == says => {}
                        Ok((b, told)) => {
                            bad.push(format!(
                                "{what} {d} {out}: {} for {want}, {told:?}",
                                vol(&b)
                            ));
                        }
                        Err(e) => bad.push(format!("{what} {d} {out}: {e:?}")),
                    }
                }
            }
        }
    }
    none(&bad);
    let want = Lug::new(5.0, 13.0, 5.0, 0.0).follows(-2.2);
    assert!(rel(want, 344.733_222_366_814_5) < 1e-9, "{want}");
}

/// What the move costs is what it needs: one unit less runs out, and says that and not that the tip
/// cannot follow. A stop comes out as itself.
#[test]
fn a_short_budget_and_a_stop_come_out_as_themselves() {
    for (lean, d) in [(1.0, 0.3), (0.5, -1.5)] {
        let lug = Lug::new(5.0, 56.0, lean, 0.0);
        let part = lug.drawn();
        let side = face_at(&part, lug.side(true));
        for share in [0_u64, 1, 10, 100, 1000] {
            let settings = Settings::new().with_budget(share);
            if let Err(e) = moved(&part, &[(side, d)], &settings) {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{lean} {share}: {e:?}");
            }
        }
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        stop.set();
        let settings = Settings::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let e = offset_faces(&part, &[(side, mm(d))], Join::Extend, &mut cx).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Cancelled, "{lean}: {e:?}");
    }
}

/// The least budget a move is made on makes the same body as an open one, and every smaller one tried
/// runs out, one unit less among them: for a tip that follows, one cut and one whose side went out.
#[test]
fn the_least_budget_makes_the_same_body_and_one_unit_less_none() {
    for (lean, bore, d) in [
        (1.0, 0.0, 0.3),
        (0.5, 0.0, -1.5),
        (1.0, 2.0, -0.3),
        (5.0, 2.0, -5.0),
    ] {
        let lug = Lug::new(5.0, 56.0, lean, bore);
        let part = lug.drawn();
        let side = face_at(&part, lug.side(true));
        let on = |limit: u64| moved(&part, &[(side, d)], &Settings::new().with_budget(limit));
        let want = vol(&moved(&part, &[(side, d)], &Settings::new()).unwrap().0);
        let (mut short, mut enough) = (0_u64, 1_u64);
        while let Err(e) = on(enough) {
            assert_eq!(
                e.kind(),
                ErrorKind::Exhausted,
                "{lean} {d} on {enough}: {e:?}"
            );
            short = enough;
            enough *= 2;
        }
        while enough - short > 1 {
            let limit = u64::midpoint(short, enough);
            match on(limit) {
                Ok(_) => enough = limit,
                Err(e) => {
                    assert_eq!(
                        e.kind(),
                        ErrorKind::Exhausted,
                        "{lean} {d} on {limit}: {e:?}"
                    );
                    short = limit;
                }
            }
        }
        let (b, _) = on(enough).unwrap();
        assert!(
            rel(vol(&b), want) < 1e-12,
            "{lean} {d} on {enough}: {} for {want}",
            vol(&b)
        );
        for share in 1..16 {
            let e = on(enough * share / 16).unwrap_err();
            assert_eq!(
                e.kind(),
                ErrorKind::Exhausted,
                "{lean} {d}, {share} of 16: {e:?}"
            );
        }
    }
}

/// What else stands on the lug: a hole half way along it, a post on its top, a wall across its way.
fn with(lug: &Lug, what: &str) -> Brep {
    let part = lug.drawn();
    match what {
        "hole" => cut(&part, &lug.rod([40.0, 0.0], 1.0)),
        "post" => union(&part, &cylinder([40.0, 0.0, T], [0.0, 0.0, 1.0], 1.0, 4.0)),
        // a frame round the lug on the plane of its base, its far wall from x = 64 to 70
        _ => {
            let outer = polygon(&[[-5.0, -30.0], [70.0, -30.0], [70.0, 30.0], [-5.0, 30.0]]);
            let inner = polygon(&[[0.0, -25.0], [64.0, -25.0], [64.0, 25.0], [0.0, 25.0]]);
            union(&part, &extrude_in(&lug.f, outer, vec![inner], 0.0, T))
        }
    }
}

/// A hole the tip would pass, whole or in part, holds it, and so does a post it would leave standing on
/// nothing: the side cuts it. A post that keeps a part of its foot hangs over the tip. With a wall past the tip the sharp corner of the sides would lie in the
/// wall, and the tip can't be taken off: it is cut, or refused by name where the side goes out.
#[test]
fn a_tip_does_not_run_into_what_else_stands_there() {
    let lug = Lug::new(5.0, 56.0, 1.0, 0.0);
    let mut bad = Vec::new();
    for what in ["hole", "post", "wall"] {
        let part = with(&lug, what);
        let side = face_at(&part, lug.side(true));
        let tip = face_at(&part, [61.0, 0.0, 4.0]);
        // what the part has beside the lug
        let more = vol(&part) - T * lug.area(0.0);
        for d in [-1.5, -0.8, -0.75, -0.7, -0.6, -0.3, 0.05, 0.3] {
            // the tip's end is at 41 for 0.7 and at 39 for 0.77, the far and the near side of both
            let clear = match what {
                "hole" => d > -0.68,
                "post" => d > -0.77,
                _ => false,
            };
            let (b, told) = match moved(&part, &[(side, d)], &Settings::new()) {
                Ok(made) => made,
                Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
                    face,
                    why: BlendWhy::TipCannotFollow { .. },
                })) if what == "wall" && d > 0.0 && face == tip => continue,
                Err(e) => {
                    bad.push(format!("{what} {d}: {e:?}"));
                    continue;
                }
            };
            let want = more + if clear { lug.follows(d) } else { lug.stays(-d) };
            let says = Warning {
                entity: Entity::Face(tip),
                kind: WarningKind::RoundCutBySide { side },
            };
            let says = if clear { Vec::new() } else { vec![says] };
            let report = under(&Settings::new(), |cx| {
                scx_check::check(&b, cx, Scope::Full).unwrap()
            });
            if !report.is_clean() || rel(vol(&b), want) > 1e-9 || told != says {
                bad.push(format!("{what} {d}: {} for {want}, {told:?}", vol(&b)));
            }
        }
    }
    none(&bad);
}

/// One side in and the other out: the tip that would pass its bore is refused by name, whichever side is
/// asked first, since left where it is it would stand back from the side moved out.
#[test]
fn a_tip_between_a_side_in_and_a_side_out_is_refused_where_it_loses_its_bore() {
    let lug = Lug::new(5.0, 56.0, 1.0, 2.0);
    let part = lug.drawn();
    let [a, b] = [true, false].map(|up| face_at(&part, lug.side(up)));
    for asks in [[(a, -0.5), (b, 0.1)], [(b, 0.1), (a, -0.5)]] {
        let e = moved(&part, &asks, &Settings::new()).unwrap_err();
        assert!(
            matches!(
                e,
                OffsetError::Unsupported(OffsetUnsupported::Blend {
                    why: BlendWhy::TipCannotFollow { why: TipWhy::Hole },
                    ..
                })
            ),
            "{e:?}"
        );
    }
}

/// The tip deleted leaves the corner its sides meet in, 573 mm from the tip at half a degree.
#[test]
fn a_deleted_tip_leaves_the_sharp_corner() {
    for lean in [0.1, 0.5, 1.0, 5.0] {
        let lug = Lug::new(5.0, 56.0, lean, 0.0);
        let part = lug.drawn();
        let tip = face_at(&part, [61.0, 0.0, 4.0]);
        let made = under(&Settings::new(), |cx| delete_faces(&part, &[tip], cx)).unwrap();
        let [_, _, _, [_, base]] = lug.corners();
        let want = T * base * base / tan(lug.h);
        assert!(
            rel(vol(&made.body), want) < 1e-9,
            "{lean}: {} for {want}",
            vol(&made.body)
        );
        assert_eq!(made.body.faces().count(), 5, "{lean}");
    }
}

/// A lug whose top and bottom close up too: the pair that meets first closes the gap, 342 mm out for the
/// sides, the top and bottom further out or nearer, all of it past the box the meets are looked for in.
#[test]
fn a_deleted_tip_closes_where_its_faces_first_meet() {
    let lug = Lug::new(5.0, 56.0, 1.0, 0.0);
    let [_, _, _, [_, base]] = lug.corners();
    let sides = base / tan(lug.h);
    for far in [450.0, 300.0] {
        // 6 high at the base, no height at `far`
        let side = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let high = |x: f64| 3.0 * (1.0 - x / far);
        let wedge = extrude_in(
            &side,
            polygon(&[
                [-1.0, -high(-1.0)],
                [90.0, -high(90.0)],
                [90.0, high(90.0)],
                [-1.0, high(-1.0)],
            ]),
            Vec::new(),
            -40.0,
            40.0,
        );
        let thick = Lug {
            f: at([0.0, 0.0, -T / 2.0]),
            ..lug
        };
        let part = common(&thick.drawn(), &wedge);
        let tip = face_at(&part, [61.0, 0.0, 0.0]);
        let made = under(&Settings::new(), |cx| delete_faces(&part, &[tip], cx)).unwrap();
        // the width 2 base (1 - x / sides) by the height 6 (1 - x / far), up to the nearer
        let end = sides.min(far);
        let want = 12.0
            * base
            * (end - end * end * (1.0 / sides + 1.0 / far) / 2.0
                + end * end * end / (3.0 * sides * far));
        assert!(
            rel(vol(&made.body), want) < 1e-9,
            "{far}: {} for {want}",
            vol(&made.body)
        );
    }
}
