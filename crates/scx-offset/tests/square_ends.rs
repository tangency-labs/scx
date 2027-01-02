// Written for solidcorex. Apache-2.0.
//! A blend that stopped where the part goes on follows an edit as one that ends on a face does (row
//! `PF9234`, Brett D166): the flat it stops in goes and comes back with it.
//!
//! The part is a plate 20 high whose front turns by 5 degrees at `x = 30`, in or out. The top edge of
//! the front's first piece is blended, stopping square there or run on. The plate is then edited.
//!
//! **Truth.** The same edit of the plate without the blend, the blend made after it. That volume is
//! closed: the plate's, a polygon times its height, less the blend's section times the length of the
//! edge where it stops square (the edge meets the end wall at `x = 0` at a right angle).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EndStyle, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_local::Motion;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_offset::{Join, direct, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The options of a blend asked to stop at the end of its edge.
fn stopping() -> BlendOptions {
    BlendOptions {
        ends: EndStyle::Square,
        ..BlendOptions::default()
    }
}

const LONG: f64 = 30.0;
const HIGH: f64 = 20.0;
const DEEP: f64 = 40.0;
const TURN: f64 = 5.0 * PI / 180.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The plate, its front turned by `turn` at `x = 30`, in for a positive one.
fn plate(turn: f64) -> Brep {
    let (s, c) = fmath::sin_cos(turn);
    let far = [LONG * (1.0 + c), LONG * s];
    let ring = [[0.0, 0.0], [LONG, 0.0], far, [far[0], DEEP], [0.0, DEEP]];
    let at = |i: usize| Point2::new(ring[i % 5][0], ring[i % 5][1]);
    let segs = (0..5).map(|i| Segment::line(at(i), at(i + 1))).collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let up = made::Span::new(mm(0.0), mm(HIGH));
    made::extrude(&region, &Frame::WORLD, up, &doc)
        .unwrap()
        .body
}

/// The plane face of `b` that looks along `n`.
fn facing(b: &Brep, n: Vec3) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && scx_local::outward_normal(b, f.id()).is_some_and(|(_, m)| m.dot(n) > 1.0 - 1e-9)
        })
        .unwrap()
        .id()
}

const FRONT: Vec3 = Vec3::new(0.0, -1.0, 0.0);

fn beyond(turn: f64) -> Vec3 {
    let (s, c) = fmath::sin_cos(turn);
    Vec3::new(s, -c, 0.0)
}

/// The edge blended: between the top and the front.
fn edge(b: &Brep) -> EdgeId {
    let (top, front) = (facing(b, Vec3::Z), facing(b, FRONT));
    b.edges()
        .find(|e| [top, front].iter().all(|f| e.fins().any(|n| n.face == *f)))
        .unwrap()
        .id()
}

#[derive(Debug, Clone, Copy)]
enum Kind {
    Round(f64),
    Equal(f64),
    Uneven(f64, f64),
}

impl Kind {
    /// The area of the blend's section, between two faces square to each other.
    fn area(self) -> f64 {
        match self {
            Self::Round(r) => (1.0 - FRAC_PI_4) * r * r,
            Self::Equal(d) => d * d / 2.0,
            Self::Uneven(a, b) => a * b / 2.0,
        }
    }
}

fn blended(b: &Brep, kind: Kind, ends: EndStyle, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let (size, section) = match kind {
        Kind::Round(r) => (Size::Radius(mm(r)), Section::Circle),
        Kind::Equal(d) => (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord),
        Kind::Uneven(x, y) => (
            Size::Chamfer(Chamfer::Distances {
                first: mm(x),
                second: mm(y),
                along: facing(b, Vec3::Z),
            }),
            Section::Chord,
        ),
    };
    let ask = BlendAsk {
        edges: vec![edge(b)],
        size,
        section,
    };
    let opts = BlendOptions { ends, ..stopping() };
    let out = blend_with(b, &[ask], &opts, cx).unwrap();
    (out.done.body, out.made[0].face())
}

fn vol(b: &Brep) -> f64 {
    let whole = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut all) = (Scratch::new(), Budget::unlimited());
    volume(b, whole, &mut scratch, &mut all, &Stop::new())
        .unwrap()
        .value
}

/// What `got` is against `want`: nothing where they agree and `got` is clean.
fn against(got: &Brep, want: &Brep, cx: &mut Cx<'_>) -> Result<(), String> {
    let c = scx_check::check(got, cx, Scope::Full).unwrap();
    if !c.is_clean() || c.class != Class::Solid {
        return Err(format!("not clean: {:?}", c.list));
    }
    let (g, w) = (vol(got), vol(want));
    if (g - w).abs() > 1e-7 || got.faces().count() != want.faces().count() {
        let n = |b: &Brep| b.faces().count();
        return Err(format!("{g} on {} for {w} on {}", n(got), n(want)));
    }
    Ok(())
}

/// Every kind, style, turn and mode: `test` says what is wrong, all of it told at once.
fn each(test: impl Fn(Kind, EndStyle, f64, &mut Cx<'_>) -> Vec<String>) {
    let mut wrong = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for turn in [TURN, -TURN] {
            for kind in [Kind::Round(3.0), Kind::Equal(2.0), Kind::Uneven(2.0, 3.0)] {
                for ends in [EndStyle::Square, EndStyle::RunOn] {
                    // Run on takes no chamfer of two distances yet
                    if matches!((kind, ends), (Kind::Uneven(..), EndStyle::RunOn)) {
                        continue;
                    }
                    let doc = Document::default();
                    let settings = Settings::new().with_proofs(proofs);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let what = format!("{proofs:?} {kind:?} {ends:?} {turn:.3}");
                    let said = test(kind, ends, turn, cx);
                    wrong.extend(said.into_iter().map(|s| format!("{what}: {s}")));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}:\n{}", wrong.len(), wrong.join("\n"));
}

/// Whether a move of the face `name` may be refused, as the kernel refused it before the ends were
/// read: the front of a chamfer that was not named, which stays where it is and leaves the end nothing
/// to stand on; the wall beyond, drawn in under a round that ran on over it; and any face where a
/// blend ran on beside a front that leans out, over the ledge it left there.
fn may_refuse((kind, ends, turn): (Kind, EndStyle, f64), name: &str, d: f64) -> bool {
    let (ran, round) = (ends == EndStyle::RunOn, matches!(kind, Kind::Round(_)));
    (ran && turn < 0.0)
        || (ran && round && name == "beyond" && d < 0.0)
        || (name == "front" && !round)
}

/// The volume where the top or the front is offset over the ledge that a round of `r` left beside a
/// front leaning out, `None` for another move. The round stays where it is: the front leaves a step
/// under it, the top one behind it, or cuts it. In slabs: the plate's section `low` up to the ledge,
/// the straight one above it, less the round's section along the whole length.
fn over_the_ledge(r: f64, name: &str, d: f64) -> Option<f64> {
    let (s, c) = fmath::sin_cos(TURN);
    let (long, wide, out) = (LONG * (1.0 + c), LONG * c, LONG * s);
    let ledge = HIGH - r;
    let rounded = long * DEEP * r - Kind::Round(r).area() * long;
    let low = long * DEEP + wide * out / 2.0;
    let behind = long * (DEEP - r) * d;
    match name {
        "front" if d > 0.0 => {
            let left = out - d;
            let low = long * (DEEP + d) + wide * left * left / out / 2.0;
            Some(low * ledge + rounded)
        }
        "top" if d > 0.0 => Some(low * ledge + rounded + behind),
        "top" => {
            let under = |t: f64| (t * (r * r - t * t).sqrt() + r * r * fmath::asin(t / r)) / 2.0;
            Some(low * ledge + rounded + behind - long * (under(r) - under(r + d)))
        }
        _ => None,
    }
}

/// What the front takes, drawn in by `d` under the plane of a chamfer: a prism up to the chamfer's end, and from there the
/// wedge before the wall that turns in, both up to that plane. It rises from `low` at the front by `rise`.
fn under_the_chamfer(kind: Kind, d: f64, turn: f64) -> f64 {
    let (back, down) = match kind {
        Kind::Equal(c) => (c, c),
        Kind::Uneven(back, down) => (back, down),
        Kind::Round(r) => (r, r),
    };
    let (low, rise) = (HIGH - down, down / back);
    // The integrals of low + rise y, and of that times y, from 0 to d.
    let level = low * d + rise * d * d / 2.0;
    let wedge = low * d * d / 2.0 + rise * d * d * d / 3.0;
    LONG * level + wedge / fmath::tan(turn)
}

/// A face moved, each of the plate's: the edge the blend is on grows, shrinks or shifts with it.
#[test]
fn a_blend_that_stopped_follows_each_face_moved() {
    each(|kind, ends, turn, cx| {
        let sharp = plate(turn);
        let (b, blend) = blended(&sharp, kind, ends, cx);
        let mut wrong = Vec::new();
        for (name, n) in [
            ("top", Vec3::Z),
            ("front", FRONT),
            ("beyond", beyond(turn)),
            ("start", -Vec3::X),
            ("far end", Vec3::X),
        ] {
            for d in [0.7, -0.7] {
                let by = Motion::Offset(mm(d));
                let bare = direct::move_faces(&sharp, &[facing(&sharp, n)], by, cx).unwrap();
                let want = blended(&bare.body, kind, ends, cx).0;
                // an unnamed chamfer is a plane face like another, and stays where it is where
                // a face it stands on moves
                let stays = !matches!(kind, Kind::Round(_)) && ["top", "front"].contains(&name);
                let face = facing(&b, n);
                let moved = direct::move_faces(&b, &[face], by, cx)
                    .map(|m| (m.body, m.changes.faces.kept(blend)))
                    .map_err(|e| format!("{e:?}"));
                let offset = offset_faces(&b, &[(face, mm(d))], Join::Extend, cx)
                    .map(|m| (m.body, m.changes.faces.kept(blend)))
                    .map_err(|e| format!("{e:?}"));
                for (how, got) in [("move", moved), ("offset", offset)] {
                    if got.is_err() && may_refuse((kind, ends, turn), name, d) {
                        continue;
                    }
                    let held = got.and_then(|(got, kept)| {
                        let over = match kind {
                            Kind::Round(r) if ends == EndStyle::RunOn && turn < 0.0 => {
                                over_the_ledge(r, name, d)
                            }
                            _ => None,
                        };
                        if let Some(v) = over {
                            let c = scx_check::check(&got, cx, Scope::Full).unwrap();
                            c.is_clean()
                                .then_some(())
                                .ok_or_else(|| format!("{:?}", c.list))?;
                            let off = vol(&got) - v;
                            (off.abs() < 1e-7)
                                .then_some(())
                                .ok_or_else(|| format!("{off} off {v}"))?;
                        } else if stays {
                            let c = scx_check::check(&got, cx, Scope::Full).unwrap();
                            c.is_clean()
                                .then_some(())
                                .ok_or_else(|| format!("{:?}", c.list))?;
                        } else {
                            against(&got, &want, cx)?;
                        }
                        // The front drawn in under the wall that turns in goes past the chamfer's end. It stops on the chamfer's
                        // plane there, which bounds what stays over it.
                        let past = name == "front" && d < 0.0 && turn > 0.0;
                        if let (true, true, EndStyle::Square) = (stays, past, ends) {
                            let v = vol(&b) - under_the_chamfer(kind, -d, turn);
                            let off = vol(&got) - v;
                            (off.abs() < 1e-7 && kept.len() == 2)
                                .then_some(())
                                .ok_or_else(|| format!("{off} off {v}, the blend is {kept:?}"))?;
                            return Ok(());
                        }
                        let one = kept.len() == 1;
                        one.then_some(())
                            .ok_or_else(|| format!("the blend is {kept:?}"))
                    });
                    if let Err(e) = held {
                        wrong.push(format!("{name} {d} {how}: {e}"));
                    }
                }
            }
        }
        wrong
    });
}

/// The blend deleted leaves the plate as it was, its flat gone with it and said; blended again at
/// another size the part is the plate blended at that size.
#[test]
fn a_blend_that_stopped_is_deleted_with_its_flat_and_made_again() {
    each(|kind, ends, turn, cx| {
        let sharp = plate(turn);
        let (b, blend) = blended(&sharp, kind, ends, cx);
        let mut wrong = Vec::new();
        if ends == EndStyle::Square {
            let sharp_less = vol(&sharp) - kind.area() * LONG;
            if (vol(&b) - sharp_less).abs() > 1e-8 {
                wrong.push(format!("made {} for {sharp_less}", vol(&b)));
            }
        }
        let done = match direct::delete_faces(&b, &[blend], cx) {
            Ok(done) => done,
            // the ledge beside a front that leans out has no place on the plate
            Err(_) if ends == EndStyle::RunOn && turn < 0.0 => return wrong,
            Err(e) => return vec![format!("delete: {e:?}")],
        };
        if let Err(e) = against(&done.body, &sharp, cx) {
            wrong.push(format!("delete: {e}"));
        }
        let said = done.report.warnings.iter().filter(
            |w| matches!(w.kind, WarningKind::EndWentWithBlend { blend: of } if of == blend),
        );
        let flats = usize::from(ends == EndStyle::Square);
        let said = said.count();
        if said != flats {
            wrong.push(format!("delete: {said} ends said for {flats}"));
        }
        let other = match kind {
            Kind::Round(_) => Kind::Round(1.5),
            Kind::Equal(_) | Kind::Uneven(..) => Kind::Equal(1.0),
        };
        let again = blended(&done.body, other, ends, cx).0;
        let want = blended(&sharp, other, ends, cx).0;
        if let Err(e) = against(&again, &want, cx) {
            wrong.push(format!("again: {e}"));
        }
        wrong
    });
}

/// Two blends that follow one face, one stopped square and one run on: each goes back as it was, and on a
/// smaller budget the edit is that body or the budget's refusal, never another body.
#[test]
fn a_tight_budget_never_changes_how_two_blends_end() {
    let sharp = plate(TURN);
    let doc = Document::default();
    let within = |limit: Option<u64>, f: &mut dyn FnMut(&mut Cx<'_>)| {
        let settings = limit.map_or_else(Settings::new, |l| Settings::new().with_budget(l));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    };
    let both = |b: &Brep, cx: &mut Cx<'_>| {
        let top = blended(b, Kind::Round(3.0), EndStyle::Square, cx).0;
        let (floor, front) = (facing(&top, -Vec3::Z), facing(&top, FRONT));
        let foot = top
            .edges()
            .find(|e| {
                [floor, front]
                    .iter()
                    .all(|f| e.fins().any(|n| n.face == *f))
            })
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![foot],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        let opts = BlendOptions {
            ends: EndStyle::RunOn,
            ..stopping()
        };
        blend_with(&top, &[ask], &opts, cx).unwrap().done.body
    };
    let mut work = 0;
    let (mut b, mut want) = (None, 0.0);
    within(None, &mut |cx| {
        let body = both(&sharp, cx);
        let by = Motion::Offset(mm(0.7));
        let bare = direct::move_faces(&sharp, &[facing(&sharp, FRONT)], by, cx).unwrap();
        let whole = both(&bare.body, cx);
        want = vol(&whole);
        let got = direct::move_faces(&body, &[facing(&body, FRONT)], by, cx).unwrap();
        against(&got.body, &whole, cx).unwrap();
        work = got.report.work;
        b = Some(body);
    });
    let b = b.unwrap();
    let mut built = 0;
    // from a sixteenth of the work told to many times it, by halves
    for part in 0..32 {
        let limit = (work / 16) * (2 + part % 2) * (1 << (part / 2)) / 2;
        within(Some(limit), &mut |cx| {
            let by = Motion::Offset(mm(0.7));
            match direct::move_faces(&b, &[facing(&b, FRONT)], by, cx) {
                Ok(got) => {
                    built += 1;
                    let v = vol(&got.body);
                    assert!((v - want).abs() < 1e-7, "{limit}: {v} for {want}");
                }
                Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}"),
            }
        });
    }
    assert!(built > 0 && built < 32, "{work}: {built}");
}

/// Row `PF10409` with row `PF9234`: the wall past the end of a round that stopped square is moved on budgets from
/// one unit up, each of them. The round is read before it is set aside; a reading the work ran out in is `Exhausted`,
/// never a round left behind, and so is all else until the part is made. Two budgets came back `Cancelled` with no
/// stop set, where the reading of the edge a rail runs on along was cut short (row `PF10921`).
#[test]
fn a_round_beside_a_moved_wall_is_not_left_behind_on_a_short_budget() {
    let sharp = plate(TURN);
    let (doc, stop) = (Document::default(), Stop::new());
    let by = Motion::Offset(mm(0.7));
    let moved = |b: &Brep, limit: Option<u64>| {
        let settings = limit.map_or_else(Settings::new, |l| Settings::new().with_budget(l));
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        direct::move_faces(b, &[facing(b, beyond(TURN))], by, cx).map(|made| made.body)
    };
    let (settings, mut scratch) = (Settings::new(), Scratch::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let part = blended(&sharp, Kind::Round(3.0), EndStyle::Square, cx).0;
    let bare = moved(&sharp, None).unwrap();
    let want = vol(&blended(&bare, Kind::Round(3.0), EndStyle::Square, cx).0);
    let (mut limit, mut other) = (1, Vec::new());
    let made = loop {
        match moved(&part, Some(limit)) {
            Ok(made) => break made,
            Err(e) if e.kind() == ErrorKind::Exhausted => {}
            Err(e) => other.push((limit, e)),
        }
        limit += 1;
    };
    assert!(other.is_empty(), "{other:?}");
    assert!(limit > 9, "{limit}");
    assert!(
        (vol(&made) - want).abs() < 1e-7,
        "{limit}: {} for {want}",
        vol(&made)
    );
}
