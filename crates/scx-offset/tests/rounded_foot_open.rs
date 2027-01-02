// Written for solidcorex. Apache-2.0.
//! Inward shells of a box with rounded uprights and a rounded foot, open at the foot (row
//! `PF13061`, #3782). The foot's round runs smoothly into the opening, so its inset ends a wall
//! short of it, and the cavity goes on to the opening straight down from there: beside each side in a
//! flat step, beside each upright in a curved one. Each volume is held to an integral of the
//! sections of the body and of its cavity, worked out without a kernel.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Event, NoTrace, PlainCx, Proofs, Scratch, Settings, Trace};
use scx_brep::{Brep, Changes, Document, FaceId, Origin};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{sin_cos, tan};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_offset::{Join, OffsetError, OffsetUnsupported, shell};
use scx_planar::{Corner, Region};
use scx_surface::Surface;
use scx_taper::{Span, Taper, extrude};

use crate::sc_b11::{at, block, face_at, fillet, mm, polygon, union, vol, with_cx};

/// Half the box's foot, and its height.
const HALF: [f64; 2] = [30.0, 20.0];
const HIGH: f64 = 20.0;

/// The box, its sides leaning out by `lean` degrees going up, `count` uprights rounded by `round`,
/// its foot by `foot`.
#[derive(Clone, Copy, Debug)]
struct Part {
    lean: f64,
    round: f64,
    count: u8,
    foot: f64,
}

const PART: Part = Part {
    lean: 0.0,
    round: 5.0,
    count: 4,
    foot: 2.0,
};

impl Part {
    fn build(self) -> Brep {
        let [x, y] = HALF;
        let k = tan(self.lean * (PI / 180.0));
        let boxed = with_cx(|cx| {
            let outline = polygon(&[[-x, -y], [x, -y], [x, y], [-x, y]]);
            let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
            let taper = Taper::new(-self.lean * (PI / 180.0), Corner::Extend);
            let span = Span::new(mm(0.0), mm(HIGH));
            extrude(&region, &at([0.0; 3]), span, taper, cx)
                .unwrap()
                .body
        });
        let (a, b, middle) = (x + k * 0.5 * HIGH, y + k * 0.5 * HIGH, 0.5 * HIGH);
        let uprights = [[-a, -b], [a, -b], [a, b], [-a, b]].map(|[p, q]| [p, q, middle]);
        let rounded = fillet(&boxed, &uprights[..usize::from(self.count)], self.round);
        // All round at one edge where every upright is rounded, else side by side.
        let sides = [[0.0, -y, 0.0], [x, 0.0, 0.0], [0.0, y, 0.0], [-x, 0.0, 0.0]];
        let picks = if self.count == 4 { 1 } else { 4 };
        fillet(&rounded, &sides[..picks], self.foot)
    }

    /// The area at height `z` of the part moved in by `w`, its foot's round and all.
    ///
    /// A quarter of it is half the integral of `h h - h' h'` over a quarter turn, `h` the section's reach
    /// from the axis in each direction. A wall's reach is that of the box's walls moved in by the
    /// upright's radius, and of a ball rolled on them: leaning, the ball touches off its own level.
    fn area(self, w: f64, z: f64) -> f64 {
        let k = tan(self.lean * (PI / 180.0));
        let slant = sqrt(1.0 + k * k);
        // The reach and its change, of the walls in by `d` at height `z`; how it grows going up.
        let walls = |d: f64, z: f64, t: f64, round: f64| {
            let (s, c) = sin_cos(t);
            let (e, m) = (k * z - (d + round) * slant, k * (c + s));
            let (q, turn) = (sqrt(1.0 + m * m), k * (c - s));
            let [x, y] = HALF.map(|x| x + e);
            let reach = [
                x * c + y * s + round * q,
                y * c - x * s + round * m * turn / q,
            ];
            (reach, m / q, turn / q)
        };
        let ball = self.foot - w;
        let reach = |t: f64, round: f64| {
            if ball <= 0.0 {
                return walls(w, z, t, (round - w).max(0.0)).0;
            }
            let left = (round - self.foot).max(0.0);
            let ([h, dh], up, turn) = walls(self.foot, z, t, left);
            if z + ball * up >= self.foot {
                let q = 1.0 / sqrt(1.0 - up * up);
                return [h + ball * q, dh + ball * up * turn * q];
            }
            let ([h, dh], ..) = walls(self.foot, self.foot, t, left);
            let under = self.foot - z;
            [h + sqrt((ball * ball - under * under).max(0.0)), dh]
        };
        let quarter = gauss(0.0, FRAC_PI_2, 120, |t| {
            let [h, dh] = reach(t, self.round);
            0.5 * (h * h - dh * dh)
        });
        let square = reach(0.0, 0.0)[0] * reach(FRAC_PI_2, 0.0)[0];
        f64::from(self.count) * quarter + f64::from(4 - self.count) * square
    }

    /// The volume of the shell `wall` thick, open at the foot; below zero it grows outward, and
    /// ends on the foot's own plane.
    fn shelled(self, wall: f64) -> f64 {
        // The round's sections open as a square root at its lowest point `lo`: `z = lo + s s`.
        let whole = |w: f64, lo: f64, top: f64| {
            let bend = 1.25 * self.foot;
            let round = |s: f64| 2.0 * s * self.area(w, lo + s * s);
            gauss(0.0, sqrt(bend - lo), 120, round) + gauss(bend, top, 16, |z| self.area(w, z))
        };
        if wall < 0.0 {
            return whole(wall, 0.0, HIGH - wall) - whole(0.0, 0.0, HIGH);
        }
        let cavity = if wall < self.foot {
            whole(wall, wall, HIGH - wall) + wall * self.area(wall, wall)
        } else {
            whole(wall, 0.0, HIGH - wall)
        };
        whole(0.0, 0.0, HIGH) - cavity
    }
}

/// Gauss's three points on each of `n` pieces.
fn gauss(from: f64, to: f64, n: u32, f: impl Fn(f64) -> f64) -> f64 {
    let h = (to - from) / f64::from(n);
    let off = sqrt(0.15) * h;
    (0..n)
        .map(|i| {
            let m = from + (f64::from(i) + 0.5) * h;
            h * (5.0 * (f(m - off) + f(m + off)) + 8.0 * f(m)) / 18.0
        })
        .sum()
}

/// `body` shelled `wall` inward, open at `open`.
fn shelled(
    body: &Brep,
    open: FaceId,
    wall: f64,
    (settings, stop): (&Settings, &Stop),
) -> Result<(Brep, u64), OffsetError> {
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
    shell(body, &[open], mm(-wall), Join::Extend, &mut cx).map(|d| (d.body, d.report.work))
}

/// The shell of `body` with `settings` is a clean solid of volume `want`; with it.
fn holds(case: &str, body: &Brep, open: FaceId, wall: f64, want: f64, settings: &Settings) -> Brep {
    let stop = Stop::new();
    let (made, _) =
        shelled(body, open, wall, (settings, &stop)).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
    let got = vol(&made);
    assert!((got - want).abs() < 1e-4, "{case}: {got} for {want}");
    made
}

/// `part` shelled open at its foot in each mode of `modes`.
fn opens(part: Part, wall: f64, faces: usize, modes: &[Proofs]) {
    let body = part.build();
    let open = face_at(&body, [0.0; 3]);
    for &proofs in modes {
        let case = format!("{part:?}, wall {wall}, {proofs:?}");
        let settings = Settings::new().with_proofs(proofs);
        let made = holds(&case, &body, open, wall, part.shelled(wall), &settings);
        assert_eq!(made.faces().count(), faces, "{case}");
        // Under every corner of the cavity's round, at the wall's height, stands one of the opening.
        let level = |z: f64| -> Vec<Point3> {
            let all = made.vertices().map(scx_brep::Vertex::point);
            all.filter(|p| (p.z - z).abs() < 1e-5).collect()
        };
        let (rim, over) = (level(0.0), level(wall));
        for p in &over {
            let stands = |q: &Point3| (*p - *q).cross(Vec3::Z).length() < 1e-5;
            assert!(rim.iter().any(stands), "{case}: {p:?}");
        }
        assert_eq!(over.len(), rim.len(), "{case}");
    }
}

/// `b` turned and moved.
fn turned(b: &Brep) -> Brep {
    let axis = Vec3::new(1.0, 2.0, 2.0);
    placed(
        b,
        &Affine::rotation(Point3::new(1.0, 2.0, 3.0), axis, 0.7).unwrap(),
    )
}

/// `b` placed by `to`.
fn placed(b: &Brep, to: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(to, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// `b` with every face on the exact spline copy of its surface.
fn on_nets(b: &Brep) -> Brep {
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let mut d = b.edit();
    for f in b.faces() {
        let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    for f in b.faces() {
        d.write_pcurves_fitting(f.id(), &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Both modes.
const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

#[test]
fn upright_sides_are_shelled_open_at_a_rounded_foot() {
    opens(PART, 0.5, 42, &BOTH);
    opens(PART, 1.5, 42, &BOTH);
}

/// The uprights' rounds lean with the sides, so the foot's round turns each corner on no torus: it is a
/// stored blend, moved in place, and the step under it stands on a spline. With exact proofs, on the
/// tighter normal of a cylinder's foot (row PF9430), leaning by 2 degrees at a wall of 0.5. One upright
/// alone, for the time.
#[test]
fn leaning_sides_are_shelled_open_at_a_rounded_foot() {
    for (lean, wall) in [(-2.0, 0.5), (2.0, 1.5)] {
        let part = Part {
            lean,
            count: 1,
            ..PART
        };
        opens(part, wall, 27, &[Proofs::Sample]);
    }
    let part = Part {
        lean: 2.0,
        count: 1,
        ..PART
    };
    opens(part, 0.5, 27, &[Proofs::Prove]);
}

/// One upright rounded, or two: the foot's round meets itself in a mitre at the sharp ones.
#[test]
fn some_uprights_rounded_are_shelled_open_at_a_rounded_foot() {
    opens(Part { count: 1, ..PART }, 0.5, 27, &BOTH);
    opens(Part { count: 2, ..PART }, 1.5, 32, &BOTH);
}

/// Grown outward the walls end on the foot's own plane, not under it.
#[test]
fn an_outward_wall_ends_on_the_plane_of_the_foot() {
    let body = PART.build();
    let open = face_at(&body, [0.0; 3]);
    let made = holds(
        "out",
        &body,
        open,
        -0.5,
        PART.shelled(-0.5),
        &Settings::new(),
    );
    assert!(made.vertices().all(|v| v.point().z > -1e-5));
}

/// Turned in space, mirrored, and on exact spline copies of its faces, read as what they are or not.
#[test]
fn a_turned_part_and_its_spline_copy_are_shelled_alike() {
    let body = PART.build();
    let open = face_at(&body, [0.0; 3]);
    let own = Settings::new().with_proofs(Proofs::Sample);
    let plain = own.with_geometry_promotion_disabled(true);
    let nets = on_nets(&body);
    let mirror = Affine::reflection(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 2.0, 2.0)).unwrap();
    for (case, body, settings) in [
        ("mirrored", &placed(&body, &mirror), &own),
        ("turned", &turned(&body), &own),
        ("a copy", &nets, &own),
        ("a copy, read as it is", &nets, &plain),
        ("a turned copy, read as it is", &turned(&nets), &plain),
    ] {
        let made = holds(case, body, open, 0.5, PART.shelled(0.5), settings);
        assert_eq!(made.faces().count(), 42, "{case}");
    }
}

/// The part cut off flat just above its foot: the round comes in to the cut at an angle, `acos(1 - h/R)`,
/// and moved in it stands `2 h d` off the wall's step in the square. Where that is past the tolerance
/// there is no step, and the shell is refused by name as it was before there were any; uncut it builds.
#[test]
fn a_foot_cut_just_above_its_end_is_refused_by_name() {
    let whole = PART.build();
    for wall in [0.5, 1.5] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let open = face_at(&whole, [0.0; 3]);
            holds("uncut", &whole, open, wall, PART.shelled(wall), &settings);
        }
    }
    let (doc, mut plain) = (Document::default(), PlainCx::new());
    for h in [2e-5, 6e-5, 9e-5] {
        let block = scx_make::block(
            &at([-40.0, -40.0, h]),
            [80.0, 80.0, 30.0].map(mm),
            &mut plain.cx(&doc),
        );
        let cut = boolean(
            &whole,
            &block.unwrap().body,
            BooleanOp::Intersect,
            &mut plain.cx(&doc),
        );
        let cut = cut.unwrap().body;
        let open = face_at(&cut, [0.0, 0.0, h]);
        for wall in [0.5, 1.5] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let settings = Settings::new().with_proofs(proofs);
                let made = shelled(&cut, open, wall, (&settings, &Stop::new()));
                assert!(
                    matches!(&made, Err(e) if e.kind() == ErrorKind::Unsupported),
                    "{h}, wall {wall}, {proofs:?}: {:?}",
                    made.map(|(_, work)| work)
                );
            }
        }
    }
}

/// `body` with a bore of radius `r` along the axis, right through it.
fn bored(body: &Brep, r: f64) -> Brep {
    bored_at(body, [0.0, 0.0, r])
}

/// `body` with a bore of radius `r` right through it, along the line at `x`, `y`.
fn bored_at(body: &Brep, [x, y, r]: [f64; 3]) -> Brep {
    let (doc, mut plain) = (Document::default(), PlainCx::new());
    let span = [mm(r), mm(3.0 * HIGH)];
    let tool = scx_make::cylinder(&at([x, y, -HIGH]), span[0], span[1], &mut plain.cx(&doc));
    let tool = tool.unwrap().body;
    let cut = boolean(body, &tool, BooleanOp::Subtract, &mut plain.cx(&doc));
    cut.unwrap().body
}

/// A bore through the opening of an upright box: a ring of the opening stays round it. The wall round the bore is a tube as high as the cavity, with the
/// top's plate over it.
#[test]
fn a_bore_through_the_opening_keeps_its_ring() {
    let (r, wall) = (4.0, 1.5);
    let body = bored(&PART.build(), r);
    let open = face_at(&body, [20.0, 0.0, 0.0]);
    let tube = PI * ((r + wall) * (r + wall) - r * r) * (HIGH - wall);
    let want = PART.shelled(wall) - PI * r * r * wall + tube;
    for proofs in BOTH {
        let settings = Settings::new().with_proofs(proofs);
        let made = holds("bored", &body, open, wall, want, &settings);
        let ring = face_at(&made, [r + 0.5 * wall, 0.0, 0.0]);
        assert_eq!(made.face(ring).unwrap().loops().count(), 2);
    }
}

/// What bores of these radii, shelled `wall` inward with the foot open, add to the box's own shell: a
/// tube each as high as the cavity, less the bore.
fn tubes(bores: &[[f64; 3]], wall: f64) -> f64 {
    let tube = |r: f64| PI * ((r + wall) * (r + wall) * (HIGH - wall) - r * r * HIGH);
    bores.iter().map(|b| tube(b[2])).sum()
}

/// Notes whether the shell was cut by a Boolean.
#[derive(Default)]
struct Cut(AtomicBool);

impl Trace for Cut {
    fn event(&self, event: Event) {
        if event == Event::Phase("shell: the cut") {
            self.0.store(true, Ordering::Relaxed);
        }
    }
}

/// `body` shelled `wall` inward with `open` open, by which way, and the work it told.
fn told(body: &Brep, open: FaceId, wall: f64, proofs: Proofs) -> (Brep, Changes, bool, u64) {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let cut = Cut::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &cut);
    let d = shell(body, &[open], mm(-wall), Join::Extend, &mut cx).unwrap();
    let was_cut = cut.0.load(Ordering::Relaxed);
    (d.body, d.changes, was_cut, d.report.work)
}

/// Bores through the opening of a box with leaning sides (row `PF13391`, #4117): the opening's outline is
/// the cavity's own and round each bore a ring is left, a piece of the opening. No Boolean is asked, which
/// takes minutes with exact proofs, and the work stays near that of the box without bores.
#[test]
fn bores_through_a_leaning_opening_leave_a_ring_each() {
    let three = [[-12.0, 3.0, 4.0], [0.0, -5.0, 3.0], [14.0, 4.0, 2.5]];
    for (lean, bores, modes) in [
        (2.0, &[[0.0, 0.0, 4.0]][..], &BOTH[..]),
        (2.0, &three[..], &BOTH[..1]),
        (-2.0, &three[..], &BOTH[1..]),
    ] {
        let part = Part { lean, ..PART };
        let plain = part.build();
        let body = bores.iter().fold(plain.clone(), |b, &at| bored_at(&b, at));
        let open = face_at(&body, [20.0, -10.0, 0.0]);
        for &proofs in modes {
            let case = format!("{part:?}, {} bores, {proofs:?}", bores.len());
            let settings = Settings::new().with_proofs(proofs);
            let want = part.shelled(0.5) + tubes(bores, 0.5);
            let made = holds(&case, &body, open, 0.5, want, &settings);
            let (same, changes, cut, work) = told(&body, open, 0.5, proofs);
            assert!(!cut, "{case}");
            let (_, _, _, alone) = told(&plain, face_at(&plain, [0.0; 3]), 0.5, proofs);
            assert!(work < 2 * alone, "{case}: {work}, {alone} without a bore");
            assert_eq!(vol(&same), vol(&made), "{case}");
            let mut kept = 0;
            for &[x, y, r] in bores {
                let ring = face_at(&made, [x + r + 0.25, y, 0.0]);
                assert_eq!(made.face(ring).unwrap().loops().count(), 2, "{case}");
                if ring == open {
                    kept += 1;
                } else {
                    let from: Vec<_> = changes
                        .faces
                        .origins(ring)
                        .unwrap()
                        .iter()
                        .copied()
                        .collect();
                    assert_eq!(from, [Origin::Face(open)], "{case}");
                }
            }
            assert_eq!(kept, 1, "{case}");
            let flat = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z.abs() < 1e-9);
            assert_eq!(made.faces().filter(flat).count(), bores.len(), "{case}");
        }
    }
}

/// A bore whose mouth is rounded runs smoothly into the opening as the foot does: nothing of the opening
/// is left round it, beside a sharp one that keeps its ring.
#[test]
fn a_bore_with_a_rounded_mouth_leaves_no_ring() {
    let (r, mouth, wall) = (4.0, 1.0, 0.5);
    let part = Part { lean: 2.0, ..PART };
    let round = fillet(&bored(&part.build(), r), &[[r, 0.0, 0.0]], mouth);
    // what a round of `m` about a bore of `r` takes beside the bore
    let taken = |r: f64, m: f64| {
        let c = r + m;
        PI * ((c * c - r * r) * m - 2.0 * c * 0.25 * PI * m * m + 2.0 / 3.0 * m * m * m)
    };
    let (wide, c) = (r + wall, r + mouth);
    let step = PI * (c * c - wide * wide) * wall;
    let one = taken(wide, mouth - wall) + step - taken(r, mouth) + tubes(&[[0.0, 0.0, r]], wall);
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let open = face_at(&round, [20.0, 0.0, 0.0]);
    let made = holds(
        "round",
        &round,
        open,
        wall,
        part.shelled(wall) + one,
        &settings,
    );
    assert!(made.face(open).is_none());
    let second = [14.0, 4.0, 2.5];
    let both = bored_at(&round, second);
    let open = face_at(&both, [20.0, -10.0, 0.0]);
    let want = part.shelled(wall) + one + tubes(&[second], wall);
    let made = holds("both", &both, open, wall, want, &settings);
    assert_eq!(face_at(&made, [14.0 + 2.75, 4.0, 0.0]), open);
    assert_eq!(made.face(open).unwrap().loops().count(), 2);
}

/// Bored, and open at the smooth foot and at the sharp top: the top is cut down to a ring along its edge
/// and one round the bore, and the bore's tube stands on its own inside the box's. An upright box, which
/// the Boolean cuts, comes out alike.
#[test]
fn a_bored_part_open_at_both_ends_is_two_solids() {
    for (lean, by_boolean) in [(0.0, true), (2.0, false)] {
        open_at_both_ends(Part { lean, ..PART }, by_boolean);
    }
}

fn open_at_both_ends(part: Part, by_boolean: bool) {
    let (r, wall) = (4.0, 0.5);
    let body = bored(&part.build(), r);
    let foot = face_at(&body, [20.0, 0.0, 0.0]);
    let top = face_at(&body, [20.0, 0.0, HIGH]);
    let plate = gauss(HIGH - wall, HIGH, 4, |z| part.area(wall, z));
    let want = part.shelled(wall) - plate + PI * ((r + wall) * (r + wall) - r * r) * HIGH;
    for open in [[foot, top], [top, foot]] {
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        let cut = Cut::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &cut);
        let made = shell(&body, &open, mm(-wall), Join::Extend, &mut cx)
            .unwrap()
            .body;
        assert_eq!(cut.0.load(Ordering::Relaxed), by_boolean);
        assert_eq!(made.regions().filter(|r| r.is_solid()).count(), 2);
        let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{report:?}"
        );
        let got = vol(&made);
        assert!((got - want).abs() < 1e-4, "{got} for {want}");
        let edge = HALF[0] + HIGH * tan(part.lean * (PI / 180.0));
        let rim = face_at(&made, [edge - 0.25, 0.0, HIGH]);
        let ring = face_at(&made, [r + 0.25, 0.0, HIGH]);
        assert_ne!(rim, ring);
        assert!(rim == top || ring == top);
    }
}

/// A stop set while leaning walls are cut with exact proofs, which takes minutes, ends the cut itself.
/// Two bores so near each other that the walls round them run together are left to that cut: no ring stands
/// alone there.
#[test]
fn a_stop_inside_the_slow_cut_ends_it() {
    /// Sets the stop half a second into the cut.
    struct Later<'s, 'e>(&'s std::thread::Scope<'s, 'e>, &'s Stop);
    impl Trace for Later<'_, '_> {
        fn event(&self, event: Event) {
            if event == Event::Phase("shell: the cut") {
                let stop = self.1;
                self.0.spawn(move || {
                    std::thread::sleep(std::time::Duration::from_millis(500));
                    stop.set();
                });
            }
        }
    }
    let part = Part {
        lean: 2.0,
        count: 4,
        ..PART
    };
    let body = bored_at(&bored(&part.build(), 4.0), [8.6, 0.0, 4.0]);
    let open = face_at(&body, [-20.0, 0.0, 0.0]);
    let settings = Settings::new().with_proofs(Proofs::Prove);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let made = std::thread::scope(|threads| {
        let later = Later(threads, &stop);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &later);
        shell(&body, &[open], mm(-0.5), Join::Extend, &mut cx).map(|d| d.report.work)
    });
    assert!(
        matches!(&made, Err(OffsetError::Boolean(e)) if e.kind() == ErrorKind::Cancelled),
        "{made:?}"
    );
}

/// A shell is made on the work it tells and not on one unit less (row `PF13293`): open at the top, where
/// it told 4601 units and needed 9156, and at the foot, upright and leaning. The leaning one told 344166,
/// and needed more.
#[test]
fn a_shell_needs_the_work_it_tells() {
    let leaning = Part {
        lean: 2.0,
        count: 1,
        ..PART
    };
    for (part, z, wall, bore) in [
        (PART, HIGH, 0.5, false),
        (PART, 0.0, 0.5, false),
        (leaning, 0.0, 1.5, false),
        (leaning, 0.0, 1.5, true),
    ] {
        let mut body = part.build();
        if bore {
            body = bored_at(&bored(&body, 4.0), [12.0, 3.0, 3.0]);
        }
        let open = face_at(&body, [20.0, -10.0, z]);
        let run = |limit: u64| {
            let settings = Settings::new()
                .with_proofs(Proofs::Sample)
                .with_budget(limit);
            shelled(&body, open, wall, (&settings, &Stop::new()))
                .map(|(_, work)| work)
                .map_err(|e| e.kind())
        };
        let work = run(u64::MAX).unwrap();
        assert_eq!(run(work), Ok(work), "{part:?} open at {z}");
        let short = run(work - 1);
        assert_eq!(short, Err(ErrorKind::Exhausted), "{part:?} open at {z}");
    }
}

/// What the shell charges is enough for it and one unit less is not; a stop ends it as a stop.
#[test]
fn a_short_budget_and_a_stop_come_out_as_themselves() {
    let body = PART.build();
    let open = face_at(&body, [0.0; 3]);
    let run = |limit: Option<u64>, stop: &Stop| {
        let settings = limit.map_or_else(Settings::new, |l| Settings::new().with_budget(l));
        shelled(&body, open, 0.5, (&settings, stop))
            .map(|(_, work)| work)
            .map_err(|e| e.kind())
    };
    let go = Stop::new();
    let work = run(None, &go).unwrap();
    assert_eq!(run(Some(work), &go), Ok(work));
    assert_eq!(run(Some(work - 1), &go), Err(ErrorKind::Exhausted));
    assert_eq!(run(Some(0), &go), Err(ErrorKind::Exhausted));
    go.set();
    assert_eq!(run(None, &go), Err(ErrorKind::Cancelled));
}

/// With exact proofs, all four uprights rounded: the opening's outline is the cavity's own, so the
/// cavity's walls are written onto its edges and no net is traced against another.
#[test]
fn leaning_sides_are_shelled_open_with_exact_proofs() {
    for (lean, foot) in [(2.0, 2.0), (-2.0, 4.0)] {
        let part = Part { lean, foot, ..PART };
        opens(part, 0.5, 42, &[Proofs::Prove]);
    }
}

/// A stop set half a second into a shell that is written directly ends it as a stop: leaning sides with
/// exact proofs, the slowest of these, take some seconds.
#[test]
fn a_stop_in_the_middle_of_the_direct_shell_ends_it() {
    let part = Part {
        lean: -2.0,
        foot: 4.0,
        ..PART
    };
    let body = part.build();
    let open = face_at(&body, [0.0; 3]);
    let settings = Settings::new().with_proofs(Proofs::Prove);
    let stop = Stop::new();
    let made = std::thread::scope(|threads| {
        threads.spawn(|| {
            std::thread::sleep(std::time::Duration::from_millis(500));
            stop.set();
        });
        shelled(&body, open, 0.5, (&settings, &stop)).map(|(_, work)| work)
    });
    assert!(
        matches!(&made, Err(e) if e.kind() == ErrorKind::Cancelled),
        "{made:?}"
    );
}

/// Open at the smooth foot and at the top, whose edges are sharp: the foot goes whole and the top keeps
/// a ring. On leaning sides, whose rounds at the foot's corners are blends.
#[test]
fn a_smooth_opening_and_a_sharp_one_are_opened_together() {
    let part = Part { lean: -2.0, ..PART };
    let body = part.build();
    let (foot, top) = (face_at(&body, [0.0; 3]), face_at(&body, [0.0, 0.0, HIGH]));
    for wall in [0.5, 1.5] {
        let plate = gauss(HIGH - wall, HIGH, 4, |z| part.area(wall, z));
        let want = part.shelled(wall) - plate;
        for proofs in BOTH {
            for open in [[foot, top], [top, foot]] {
                let settings = Settings::new().with_proofs(proofs);
                let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = shell(&body, &open, mm(-wall), Join::Extend, &mut cx)
                    .unwrap()
                    .body;
                let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
                assert!(
                    report.is_clean() && report.class == Class::Solid,
                    "{report:?}"
                );
                let got = vol(&made);
                assert!((got - want).abs() < 1e-4, "{wall}: {got} for {want}");
                assert!(made.face(foot).is_none());
                assert_eq!(made.face(top).unwrap().loops().count(), 2);
            }
        }
    }
}

/// The opening goes and its edges stay: each is the body's own, between the wall outside it and the
/// cavity's step. On leaning sides, whose rounds at the foot's corners are blends.
#[test]
fn a_smooth_opening_goes_whole_and_leaves_its_edges() {
    let part = Part { lean: -2.0, ..PART };
    let body = part.build();
    let open = face_at(&body, [0.0; 3]);
    let rim: Vec<_> = body
        .face(open)
        .unwrap()
        .uses()
        .map(scx_brep::Use::edge)
        .collect();
    assert_eq!(rim.len(), 8);
    for wall in [0.5, 1.5] {
        let made = holds(
            "whole",
            &body,
            open,
            wall,
            part.shelled(wall),
            &Settings::new().with_proofs(Proofs::Sample),
        );
        assert!(made.face(open).is_none());
        for e in &rim {
            let kept = made.edge(e.id()).unwrap();
            assert_eq!(kept.geometry(), e.geometry());
            assert_eq!(kept.fins().count(), 2);
        }
        assert!(made.faces().all(|f| {
            !matches!(f.surface(), Surface::Plane(p) if p.frame().z().z.abs() > 0.5)
                || f.uses().all(|u| u.start().point().z > 1.0)
        }));
    }
}

/// Boxes 20 high side by side and through each other, joined. The flat of each one's foot is the
/// rectangle given, with a round of 2 about it, so where two flats meet at a corner only, so do
/// the rounds beside them.
fn footed(flats: &[[f64; 4]]) -> Brep {
    let boxed = |&[a, b, c, d]: &[f64; 4]| {
        let size = [c - a + 4.0, d - b + 4.0, HIGH];
        let (x, y) = (0.5 * (a + c), 0.5 * (b + d));
        let sides = [
            [x, b - 2.0, 0.0],
            [c + 2.0, y, 0.0],
            [x, d + 2.0, 0.0],
            [a - 2.0, y, 0.0],
        ];
        fillet(&block([a - 2.0, b - 2.0, 0.0], size), &sides, 2.0)
    };
    let mut all = flats.iter().map(boxed);
    let first = all.next().unwrap();
    all.fold(first, |made, b| union(&made, &b))
}

/// `b` with the face across the first edge of `open` on the exact spline copy of its surface.
fn one_on_a_net(b: &Brep, open: FaceId) -> Brep {
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let edge = b.face(open).unwrap().uses().next().unwrap().edge();
    let beside = edge.fins().find(|f| f.face != open).unwrap().face;
    let f = b.face(beside).unwrap();
    let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
    let mut d = b.edit();
    d.face_mut(beside).unwrap().surface = Surface::Nurbs(Arc::new(net));
    d.write_pcurves_fitting(beside, &doc, Proofs::Prove, &mut budget, &stop)
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Two flats of a foot that meet at a corner only, opened together, leave no wall there, and the cavity
/// would touch itself along a line: no solid has that shape. The same with one flat that comes round to
/// its own corner, whose loop passes it twice. Both are refused, and no body is given.
#[test]
fn openings_that_touch_at_a_corner_are_refused() {
    let (a, b) = ([0.0, 0.0, 20.0, 20.0], [-20.0, -20.0, 0.0, 0.0]);
    let two = footed(&[a, b]);
    let pinched = footed(&[a, b, [-26.0, -15.0, -10.0, 25.0], [-21.0, 10.0, 15.0, 23.0]]);
    let foot =
        |b: &Brep, at: &[[f64; 3]]| -> Vec<FaceId> { at.iter().map(|&p| face_at(b, p)).collect() };
    let pair = foot(&two, &[[10.0, 10.0, 0.0], [-10.0, -10.0, 0.0]]);
    let round = foot(&pinched, &[[10.0, 10.0, 0.0]]);
    assert_ne!(pair[0], pair[1]);
    let face = pinched.face(round[0]).unwrap();
    let twice = |u: &scx_brep::Use<'_>| (u.start().point() - Point3::ORIGIN).length() < 1e-9;
    assert_eq!(
        (face.loops().count(), face.uses().filter(twice).count()),
        (1, 2)
    );
    for (body, open) in [(&two, &pair), (&pinched, &round)] {
        for body in [body, &one_on_a_net(body, open[0])] {
            for proofs in BOTH {
                let settings = Settings::new().with_proofs(proofs);
                let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = shell(body, open, mm(-0.5), Join::Extend, &mut cx).map(|d| vol(&d.body));
                assert!(
                    matches!(
                        &made,
                        Err(OffsetError::WallsTouch { .. }
                            | OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. }))
                    ),
                    "{made:?}"
                );
            }
        }
    }
}
