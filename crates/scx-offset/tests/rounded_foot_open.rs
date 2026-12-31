// Written for solidcorex. Apache-2.0.
//! Inward shells of a box with rounded uprights and a rounded foot, open at the foot (row
//! `PF13061`, #3782). The foot's round runs smoothly into the opening, so its inset ends a wall
//! short of it, and the cavity goes on to the opening straight down from there: beside each side in a
//! flat step, beside each upright in a curved one. Each volume is held to an integral of the
//! sections of the body and of its cavity, worked out without a kernel.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Event, NoTrace, PlainCx, Proofs, Scratch, Settings, Trace};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{sin_cos, tan};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_offset::{Join, OffsetError, shell};
use scx_planar::{Corner, Region};
use scx_surface::Surface;
use scx_taper::{Span, Taper, extrude};

use crate::sc_b11::{at, face_at, fillet, mm, polygon, vol, with_cx};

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
        let quarter = gauss(0.0, FRAC_PI_2, 60, |t| {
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
            gauss(0.0, sqrt(bend - lo), 60, round) + gauss(bend, top, 8, |z| self.area(w, z))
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
    let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 2.0, 2.0), 0.7).unwrap();
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(&turn, &doc).unwrap();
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
/// stored blend, moved in place, and the step under it stands on a spline. With exact proofs the same
/// shells build too, but tracing the cavity against the body then takes minutes. One upright alone, for
/// the time.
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

/// Turned in space, and on exact spline copies of its faces, read as what they are or not.
#[test]
fn a_turned_part_and_its_spline_copy_are_shelled_alike() {
    let body = PART.build();
    let open = face_at(&body, [0.0; 3]);
    let own = Settings::new().with_proofs(Proofs::Sample);
    let plain = own.with_geometry_promotion_disabled(true);
    let nets = on_nets(&body);
    for (case, body, settings) in [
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

/// A stop set while leaning walls are cut with exact proofs, which takes minutes, ends the cut itself.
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
        count: 1,
        ..PART
    };
    let body = part.build();
    let open = face_at(&body, [0.0; 3]);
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
    for (part, z, wall) in [(PART, HIGH, 0.5), (PART, 0.0, 0.5), (leaning, 0.0, 1.5)] {
        let body = part.build();
        let open = face_at(&body, [0.0, 0.0, z]);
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
