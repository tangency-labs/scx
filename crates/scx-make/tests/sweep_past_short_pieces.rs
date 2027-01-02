// Written for solidcorex. Apache-2.0.
//! A sweep along straight pieces past a short one, where the profile is so wide that the short piece
//! has no length left on its side: the pieces on either side of it meet each other there.
//!
//! Truth, from no kernel code: a profile point `d` to the left of the path runs on the path's lines
//! moved `d` to the left. A corner turning left by `a` takes `d tan(a / 2)` off each of its two
//! pieces, a right turn adds as much. A piece whose length comes to nothing is left out from that
//! `d` on, its two turns then being one. The volume is the length of what is left, integrated over
//! the profile's height at each `d`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::Scope;
use scx_make::{Made, MakeError, Path, PathFrame, Piece, Refusal, Shape, SweepFaces, sweep};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// How long the pieces `lens`, turning left by `turns` (degrees) one after the other, are together
/// on the line moved `d` to the left, from 0 to `reach`: the `d` at each change and the length there.
fn lengths(lens: &[f64], turns: &[f64], reach: f64) -> Vec<(f64, f64)> {
    let mut left = lens.to_vec();
    // `turn[i]` before piece `i`, `turn[i + 1]` after it; none at the path's two ends
    let mut turn: Vec<f64> = turns.iter().map(|t| t.to_radians()).collect();
    turn.insert(0, 0.0);
    turn.push(0.0);
    let half = |t: f64| fmath::tan(t / 2.0);
    let (mut d, mut out) = (0.0, vec![(0.0, lens.iter().sum::<f64>())]);
    loop {
        let n = left.len();
        let rate: Vec<f64> = (0..n).map(|i| half(turn[i]) + half(turn[i + 1])).collect();
        let (step, gone) = (0..n)
            .filter(|&i| rate[i] > 0.0)
            .map(|i| (left[i] / rate[i], i))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .unwrap_or((f64::INFINITY, 0));
        let to = step.min(reach - d);
        for (l, r) in left.iter_mut().zip(&rate) {
            *l -= r * to;
        }
        d += to;
        out.push((d, left.iter().sum()));
        if to < step {
            return out;
        }
        left.remove(gone);
        let first = turn.remove(gone);
        turn[gone] += first;
    }
}

/// The integral of the length over `d` from 0 to `reach`, each `d` weighed by `height`.
fn beside(lens: &[f64], turns: &[f64], reach: f64, height: &dyn Fn(f64) -> f64) -> f64 {
    if reach <= 0.0 {
        return 0.0;
    }
    let at = lengths(lens, turns, reach);
    let steps = 2000_u32;
    at.windows(2)
        .map(|w| {
            let ((a, la), (b, lb)) = (w[0], w[1]);
            // in `a + (b - a) sin^2`, which takes a round profile's upright sides
            let f = |k: u32| {
                let x = f64::from(k) / f64::from(steps) * core::f64::consts::FRAC_PI_2;
                let (s, c) = (fmath::sin(x), fmath::cos(x));
                2.0 * s * c * (b - a) * height(a + (b - a) * s * s) * (la + (lb - la) * s * s)
            };
            let inner: f64 = (1..steps).map(|k| f64::from(2 + 2 * (k % 2)) * f(k)).sum();
            (f(0) + inner + f(steps)) * core::f64::consts::FRAC_PI_2 / f64::from(steps) / 3.0
        })
        .sum()
}

/// A profile: its first coordinate to the left of the path, its second up.
#[derive(Clone, Copy, Debug)]
enum Section {
    /// From, to, and from, to up.
    Bar([f64; 4]),
    /// [`Section::Bar`], each side a cubic spline.
    Spline([f64; 4]),
    /// A bar with a hole through it.
    Tube([f64; 4], [f64; 4]),
    /// A circle about the path: its radius.
    Rod(f64),
    /// From the path so far below, so far above, each half so high.
    Step(f64, f64, f64),
    /// Standing on the path, `0` wide at the top, so its roof slopes: its width and its height.
    Wedge(f64, f64),
}

impl Section {
    fn region(self) -> Region {
        let p = Point2::new;
        let corners = |[a, b, c, d]: [f64; 4]| vec![p(a, c), p(b, c), p(b, d), p(a, d)];
        let round = |q: &[Point2], side: &dyn Fn(Point2, Point2) -> Segment| -> Vec<Segment> {
            let ends = q.iter().zip(q.iter().cycle().skip(1));
            ends.map(|(&a, &b)| side(a, b)).collect()
        };
        let line = |a, b| Segment::line(a, b);
        let (outer, holes) = match self {
            Self::Bar(b) => (round(&corners(b), &line), vec![]),
            Self::Spline(b) => (
                round(&corners(b), &|a, b| {
                    Segment::cubic(a, a.lerp(b, 0.2), a.lerp(b, 0.7), b)
                }),
                vec![],
            ),
            Self::Tube(b, h) => {
                let mut h = corners(h);
                h.reverse();
                (round(&corners(b), &line), vec![round(&h, &line)])
            }
            Self::Rod(r) => (
                vec![Segment::circle(p(0.0, 0.0), r, Sense::Forward)],
                vec![],
            ),
            Self::Step(a, b, h) => {
                let top = [p(b, h), p(b, 2.0 * h), p(0.0, 2.0 * h)];
                let below = [p(0.0, 0.0), p(a, 0.0), p(a, h)];
                (round(&[&below[..], &top[..]].concat(), &line), vec![])
            }
            Self::Wedge(w, h) => (round(&[p(0.0, 0.0), p(w, 0.0), p(0.0, h)], &line), vec![]),
        };
        Region::new(outer, holes, Document::default().resolution()).unwrap()
    }

    fn volume(self, lens: &[f64], turns: &[f64]) -> f64 {
        let back: Vec<f64> = turns.iter().map(|t| -t).collect();
        let bar = |[a, b, c, d]: [f64; 4]| {
            let to = |x: f64| beside(lens, turns, x, &|_| d - c);
            let other = |x: f64| beside(lens, &back, x, &|_| d - c);
            to(b) - to(a) + other(-a) - other(-b)
        };
        match self {
            Self::Bar(b) | Self::Spline(b) => bar(b),
            Self::Tube(b, h) => bar(b) - bar(h),
            Self::Rod(r) => {
                let chord = |d: f64| 2.0 * (r * r - d * d).max(0.0).sqrt();
                beside(lens, turns, r, &chord) + beside(lens, &back, r, &chord)
            }
            Self::Step(a, b, h) => bar([0.0, a, 0.0, h]) + bar([0.0, b, h, 2.0 * h]),
            Self::Wedge(w, h) => beside(lens, turns, w, &|d| h * (1.0 - d / w)),
        }
    }
}

/// How the whole of it stands.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Stand {
    Flat,
    /// Mirrored across the path's first piece.
    Mirrored,
    /// Turned in space.
    Turned,
}

impl Stand {
    fn place(self, [x, y, z]: [f64; 3]) -> Vec3 {
        match self {
            Self::Flat => Vec3::new(x, y, z),
            Self::Mirrored => Vec3::new(x, -y, z),
            Self::Turned => Vec3::new(
                (2.0 * x - y + 2.0 * z) / 3.0,
                (2.0 * x + 2.0 * y - z) / 3.0,
                (-x + 2.0 * y + 2.0 * z) / 3.0,
            ),
        }
    }
}

/// The corners of the path, from the origin along x.
fn corners(lens: &[f64], turns: &[f64]) -> Vec<[f64; 3]> {
    let (mut at, mut way) = ([0.0, 0.0, 0.0], 0.0_f64);
    let mut out = vec![at];
    for (i, l) in lens.iter().enumerate() {
        way += i.checked_sub(1).map_or(0.0, |k| turns[k]).to_radians();
        at = [
            at[0] + l * fmath::cos(way),
            at[1] + l * fmath::sin(way),
            0.0,
        ];
        out.push(at);
    }
    out
}

/// The volume of the sweep through `points`, whose full check must find nothing.
fn swept(
    section: Section,
    points: &[[f64; 3]],
    stand: Stand,
    proofs: Proofs,
) -> Result<f64, MakeError> {
    let settings = Settings::new().with_proofs(proofs);
    made(&section.region(), 0.0, points, stand, &settings).map(|(_, volume)| volume)
}

/// The sweep of `profile` through `points` and its volume; its full check must find nothing. The
/// section's first axis stands turned by `turn` about the path, from its left towards up.
fn made(
    profile: &Region,
    turn: f64,
    points: &[[f64; 3]],
    stand: Stand,
    settings: &Settings,
) -> Result<(Made<SweepFaces>, f64), MakeError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let on: Vec<Point3> = points
        .iter()
        .map(|&p| Point3::ORIGIN + stand.place(p))
        .collect();
    let pieces: Vec<Piece> = on
        .windows(2)
        .map(|w| Piece::Line {
            from: w[0],
            to: w[1],
        })
        .collect();
    let path = Path::new(&pieces, doc.resolution()).unwrap();
    let along = on[1] - on[0];
    let left = stand.place([
        points[0][1] - points[1][1],
        points[1][0] - points[0][0],
        0.0,
    ]);
    let up = along.cross(left) / along.length();
    let first = left * fmath::cos(turn) + up * fmath::sin(turn);
    let plane = Frame::new(on[0], along, first).unwrap();
    let made = sweep(profile, &plane, &path, &PathFrame::Shaped(Shape::PLAIN), cx)?;
    let found = scx_check::check(&made.body, cx, Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{profile:?} {stand:?} {settings:?}: {:?}",
        found.list
    );
    let volume = scx_mass::volume(
        &made.body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    let volume = volume.unwrap().value;
    Ok((made, volume))
}

#[track_caller]
fn right(section: Section, lens: &[f64], turns: &[f64], stand: Stand, proofs: Proofs) {
    let want = section.volume(lens, turns);
    let row = format!("{section:?} along {lens:?} turning {turns:?}, {stand:?}, {proofs:?}");
    let got = swept(section, &corners(lens, turns), stand, proofs);
    let got = got.unwrap_or_else(|e| panic!("{row}: {e:?}"));
    assert!(
        (got - want).abs() <= 1e-7 * want,
        "{row}: {got}, right {want}"
    );
}

const STANDS: [Stand; 3] = [Stand::Flat, Stand::Mirrored, Stand::Turned];
const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

/// 60 along x, 2 on after a left turn of 80 degrees, 60 on after a right turn of 30. The volumes
/// are 5 times the area between the path and the line moved left, by hand: the short piece is lost
/// at 2 / (tan 40 - tan 15), 3.50, and from there the two long ones turn by 50 degrees at once.
#[test]
fn a_bar_beside_a_short_piece_between_opposite_turns_keeps_its_side_whole() {
    let (lens, turns) = ([60.0, 2.0, 60.0], [80.0, -30.0]);
    for (w, want) in [
        (2.0, 1_208.576_991),
        (5.0, 2_979.782_998),
        (8.0, 4_707.839_151),
        (12.0, 6_946.630_951),
        (20.0, 11_200.386_875),
    ] {
        let bar = [0.0, w, 0.0, 5.0];
        assert!((Section::Bar(bar).volume(&lens, &turns) - want).abs() < 1e-5);
        for stand in STANDS {
            for proofs in BOTH {
                right(Section::Bar(bar), &lens, &turns, stand, proofs);
                right(Section::Spline(bar), &lens, &turns, stand, proofs);
            }
        }
    }
}

/// Past a first piece of 1, which has nothing left beside the section, the section's heights decide
/// how the next pieces meet. A hexagon 6 wide and 5 high, its first corner in the middle of its floor
/// and two of its sides slanted, drawn with lines, with splines of degree 4 run at an uneven speed
/// and with conics that bow by less than 1e-10, which stay conics. Drawn square to the path, and drawn
/// turned in a frame turned back, where the level sides are at a slant in the drawing. Run either way
/// round, with promotion on and off: the volume of the one of lines.
#[test]
fn straight_sides_of_every_kind_are_swept_as_lines_where_the_heights_decide() {
    type Side = fn(Point2, Point2) -> Segment;
    let uneven: Side =
        |a, b| Segment::bezier(&[0.0, 0.1, 0.3, 0.8, 1.0].map(|t| a.lerp(b, t))).unwrap();
    let conic: Side = |a, b| {
        let along = b - a;
        let off = Vec2::new(along.y, -along.x) * (1e-10 / along.length());
        Segment::conic(a, a.lerp(b, 0.4) + off, b, 2.0).unwrap()
    };
    let hexagon = [
        [3.0, 0.0],
        [5.0, 0.0],
        [6.0, 2.0],
        [5.5, 5.0],
        [0.0, 5.0],
        [0.0, 0.0],
    ];
    let outline = |side: Side, back: bool, turn: f64| -> Vec<Segment> {
        let (sin, cos) = (fmath::sin(turn), fmath::cos(turn));
        let drawn = |[x, y]: [f64; 2]| Point2::new(x * cos + y * sin, y * cos - x * sin);
        let mut q: Vec<Point2> = hexagon.iter().map(|&p| drawn(p)).collect();
        if back {
            q.reverse();
        }
        let ends = q.iter().zip(q.iter().cycle().skip(1));
        ends.map(|(&a, &b)| side(a, b)).collect()
    };
    let held = |s: &Segment| matches!(s, Segment::Conic { .. });
    assert!(outline(conic, false, 0.3).iter().all(held));
    let path = corners(&[1.0, 2.0, 60.0], &[80.0, -30.0]);
    for (off, back, turn) in [
        (false, false, 0.0),
        (false, true, 1.1),
        (true, false, 0.3),
        (true, true, 2.0),
    ] {
        let settings = Settings::new()
            .with_proofs(Proofs::Sample)
            .with_geometry_promotion_disabled(off);
        let volume = |side: Side| {
            let profile = outline(side, back, turn);
            let profile = Region::new(profile, vec![], Document::default().resolution());
            made(&profile.unwrap(), turn, &path, Stand::Turned, &settings).map(|(_, v)| v)
        };
        let want = volume(Segment::line).unwrap();
        for (name, side) in [("uneven", uneven), ("conic", conic)] {
            let row = format!("{name}, back {back}, turned {turn}, promotion off {off}");
            let got = volume(side).unwrap_or_else(|e| panic!("{row}: {e:?}"));
            assert!((got - want).abs() <= 1e-9 * want, "{row}: {got}, {want}");
        }
    }
}

/// On the same path a bar 6 by 5 whose top bows up by 1e-3 or 0.4 in a parabola, drawn as a cubic and
/// as the same curve of degree 4: one volume, and more than the flat bar's.
#[test]
fn a_side_that_bows_is_swept_alike_as_a_cubic_and_raised() {
    let path = corners(&[1.0, 2.0, 60.0], &[80.0, -30.0]);
    let p = Point2::new;
    let volume = |top: Segment| {
        let outer = vec![
            Segment::line(p(0.0, 0.0), p(6.0, 0.0)),
            Segment::line(p(6.0, 0.0), p(6.0, 5.0)),
            top,
            Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
        ];
        let profile = Region::new(outer, vec![], Document::default().resolution()).unwrap();
        let settings = Settings::new().with_proofs(Proofs::Sample);
        made(&profile, 0.0, &path, Stand::Flat, &settings)
            .unwrap()
            .1
    };
    let flat = volume(Segment::line(p(6.0, 5.0), p(0.0, 5.0)));
    for bow in [1e-3, 0.4] {
        let (a, m, b) = (p(6.0, 5.0), p(3.0, 5.0 + 2.0 * bow), p(0.0, 5.0));
        let (c, d) = (a.lerp(m, 2.0 / 3.0), b.lerp(m, 2.0 / 3.0));
        let raised = [a, a.lerp(c, 0.75), c.lerp(d, 0.5), b.lerp(d, 0.75), b];
        let cubic = volume(Segment::cubic(a, c, d, b));
        let got = volume(Segment::bezier(&raised).unwrap());
        assert!((got - cubic).abs() <= 1e-9 * cubic, "{bow}: {got}, {cubic}");
        assert!(got > flat, "{bow}: {got}, flat {flat}");
    }
}

/// Three pairs of turns, two lengths of the short piece, five widths, to either side.
#[test]
fn sixty_bars_past_a_short_piece() {
    for (a, b) in [(60.0, 20.0), (80.0, 30.0), (45.0, 20.0)] {
        for short in [2.0, 4.0] {
            for w in [2.0, 5.0, 8.0, 12.0, 20.0] {
                for bar in [[0.0, w, 0.0, 5.0], [-w, 0.0, 0.0, 5.0]] {
                    let lens = [60.0, short, 60.0];
                    right(
                        Section::Bar(bar),
                        &lens,
                        &[a, -b],
                        Stand::Flat,
                        Proofs::Sample,
                    );
                }
            }
        }
    }
}

/// Profiles on both sides of the path and across it, off it to one side (the short piece keeps
/// nothing there), with a hole, round, and with a roof that slopes.
#[test]
fn profiles_of_every_kind_past_a_short_piece() {
    let (lens, turns) = ([60.0, 2.0, 60.0], [80.0, -30.0]);
    for section in [
        Section::Bar([-7.0, 12.0, -3.0, 5.0]),
        Section::Bar([5.0, 14.0, 0.0, 5.0]),
        Section::Spline([-7.0, 12.0, -3.0, 5.0]),
        Section::Tube([-9.0, 12.0, -5.0, 5.0], [-6.0, 8.0, -3.0, 3.0]),
        Section::Rod(9.0),
        Section::Wedge(14.0, 9.0),
    ] {
        for stand in STANDS {
            for proofs in BOTH {
                right(section, &lens, &turns, stand, proofs);
            }
        }
    }
}

/// Between turns to one side the two long pieces reach past each other: off the path and with a hole
/// they still end where they meet, and the bore stays open.
#[test]
fn a_short_piece_between_turns_to_one_side() {
    for (lens, turns) in [
        (&[60.0, 2.0, 60.0][..], &[40.0, 40.0][..]),
        (&[60.0, 2.0, 2.0, 60.0], &[30.0, 30.0, 30.0]),
        // beside a short piece between opposite turns
        (&[60.0, 2.0, 60.0, 2.0, 60.0], &[80.0, -30.0, 70.0, 80.0]),
    ] {
        for section in [
            Section::Bar([-12.0, 12.0, 0.0, 5.0]),
            Section::Bar([8.0, 14.0, 0.0, 5.0]),
            Section::Tube([-9.0, 9.0, -9.0, 9.0], [-7.0, 7.0, -7.0, 7.0]),
        ] {
            for proofs in BOTH {
                right(section, lens, turns, Stand::Flat, proofs);
            }
        }
    }
}

/// Several short pieces in a row: some lost, all lost, and lost one because of another.
#[test]
fn several_short_pieces_in_a_row() {
    let paths: [(&[f64], &[f64]); 5] = [
        (&[60.0, 2.0, 2.0, 60.0], &[50.0, 30.0, -40.0]),
        (&[60.0, 2.0, 2.0, 60.0], &[60.0, -50.0, 30.0]),
        (&[60.0, 1.5, 2.0, 1.0, 60.0], &[70.0, -40.0, 30.0, -35.0]),
        (
            &[60.0, 1.0, 1.0, 1.0, 1.0, 60.0],
            &[30.0, 30.0, 30.0, -20.0, -25.0],
        ),
        // two that are lost at one distance
        (&[60.0, 2.0, 60.0, 2.0, 60.0], &[80.0, -30.0, -30.0, 80.0]),
    ];
    for (lens, turns) in paths {
        for w in [3.0, 8.0, 14.0] {
            for section in [
                Section::Bar([0.0, w, 0.0, 5.0]),
                Section::Bar([-w, w, -2.0, 3.0]),
                Section::Rod(w),
            ] {
                right(section, lens, turns, Stand::Flat, Proofs::Sample);
            }
        }
        right(
            Section::Bar([-8.0, 8.0, -2.0, 3.0]),
            lens,
            turns,
            Stand::Turned,
            Proofs::Prove,
        );
    }
}

/// Three pieces of 3 that curl up by 140 degrees under a bar 6 wide to the inside. The middle one has
/// nothing left at 2.14 and either end one at 4.28, so each covers a triangle, 3 long and as high as
/// that, square at the path's end. The body is the three together, 14.644846 by a scan of the
/// triangles: past the path's own end nothing is there to cut the next piece back.
#[test]
fn a_path_that_curls_up_is_not_cut_back_past_its_ends() {
    let bar = Section::Bar([0.0, 6.0, 0.0, 5.0]);
    for stand in STANDS {
        for proofs in BOTH {
            let got = swept(bar, &corners(&[3.0; 3], &[70.0; 2]), stand, proofs).unwrap();
            assert!(
                (got - 73.224_232).abs() < 2e-6,
                "{stand:?} {proofs:?}: {got}"
            );
        }
    }
}

/// A section 6 wide below and 12 above holds what its two halves hold. The first piece has nothing left
/// on the upper half's side past 7.34, and at 6 the lower half needs a triangle of 0.003636694 square
/// that no line sweeps there up to its own corners' planes: one that is swept by a line farther than 6
/// beside the path, which the lower half does not reach. Where it is 5 wide nothing is open.
#[test]
fn a_stepped_section_holds_what_its_halves_hold() {
    let path = [
        [10.0, 10.0, 0.0],
        [13.0, 10.0, 0.0],
        [13.96, 10.72, 0.0],
        [15.88, 11.28, 0.0],
        [20.08, 25.68, 0.0],
    ];
    for (low, want) in [(6.0, 132.538_742), (5.0, 125.783_286)] {
        for proofs in BOTH {
            let of = |s| swept(s, &path, Stand::Flat, proofs).unwrap();
            let whole = of(Section::Step(low, 12.0, 0.5));
            let halves =
                of(Section::Bar([0.0, low, 0.0, 0.5])) + of(Section::Bar([0.0, 12.0, 0.5, 1.0]));
            assert!(
                (whole - halves).abs() < 1e-7,
                "{proofs:?}: {whole}, {halves}"
            );
            assert!((whole - want).abs() < 2e-6, "{proofs:?}: {whole}");
        }
    }
    // between long pieces, by hand
    for (low, high) in [(5.0, 12.0), (12.0, 5.0), (3.0, 8.0)] {
        for stand in STANDS {
            right(
                Section::Step(low, high, 2.0),
                &[60.0, 2.0, 60.0],
                &[80.0, -30.0],
                stand,
                Proofs::Sample,
            );
        }
    }
}

/// Three paths whose first or last piece is used up beside the bar. On the first two the lines cover
/// all there is up to their own corners' planes, and only points shared to rounding are left between
/// them: nothing is refused for those, wherever the path stands. On the third a gap of 0.779 square is
/// left, and filled. The areas are those of the lines' strips, united by planar clipping.
#[test]
fn a_gap_is_told_from_a_shared_point() {
    let paths: [(&[[f64; 2]], f64, f64); 3] = [
        (
            &[
                [0.0, 0.0],
                [3.0, 0.0],
                [5.123_532_233_009_678, -1.426_844_365_318_390_7],
                [6.474_283_078_227_106, -0.959_630_681_263_068_6],
                [9.835_500_649_178_47, -1.113_242_022_485_604_8],
                [11.688_255_996_046_797, 0.486_673_412_033_792_1],
                [12.132_651_568_376_259, 3.453_576_271_126_75],
            ],
            13.480_143_703_185_687,
            120.222_861_925,
        ),
        (
            &[
                [0.0, 0.0],
                [3.0, 0.0],
                [3.948_228_216_186_396, 0.724_216_884_042_951_5],
                [6.099_242_145_110_645_6, 1.478_138_301_995_399],
                [12.525_823_162_020_354, 15.031_700_801_688_821],
            ],
            11.135_277_257_215_627,
            168.160_136_444,
        ),
        (
            &[
                [0.0, 0.0],
                [30.0, 0.0],
                [33.523_051_197_141_29, 4.691_211_705_699_369],
                [37.144_788_405_959_57, 6.460_242_130_096_736],
                [39.132_772_715_930_97, 6.270_527_947_729_738],
                [44.936_823_958_436_655, 20.102_121_824_588_913],
            ],
            9.154_651_871_474_863,
            462.871_273,
        ),
    ];
    for (path, w, want) in paths {
        for [x, y] in [[0.0, 0.0], [10.0, 10.0], [100.0, 0.0]] {
            let points: Vec<[f64; 3]> = path.iter().map(|p| [p[0] + x, p[1] + y, 0.0]).collect();
            for proofs in BOTH {
                let got = swept(
                    Section::Bar([0.0, w, 0.0, 1.0]),
                    &points,
                    Stand::Flat,
                    proofs,
                );
                let got = got.unwrap_or_else(|e| panic!("{w} at {x}, {y}: {e:?}"));
                assert!(
                    (got - want).abs() < 2e-6,
                    "{w} at {x}, {y}: {got} for {want}"
                );
            }
        }
    }
}

/// The profile's edge a hair to either side of where the short piece is lost: neither side of it is
/// refused, and none is wrong.
#[test]
fn a_bar_that_just_reaches_where_the_short_piece_is_lost() {
    let tan = |a: f64| fmath::tan(a.to_radians());
    let lost = 2.0 / (tan(40.0) - tan(15.0));
    for off in [-1e-4, -1e-5, -1e-6, 0.0, 1e-6, 1e-5, 2e-5, 5e-5, 1e-4, 1e-3] {
        let bar = Section::Bar([0.0, lost + off, 0.0, 5.0]);
        for proofs in BOTH {
            right(bar, &[60.0, 2.0, 60.0], &[80.0, -30.0], Stand::Flat, proofs);
        }
    }
}

/// Round a closed path with a side of 5 between opposite turns, begun at each of its corners and
/// amid a side. The body is the loop less its inner offset, 10 high.
#[test]
fn a_bar_round_a_closed_path_with_a_short_side() {
    let round = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 5.0],
        [70.0, 35.0],
        [70.0, 90.0],
        [0.0, 90.0],
    ];
    let area = |p: &[[f64; 2]]| {
        let next = p.iter().cycle().skip(1);
        p.iter()
            .zip(next)
            .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
            .sum::<f64>()
            / 2.0
    };
    let root = 2.0_f64.sqrt();
    for w in [5.0, 12.0, 20.0] {
        let mut inner = vec![[w, w]];
        if w < 5.0 / (2.0 - root) {
            inner.extend([[40.0 - w, w], [40.0 - w, 5.0 + (root - 1.0) * w]]);
        } else {
            // the bottom meets the slant
            inner.push([35.0 + (1.0 - root) * w, w]);
        }
        inner.extend([
            [70.0 - w, 35.0 + (root - 1.0) * w],
            [70.0 - w, 90.0 - w],
            [w, 90.0 - w],
        ]);
        let want = 10.0 * (area(&round) - area(&inner));
        for from in 0..=round.len() {
            let mut points: Vec<[f64; 3]> = (0..round.len())
                .map(|k| round[(from + k) % round.len()])
                .map(|[x, y]| [x, y, 0.0])
                .collect();
            if from == round.len() {
                points.push(points[0]);
                points[0] = [20.0, 0.0, 0.0];
            }
            points.push(points[0]);
            for stand in [Stand::Flat, Stand::Mirrored] {
                let got = swept(
                    Section::Bar([0.0, w, 0.0, 10.0]),
                    &points,
                    stand,
                    Proofs::Sample,
                );
                let got = got.unwrap_or_else(|e| panic!("{w} from {from}, {stand:?}: {e:?}"));
                assert!(
                    (got - want).abs() <= 1e-7 * want,
                    "{w} from {from}, {stand:?}: {got}, right {want}"
                );
            }
        }
    }
}

/// Where the piece after the short one leaves the plane of the other two their moved lines never
/// meet: refused by the short piece's name.
#[test]
fn a_short_piece_out_of_its_neighbours_plane_is_refused() {
    let mut points = corners(&[60.0, 2.0, 60.0], &[80.0, -30.0]);
    for up in [6e-5, 6.0] {
        points[3][2] = up;
        for proofs in BOTH {
            let got = swept(
                Section::Bar([0.0, 12.0, 0.0, 5.0]),
                &points,
                Stand::Flat,
                proofs,
            );
            assert!(
                matches!(
                    got,
                    Err(MakeError::Refused(Refusal::MitresMeet { piece: 1 }))
                ),
                "{up}, {proofs:?}: {got:?}"
            );
        }
    }
}
