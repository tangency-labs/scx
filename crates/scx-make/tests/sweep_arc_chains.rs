// Written for solidcorex. Apache-2.0.
//! A bar swept round one or more arcs that turn by more than half a circle in all, into a sharp
//! corner (#4222 was the same of one circle). The run past the corner comes near its own start, or
//! into it; what is cut at the corner may take nothing of what the path sweeps elsewhere.
//!
//! Judged by the full check and the volume: the height times the area of the union of the rings,
//! bands and corner squares the path sweeps, worked out here line by line across the plane, or
//! their plain sum where no two of them share anything.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::TAU;

use scx_brep::op::{PlainCx, Scratch, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{Made, MakeError, Path, PathFrame, Piece, Refusal, Shape, SweepFaces, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

use Go::{Arc, Corner, Line};

type At = [f64; 2];

/// A step of a path that starts at `(30, 0)` along `+y`; angles in degrees, to the left.
#[derive(Clone, Copy, Debug)]
enum Go {
    /// An arc of a radius by an angle.
    Arc(f64, f64),
    Line(f64),
    Corner(f64),
}

fn left(d: At) -> At {
    [-d[1], d[0]]
}

fn on(p: At, d: At, t: f64) -> At {
    [p[0] + d[0] * t, p[1] + d[1] * t]
}

fn turned(d: At, by: f64) -> At {
    let (s, c) = fmath::sin_cos(by);
    [d[0] * c - d[1] * s, d[0] * s + d[1] * c]
}

/// What a step sweeps: a part of a ring, from the direction `from` by `by`, or a polygon.
enum Swept {
    Ring {
        centre: At,
        radii: [f64; 2],
        from: At,
        by: f64,
    },
    Poly(Vec<At>),
}

/// Where the line at height `y` crosses the stretch from `a` to `b`.
fn crossing(a: At, b: At, y: f64) -> Option<f64> {
    ((a[1] > y) != (b[1] > y)).then(|| a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1]))
}

impl Swept {
    fn area(&self) -> f64 {
        match self {
            Self::Ring { radii, by, .. } => {
                (radii[1] * radii[1] - radii[0] * radii[0]) * by.abs() / 2.0
            }
            Self::Poly(p) => {
                let cross = |i: usize| {
                    let (a, b) = (p[i], p[(i + 1) % p.len()]);
                    a[0] * b[1] - a[1] * b[0]
                };
                (0..p.len()).map(cross).sum::<f64>().abs() / 2.0
            }
        }
    }

    fn holds(&self, q: At) -> bool {
        match self {
            Self::Ring {
                centre,
                radii,
                from,
                by,
            } => {
                let v = [q[0] - centre[0], q[1] - centre[1]];
                let r = fmath::hypot(v[0], v[1]);
                let (sin, cos) = (
                    from[0] * v[1] - from[1] * v[0],
                    from[0] * v[0] + from[1] * v[1],
                );
                let round = (fmath::atan2(sin, cos) * by.signum()).rem_euclid(TAU);
                r >= radii[0] && r <= radii[1] && round <= by.abs()
            }
            Self::Poly(p) => {
                let over = |i: &usize| {
                    crossing(p[*i], p[(*i + 1) % p.len()], q[1]).is_some_and(|x| q[0] < x)
                };
                (0..p.len()).filter(over).count() % 2 == 1
            }
        }
    }

    /// The stretches of the line at height `y` inside.
    fn stretches(&self, y: f64) -> Vec<At> {
        let mut xs = Vec::new();
        match self {
            Self::Poly(p) => {
                xs.extend((0..p.len()).filter_map(|i| crossing(p[i], p[(i + 1) % p.len()], y)));
            }
            Self::Ring {
                centre,
                radii,
                from,
                by,
            } => {
                for d in [*from, turned(*from, *by)] {
                    xs.extend(crossing(
                        on(*centre, d, radii[0]),
                        on(*centre, d, radii[1]),
                        y,
                    ));
                }
                for r in radii {
                    let h = r * r - (y - centre[1]) * (y - centre[1]);
                    if h > 0.0 {
                        xs.extend([centre[0] - h.sqrt(), centre[0] + h.sqrt()]);
                    }
                }
            }
        }
        xs.sort_by(f64::total_cmp);
        xs.windows(2)
            .map(|w| [w[0], w[1]])
            .filter(|w| w[1] > w[0] && self.holds([f64::midpoint(w[0], w[1]), y]))
            .collect()
    }
}

/// What the bar from the path to `w` on its left sweeps, a negative `w` to its right; at each
/// corner, which turns away from the bar, the square outside it.
fn swept(go: &[Go], w: f64) -> Vec<Swept> {
    let (mut p, mut d) = ([30.0, 0.0], [0.0, 1.0]);
    let mut out = Vec::new();
    for step in go {
        let n = left(d);
        match *step {
            Line(l) => {
                let q = on(p, d, l);
                out.push(Swept::Poly(vec![p, on(p, n, w), on(q, n, w), q]));
                p = q;
            }
            Arc(r, deg) => {
                let (s, by) = (deg.signum(), deg.to_radians());
                let centre = on(p, n, s * r);
                let from = [-n[0] * s, -n[1] * s];
                let (a, b) = (r, r - s * w);
                out.push(Swept::Ring {
                    centre,
                    radii: [a.min(b), a.max(b)],
                    from,
                    by,
                });
                p = on(centre, turned(from, by), r);
                d = turned(d, by);
            }
            Corner(deg) => {
                let after = turned(d, deg.to_radians());
                let tip = on(on(p, n, w), d, -w * fmath::tan(deg.to_radians() / 2.0));
                out.push(Swept::Poly(vec![
                    p,
                    on(p, n, w),
                    tip,
                    on(p, left(after), w),
                ]));
                d = after;
            }
        }
    }
    out
}

/// The area the shapes cover, and how near that is: their sum where they share nothing.
fn covered(shapes: &[Swept]) -> (f64, f64) {
    const LINES: u32 = 40_000;
    let step = 300.0 / f64::from(LINES);
    let mut shared = 0.0;
    for k in 0..LINES {
        let y = -150.0 + step * (f64::from(k) + 0.5) + 1e-7;
        let mut all: Vec<At> = shapes.iter().flat_map(|s| s.stretches(y)).collect();
        all.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let mut to = f64::NEG_INFINITY;
        for s in all {
            shared += (to.min(s[1]) - s[0]).max(0.0);
            to = to.max(s[1]);
        }
    }
    let sum: f64 = shapes.iter().map(Swept::area).sum();
    if shared * step < 1e-5 {
        (sum, 1e-6)
    } else {
        (sum - shared * step, 1e-2)
    }
}

/// The path, and the frame of the bar at its start; `back`, listed from its other end.
fn path_of(go: &[Go], back: bool) -> (Vec<Piece>, Frame) {
    let (mut p, mut d) = ([30.0, 0.0], [0.0, 1.0]);
    let at = |p: At| Point3::new(p[0], p[1], 0.0);
    let along = |d: At, s: f64| Vec3::new(d[0] * s, d[1] * s, 0.0);
    let mut out = Vec::new();
    for step in go {
        match *step {
            Line(l) => {
                let q = on(p, d, l);
                let (from, to) = if back { (q, p) } else { (p, q) };
                out.push(Piece::Line {
                    from: at(from),
                    to: at(to),
                });
                p = q;
            }
            Arc(r, deg) => {
                let (s, by, n) = (deg.signum(), deg.to_radians(), left(d));
                let centre = on(p, n, s * r);
                let q = on(centre, turned([-n[0] * s, -n[1] * s], by), r);
                let (start, up) = if back { (q, -s) } else { (p, s) };
                out.push(Piece::Arc {
                    centre: at(centre),
                    axis: if up > 0.0 { UnitVec3::Z } else { -UnitVec3::Z },
                    start: at(start),
                    angle: by.abs(),
                });
                p = q;
                d = turned(d, by);
            }
            Corner(deg) => d = turned(d, deg.to_radians()),
        }
    }
    let (from, way) = if back {
        out.reverse();
        ((p, d), -1.0)
    } else {
        (([30.0, 0.0], [0.0, 1.0]), 1.0)
    };
    let frame = Frame::new(at(from.0), along(from.1, way), along(left(from.1), 1.0));
    (out, frame.unwrap())
}

/// The bar from the path to `w` on its left, from `z` -1 to 1, its sides lines or the same lines as
/// cubic splines.
fn bar(w: f64, splines: bool) -> Region {
    let (lo, hi) = (w.min(0.0), w.max(0.0));
    let at = [[lo, -1.0], [hi, -1.0], [hi, 1.0], [lo, 1.0]].map(|p| Point2::new(p[0], p[1]));
    let side = |i: usize| {
        let (a, b) = (at[i], at[(i + 1) % 4]);
        if splines {
            let third = (b - a) * (1.0 / 3.0);
            Segment::cubic(a, a + third, a + third * 2.0, b)
        } else {
            Segment::line(a, b)
        }
    };
    Region::new(
        (0..4).map(side).collect(),
        Vec::new(),
        Document::default().resolution(),
    )
    .unwrap()
}

fn made(go: &[Go], w: f64, splines: bool, back: bool) -> Result<Made<SweepFaces>, MakeError> {
    let (pieces, frame) = path_of(go, back);
    let path = Path::new(&pieces, Document::default().resolution()).unwrap();
    let doc = Document::default();
    sweep(
        &bar(w, splines),
        &frame,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The bar swept along `go` from either end, of lines and of splines, has the volume worked out here
/// and is clean. Whether a corner was left unmitred.
fn right(go: &[Go], w: f64) -> bool {
    let (area, near) = covered(&swept(go, w));
    let want = 2.0 * area;
    let mut unmitred = false;
    for (splines, back) in [(false, false), (false, true), (true, false), (true, true)] {
        let what = format!("{go:?}, {w} wide, splines {splines}, back {back}");
        let m = made(go, w, splines, back).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let got = volume(&m.body);
        assert!((got - want).abs() <= near, "{what}: {got} for {want}");
        let doc = Document::default();
        let found = scx_check::check(&m.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{what}: {:?}", found.list);
        assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
        let mut said = m.faces.warnings.iter();
        unmitred |= said.any(|w| matches!(w.kind, WarningKind::CornerNotMitred { .. }));
    }
    unmitred
}

/// Two arcs about two centres, 335 degrees in all: by hand `16 (26 pi + 1/2 + 26 b + 28)`, `b` 155
/// degrees, and `16 (26 pi + 24 b + 28)` for the second of radius 28. Before, the cuts at the corner
/// took 4.46 and 14.67 from the start of the first arc, without a word.
#[test]
fn two_arcs_about_two_centres_keep_their_start() {
    let b = f64::to_radians(155.0);
    for (r, gap) in [(30.0, 0.5), (28.0, 0.0), (35.0, 0.5), (20.0, 5.0)] {
        let mut go = vec![Arc(30.0, 180.0)];
        if gap > 0.0 {
            go.push(Line(gap));
        }
        go.extend([Arc(r, 155.0), Corner(-90.0), Line(20.0)]);
        if r > 25.0 {
            let hand = 16.0 * (26.0 * core::f64::consts::PI + gap + (r - 4.0) * b + 28.0);
            let (area, _) = covered(&swept(&go, 8.0));
            assert!((2.0 * area - hand).abs() < 1e-9, "{area} {hand}");
        }
        assert!(!right(&go, 8.0), "{r}");
    }
}

/// An arc of nearly a half turn beside the corner, after another: the plane of its far end, run on
/// through the axis, comes up in front of the corner, and the run's end past it was left standing:
/// 12.89 too much at a right angle, 158.7 at 150 degrees.
#[test]
fn an_arc_of_nearly_a_half_turn_after_another_is_cut_at_its_corner() {
    for turn in [-30.0, -90.0, -150.0] {
        right(
            &[Arc(30.0, 90.0), Arc(20.0, 170.0), Corner(turn), Line(20.0)],
            8.0,
        );
        right(
            &[
                Arc(30.0, 90.0),
                Line(0.5),
                Arc(28.0, 155.0),
                Corner(turn),
                Line(20.0),
            ],
            8.0,
        );
    }
    right(
        &[
            Arc(30.0, 120.0),
            Line(0.5),
            Arc(28.0, 170.0),
            Corner(90.0),
            Line(8.0),
        ],
        -8.0,
    );
    let legs = [
        Line(20.0),
        Corner(-90.0),
        Arc(30.0, 180.0),
        Line(0.5),
        Arc(28.0, 60.0),
        Corner(-90.0),
        Line(20.0),
    ];
    right(&legs, 8.0);
}

/// An arc of more than a half turn beside the corner, with another piece before it, was refused for an
/// empty profile: the mitre's cut was kept to one side of the arc's far end, of which nothing is left.
#[test]
fn an_arc_past_a_half_turn_after_another_piece_is_cut_at_its_corner() {
    for by in [185.0, 200.0, 250.0] {
        for before in [Line(10.0), Arc(30.0, -15.0)] {
            assert!(!right(
                &[before, Arc(30.0, by), Corner(-90.0), Line(20.0)],
                8.0
            ));
            assert!(!right(
                &[before, Arc(30.0, by), Corner(90.0), Line(20.0)],
                -8.0
            ));
        }
    }
}

/// A bar whose end past the corner comes back into its own start is one solid with the shared part
/// counted once, its arc in one piece, in two and in three. It ran through itself without an error
/// at 318 and 326 degrees (#4282), and was refused from 335 on (#4263).
#[test]
fn a_bar_that_comes_back_into_its_start_is_one_solid() {
    for by in [318.0, 326.0, 335.0, 345.0] {
        for turn in [-120.0, -150.0] {
            for parts in [
                vec![by],
                vec![35.0, by - 35.0],
                vec![35.0, 135.0, by - 170.0],
            ] {
                let mut go: Vec<Go> = parts.into_iter().map(|part| Arc(30.0, part)).collect();
                go.extend([Corner(turn), Line(20.0)]);
                assert!(right(&go, 8.0));
            }
        }
    }
    // two circles whose ends meet
    right(
        &[
            Arc(30.0, 200.0),
            Arc(28.0, 155.0),
            Corner(-90.0),
            Line(20.0),
        ],
        8.0,
    );
    right(
        &[
            Arc(30.0, 200.0),
            Line(5.0),
            Arc(20.0, 110.0),
            Corner(-150.0),
            Line(20.0),
        ],
        8.0,
    );
}

/// A closed sector of 330 degrees and radius 30, the bar 20 wide on the outside of the arc. By hand, with
/// `c` and `s` the cosine and sine of 30 degrees: the ring from 30 to 50; the mitred bands of the two radii,
/// `50 u` with `u = 50 tan 15`, in the gap up to the arc's end planes; and past each of these planes the
/// triangle of the other radius's band, whose corner's diagonal leaves the band at the radius `r`.
#[test]
fn a_bar_round_a_closed_sector_counts_what_its_ends_share_once() {
    let (sin, cos) = (0.5, 3.0_f64.sqrt() / 2.0);
    let u = 50.0 * (2.0 - 3.0_f64.sqrt());
    let r = (50.0 + 30.0 * sin) / (cos + sin);
    let h = r * sin - (r - 30.0) * cos;
    let triangles = (u - h) * (50.0 * cos + 20.0 * sin - 50.0);
    let want = 2.0 * (1600.0 * f64::to_radians(330.0) / 2.0 + 50.0 * u + triangles);
    assert!((want - 10_586.997_098_444).abs() < 1e-8, "{want}");
    let go = [
        Arc(30.0, 330.0),
        Corner(90.0),
        Line(30.0),
        Corner(-150.0),
        Line(30.0),
    ];
    for back in [false, true] {
        let m = made(&go, -20.0, false, back).unwrap();
        let got = volume(&m.body);
        assert!((got - want).abs() < 1e-6, "{back}: {got} for {want}");
        let doc = Document::default();
        let found = scx_check::check(&m.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(found.is_clean(), "{back}: {found:?}");
    }
}

/// An arc of 357 degrees with a line straight up at its end: what the arc is short of cannot be cut beside
/// the line, and the refusal names the arc, its radius and how far the bar reaches.
#[test]
fn an_arc_of_nearly_a_whole_turn_into_a_line_straight_up_is_refused_by_name() {
    let (mut pieces, frame) = path_of(&[Arc(30.0, 357.0), Corner(-90.0), Line(20.0)], false);
    let Some(Piece::Line { from, to }) = pieces.last_mut() else {
        panic!("{pieces:?}");
    };
    *to = *from + Vec3::new(0.0, 0.0, 20.0);
    let doc = Document::default();
    let path = Path::new(&pieces, doc.resolution()).unwrap();
    let way = PathFrame::Shaped(Shape::PLAIN);
    let got = sweep(
        &bar(8.0, false),
        &frame,
        &path,
        &way,
        &mut PlainCx::new().cx(&doc),
    );
    let Err(MakeError::Refused(Refusal::TightArc {
        piece: 0,
        radius,
        reach,
    })) = got
    else {
        panic!("{:?}", got.map(|_| ()));
    };
    assert!((radius - 30.0).abs() < 1e-9 && (reach - 8.0).abs() < 1e-9);
}
