// Written for solidcorex. Apache-2.0.
//! A bar 10 wide and 8 high whose far wall and top bend at one place, or at two: the round or
//! chamfer of its long edge between them runs on past the bend, cut by the walls beyond, up to
//! where their shared edge meets it. With the faces written as nets the blend goes on the planes
//! only where those build it right: at both of its ends between flat end faces that bend away from
//! the supports, not both of them standing out.
//!
//! Truth: the bar is straight along `x` below its two outlines, so what the blend takes is, at each
//! `x`, the part of the corner outside the ball's circle or the chamfer's line that both walls
//! leave, a closed form ([`corner`]), summed along the bar ([`taken`]). No kernel call.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_bodyq::nurbs_twin_of;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::{common, edges_at, extrude_in, frame, mm, p2, sound, vol};

/// The bar between its two bends.
const LONG: f64 = 20.0;

/// How a wall goes on past a bend.
#[derive(Clone, Copy)]
enum Past {
    /// Straight, leaning in by so many degrees (out where negative).
    Flat(f64),
    /// Leaning in by so many degrees at the bend, then round a circle this large: levelling out, or
    /// steepening where the radius is negative.
    Round(f64, f64),
}

impl Past {
    /// How far below its height before the bend the wall is, `x` past it.
    fn drop(self, x: f64) -> f64 {
        match self {
            Self::Flat(a) => fmath::tan(a.to_radians()) * x,
            Self::Round(a, r) => {
                let (s, c) = (fmath::sin(a.to_radians()), fmath::cos(a.to_radians()));
                r.signum() * (r * r - (x - r * s) * (x - r * s)).sqrt() - r * c
            }
        }
    }

    /// The outline from the bend at `(at, h)` to `long` past it, towards `way` (1 or -1).
    fn outline(self, at: f64, h: f64, long: f64, way: f64) -> Segment {
        let (bend, end) = (p2(at, h), p2(at + way * long, h - self.drop(long)));
        let (from, to) = if way > 0.0 { (end, bend) } else { (bend, end) };
        match self {
            Self::Flat(_) => Segment::line(from, to),
            Self::Round(a, r) => {
                let (s, c) = (fmath::sin(a.to_radians()), fmath::cos(a.to_radians()));
                let sense = if r > 0.0 {
                    Sense::Reversed
                } else {
                    Sense::Forward
                };
                Segment::arc(p2(at + way * r * s, h + r * c), from, to, sense)
            }
        }
    }
}

/// One end of the bar: how the far wall and the top go on, and how far.
type End = ([Past; 2], f64);

/// The bar with its bends at `x` 0 and, with a `left` end, at `-LONG`.
fn bar(right: End, left: Option<End>) -> Brep {
    let prism = |k: usize, h: f64, z: [f64; 3], from: f64, to: f64| {
        let (r, l) = (right.0[k], left.map(|(p, long)| (p[k], long)));
        let (x0, x1) = (l.map_or(-LONG, |(_, long)| -LONG - long), right.1);
        let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
        let low = l.map_or(h, |(p, long)| h - p.drop(long));
        let mut out = vec![
            line([x0, 0.0], [x1, 0.0]),
            line([x1, 0.0], [x1, h - r.drop(x1)]),
            r.outline(0.0, h, x1, 1.0),
            line([0.0, h], [-LONG, h]),
        ];
        out.extend(l.map(|(p, long)| p.outline(-LONG, h, long, -1.0)));
        out.push(line([x0, low], [x0, 0.0]));
        extrude_in(&frame([0.0; 3], z, [1.0, 0.0, 0.0]), out, vec![], from, to)
    };
    common(
        &prism(0, 10.0, [0.0, 0.0, 1.0], -5.0, 60.0),
        &prism(1, 8.0, [0.0, -1.0, 0.0], -60.0, 5.0),
    )
}

/// The area of the corner of a square `size` wide that lies outside the round (or past the
/// chamfer's line) and that walls at `a` and `b` of the square's sides leave.
fn corner(round: bool, size: f64, a: f64, b: f64) -> f64 {
    if a <= 0.0 || b <= 0.0 {
        return 0.0;
    }
    if !round {
        return 0.5 * (a + b - size).max(0.0) * (a + b - size).max(0.0);
    }
    if a * a + b * b <= size * size {
        return 0.0;
    }
    let from = (size * size - b * b).max(0.0).sqrt();
    let under = |u: f64| {
        0.5 * (u * (size * size - u * u).max(0.0).sqrt() + size * size * fmath::asin(u / size))
    };
    b * (a - from) - (under(a) - under(from))
}

/// What the blend takes along an end up to where the walls leave nothing, by Simpson's rule.
fn past(round: bool, size: f64, (walls, long): End) -> f64 {
    let at = |x: f64| {
        let [a, b] = walls.map(|w| size - w.drop(x));
        corner(round, size, a, b)
    };
    let (mut near, mut far) = (0.0, long);
    if at(long) <= 0.0 {
        for _ in 0..80 {
            let mid = 0.5 * (near + far);
            if at(mid) > 0.0 { near = mid } else { far = mid }
        }
    }
    let n = 40_000_u32;
    let h = far / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| at(f64::from(i) * h) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (at(0.0) + inner + at(far)) * h / 3.0
}

/// What the blend takes of the bar.
fn taken(round: bool, size: f64, right: End, left: Option<End>) -> f64 {
    corner(round, size, size, size) * LONG
        + past(round, size, right)
        + left.map_or(0.0, |e| past(round, size, e))
}

/// The long edge of `b` blended.
fn blended(
    b: &Brep,
    (round, size): (bool, f64),
    proofs: Proofs,
    promote: bool,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promote);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (size, section) = if round {
        (Size::Radius(mm(size)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(size))), Section::Chord)
    };
    let ask = BlendAsk {
        edges: edges_at(b, &[[-0.5 * LONG, 10.0, 8.0]]),
        size,
        section,
    };
    blend_with(b, &[ask], &BlendOptions::default(), &mut cx).map(|d| d.done.body)
}

/// Both proofs, promotion on and off.
const WAYS: &[(Proofs, bool)] = &[
    (Proofs::Sample, true),
    (Proofs::Sample, false),
    (Proofs::Prove, true),
    (Proofs::Prove, false),
];

/// Both proofs with promotion on.
const PROMOTED: &[(Proofs, bool)] = &[(Proofs::Sample, true), (Proofs::Prove, true)];

/// The faces of `b` that `which` takes, as nets.
fn nets(b: &Brep, which: impl Fn(&Brep) -> Vec<FaceId>) -> Brep {
    nurbs_twin_of(b, &which(b)).unwrap().body
}

fn every(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// Blended each of the `ways` as nets, the bar loses what the truth says. The net of a round lies within
/// half the resolution of the ball's over a quarter tube of the bar's length.
#[track_caller]
fn takes(b: &Brep, ways: &[(Proofs, bool)], ask: (bool, f64), want: f64) {
    for &(proofs, promote) in ways {
        let what = format!("{ask:?} {proofs:?} promoted {promote}");
        let got = blended(b, ask, proofs, promote).unwrap_or_else(|e| panic!("{what}: {e}"));
        sound(&what, &got);
        let off = vol(b) - vol(&got);
        let within = if ask.0 {
            5e-6 * 1.6 * ask.1 * 60.0
        } else {
            1e-6
        };
        assert!((off - want).abs() < within, "{what}: {off}, want {want}");
    }
}

/// Between flat walls the nets answer as the planes: at gentle bends, whose next edge meets the
/// blend many times its size past the bend, and at a steep one.
#[test]
fn on_nets_a_blend_runs_on_past_a_bend_to_the_next_edge() {
    for (a, long) in [(1.0, 40.0), (10.0, 20.0), (30.0, 8.0)] {
        let right = ([Past::Flat(a), Past::Flat(0.5 * a)], long);
        let b = nets(&bar(right, None), every);
        for ask in [(true, 1.5), (false, 1.5)] {
            takes(&b, WAYS, ask, taken(ask.0, ask.1, right, None));
        }
    }
}

/// Walls that go on round a circle, levelling out or steepening: put on the planes, the chamfer
/// before the steepening ones took 9.7 mm3 for these 29.1. At one end of the bar or at the far one,
/// a flat bend at the other.
#[test]
fn a_chamfer_before_curved_walls_keeps_its_net() {
    let flat = ([Past::Flat(3.0); 2], 30.0);
    for curved in [
        ([Past::Round(1.0, 150.0); 2], 5.0),
        ([Past::Round(1.0, -150.0); 2], 25.0),
    ] {
        for (right, left) in [(curved, None), (curved, Some(flat)), (flat, Some(curved))] {
            let b = nets(&bar(right, left), every);
            takes(&b, WAYS, (false, 1.5), taken(false, 1.5, right, left));
        }
    }
}

/// Walls that level out and come back up past the height of the edge: the edge they share leaves
/// the corner towards the round and never meets it. The far wall and the top differ, so they do
/// not come back together.
#[test]
fn a_chamfer_before_walls_that_come_back_up_is_not_lost() {
    let right = ([Past::Flat(5.0), Past::Round(10.0, 15.0)], 9.0);
    let b = nets(&bar(right, None), every);
    let got = blended(&b, (false, 1.5), Proofs::Sample, true).unwrap();
    sound("the top comes back up", &got);
}

/// The top goes straight on past the bend of the wall, parted there by a smooth edge: the planes
/// refuse that end, and the net of the far wall alone builds it.
#[test]
fn a_blend_beside_a_wall_that_goes_straight_on_keeps_its_net() {
    let right = ([Past::Flat(30.0), Past::Flat(0.0)], 10.0);
    let b = nets(&bar(right, None), |b| {
        let edge = edges_at(b, &[[-0.5 * LONG, 10.0, 8.0]])[0];
        let far = |f: &FaceId| {
            b.face(*f)
                .unwrap()
                .uses()
                .all(|u| b.edge(u.record().edge).unwrap().start().point().y > 9.0)
        };
        let sides = b.edge(edge).unwrap().fins().map(|f| f.face);
        sides.filter(far).collect()
    });
    // proved, the round's cut by the wall is not traced, as before
    for (ask, ways) in [((true, 1.5), &WAYS[..2]), ((false, 1.5), WAYS)] {
        takes(&b, ways, ask, taken(ask.0, ask.1, right, None));
    }
}

/// One wall leans in past the bend and the other stands out: carried back, the one that stands out
/// leaves part of what the blend alone would take, and the one that leans in leaves it all. As nets
/// the bar was refused; it is put on its planes, which build it.
#[test]
fn a_blend_between_a_wall_leaning_in_and_one_standing_out_goes_on_the_planes() {
    for (far, top) in [(-10.0_f64, 10.0_f64), (30.0, -10.0), (-30.0, 10.0)] {
        let b = nets(&bar(([Past::Flat(far), Past::Flat(top)], 8.0), None), every);
        let back = ([Past::Flat(-far.min(top)), Past::Flat(0.0)], LONG);
        for (round, size) in [(true, 1.5), (false, 1.5)] {
            let want = corner(round, size, size, size) * LONG - past(round, size, back);
            takes(&b, PROMOTED, (round, size), want);
        }
    }
}

/// The top stands out so little that, carried back, it would cut the chamfer all along the bar to
/// its far end and past it: the planes take 97.7 mm3 for 99.6 there, so as nets the bar is not put
/// on them.
#[test]
fn a_chamfer_that_one_wall_would_cut_back_past_the_whole_bar_is_not_put_on_planes() {
    let b = nets(
        &bar(([Past::Flat(0.3), Past::Flat(-10.0)], 40.0), None),
        every,
    );
    let back = ([Past::Flat(0.0), Past::Flat(10.0)], LONG);
    let want = corner(false, 4.0, 4.0, 4.0) * LONG - past(false, 4.0, back);
    for &(proofs, promote) in WAYS {
        if let Ok(got) = blended(&b, (false, 4.0), proofs, promote) {
            let off = vol(&b) - vol(&got);
            assert!((off - want).abs() < 1e-6, "{off}, want {want}");
        }
    }
}

/// Walls that stand out past the bend: the planes' end there leaves 13.5 mm3 too much of the part,
/// so as nets the round is not put on them. It is refused, or right.
#[test]
fn a_round_before_walls_that_stand_out_is_not_put_on_planes() {
    let right = ([Past::Flat(-3.0); 2], 40.0);
    let b = nets(&bar(right, None), every);
    // both walls carried back past the bend leave part of what the round alone would take
    let back = ([Past::Flat(3.0); 2], LONG);
    let want = corner(true, 7.0, 7.0, 7.0) * LONG - past(true, 7.0, back);
    for &(proofs, promote) in WAYS {
        if let Ok(got) = blended(&b, (true, 7.0), proofs, promote) {
            let off = vol(&b) - vol(&got);
            assert!((off - want).abs() < 1e-2, "{off}, want {want}");
        }
    }
}
