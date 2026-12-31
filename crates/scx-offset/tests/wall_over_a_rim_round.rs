// Written for solidcorex. Apache-2.0.
//! A pipe standing on the side of a rounded disc, hollowed outwards (issue 2622). The pipe's wall grows
//! by the thickness on both sides, the flat of the disc's side stays as high as it is, so from a
//! certain wall on the foot of the pipe runs out over the rounds of the rims.
//!
//! What is right is worked out here by quadrature, from the sizes alone: the same shape grown by the wall,
//! less the shape.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, Event, NoTrace, Scratch, Settings, Trace};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, asin, cos, sin};
use scx_offset::{Join, OffsetError, OffsetUnsupported, TopologyCause, shell};

use crate::issue_walls::issue_kit::{
    BOTH, Kit, Wrong, X, Y, Z, edge_at, face_at, frame, mm, short, volume,
};

/// The disc's radius.
const DISC: f64 = 50.0;
/// Its height, from z = 0 on.
const HIGH: f64 = 40.0;
/// The radius of the rounds on its rims.
const ROUND: f64 = 6.0;
/// Where a pipe ends along y.
const LONG: f64 = 90.0;

/// A pipe of radius `r` along y from (`x`, 0, `z`).
#[derive(Debug, Clone, Copy)]
struct Pipe {
    x: f64,
    z: f64,
    r: f64,
}

/// The issue's own, its foot over both rounds at once: from a wall of 2 on.
const ISSUE: Pipe = Pipe {
    x: 35.0,
    z: 20.0,
    r: 12.0,
};

/// One nearer to the lower rim, its foot over that round alone: from a wall of 1 on.
const LOW: Pipe = Pipe {
    x: 20.0,
    z: 17.0,
    r: 10.0,
};

/// Which rims of the disc are rounded.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Rims {
    Both,
    /// The upper one is sharp, for a disc open at its top.
    Lower,
}

impl Rims {
    /// The volume of the disc grown by `w`, by Pappus: under a round a quarter circle about the disc's
    /// radius less the round's. An open top stays where it is.
    fn disc(self, w: f64) -> f64 {
        let (disc, round) = (DISC + w, ROUND + w);
        let flat = disc - round;
        let rim = PI
            * (flat * flat * round
                + 0.5 * PI * flat * round * round
                + 2.0 / 3.0 * round * round * round);
        match self {
            Self::Both => PI * disc * disc * (HIGH - 2.0 * ROUND) + 2.0 * rim,
            Self::Lower => PI * disc * disc * (HIGH - ROUND) + rim,
        }
    }

    /// The heights between which the disc's side is flat, whatever it has grown by.
    fn flat(self) -> [f64; 2] {
        match self {
            Self::Both => [ROUND, HIGH - ROUND],
            Self::Lower => [ROUND, HIGH],
        }
    }

    /// The area at the height `z` of a strip `half` to each side of `x`, from the circle of the disc grown
    /// by `w` to the pipe's end.
    fn strip(self, w: f64, z: f64, x: f64, half: f64) -> f64 {
        let [low, high] = self.flat();
        let (round, off) = (ROUND + w, (low - z).max(z - high).max(0.0));
        let a = DISC - ROUND + (round * round - off * off).max(0.0).sqrt();
        let under = |x: f64| 0.5 * (x * (a * a - x * x).sqrt() + a * a * asin(x / a));
        2.0 * half * LONG - under(x + half) + under(x - half)
    }

    /// The volume of `pipe` outside the disc, both grown by `w`: by the angle in the pipe's section, in
    /// pieces that end where the rounds begin.
    fn outside(self, pipe: Pipe, w: f64) -> f64 {
        let r = pipe.r + w;
        let level = |z: f64| asin(((z - pipe.z) / r).clamp(-1.0, 1.0));
        let [low, high] = self.flat().map(level);
        [[-FRAC_PI_2, low], [low, high], [high, FRAC_PI_2]]
            .map(|ends| {
                simpson(ends, |a| {
                    let half = r * cos(a);
                    self.strip(w, pipe.z + r * sin(a), pipe.x, half) * half
                })
            })
            .iter()
            .sum()
    }

    /// What a wall of `w` round the disc with `pipes` on it takes, their ends open.
    fn wall(self, pipes: &[Pipe], w: f64) -> f64 {
        let whole = |w| self.disc(w) + pipes.iter().map(|&p| self.outside(p, w)).sum::<f64>();
        whole(w) - whole(0.0)
    }
}

/// The integral of `f` between `ends`, by Simpson's rule.
fn simpson([a, b]: [f64; 2], f: impl Fn(f64) -> f64) -> f64 {
    let n = 2000;
    let h = (b - a) / f64::from(n);
    (0..n)
        .map(|i| {
            let x = a + h * f64::from(i);
            h / 6.0 * (f(x) + 4.0 * f(x + 0.5 * h) + f(x + h))
        })
        .sum()
}

/// The disc with its `rims` rounded, its seam at the angle `seam`.
fn disc(k: Kit, rims: Rims, seam: f64) -> Brep {
    let round = |a: f64| [cos(seam + a), sin(seam + a), 0.0];
    let disc = k.rod(&frame([0.0; 3], Z, round(0.0)), DISC, HIGH);
    let [x, y, _] = round(2.0).map(|c| c * DISC);
    let mut edges = vec![edge_at(&disc, [x, y, 0.0])];
    if rims == Rims::Both {
        edges.push(edge_at(&disc, [x, y, HIGH]));
    }
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(ROUND)),
        section: scx_surface::blend::Section::Circle,
    };
    k.cx(|cx| blend(&disc, &[ask], cx).unwrap().done.body)
}

/// The pipe on its own, from the disc's middle on.
fn rod(k: Kit, pipe: Pipe) -> Brep {
    k.rod(&frame([pipe.x, 0.0, pipe.z], Y, X), pipe.r, LONG)
}

/// `b` hollowed outwards by `wall`, open at the faces through `open`.
fn hollowed(k: Kit, b: &Brep, open: &[[f64; 3]], wall: f64) -> Result<Brep, OffsetError> {
    let open: Vec<_> = open.iter().map(|&at| face_at(b, at)).collect();
    k.cx(|cx| shell(b, &open, mm(wall), Join::Extend, cx).map(|d| d.body))
}

/// Says so in `wrong` if `made` is not refused for the edges of `crossed` that cross.
fn refused(
    wrong: &mut Wrong,
    (what, k): (&str, Kit),
    made: Result<Brep, OffsetError>,
    crossed: FaceId,
) {
    match made {
        Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            faces,
            cause: Some(TopologyCause::LoopCrossesItself { face }),
        })) if face == crossed && faces == [crossed] => {}
        made => wrong.say(
            what,
            k,
            made.map_or_else(|e| short(&e), |_| "a shell".into()),
        ),
    }
}

/// The middle of the pipe's end.
fn end(pipe: Pipe) -> [f64; 3] {
    [pipe.x, LONG, pipe.z]
}

/// The table of the issue, so that the quadrature here is held to numbers worked out apart from it.
#[test]
fn the_quadrature_gives_the_issue_s_volumes() {
    for (w, want) in [
        (1.0, 30893.2000),
        (2.0, 63151.5797),
        (2.1, 66452.7243),
        (3.0, 96781.2034),
        (4.0, 131_789.966_8),
    ] {
        let got = Rims::Both.wall(&[ISSUE], w);
        assert!((got - want).abs() < 6e-5, "wall {w}: {got}, not {want}");
    }
}

/// Up to the wall at which the foot reaches the rounds the shell is as it was.
#[test]
fn a_wall_within_the_flat_of_the_side_is_right() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for (pipe, walls) in [(ISSUE, [1.0, 1.99, 2.0]), (LOW, [0.5, 0.99, 1.0])] {
            let b = k.union(&disc(k, Rims::Both, 0.0), &rod(k, pipe));
            for w in walls {
                let made = hollowed(k, &b, &[end(pipe)], w).map_err(|e| short(&e));
                let want = Rims::Both.wall(&[pipe], w);
                let what = format!("{pipe:?} by {w}");
                wrong.solid((&what, k), made, (want, 1e-5), None);
            }
        }
    }
    wrong.done();
}

/// Past it the outer wall runs on over the rounds: the pipe's outside meets them as it meets the side,
/// wherever the disc's seam is. By 10 the pipe has grown out past the cylinder of the disc's side on one
/// hand.
#[test]
fn a_wall_past_the_flat_of_the_side_runs_on_over_the_rounds() {
    let mut wrong = Wrong::default();
    // perf: one seam is enough to see the second way of proving
    for (k, seams) in BOTH.map(Kit).into_iter().zip([3, 1]) {
        for (pipe, walls) in [
            (ISSUE, [2.01, 2.1, 3.0, 4.0]),
            (LOW, [1.01, 2.0, 4.0, 10.0]),
        ] {
            // beside the pipe, away from it, and through the middle of its foot
            for seam in [0.0, 2.5, acos(pipe.x / DISC)].into_iter().take(seams) {
                let b = k.union(&disc(k, Rims::Both, seam), &rod(k, pipe));
                for w in walls {
                    let made = hollowed(k, &b, &[end(pipe)], w).map_err(|e| short(&e));
                    let want = Rims::Both.wall(&[pipe], w);
                    let what = format!("{pipe:?} by {w}, the seam at {seam}");
                    wrong.solid((&what, k), made, (want, 1e-5), None);
                }
            }
        }
    }
    wrong.done();
}

/// The offset refused before the pipe is grown apart is told with the shell: all that was charged is in its
/// report, and nothing is left as in none.
#[test]
fn a_shell_with_the_pipe_grown_apart_tells_the_refused_offset_too() {
    let k = Kit(BOTH[0]);
    let b = k.union(&disc(k, Rims::Both, 0.0), &rod(k, ISSUE));
    let whole = crate::shell_covered_pick::told_by(&b, &[face_at(&b, end(ISSUE))], 2.1);
    assert!(whole > 100_000, "{whole}");
}

/// Two pipes on one side, each over the rounds.
#[test]
fn two_pipes_on_one_side_both_run_on() {
    let mut wrong = Wrong::default();
    // on the other side of the disc: the same volume as along +y
    let back = Pipe {
        x: -20.0,
        z: 18.0,
        r: 11.0,
    };
    for k in BOTH.map(Kit) {
        let away = k.rod(
            &frame([back.x, 0.0, back.z], [0.0, -1.0, 0.0], X),
            back.r,
            LONG,
        );
        let b = k.union(&disc(k, Rims::Both, 0.0), &rod(k, ISSUE));
        let b = k.union(&b, &away);
        let open = [end(ISSUE), [back.x, -LONG, back.z]];
        for w in [1.0, 2.5, 4.0] {
            let made = hollowed(k, &b, &open, w).map_err(|e| short(&e));
            let want = Rims::Both.wall(&[ISSUE, back], w);
            wrong.solid((&format!("by {w}"), k), made, (want, 1e-5), None);
        }
    }
    wrong.done();
}

/// A square post in place of the pipe: its walls are flat, two of them level.
#[test]
fn a_post_runs_on_as_a_pipe_does() {
    let (x, z, half) = (30.0, 20.0, 12.0);
    let outside = |w: f64| {
        let q = half + w;
        let [low, high] = Rims::Both.flat();
        let strip = |z: f64| Rims::Both.strip(w, z, x, q);
        let cuts = [z - q, low.max(z - q), high.min(z + q), z + q];
        cuts.windows(2)
            .map(|c| simpson([c[0], c[1]], strip))
            .sum::<f64>()
    };
    let whole = |w: f64| Rims::Both.disc(w) + outside(w);
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let post = k.block([x - half, 0.0, z - half], [2.0 * half, LONG, 2.0 * half]);
        let b = k.union(&disc(k, Rims::Both, 0.0), &post);
        // its upper wall lies along the upper rim by 2, and past it by the resolution after that
        for w in [1.0, 1.99999, 2.0, 2.000001, 2.00001, 2.00002, 2.1, 4.0] {
            let made = hollowed(k, &b, &[[x, LONG, z]], w).map_err(|e| short(&e));
            let want = whole(w) - whole(0.0);
            wrong.solid((&format!("by {w}"), k), made, (want, 1e-5), None);
        }
    }
    wrong.done();
}

/// A bore along the disc's axis leaves a ring 8 thick under a pipe that points at the axis. By 8 the pipe
/// could not end square to itself that far behind its foot, as it would stand out into the bore.
#[test]
fn a_pipe_on_a_ring_runs_on() {
    let bore = 42.0;
    let pipe = Pipe {
        x: 0.0,
        z: 20.0,
        r: 12.0,
    };
    // The bore gets narrower by the wall, and longer.
    let hole = |w: f64| PI * (bore - w) * (bore - w) * (HIGH + 2.0 * w);
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let b = k.union(&disc(k, Rims::Both, 0.0), &rod(k, pipe));
        let b = k.cut(&b, &k.rod(&frame([0.0, 0.0, -10.0], Z, X), bore, 60.0));
        for w in [1.0, 2.1, 8.0] {
            let made = hollowed(k, &b, &[end(pipe)], w).map_err(|e| short(&e));
            let want = Rims::Both.wall(&[pipe], w) - hole(w) + hole(0.0);
            wrong.solid((&format!("by {w}"), k), made, (want, 1e-5), None);
        }
    }
    wrong.done();
}

/// A pipe under the open top of the disc: the rim there is sharp and stays, so past it the pipe's wall
/// would stand over the opening's side with nothing of the disc's behind it. It is refused for the edges
/// that cross, and is right before that.
#[test]
fn a_pipe_grown_past_an_open_rim_is_refused_by_name() {
    let pipe = Pipe {
        x: 20.0,
        z: 27.0,
        r: 9.0,
    };
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let b = k.union(&disc(k, Rims::Lower, 0.0), &rod(k, pipe));
        let side = face_at(&b, [-DISC, 0.0, pipe.z]);
        let open = [end(pipe), [-20.0, 0.0, HIGH]];
        let made = hollowed(k, &b, &open, 3.9).map_err(|e| short(&e));
        let want = Rims::Lower.wall(&[pipe], 3.9);
        wrong.solid(("by 3.9", k), made, (want, 1e-5), None);
        for w in [4.1, 6.0] {
            refused(
                &mut wrong,
                (&format!("by {w}"), k),
                hollowed(k, &b, &open, w),
                side,
            );
        }
    }
    wrong.done();
}

/// A pocket with an open floor over the place where the pipe would run on into the disc. By 6 the pipe's
/// wall there is higher than the floor, which stays where it is: a ridge on it would be no wall of this
/// shape, and the shell is refused. By 3 it is right.
#[test]
fn no_ridge_comes_up_through_the_open_floor_of_a_pocket() {
    let pipe = Pipe {
        z: 17.0,
        r: 10.0,
        ..ISSUE
    };
    let floor = 29.0;
    // The pocket gets smaller by the wall on every side and longer at its mouth.
    let pocket = |w: f64| (22.0 - 2.0 * w) * (14.0 - 2.0 * w) * (HIGH + w - floor);
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let b = k.union(&disc(k, Rims::Both, 0.0), &rod(k, pipe));
        let b = k.cut(&b, &k.block([10.0, 16.0, floor], [22.0, 14.0, 20.0]));
        let side = face_at(&b, [-DISC, 0.0, pipe.z]);
        let open = [end(pipe), [21.0, 23.0, floor]];
        let made = hollowed(k, &b, &open, 3.0).map_err(|e| short(&e));
        let want = Rims::Both.wall(&[pipe], 3.0) - pocket(3.0) + pocket(0.0);
        wrong.solid(("by 3", k), made, (want, 1e-5), None);
        refused(&mut wrong, ("by 6", k), hollowed(k, &b, &open, 6.0), side);
    }
    wrong.done();
}

/// A stub of a pipe that ends 1 off the disc, open there. A disc's wall of 2.5 would close the opening in
/// part: the stub's foot has gone out over its end, so it is the stub's wall whose edges cross.
#[test]
fn a_wall_that_would_close_an_open_stub_is_refused_by_name() {
    let top = DISC + 1.0;
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let stub = k.rod(&frame([0.0, 0.0, 20.0], Y, X), 12.0, top);
        let b = k.union(&disc(k, Rims::Both, 0.0), &stub);
        let wall = face_at(&b, [0.0, top - 0.5, 32.0]);
        let made = hollowed(k, &b, &[[0.0, top, 20.0]], 2.5);
        refused(&mut wrong, ("by 2.5", k), made, wall);
    }
    wrong.done();
}

/// The issue's body, its shell on `limit` units of work, and what that has to be by 4.
fn on_a_limit(
    b: &Brep,
    limit: u64,
    stop: &Stop,
    trace: &dyn Trace,
) -> Result<(Brep, u64), OffsetError> {
    let settings = Settings::new().with_budget(limit);
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, stop, trace);
    let open = [face_at(b, end(ISSUE))];
    shell(b, &open, mm(4.0), Join::Extend, cx).map(|d| (d.body, d.report.work))
}

/// On a short grant the shell is the right one or the budget's refusal, never another body, and a stop
/// set at any step of the split is heard.
#[test]
fn a_short_grant_or_a_late_stop_ends_the_split() {
    struct StopAt<'a>(&'a Stop, &'static str);
    impl Trace for StopAt<'_> {
        fn event(&self, event: Event) {
            if event == Event::Phase(self.1) {
                self.0.set();
            }
        }
    }
    let k = Kit(scx_brep::op::Proofs::Prove);
    let b = k.union(&disc(k, Rims::Both, 0.0), &rod(k, ISSUE));
    let want = Rims::Both.wall(&[ISSUE], 4.0);
    let (_, work) = on_a_limit(&b, u64::MAX, &Stop::new(), &NoTrace).unwrap();
    let mut built = 0;
    for part in 0..24 {
        let limit = (work / 256) * (2 + part % 2) * (1 << (part / 2)) / 2;
        match on_a_limit(&b, limit, &Stop::new(), &NoTrace) {
            Ok((made, _)) => {
                built += 1;
                let got = volume(&made);
                assert!(
                    (got - want).abs() < 1e-5,
                    "{limit} of {work}: {got} for {want}"
                );
            }
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {work}: {e:?}"),
        }
    }
    assert!(built > 0 && built < 24, "{work}: {built}");
    for phase in [
        "boss split: rest",
        "boss split: boss",
        "boss split: openings",
    ] {
        let stop = Stop::new();
        let made = on_a_limit(&b, u64::MAX, &stop, &StopAt(&stop, phase));
        assert!(stop.is_set(), "{phase}");
        assert!(
            matches!(&made, Err(e) if e.kind() == ErrorKind::Cancelled),
            "{phase}: {:?}",
            made.err()
        );
    }
}
