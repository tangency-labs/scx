// Written for solidcorex. Apache-2.0.
//! A shell of a box with a post that hangs over its front, the hollow edge between the front and the post's
//! underside chamfered or rounded (row PF13144). Past a wall of the chamfer's size by the root of two, or of
//! the round's radius, the box's moved top stands below the fill's moved foot, and the short upright edges
//! between the front and the post run the other way.
//!
//! **Volumes.** By hand from strips in y, each the post's width there times how far the post goes down in it:
//! to the box's top behind the front, and to the fill or the underside before it. On no code of the kernel.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};
use core::sync::atomic::{AtomicU32, Ordering};

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, Event, NoTrace, Report, Scratch, Settings, Trace};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::blend::Section;

use crate::past_an_end::{block, mm, with};

/// The box, 120 x 30 x 12, and how high the post on it is.
const BOX: [f64; 3] = [120., 30., 12.];
const HIGH: f64 = 24.;
/// The post's middle, and its radius or half its width.
const AT: [f64; 2] = [60., 10.];
/// The middle of one that hangs over by 1.3 only.
const SHALLOW: f64 = 14.;
const R: f64 = 15.3;

#[derive(Clone, Copy, Debug)]
enum Post {
    /// With its seam so far round from +X.
    Cylinder(f64),
    Square,
    /// A cylinder at [`SHALLOW`].
    Shallow,
}

impl Post {
    const fn y(self) -> f64 {
        match self {
            Self::Cylinder(_) | Self::Square => AT[1],
            Self::Shallow => SHALLOW,
        }
    }
}

#[derive(Clone, Copy, Debug)]
enum Fill {
    Chamfer(f64),
    Round(f64),
}

fn under<T>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace))
}

fn part(post: Post, fill: Fill) -> Brep {
    let stand = match post {
        Post::Cylinder(_) | Post::Shallow => {
            let seam = if let Post::Cylinder(seam) = post {
                seam
            } else {
                0.
            };
            let x = Vec3::new(cos(seam), sin(seam), 0.);
            let on = Frame::new(Point3::new(AT[0], post.y(), BOX[2]), Vec3::Z, x).unwrap();
            let rod = under(&Settings::new(), |cx| {
                scx_make::cylinder(&on, mm(R), mm(HIGH), cx)
            });
            rod.unwrap().body
        }
        Post::Square => block(
            [AT[0] - R, AT[1] - R, BOX[2]],
            [AT[0] + R, AT[1] + R, BOX[2] + HIGH],
        ),
    };
    let b = with(&block([0.; 3], BOX), &[stand]);
    // the front's top edge, where it runs under the post
    let hollow = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            let on = |t: f64| {
                let q = curve.point(t);
                q.y.abs() < 1e-9 && (q.z - BOX[2]).abs() < 1e-9 && (q.x - AT[0]).abs() < R + 1e-9
            };
            [interval.min(), interval.mid(), interval.max()]
                .into_iter()
                .all(on)
        }
        EdgeShape::Collapsed => false,
    };
    let (size, section) = match fill {
        Fill::Chamfer(f) => (Size::Chamfer(Chamfer::Equal(mm(f))), Section::Chord),
        Fill::Round(f) => (Size::Radius(mm(f)), Section::Circle),
    };
    let edges: Vec<_> = b.edges().filter(hollow).map(scx_brep::Edge::id).collect();
    assert_eq!(edges.len(), 1);
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let made = under(&Settings::new(), |cx| blend(&b, &[ask], cx));
    made.unwrap().done.body
}

/// What the part holds whose faces have all moved in by `t`, but for the bottom.
fn inside(post: Post, fill: Fill, t: f64) -> f64 {
    let r = R - t;
    let top = BOX[2] + HIGH - t;
    let stock = (BOX[0] - 2. * t) * (BOX[1] - 2. * t) * (BOX[2] - t);
    let width = |y: f64| match post {
        Post::Cylinder(_) | Post::Shallow => {
            2. * (r * r - (y - post.y()) * (y - post.y())).max(0.).sqrt()
        }
        Post::Square => 2. * r,
    };
    let under = BOX[2] + t;
    let foot = |y: f64| match fill {
        Fill::Chamfer(f) => under.min(BOX[2] - f + SQRT_2 * t - y),
        Fill::Round(f) if y > -f => {
            let q = f + t;
            BOX[2] - f + (q * q - (y + f) * (y + f)).max(0.).sqrt()
        }
        Fill::Round(_) => under,
    };
    let n = 100_000_u32;
    // before the front, and behind it
    let strips = |from: f64, to: f64, low: &dyn Fn(f64) -> f64| {
        let step = (to - from) / f64::from(n);
        let at = |i: u32| from + step * (f64::from(i) + 0.5);
        (0..n)
            .map(|i| width(at(i)) * (top - low(at(i))) * step)
            .sum::<f64>()
    };
    stock + strips(post.y() - r, t, &foot) + strips(t, post.y() + r, &|_| BOX[2] - t)
}

/// `b` shelled in by `t`, open at the bottom, is sound and has the volume by hand.
fn builds(b: &Brep, (post, fill, t): (Post, Fill, f64), proofs: Proofs, net: bool) {
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(net);
    let want = inside(post, fill, 0.) - inside(post, fill, t);
    let open: Vec<FaceId> = (b.faces())
        .filter(|f| f.uses().all(|u| u.start().point().z.abs() < 1e-9))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(open.len(), 1);
    let what = format!("{post:?} {fill:?} wall {t} {proofs:?} net {net}");
    under(&settings, |cx| {
        let made = shell(b, &open, mm(-t), Join::Extend, cx);
        let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}")).body;
        let check = scx_check::check(&made, cx, scx_check::Scope::Full).unwrap();
        assert!(check.is_clean(), "{what}: {check:?}");
        let accuracy = scx_mass::RelAccuracy::new(1e-10).unwrap();
        let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
        let got = scx_mass::volume(&made, accuracy, scratch, budget, &Stop::new());
        let got = got.unwrap().value;
        assert!((got - want).abs() < 2e-3, "{what}: {got} for {want}");
    });
}

/// Walls below and above the one, `at`, for which the upright edges have no length; none over 3, as some of
/// the underside is to be left.
fn walls(at: f64) -> impl Iterator<Item = f64> {
    let all = [0.7, 0.99, 1.01, 1.5, 2.8].map(|n| n * at);
    all.into_iter().filter(|&t| t <= 3.)
}

const POSTS: [Post; 2] = [Post::Cylinder(0.), Post::Square];

/// The issue's part: 17631.614, where 17668.541 came out.
#[test]
fn the_issue_s_shell_has_the_volume_by_hand() {
    let (post, fill) = (Post::Cylinder(0.), Fill::Chamfer(1.));
    let want = inside(post, fill, 0.) - inside(post, fill, 2.);
    assert!((want - 17631.614).abs() < 1e-3, "{want}");
    let solid = 43200. + PI * R * R * HIGH;
    assert!(inside(post, fill, 0.) > solid);
    let b = part(post, fill);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        // the second takes the whole underside: 5.3 hang over
        for t in [2., 4.9] {
            builds(&b, (post, fill, t), proofs, false);
        }
    }
}

#[test]
fn a_wall_past_a_chamfer_under_an_overhang() {
    for post in POSTS {
        for f in [0.5, 1., 2.] {
            let b = part(post, Fill::Chamfer(f));
            for t in walls(f * FRAC_1_SQRT_2) {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    builds(&b, (post, Fill::Chamfer(f), t), proofs, false);
                }
            }
        }
    }
}

#[test]
fn a_wall_past_a_round_under_an_overhang() {
    for post in POSTS {
        for f in [0.5, 1., 2.] {
            let b = part(post, Fill::Round(f));
            for t in walls(f) {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    builds(&b, (post, Fill::Round(f), t), proofs, false);
                }
            }
        }
    }
}

/// Every face an exact spline.
#[test]
fn spline_faces_are_shelled_as_the_faces_they_copy() {
    for post in POSTS {
        for (fill, at) in [(Fill::Chamfer(1.), FRAC_1_SQRT_2), (Fill::Round(1.), 1.)] {
            let net = scx_bodyq::nurbs_twin(&part(post, fill), &[]).unwrap().body;
            for t in [0.7 * at, 1.5 * at, 2.8 * at] {
                builds(&net, (post, fill, t), Proofs::Sample, true);
            }
        }
    }
}

/// Where the cylinder's seam is, before the front, behind it and round the sides, is no part of it.
#[test]
fn the_seam_may_stand_anywhere() {
    for seam in [0.6131, PI / 2., PI, 4., 1.5 * PI, 5.6] {
        let post = Post::Cylinder(seam);
        for fill in [Fill::Chamfer(1.), Fill::Round(1.)] {
            builds(&part(post, fill), (post, fill, 2.), Proofs::Sample, false);
        }
    }
}

/// The overhang is 1.3, and nothing of the underside is left beside the chamfer: the cavity is put together
/// from the faces' sides, and had no room for the post behind the front's plane (10826.863 for 10823.762).
#[test]
fn a_shallow_overhang_keeps_the_post_behind_the_front() {
    let (post, fill) = (Post::Shallow, Fill::Chamfer(1.));
    let b = part(post, fill);
    for t in [1.2, 2.] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            builds(&b, (post, fill, t), proofs, false);
        }
    }
}

/// On a budget too small, and on a stop, the answer is that, by the edge's rule and by the sides alike.
#[test]
fn a_short_budget_and_a_stop_are_the_answer() {
    for post in [Post::Cylinder(0.), Post::Shallow] {
        let b = part(post, Fill::Chamfer(1.));
        let open: Vec<FaceId> = (b.faces())
            .filter(|f| f.uses().all(|u| u.start().point().z.abs() < 1e-9))
            .map(scx_brep::Face::id)
            .collect();
        let doc = Document::default();
        let run = |limit: u64, stop: &Stop| {
            let (settings, mut scratch) = (Settings::new().with_budget(limit), Scratch::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            shell(&b, &open, mm(-2.), Join::Extend, &mut cx).map_err(|e| e.kind())
        };
        let (mut limit, mut short) = (1, 0);
        while let Err(kind) = run(limit, &Stop::new()) {
            assert_eq!(kind, ErrorKind::Exhausted, "{post:?} on {limit}");
            short += 1;
            limit += limit / 3 + 1;
        }
        assert!(short > 0, "{post:?}");
        let stop = Stop::new();
        stop.set();
        assert_eq!(
            run(limit, &stop).err(),
            Some(ErrorKind::Cancelled),
            "{post:?}"
        );
    }
}

/// How often each phase of the terms with both sides of a concave edge began, and the stop set at one.
struct Watch<'a> {
    seen: [AtomicU32; 3],
    stop: &'a Stop,
    at: Option<(usize, u32)>,
}

const PHASES: [&str; 3] = [
    "terms with both: screen",
    "terms with both: trial",
    "terms with both: tried",
];

impl Trace for Watch<'_> {
    fn event(&self, event: Event) {
        for (k, (seen, name)) in self.seen.iter().zip(PHASES).enumerate() {
            if event == Event::Phase(name) {
                let now = seen.fetch_add(1, Ordering::Relaxed) + 1;
                if self.at == Some((k, now)) {
                    self.stop.set();
                }
            }
        }
    }
}

/// The choice of the terms with both sides of a concave edge, and what is built of them, are on what the
/// steps before leave of the budget, and a stop ends them where it is set: neither goes on to a later trial.
#[test]
fn the_added_terms_are_on_what_is_left() {
    let b = part(Post::Shallow, Fill::Chamfer(1.));
    let open: Vec<FaceId> = (b.faces())
        .filter(|f| f.uses().all(|u| u.start().point().z.abs() < 1e-9))
        .map(scx_brep::Face::id)
        .collect();
    let doc = Document::default();
    let run = |limit: u64, at: Option<(usize, u32)>| {
        let (settings, mut scratch) = (Settings::new().with_budget(limit), Scratch::new());
        let stop = Stop::new();
        let watch = Watch {
            seen: [const { AtomicU32::new(0) }; 3],
            stop: &stop,
            at,
        };
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &watch);
        let made = shell(&b, &open, mm(-2.), Join::Extend, &mut cx);
        let made = made.map_err(|e| e.kind()).map(|done| {
            let Report { work, .. } = done.report;
            work
        });
        (made, watch.seen.map(AtomicU32::into_inner))
    };
    let (made, [sets, trials, tried]) = run(u64::MAX, None);
    let need = made.unwrap();
    assert!(
        sets > 2 && trials == 2 && tried == 2,
        "{sets} {trials} {tried}"
    );

    // the stop in the choice, and between two trials
    let cancelled = Err(ErrorKind::Cancelled);
    assert_eq!(
        run(u64::MAX, Some((0, sets / 2))),
        (cancelled, [sets / 2, 0, 0])
    );
    assert_eq!(run(u64::MAX, Some((2, 1))), (cancelled, [sets, 1, 1]));

    // just enough, and one unit less
    assert_eq!(run(need, None), (Ok(need), [sets, 2, 2]));
    let exhausted = Err(ErrorKind::Exhausted);
    assert_eq!(run(need - 1, None).0, exhausted);
    // the steps before take more than half
    assert_eq!(run(need / 2, None), (exhausted, [0; 3]));
    // the least grant that begins trial `n`
    let least = |n: u32| {
        let (mut short, mut enough) = (0, need);
        while enough - short > 1 {
            let grant = short.midpoint(enough);
            if run(grant, None).1[1] < n {
                short = grant;
            } else {
                enough = grant;
            }
        }
        enough
    };
    let [first, second] = [1, 2].map(least);
    assert!(need / 2 < first && first + 1 < second && second < need);
    for grant in [first, first.midpoint(second), second - 1] {
        let (made, [_, trials, _]) = run(grant, None);
        assert_eq!((made, trials), (exhausted, 1), "{grant}");
    }
}
