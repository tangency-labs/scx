// Written for solidcorex. Apache-2.0.
//! `straight_wall` and `prism_to_next` between the ends it names (row PF11633): the walls of a
//! rib and of a web grown along any direction up to the next solid, drafted or not, leaning by
//! up to 89 degrees either way.
//!
//! Every volume is worked out here from the sizes. A wall drawn on a line of length `LONG`
//! and grown `lean` off the square to it is read in its own plane by `p`, square to the way run,
//! and `s`, along it, both from the line's middle: the line is `s = p tan(lean)` for
//! `|p| <= LONG cos(lean) / 2`, and with a draft `a` against the way run the wall is
//! `THICK + 2 s tan(a)` thick at `s`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::nurbs_twin;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Scope, check};
use scx_make::Made;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_prismatic::{
    Caused, FeatureError, MixedStart, Next, NextFace, PrismEnds, Stage, StraightWall, UpToCause,
    WallCause, WallDraft, WallFaces, WallPart, prism_to_next, straight_wall,
};
use scx_testkit::bodies::made::{block, cylinder};

const LONG: f64 = 20.0;
const THICK: f64 = 2.0;
/// How far along the way run, from the line's middle, the bodies stand.
const REACH: f64 = 12.0;
const LEANS: [f64; 11] = [
    0.0, 5.0, -5.0, 30.0, -30.0, 60.0, -60.0, 80.0, -80.0, 89.0, -89.0,
];
const DRAFTS: [f64; 3] = [0.0, 2.0, -2.0];
const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

type Out = Result<Next, FeatureError<UpToCause>>;

fn run<T>(proofs: Proofs, f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// Where a case stands: the line along `x`, the wall's plane `x, z`, the line's middle at the
/// origin.
#[derive(Clone, Copy)]
struct Place(Frame);

fn home() -> Place {
    Place(
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    )
}

/// Moved off the origin and turned about a slanted axis.
fn away() -> Place {
    Place(
        Frame::new(
            Point3::new(31.7, -12.3, 8.9),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(1.0, 0.7, 0.1),
        )
        .unwrap(),
    )
}

/// The way a wall grows when it leans by `degrees` toward `x`.
fn leaning(degrees: f64) -> [f64; 3] {
    let (s, c) = fmath::sin_cos(degrees.to_radians());
    [s, 0.0, c]
}

impl Place {
    fn way(&self, v: [f64; 3]) -> Vec3 {
        let f = &self.0;
        f.x().as_vec() * v[0] + f.y().as_vec() * v[1] + f.z().as_vec() * v[2]
    }

    fn at(&self, p: [f64; 3]) -> Point3 {
        self.0.origin() + self.way(p)
    }

    /// A body's frame at `o`, its z and x axes along `z` and `x`.
    fn frame(&self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        Frame::new(self.at(o), self.way(z), self.way(x)).unwrap()
    }

    /// The wall on the line along `line` (a unit direction), grown along `along`, drafted by
    /// `degrees`.
    fn spec(&self, line: [f64; 3], along: [f64; 3], travel: f64, degrees: f64) -> StraightWall {
        let half = line.map(|c| 0.5 * LONG * c);
        StraightWall {
            line: [self.at(half.map(|c| -c)), self.at(half)],
            along: self.way(along) * 3.0,
            travel,
            thickness: THICK,
            draft: (degrees != 0.0).then(|| WallDraft {
                angle: degrees.to_radians(),
                pull: None,
            }),
        }
    }

    /// A block over `|x| <= 200, |y| <= 60` of the frame at `o`, 5 high.
    fn slab(&self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Brep {
        self.slab_over(o, z, x, [-200.0, 200.0])
    }

    /// [`Place::slab`] over `over` along `x`.
    fn slab_over(&self, o: [f64; 3], z: [f64; 3], x: [f64; 3], over: [f64; 2]) -> Brep {
        let f = self.frame(o, z, x);
        let corner = f.origin() + f.x().as_vec() * over[0] - f.y().as_vec() * 60.0;
        let f = Frame::new(corner, f.z().as_vec(), f.x().as_vec()).unwrap();
        let size = [over[1] - over[0], 120.0, 5.0].map(Length::from_mm);
        block(&f, size, &Document::default()).unwrap().body
    }

    /// A cylinder along `y`, its axis through `o`.
    fn round(&self, o: [f64; 3], radius: f64) -> Brep {
        let start = [o[0], o[1] - 60.0, o[2]];
        let f = self.frame(start, [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        cylinder(
            &f,
            Length::from_mm(radius),
            Length::from_mm(120.0),
            &Document::default(),
        )
        .unwrap()
        .body
    }
}

fn made(spec: &StraightWall) -> Made<WallFaces> {
    run(Proofs::Prove, |cx| straight_wall(spec, cx)).unwrap_or_else(|e| panic!("{spec:?}: {e}"))
}

fn twin(b: &Brep) -> Brep {
    nurbs_twin(b, &[]).unwrap().body
}

fn next(proofs: Proofs, spec: &StraightWall, bodies: &[&Brep]) -> Out {
    let wall = made(spec);
    run(proofs, |cx| {
        prism_to_next(
            &wall.body,
            &wall.faces.prism_ends(),
            spec.along,
            bodies,
            MixedStart::Refuse,
            cx,
        )
    })
}

fn size(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let mut scratch = Scratch::new();
    let mut budget = Budget::unlimited();
    volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

#[track_caller]
fn clean(b: &Brep, at: &str) {
    let found = run(Proofs::Prove, |cx| check(b, cx, Scope::Full)).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{at}: {found:?}"
    );
}

/// The kept wall is a clean solid of volume `want` that ends on the bodies `hit`.
#[track_caller]
fn stops(out: Out, want: f64, hit: &[usize], at: &str) {
    let n = out.unwrap_or_else(|e| panic!("{at}: {e}"));
    assert_eq!((n.hit.as_slice(), n.inside), (hit, false), "{at}");
    let b = n.kept.body.body();
    clean(b, at);
    let v = size(b);
    assert!((v - want).abs() <= 1e-8 * want, "{at}: {v} against {want}");
}

#[track_caller]
fn refused(out: Out, at: &str) -> UpToCause {
    match out.map(|n| n.hit) {
        Err(FeatureError::Op { cause, .. }) => cause,
        other => panic!("{at}: {other:?}"),
    }
}

/// A body ahead of a wall: where along the way run it stands at `p`, in pieces of the wall's
/// width each a line `s = at + slope p` or an arc about `p = 0`.
enum Front {
    Line {
        over: [f64; 2],
        at: f64,
        slope: f64,
    },
    /// `s = centre - sqrt(radius^2 - p^2)` over all of `|p| <= over`.
    Arc {
        over: f64,
        centre: f64,
        radius: f64,
    },
}

/// The volume of the wall that leans by `lean`, drafted by `draft` (degrees), from its line to
/// `front`: the integral over `p` of `THICK (s1 - s0) + tan(a) (s1^2 - s0^2)`, from
/// `s0 = p tan(lean)` to the front's `s1`.
fn truth(lean: f64, draft: f64, front: &[Front]) -> f64 {
    let lean = fmath::tan(lean.to_radians());
    let k = fmath::tan(draft.to_radians());
    // The integral of THICK s + k s^2 over p for a line s = at + slope p.
    let line = |[a, b]: [f64; 2], at: f64, slope: f64| {
        let (one, two, three) = (b - a, (b * b - a * a) / 2.0, (b * b * b - a * a * a) / 3.0);
        THICK * (at * one + slope * two)
            + k * (at * at * one + 2.0 * at * slope * two + slope * slope * three)
    };
    front
        .iter()
        .map(|f| match *f {
            Front::Line { over, at, slope } => line(over, at, slope) - line(over, 0.0, lean),
            Front::Arc {
                over,
                centre,
                radius,
            } => {
                // The integral of the half chord, and of s and s^2.
                let chord = over * (radius * radius - over * over).sqrt()
                    + radius * radius * fmath::asin(over / radius);
                let one = 2.0 * over * centre - chord;
                let two = 2.0 * over * (centre * centre + radius * radius)
                    - 2.0 * centre * chord
                    - 2.0 * over * over * over / 3.0;
                THICK * one + k * two - line([-over, over], 0.0, lean)
            }
        })
        .sum()
}

/// The bodies a leaning rib meets, each with its front, by name.
fn ahead(place: &Place, lean: f64) -> Vec<(&'static str, Vec<Brep>, Vec<Front>)> {
    let (s, c) = fmath::sin_cos(lean.to_radians());
    let q = 0.5 * LONG * c;
    let whole = [-q, q];
    let (along, across) = ([s, 0.0, c], [c, 0.0, -s]);
    let on = |reach: f64| along.map(|a| reach * a);
    // A slope of 20 degrees to the way run's square, whichever way the rib leans.
    let (ts, tc) = fmath::sin_cos(20.0_f64.to_radians());
    let tilt = |a: f64, b: f64| {
        [
            a * along[0] + b * across[0],
            0.0,
            a * along[2] + b * across[2],
        ]
    };
    vec![
        (
            // Its underside runs along the drawn line, REACH away along the way run.
            "a slab along the line",
            vec![place.slab(on(REACH), [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])],
            vec![Front::Line {
                over: whole,
                at: REACH,
                slope: s / c,
            }],
        ),
        (
            "a slope",
            vec![place.slab(on(REACH), tilt(tc, -ts), tilt(ts, tc))],
            vec![Front::Line {
                over: whole,
                at: REACH,
                slope: ts / tc,
            }],
        ),
        (
            "a round",
            vec![place.round(on(REACH + 15.0), 15.0)],
            vec![Front::Arc {
                over: q,
                centre: REACH + 15.0,
                radius: 15.0,
            }],
        ),
        (
            "two solids",
            vec![
                place.slab_over(on(REACH), along, across, [-200.0, 0.0]),
                place.slab_over(on(REACH + 3.0), along, across, [0.0, 200.0]),
            ],
            vec![
                Front::Line {
                    over: [-q, 0.0],
                    at: REACH,
                    slope: 0.0,
                },
                Front::Line {
                    over: [0.0, q],
                    at: REACH + 3.0,
                    slope: 0.0,
                },
            ],
        ),
    ]
}

/// A rib leaning along its line by 0 to 89 degrees either way, plain, thickening and thinning by
/// 2 degrees a side, up to a slab along the line, a slope, a round and two solids side by side:
/// the volume is the one between the line and the body, under both proof modes.
#[test]
fn a_leaning_rib_ends_on_what_it_meets() {
    let place = home();
    for lean in LEANS {
        for (name, bodies, front) in ahead(&place, lean) {
            let bodies: Vec<&Brep> = bodies.iter().collect();
            let hit: Vec<usize> = (0..bodies.len()).collect();
            for draft in DRAFTS {
                let spec = place.spec([1.0, 0.0, 0.0], leaning(lean), 60.0, draft);
                let want = truth(lean, draft, &front);
                for proofs in MODES {
                    let at = format!("{name}, lean {lean}, draft {draft}, {proofs:?}");
                    stops(next(proofs, &spec, &bodies), want, &hit, &at);
                }
            }
        }
    }
}

/// The same moved and turned, and with the bodies and the rib on their NURBS images.
#[test]
fn a_leaning_rib_away_from_home_and_on_nurbs() {
    let place = away();
    for lean in [0.0, 30.0, -60.0, 80.0, -89.0] {
        for (name, bodies, front) in ahead(&place, lean) {
            let hit: Vec<usize> = (0..bodies.len()).collect();
            let twins: Vec<Brep> = bodies.iter().map(twin).collect();
            let (own, twins): (Vec<&Brep>, Vec<&Brep>) =
                (bodies.iter().collect(), twins.iter().collect());
            for draft in DRAFTS {
                let spec = place.spec([1.0, 0.0, 0.0], leaning(lean), 60.0, draft);
                let want = truth(lean, draft, &front);
                let at = format!("{name}, lean {lean}, draft {draft}");
                stops(next(Proofs::Prove, &spec, &own), want, &hit, &at);
                let wall = made(&spec);
                let ends = wall.faces.prism_ends();
                for proofs in MODES {
                    let on_nets = run(proofs, |cx| {
                        prism_to_next(
                            &twin(&wall.body),
                            &ends,
                            spec.along,
                            &twins,
                            MixedStart::Refuse,
                            cx,
                        )
                    });
                    stops(on_nets, want, &hit, &format!("{at}, nurbs, {proofs:?}"));
                }
            }
        }
    }
}

/// A rib drawn between two upright walls under a roof, 20 apart: leaning, it meets the wall it
/// leans to as well as the roof, or that wall alone. Its section is the triangle or trapezium
/// under the roof between its trailing end and that wall; the draft's part is that area times
/// how far its centroid lies along the way run.
#[test]
fn a_leaning_rib_between_two_walls() {
    let place = home();
    let roof = 8.0;
    let up = [0.0, 0.0, 1.0];
    let upright = |x: f64| {
        let f = place.frame([x, -60.0, -5.0], up, [1.0, 0.0, 0.0]);
        let size = [5.0, 120.0, 5.0 + roof].map(Length::from_mm);
        block(&f, size, &Document::default()).unwrap().body
    };
    let bodies = [
        upright(-15.0),
        upright(10.0),
        place.slab([0.0, 0.0, roof], up, [1.0, 0.0, 0.0]),
    ];
    let bodies: Vec<&Brep> = bodies.iter().collect();
    for lean in LEANS {
        let (s, c) = fmath::sin_cos(lean.abs().to_radians());
        let slant = s / c;
        // Up to the roof, or where the trailing end reaches the wall.
        let high = if slant * roof < LONG {
            roof
        } else {
            LONG / slant
        };
        let area = LONG * high - 0.5 * slant * high * high;
        // The moments about the leading end at the line's height.
        let lift = LONG * high * high / 2.0 - slant * high * high * high / 3.0;
        let back = LONG * LONG * high / 2.0 - LONG * slant * high * high / 2.0
            + slant * slant * high * high * high / 6.0;
        let along = (0.5 * LONG * area - back) * s + lift * c;
        let wall = usize::from(lean > 0.0);
        let hit: &[usize] = match (lean == 0.0, slant * roof < LONG) {
            (true, _) => &[2],
            (_, true) => &[wall, 2],
            (_, false) => &[wall],
        };
        for draft in DRAFTS {
            let want = THICK * area + 2.0 * fmath::tan(draft.to_radians()) * along;
            let spec = place.spec([1.0, 0.0, 0.0], leaning(lean), 60.0, draft);
            for proofs in MODES {
                let at = format!("lean {lean}, draft {draft}, {proofs:?}");
                stops(next(proofs, &spec, &bodies), want, hit, &at);
            }
        }
    }
}

/// The section of a wall that leans off the square to a slab across its thickness: its corners
/// are on its line and where its two sides meet the slab, `s = reach + n tan(lean)`.
fn across(lean: f64, draft: f64, reach: f64) -> f64 {
    let t = fmath::tan(lean.to_radians());
    let k = fmath::tan(draft.to_radians());
    let half = 0.5 * THICK;
    let meet = |sense: f64| (reach + sense * half * t) / (1.0 - sense * k * t);
    let (long, short) = (meet(1.0), meet(-1.0));
    LONG * (half * (long + short) + k * long * short)
}

/// A web of two lines that cross, grown along one way that leans in the plane of the first: the
/// second leans across its own thickness, its start square to the way run and its end on the
/// slab oblique across it. Drafted by 2 degrees at 89 degrees, one of its sides leans past the
/// slab and never meets it: refused, never cut short.
#[test]
fn a_leaning_web_ends_on_a_slab() {
    for (named, place) in [("home", home()), ("away", away())] {
        for lean in LEANS {
            let steep = lean.abs() > 85.0;
            // Far enough for the side nearer the slab to start under it.
            let reach = if steep { 60.0 } else { REACH };
            let (up, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let place_of = |reach: f64| leaning(lean).map(|a| reach * a);
            let slab = place.slab(place_of(reach), up, x);
            for draft in DRAFTS {
                let spec = place.spec([0.0, 1.0, 0.0], leaning(lean), 200.0, draft);
                let plain = place.spec(x, leaning(lean), 200.0, 0.0);
                for proofs in MODES {
                    let at = format!("{named}, lean {lean}, draft {draft}, {proofs:?}");
                    let out = next(proofs, &spec, &[&slab]);
                    if steep && draft != 0.0 {
                        let cause = refused(out, &at);
                        assert!(
                            matches!(
                                cause,
                                UpToCause::PartlyClear { .. } | UpToCause::NothingWithin
                            ),
                            "{at}: {cause:?}"
                        );
                    } else {
                        // `n` runs against `x` here or with it: the section is the same.
                        stops(out, across(lean, draft, reach), &[0], &at);
                    }
                    if draft == 0.0 {
                        stops(
                            next(proofs, &plain, &[&slab]),
                            THICK * LONG * reach * fmath::cos(lean.to_radians()),
                            &[0],
                            &format!("{at}, the first line"),
                        );
                    }
                }
            }
        }
    }
}

/// Which faces and edges end the wall that thins by 2 degrees a side, leaning by 36.87 degrees:
/// its sides meet 28.6 along the way run, so 20 ends it in its far cap, 28.6 in a part of the
/// cap and an edge, 60 in the edge alone. All three run up to the same slab alike, with another
/// behind it, and the wall itself is a clean solid of the volume its section gives.
#[test]
fn a_wall_that_thins_to_an_edge_is_named_by_it() {
    let place = away();
    let way = [0.6, 0.0, 0.8];
    let up = [0.0, 0.0, 1.0];
    let x = [1.0, 0.0, 0.0];
    let slab = |h: f64| place.slab([0.0, 0.0, h], up, x);
    let (near, behind) = (slab(8.0), slab(20.0));
    let k = fmath::tan(2.0_f64.to_radians());
    for (travel, far, tip) in [(20.0, true, false), (28.6, true, true), (60.0, false, true)] {
        let spec = place.spec(x, way, travel, -2.0);
        let wall = made(&spec);
        let at = format!("travel {travel}");
        assert_eq!(
            (wall.faces.far.is_some(), wall.faces.tip.is_some()),
            (far, tip),
            "{at}"
        );
        clean(&wall.body, &at);
        for proofs in MODES {
            // The line to the slab is 10 long: 20 x 8 of section, its middle 5 along.
            let want = THICK * LONG * 8.0 - 2.0 * k * LONG * 8.0 * 5.0;
            let out = next(proofs, &spec, &[&near, &behind]);
            stops(out, want, &[0], &at);
        }
    }
    // Cut square at s = 1 / k, the whole of it: over |p| <= 8, from s0 = 0.75 p.
    let whole = made(&place.spec(x, way, 60.0, -2.0));
    let want = (0..2).fold(0.0, |v, _| v + 8.0 * (1.0 / k)) + k * 0.5625 * 2.0 * 512.0 / 3.0;
    let v = size(&whole.body);
    assert!((v - want).abs() < 1e-8 * want, "{v} against {want}");
}

/// The travel ends within a hair of where the sides meet, at one end of the far cap or all along
/// it, short of it and past it: always a clean solid of the volume its section gives, and up to a
/// slab the same rib. A far corner thinner than the resolution, `off` under `1e-5 / 2 k`, is one
/// point, so the sides stand up to half the resolution off their planes there: the volumes are
/// then held to that over the sides' area.
#[test]
fn a_wall_that_ends_about_its_edge_is_a_clean_solid() {
    let place = away();
    let (up, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let k = fmath::tan(2.0_f64.to_radians());
    let slab = place.slab([0.0, 0.0, 8.0], up, x);
    // The volume over |p| <= q from s0 = p slope to s = s1(p), capped where the sides meet.
    let part = |s: f64| THICK * s - k * s * s;
    for (way, q, slope) in [(up, 10.0, 0.0), ([0.6, 0.0, 0.8], 8.0, 0.75)] {
        // The far cap runs s = travel + p slope: its ends meet the edge at these travels.
        for end in [-1.0, 1.0] {
            let meets = 1.0 / k + end * q * slope;
            for off in [0.0, 1e-9, 1e-6, 1e-5, 3e-5, 1e-4, 1e-3, 0.1] {
                for travel in [meets - off, meets + off] {
                    let at = format!("way {way:?}, travel 1/k {end} {:e}", travel - meets);
                    let spec = place.spec(x, way, travel, -2.0);
                    let wall = made(&spec);
                    clean(&wall.body, &at);
                    // Simpson's rule is exact for the squares, on each side of where the cap
                    // meets the edge.
                    let split = if slope == 0.0 {
                        q
                    } else {
                        ((1.0 / k - travel) / slope).clamp(-q, q)
                    };
                    let f = |p: f64| part((travel + p * slope).min(1.0 / k)) - part(p * slope);
                    let simpson =
                        |a: f64, b: f64| (b - a) / 6.0 * (f(a) + 4.0 * f(0.5 * (a + b)) + f(b));
                    let want = simpson(-q, split) + simpson(split, q);
                    let v = size(&wall.body);
                    let thin = (travel - meets).abs() * 2.0 * k <= 1e-5;
                    let slack = |high: f64| {
                        if thin {
                            LONG * high * 1e-5
                        } else {
                            1e-8 * want
                        }
                    };
                    let room = slack(1.0 / k);
                    assert!((v - want).abs() <= room, "{at}: {v} against {want}");
                    let s = 8.0 / way[2];
                    let kept = 2.0 * q * (THICK * s - k * s * s);
                    let n = next(Proofs::Prove, &spec, &[&slab]).unwrap();
                    assert_eq!((n.hit.as_slice(), n.inside), (&[0][..], false), "{at}");
                    let b = n.kept.body.body();
                    clean(b, &at);
                    let v = size(b);
                    assert!((v - kept).abs() <= slack(8.0), "{at}: {v} against {kept}");
                }
            }
        }
    }
}

/// A steep draft, 60 degrees a side, and the travel within a hair of where the sides meet, on
/// both sides of it, at one end of the far cap or all along it: every made corner stands on the
/// planes it is a corner of, within half the resolution, and on both long sides to rounding
/// wherever the travel runs past the closing (there the edge is where they meet).
#[test]
fn a_steep_draft_closes_on_its_planes() {
    let k = fmath::tan(60.0_f64.to_radians());
    let half = 0.5e-5;
    // The second leans by 0.5 degrees, so that the line stays open at both ends, the far cap
    // runs along it, and its two ends close at two travels.
    for place in [home(), away()] {
        for lean in [0.0, 0.5, -0.5] {
            let skew = 0.5 * LONG * fmath::sin(f64::to_radians(lean));
            for end in [-1.0, 1.0] {
                let meets = 1.0 / k - end * skew;
                for off in [
                    0.0, 1e-12, 1e-9, 1e-6, 2.8e-6, 2.9e-6, 9e-6, 1.1e-5, 1e-4, 1e-3,
                ] {
                    for past in [false, true] {
                        let travel = if past { meets + off } else { meets - off };
                        let at = format!("lean {lean}, end {end}, off {off:e}, past {past}");
                        let mut spec = place.spec([1.0, 0.0, 0.0], leaning(lean), travel, 60.0);
                        spec.draft = Some(WallDraft {
                            angle: 60.0_f64.to_radians(),
                            pull: Some(spec.along),
                        });
                        let wall = made(&spec);
                        clean(&wall.body, &at);
                        let planes = spec.planes().unwrap();
                        let mut worst = [0.0_f64; 2];
                        for plane in planes {
                            let f = &wall.faces;
                            let (face, side) = match plane.part {
                                WallPart::Start => (Some(f.start), 0),
                                WallPart::Far => (f.far, 0),
                                WallPart::Below => (Some(f.below), 1),
                                WallPart::Above => (Some(f.above), 1),
                                WallPart::End(k) => (Some(f.ends[k]), 0),
                            };
                            let Some(face) = face else { continue };
                            let face = wall.body.face(face).unwrap();
                            for u in face.loops().flat_map(scx_brep::Loop::uses) {
                                for v in [u.edge().start(), u.edge().end()] {
                                    let p = v.point();
                                    let d = (p - plane.at).dot(plane.out.as_vec()).abs();
                                    worst[side] = worst[side].max(d);
                                }
                            }
                        }
                        let [cap, side] = worst;
                        assert!(cap <= half + 1e-12, "{at}: {cap:e} off the caps");
                        // Only a far corner still apart, by less than the resolution, is midway.
                        let [t0, t1] = [-1.0, 1.0].map(|e| 2.0 * k * (1.0 / k - e * skew - travel));
                        let thin = [t0, t1].iter().any(|t| (-1e-13..1e-5).contains(t));
                        let room = if thin { half } else { 1e-12 };
                        assert!(side <= room + 1e-12, "{at}: {side:e} off the sides");
                    }
                }
            }
        }
    }
}

/// The thinning wall meets nothing before its sides do: told as a miss, whether the slab stands
/// behind the edge, or a body stops half of the wall only.
#[test]
fn a_wall_that_closes_first_has_missed() {
    let place = home();
    let (up, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for lean in [0.0, 30.0, -60.0] {
        let spec = place.spec(x, leaning(lean), 60.0, -2.0);
        let (s, c) = fmath::sin_cos(lean.to_radians());
        let on = |reach: f64| [reach * s, 0.0, reach * c];
        let beyond = place.slab(on(45.0), [s, 0.0, c], [c, 0.0, -s]);
        let half = place.slab_over(on(REACH), [s, 0.0, c], [c, 0.0, -s], [0.0, 200.0]);
        for proofs in MODES {
            let at = format!("lean {lean}, {proofs:?}");
            let cause = refused(next(proofs, &spec, &[&beyond]), &at);
            assert_eq!(cause, UpToCause::NothingWithin, "{at}");
            match refused(next(proofs, &spec, &[&half]), &at) {
                UpToCause::PartlyClear { near } => {
                    // On the edge the sides meet in, 1 / tan(2 degrees) along the way run.
                    let s = (near - place.at([0.0; 3])).dot(place.way(leaning(lean)));
                    let edge = 1.0 / fmath::tan(2.0_f64.to_radians());
                    assert!((s - edge).abs() < 1e-7, "{at}: {near:?}");
                }
                e => panic!("{at}: {e:?}"),
            }
        }
    }
    // Straight up onto a slab beside a body, square to its way.
    let spec = place.spec(x, up, 60.0, 0.0);
    let beyond = place.slab([0.0, 0.0, 70.0], up, x);
    let at = "a plain wall that ends before the slab";
    let cause = refused(next(Proofs::Prove, &spec, &[&beyond]), at);
    assert_eq!(cause, UpToCause::NothingWithin);
}

/// The planes of a wall drafted about a pull of the caller's: each long side leans against the
/// pull by its own lean and the draft's, the wall is as thick as asked on the plane square to the
/// pull through the line's middle, and the made faces lie on the planes given.
#[test]
fn a_wall_drafted_along_a_pull_of_its_own() {
    let place = away();
    let x = [1.0, 0.0, 0.0];
    for (pull, degrees) in [
        ([0.0, 0.0, 1.0], 3.0),
        ([0.2, 0.3, -1.0], 5.0),
        ([-0.4, -0.5, 0.6], -4.0),
    ] {
        let mut spec = place.spec(x, leaning(30.0), 15.0, 0.0);
        let p = place.way(pull).normalized().unwrap().as_vec();
        let angle = f64::to_radians(degrees);
        spec.draft = Some(WallDraft {
            angle,
            pull: Some(p),
        });
        let at = format!("pull {pull:?}");
        let planes = spec.planes().unwrap();
        let wall = made(&spec);
        clean(&wall.body, &at);
        let flat = place.way([0.0, 1.0, 0.0]);
        let face = |part: WallPart| -> FaceId {
            match part {
                WallPart::Start => wall.faces.start,
                WallPart::Far => wall.faces.far.unwrap(),
                WallPart::Below => wall.faces.below,
                WallPart::Above => wall.faces.above,
                WallPart::End(k) => wall.faces.ends[k],
            }
        };
        for plane in planes {
            let out = plane.out.as_vec();
            for u in wall
                .body
                .face(face(plane.part))
                .unwrap()
                .loops()
                .flat_map(scx_brep::Loop::uses)
            {
                let on = scx_bodyq::edge_middle(&wall.body, u.edge().id()).unwrap();
                let off = (on - plane.at).dot(out);
                assert!(off.abs() < 1e-9, "{at}: {:?} {off}", plane.part);
            }
            // `line x along` is against `y` here.
            let sense = match plane.part {
                WallPart::Below => 1.0,
                WallPart::Above => -1.0,
                _ => continue,
            };
            let own = fmath::asin(sense * flat.dot(p));
            let lean = fmath::asin(out.dot(p));
            assert!((lean - own - angle).abs() < 1e-12, "{at}: {lean} {own}");
            // The side's line on the neutral plane is the undrafted side's.
            let middle = place.at([0.0; 3]);
            let along = p - out * p.dot(out);
            let foot = plane.at - along * ((plane.at - middle).dot(p) / along.dot(p));
            let height = (foot - middle).dot(flat) * sense;
            assert!((height - 0.5 * THICK).abs() < 1e-12, "{at}: {height}");
        }
    }
}

/// What `straight_wall` refuses, by name: a line of no length, a way run along the line or none,
/// no travel, no thickness, a draft square to its pull, and a draft that closes the wall on the
/// line it starts from. That line runs from `s = -6` to 6 here, so at 12 degrees half the
/// thickness, `1 + s tan(12)`, is below nothing at one end: the first when it thickens, the
/// second when it thins.
#[test]
fn a_wall_that_cannot_be_is_refused_by_name() {
    let place = home();
    let x = [1.0, 0.0, 0.0];
    let good = place.spec(x, [0.6, 0.0, 0.8], 60.0, 0.0);
    let cause = |spec: &StraightWall| match run(Proofs::Prove, |cx| straight_wall(spec, cx)) {
        Err(FeatureError::Op { cause, .. }) => {
            assert_eq!(cause.kind(), ErrorKind::Refused, "{cause:?}");
            cause
        }
        other => panic!("{spec:?}: {other:?}"),
    };
    // The planes are refused alike.
    let edit = |f: &dyn Fn(&mut StraightWall)| {
        let mut spec = good;
        f(&mut spec);
        let made = cause(&spec);
        match spec.planes() {
            Err(FeatureError::Op { cause, .. }) => {
                assert_eq!(format!("{cause:?}"), format!("{made:?}"));
            }
            other => panic!("{spec:?}: {other:?}"),
        }
        made
    };
    assert_eq!(edit(&|w| w.line[1] = w.line[0]), WallCause::Line);
    assert_eq!(edit(&|w| w.along = place.way(x)), WallCause::Direction);
    assert_eq!(
        edit(&|w| w.along = place.way([0.0; 3])),
        WallCause::Direction
    );
    assert_eq!(edit(&|w| w.travel = -1.0), WallCause::Travel(-1.0));
    assert!(matches!(
        edit(&|w| w.travel = f64::NAN),
        WallCause::Travel(_)
    ));
    assert_eq!(edit(&|w| w.thickness = 0.0), WallCause::Thickness(0.0));
    assert_eq!(edit(&|w| w.thickness = -1.0), WallCause::Thickness(-1.0));
    assert!(matches!(
        edit(&|w| w.thickness = f64::NAN),
        WallCause::Thickness(_)
    ));
    assert_eq!(
        edit(&|w| w.travel = f64::INFINITY),
        WallCause::Travel(f64::INFINITY)
    );
    // Sizes that are numbers, a far end that is not.
    let high = 1.7e308;
    let far = edit(&|w| {
        w.line = [-10.0, 10.0].map(|x| Point3::new(x, 0.0, high));
        w.travel = high;
    });
    assert_eq!(far, WallCause::Travel(high));
    let across = WallDraft {
        angle: 0.1,
        pull: Some(place.way([0.0, 1.0, 0.0])),
    };
    assert_eq!(edit(&|w| w.draft = Some(across)), WallCause::Draft(across));
    for (degrees, at) in [(12.0, 0), (-12.0, 1)] {
        let closed = place.spec(x, [0.6, 0.0, 0.8], 60.0, degrees);
        assert!(closed.planes().is_err());
        match cause(&closed) {
            WallCause::ClosesAtStart { end, thickness } => {
                let want = THICK - 12.0 * fmath::tan(12.0_f64.to_radians());
                assert!(end == at && (thickness - want).abs() < 1e-12, "{thickness}");
            }
            e => panic!("{degrees}: {e:?}"),
        }
    }
}

/// `prism_to_next` takes the ends it is given: a leaning wall has no square ones to find, ends
/// that name nothing or no part of the prism are refused, and the kept faces say which of the
/// wall's faces they are pieces of.
#[test]
fn the_ends_are_the_callers_word() {
    let place = home();
    let spec = place.spec([1.0, 0.0, 0.0], leaning(30.0), 60.0, 0.0);
    let wall = made(&spec);
    let slab = place.slab([0.0, 0.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let ends = wall.faces.prism_ends();
    let ask = |ends: &PrismEnds| {
        run(Proofs::Prove, |cx| {
            prism_to_next(
                &wall.body,
                ends,
                spec.along,
                &[&slab],
                MixedStart::Refuse,
                cx,
            )
        })
    };
    let n = ask(&ends).unwrap();
    let from: Vec<NextFace> = n.from.values().copied().collect();
    let f = &wall.faces;
    for face in [f.start, f.below, f.above, f.ends[0], f.ends[1]] {
        assert!(from.contains(&NextFace::Prism(face)), "{face:?}: {from:?}");
    }
    assert!(from.len() == 6 && !from.contains(&NextFace::Prism(f.far.unwrap())));
    let square = run(Proofs::Prove, |cx| {
        PrismEnds::square(&wall.body, spec.along, cx)
    });
    assert!(matches!(
        square,
        Err(FeatureError::Op {
            cause: UpToCause::NoStartCap,
            ..
        })
    ));
    let without = |start: bool, far: bool| {
        let mut e = ends.clone();
        if !start {
            e.start.clear();
        }
        if !far {
            e.far.clear();
        }
        e
    };
    assert_eq!(
        refused(ask(&without(false, true)), "start"),
        UpToCause::NoStartCap
    );
    assert_eq!(
        refused(ask(&without(true, false)), "far"),
        UpToCause::NoFarCap
    );
    let mut strange = ends.clone();
    strange.far.push(FaceId::from_raw(9999));
    assert_eq!(refused(ask(&strange), "strange"), UpToCause::NotOfPrism);
}

/// A face named as a start and as a far cap is refused by name, whether the wall stops at the
/// body or short of it; named right, a wall short of every body is a miss.
#[test]
fn ends_that_contradict_each_other_are_refused() {
    let place = home();
    let up = [0.0, 0.0, 1.0];
    let x = [1.0, 0.0, 0.0];
    let wall = made(&place.spec(x, up, 1.0, 0.0));
    let stop = place.slab([0.0, 0.0, 1.0], up, x);
    let far = place.slab([0.0, 0.0, 11.0], up, x);
    let ends = wall.faces.prism_ends();
    let mut both = ends.clone();
    both.start.extend(&ends.far);
    let along = place.way(up);
    for bodies in [[&far], [&stop]] {
        let ask = |ends: &PrismEnds| {
            run(Proofs::Prove, |cx| {
                prism_to_next(&wall.body, ends, along, &bodies, MixedStart::Refuse, cx)
            })
        };
        let cause = refused(ask(&both), "both");
        assert_eq!(cause, UpToCause::StartIsFar { face: ends.far[0] });
        assert_eq!(cause.kind(), ErrorKind::Refused);
    }
    let out = run(Proofs::Prove, |cx| {
        prism_to_next(&wall.body, &ends, along, &[&far], MixedStart::Refuse, cx)
    });
    assert_eq!(refused(out, "right"), UpToCause::NothingWithin);
}

/// Lists of 200,000 entries, the same few over and over: read once, they give the same rib as
/// the short ones. One entry that is not the prism's at the end is found, a grant that ends in
/// the lists or in the walk after them runs out by name, and a stop set before them is heard.
#[test]
fn long_lists_of_ends_are_paid_for() {
    const MANY: usize = 200_000;
    let place = home();
    let spec = place.spec([1.0, 0.0, 0.0], leaning(30.0), 60.0, -2.0);
    let wall = made(&spec);
    let slab = place.slab([0.0, 0.0, 8.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let short = wall.faces.prism_ends();
    let tip = short.tip[0];
    let mut long = short.clone();
    long.start = vec![short.start[0]; MANY];
    long.tip = vec![tip; MANY];
    let ask = |ends: &PrismEnds, grant: Option<u64>, stopped: bool| {
        let doc = Document::default();
        let mut settings = Settings::new();
        if let Some(grant) = grant {
            settings = settings.with_budget(grant);
        }
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        prism_to_next(
            &wall.body,
            ends,
            spec.along,
            &[&slab],
            MixedStart::Refuse,
            &mut cx,
        )
    };
    let (a, b) = (
        ask(&short, None, false).unwrap(),
        ask(&long, None, false).unwrap(),
    );
    assert!(a.kept.body.body().same_content(b.kept.body.body()));
    assert_eq!((&a.from, &a.hit), (&b.from, &b.hit));
    let cost = b.kept.report.work - a.kept.report.work;
    assert_eq!(cost, 2 * MANY as u64 - 2);
    let mut late = long.clone();
    late.tip.push(EdgeId::from_raw(9999));
    assert_eq!(
        refused(ask(&late, None, false), "late"),
        UpToCause::NotOfPrism
    );
    let stage = |out: Out, at: &str| match out.map(|n| n.hit) {
        Err(FeatureError::Op { step, cause }) => (step.stage, cause),
        other => panic!("{at}: {other:?}"),
    };
    let many = 2 * MANY as u64;
    let faces = wall.body.faces().len() as u64;
    for grant in [1, many / 2, many - 1, many + faces - 1] {
        let at = format!("grant {grant}");
        let got = stage(ask(&long, Some(grant), false), &at);
        assert_eq!(got, (Stage::Params, UpToCause::Exhausted), "{at}");
    }
    // Enough for the lists and the faces, not for the walk to the tip; the merge's own grant is
    // as large, and is enough.
    for more in [0, 1] {
        let at = format!("{more} past the lists");
        let got = stage(ask(&long, Some(many + faces + more), false), &at);
        assert_eq!(got, (Stage::Select, UpToCause::Exhausted), "{at}");
    }
    let got = stage(ask(&long, None, true), "stopped");
    assert_eq!(got, (Stage::Params, UpToCause::Cancelled));
}
