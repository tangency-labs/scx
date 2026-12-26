// Written for solidcorex. Apache-2.0.
//! Two bores crossing at a lean, their blend running past the face they come out of (row
//! `PF7084`, the case lab's `crossed_bores`, a user's report). The cube and bores are
//! `crossed_bores`'s, the second bore tipped from y toward z.
//!
//! With `T` half the lean and equal bores of radius `R`, the edge between them rises to
//! `R cot T` and the rolling ball's contact on the upright bore to `(R + r) cot T` (an equal
//! chamfer's of `d`, to `R cot T + d`). Where the cube's top at 10 lies between the two, the
//! blend takes the neck left between the bores under the top face, and the same at the
//! bottom. scx refused that band, with smaller second bores too.
//!
//! The equal bores' reference uses neither kernel: in a slice `x = const` the bores' walls are
//! lines and the blend's section is the slice of the ball's envelope (or a chamfer's chord, a
//! triangle, as both contacts of a ball lie in one slice), clipped to the cube's square
//! ([`reference`]). For smaller second bores, the pin's volumes where it builds.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, InsertError, PlanError, RollWhy, Size, TraceError, blend_with,
};
use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, RegionId};
use scx_check::{Scope, Undecided};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_ssi::SsiError;
use scx_surface::Surface;
use scx_surface::blend::{Section, StationError};

const R: f64 = 6.0;
const HALF: f64 = 10.0;

fn in_mode<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

fn cylinder(o: [f64; 3], z: [f64; 3], r: f64, h: f64) -> Brep {
    let mm = Length::from_mm;
    in_mode(Proofs::Sample, |cx| {
        scx_make::cylinder(&frame(o, z, [1.0, 0.0, 0.0]), mm(r), mm(h), cx)
    })
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    in_mode(Proofs::Sample, |cx| boolean(a, b, how, cx))
        .unwrap()
        .body
}

/// The cube less both bores, the second of radius `rb` leaning `lean` degrees from z.
fn bored(rb: f64, lean: f64) -> Brep {
    bored_turned(rb, lean, 0.0)
}

/// [`bored`] with the leaning bore's seam turned `turn` degrees about its axis.
fn bored_turned(rb: f64, lean: f64, turn: f64) -> Brep {
    let mm = Length::from_mm;
    let cube = in_mode(Proofs::Sample, |cx| {
        scx_make::block(
            &frame([-HALF; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            [mm(2.0 * HALF); 3],
            cx,
        )
    })
    .unwrap()
    .body;
    let (s, c) = (fmath::sin(lean.to_radians()), fmath::cos(lean.to_radians()));
    let a = cylinder([0.0, 0.0, -11.0], [0.0, 0.0, 1.0], R, 22.0);
    let (p, q) = (fmath::cos(turn.to_radians()), fmath::sin(turn.to_radians()));
    let from = frame([0.0, -20.0 * s, -20.0 * c], [0.0, s, c], [p, q * c, -q * s]);
    let b = in_mode(Proofs::Sample, |cx| {
        scx_make::cylinder(&from, mm(rb), mm(40.0), cx)
    })
    .unwrap()
    .body;
    op(&op(&cube, &a, BooleanOp::Subtract), &b, BooleanOp::Subtract)
}

/// The edges between the two bores' walls: `rb` tells the walls apart from any other
/// cylinder's only by their radii, so a part with other round features keeps those over 2.
fn between(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let faces: Vec<_> = e.fins().map(|f| f.face).collect();
            faces.len() == 2
                && faces[0] != faces[1]
                && faces.iter().all(|&f| {
                    matches!(b.face(f).unwrap().surface(), Surface::Cylinder(c) if c.radius().mm() > 2.0)
                })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-10).unwrap();
    volume(
        b,
        rel,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// How far `b`'s volume may move with its faces anywhere within the part's zone.
fn reach(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-6).unwrap();
    let boundary = area(
        b,
        rel,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    b.resolution().zone().mm() * boundary
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Round,
    Chamfer,
}

fn ask(edges: Vec<EdgeId>, kind: Kind, r: f64) -> BlendAsk {
    let r = Length::from_mm(r);
    match kind {
        Kind::Round => BlendAsk {
            edges,
            size: Size::Radius(r),
            section: Section::Circle,
        },
        Kind::Chamfer => BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(r)),
            section: Section::Chord,
        },
    }
}

fn blend(body: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Brep, InsertError> {
    in_mode(proofs, |cx| {
        blend_with(body, asks, &BlendOptions::default(), cx)
    })
    .map(|b| b.done.body)
}

/// Whether `u` is a pair row PF5982 records as undecided under Prove at equal bores'
/// crossings `(±R, 0, 0)`: the intersector's refusal, at a crossing both faces come to, of two
/// blends (which vanish there), or of a blend and a bore's wall it does not stand on.
fn known_pair(b: &Brep, u: &Undecided) -> bool {
    let &Undecided::SsiRefused { a, b: c, cause } = u else {
        return false;
    };
    let (SsiError::Unresolved { at, .. } | SsiError::Singular { at, .. }) = cause else {
        return false;
    };
    let face = |f| b.face(f).unwrap();
    let blend = |f| matches!(face(f).surface(), Surface::Procedural(_));
    let wall = |f| matches!(face(f).surface(), Surface::Cylinder(_));
    let edges = |f| -> Vec<EdgeId> { face(f).uses().map(|u| u.edge().id()).collect() };
    let apart = || !edges(a).iter().any(|e| edges(c).contains(e));
    let pair = match (blend(a), blend(c)) {
        (true, true) => true,
        (true, false) => wall(c) && apart(),
        (false, true) => wall(a) && apart(),
        (false, false) => false,
    };
    let comes_to = |f, p: Point3| {
        face(f).uses().any(|u| {
            [u.edge().start(), u.edge().end()]
                .iter()
                .any(|v| v.point().distance(p) < 1e-4)
        })
    };
    pair && [R, -R].iter().any(|&x| {
        let p = Point3::new(x, 0.0, 0.0);
        at.distance(p) < 0.05 && comes_to(a, p) && comes_to(c, p)
    })
}

/// Full finds nothing and leaves nothing undecided, under Prove but the pairs of
/// [`known_pair`].
fn sound(b: &Brep, proofs: Proofs, what: &str) {
    sound_but(b, proofs, what, |_| false);
}

/// [`sound`], and what `open` names may be left undecided too.
fn sound_but(b: &Brep, proofs: Proofs, what: &str, open: impl Fn(&Undecided) -> bool) {
    let report = in_mode(proofs, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{what}: {report:?}");
    let new: Vec<&Undecided> = report
        .undecided
        .iter()
        .filter(|u| proofs == Proofs::Sample || !known_pair(b, u))
        .filter(|u| !open(u))
        .collect();
    assert!(new.is_empty(), "{what}: {new:?}");
    if proofs == Proofs::Sample {
        assert_eq!(report.class, scx_check::Class::Solid, "{what}");
    }
}

fn class(b: &Brep, p: [f64; 3]) -> PointClass {
    classify_point(
        b,
        Point3::new(p[0], p[1], p[2]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// Whether the neck is gone at both ends: the middle of the land between the bores, on the
/// top face and (the part being its own image through the origin) on the bottom one.
fn neck_gone(rb: f64, lean: f64, b: &Brep) -> bool {
    let t = lean.to_radians();
    // the second bore's highest line at z = 10
    let y = (HALF * fmath::sin(t) - rb) / fmath::cos(t);
    let mid = 0.5 * (R + y);
    let out = PointClass::In(RegionId::OUTSIDE);
    [1.0, -1.0].map(|s| class(b, [0.0, s * mid, s * (HALF - 1e-3)])) == [out, out]
}

// the reference

type P2 = [f64; 2];

/// `poly` kept where `n · p <= HALF`.
fn cut(poly: &[P2], n: P2) -> Vec<P2> {
    let side = |p: P2| p[0] * n[0] + p[1] * n[1] - HALF;
    let mut out = Vec::with_capacity(poly.len() + 2);
    for (i, &p) in poly.iter().enumerate() {
        let q = poly[(i + 1) % poly.len()];
        let (a, b) = (side(p), side(q));
        if a <= 0.0 {
            out.push(p);
        }
        if (a <= 0.0) != (b <= 0.0) {
            let t = a / (a - b);
            out.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]);
        }
    }
    out
}

/// The area of `poly` within the cube's square.
fn in_square(poly: Vec<P2>) -> f64 {
    let p = [[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]]
        .iter()
        .fold(poly, |p, &n| cut(&p, n));
    let twice: f64 = (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            a[0] * b[1] - b[0] * a[1]
        })
        .sum();
    0.5 * twice.abs()
}

/// The point of the round's section in the slice `x`, a share `t` of the way round the ball
/// from its contact on the upright bore. In the slice of the unit bores the walls meet at
/// `e`; `m` are their normals there. The ball's centre is `C (cos f, e sin f)`, `C = R + r`,
/// and its contacts lie along `(cos f, m sin f)`.
fn on_section(x: f64, r: f64, e: P2, m: [P2; 2], t: f64) -> P2 {
    let c = R + r;
    let at = |f: f64| {
        let (sf, cf) = (fmath::sin(f), fmath::cos(f));
        let [a, b] = m.map(|m| [cf, sf * m[0], sf * m[1]]);
        let dot = (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]).clamp(-1.0, 1.0);
        let w = fmath::acos(dot);
        let (wa, wb) = if w < 1e-9 {
            (1.0 - t, t)
        } else {
            let s = fmath::sin(w);
            (fmath::sin((1.0 - t) * w) / s, fmath::sin(t * w) / s)
        };
        let n = |k: usize| wa * a[k] + wb * b[k];
        [
            c * cf - r * n(0),
            c * sf * e[0] - r * n(1),
            c * sf * e[1] - r * n(2),
        ]
    };
    let (mut lo, mut hi) = (0.0, PI);
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if at(mid)[0] > x { lo = mid } else { hi = mid }
    }
    let p = at(0.5 * (lo + hi));
    [p[1], p[2]]
}

/// Where the chamfer of `d` stands at the station `t` of an edge between the bores, `half` the
/// angle from either axis to the edge's plane: the foot's `x`, its height in that plane, and its
/// distance off it. The edge is `(R cos t, R sin t / sin half)`. In the plane square to it a foot
/// stands the arc length `d` along its wall, or on the wall's ruling at `x = +-R` where that is
/// nearer: past it the chord would run inside the wall.
fn held_foot(half: f64, d: f64, t: f64) -> [f64; 3] {
    let (sh, ch) = (fmath::sin(half), fmath::cos(half));
    let (st, ct) = (fmath::sin(t), fmath::cos(t));
    let (cx, cm) = (R * ct, R * st / sh);
    let len = fmath::hypot(R * ct / sh, R * st);
    let (wx, wm) = (R * ct / sh / len, R * st / len);
    // the wall: (cx + v wx)^2 + ((cm + v wm) sh - u ch)^2 = R^2, v(0) = 0
    let out = |u: f64| {
        let y = cm * sh - u * ch;
        let (a, b) = (wx * wx + wm * wm * sh * sh, cx * wx + y * wm * sh);
        let c = cx * cx + y * y - R * R;
        (-b + (b * b - a * c).max(0.0).sqrt()) / a
    };
    let slope = |u: f64| {
        let v = out(u);
        let (x, y) = (cx + v * wx, (cm + v * wm) * sh - u * ch);
        y * ch / (x * wx + y * wm * sh)
    };
    let length = |u: f64| {
        let n = 40;
        let h = u / f64::from(n);
        let speed = |i: i32| fmath::hypot(1.0, slope(f64::from(i) * h));
        let sum: f64 = (1..n)
            .map(|i| if i % 2 == 0 { 2.0 } else { 4.0 } * speed(i))
            .sum();
        h / 3.0 * (speed(0) + sum + speed(n))
    };
    let ruling = if wx > 1e-9 {
        (cm + (R - cx) / wx * wm) * sh / ch
    } else {
        f64::INFINITY
    };
    let (mut lo, mut hi) = (0.0, d.min(ruling));
    if ruling >= d || length(ruling) > d {
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            if length(mid) < d { lo = mid } else { hi = mid }
        }
    } else {
        lo = hi;
    }
    let u = 0.5 * (lo + hi);
    let v = out(u);
    [cx + v * wx, cm + v * wm, u]
}

/// What the chamfer of `d` takes off along the edge whose plane stands `turn + lean / 2` degrees
/// from z: a chord lies in one slice `x`, so there it cuts a triangle off the wedge, clipped to
/// the cube's square. By `n` steps over a quarter of the edge; the rest are its images.
fn chamfered(lean: f64, turn: f64, d: f64, n: u32) -> f64 {
    let bearing = (turn + 0.5 * lean).to_radians();
    // the angle either axis makes with the edge's plane, the wedge's half
    let half = if turn == 0.0 { bearing } else { PI - bearing };
    let (up, side) = (
        [fmath::sin(bearing), fmath::cos(bearing)],
        [fmath::cos(bearing), -fmath::sin(bearing)],
    );
    // where the whole distance starts to fit
    let (mut lo, mut hi) = (1e-6, FRAC_PI_2);
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if held_foot(half, d, mid)[0] >= R - 1e-12 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let slice = |t: f64| {
        let [x, m, u] = held_foot(half, d, t);
        let corner = (R * R - x * x).max(0.0).sqrt() / fmath::sin(half);
        let at = |m: f64, u: f64| [m * up[0] + u * side[0], m * up[1] + u * side[1]];
        (x, in_square(vec![at(corner, 0.0), at(m, u), at(m, -u)]))
    };
    let at: Vec<(f64, f64)> = (0..=n)
        .map(|i| slice(hi + (FRAC_PI_2 - hi) * f64::from(i) / f64::from(n)))
        .collect();
    let quarter: f64 = at
        .windows(2)
        .map(|w| 0.5 * (w[0].1 + w[1].1) * (w[0].0 - w[1].0))
        .sum();
    4.0 * quarter
}

/// The equal bores at `lean` blended by `r` (0: not at all), by `n` slices (the midpoint rule
/// in `x = R cos p`) and `n` chords across a round's section.
fn sliced(lean: f64, kind: Kind, r: f64, n: u32) -> f64 {
    if kind == Kind::Chamfer {
        let taken: f64 = [0.0, 90.0]
            .map(|turn| chamfered(lean, turn, r, 4 * n))
            .iter()
            .sum();
        return sliced(lean, Kind::Round, 0.0, n) - taken;
    }
    let (s, c) = (fmath::sin(lean.to_radians()), fmath::cos(lean.to_radians()));
    // two of the four wedges; the others are their images through the origin
    let wedges = [
        ([1.0, (1.0 + c) / s], [[1.0, 0.0], [-c, s]], 1.0),
        ([1.0, (c - 1.0) / s], [[1.0, 0.0], [c, -s]], -1.0),
    ];
    let h = FRAC_PI_2 / f64::from(n);
    let half: f64 = (0..n)
        .map(|i| {
            let p = (f64::from(i) + 0.5) * h;
            let (x, a) = (R * fmath::cos(p), R * fmath::sin(p));
            let kept: f64 = wedges
                .iter()
                .map(|&(e, m, up)| {
                    let corner = [a * e[0], a * e[1]];
                    // `k` along the upright wall and `l` along the leaning one
                    let at = |k: f64, l: f64| [corner[0] + l * s, corner[1] + k * up + l * c];
                    let far = 60.0;
                    let whole = in_square(vec![corner, at(far, 0.0), at(far, far), at(0.0, far)]);
                    let taken = if r == 0.0 {
                        0.0
                    } else {
                        let round = (0..=n).map(|j| {
                            // closer together toward the contacts
                            let t = 0.5 * (1.0 - fmath::cos(PI * f64::from(j) / f64::from(n)));
                            on_section(x, r, e, m, t)
                        });
                        in_square(core::iter::once(corner).chain(round).collect())
                    };
                    whole - taken
                })
                .sum();
            2.0 * kept * a * h
        })
        .sum();
    2.0 * (half + (HALF - R) * 4.0 * HALF * HALF)
}

/// [`sliced`] with its error's leading term (as `1 / n²`) taken out, and as its room how far
/// that moves when the slices are halved.
fn reference(lean: f64, kind: Kind, r: f64) -> (f64, f64) {
    let [a, b, c] = [75, 150, 300].map(|n| sliced(lean, kind, r, n));
    let (coarse, fine) = (b + (b - a) / 3.0, c + (c - b) / 3.0);
    (fine, (fine - coarse).abs())
}

/// The slices give the closed form of the unblended part and PF5982's flux quadrature of the
/// rounded one at lean 90, and for the held chamfers the same loss integrated over the sections
/// square to the edges in place of the slices (row `PF8082`; to 1e-5, no kernel).
#[test]
fn the_reference_holds() {
    let near = |(got, room): (f64, f64), want: f64| {
        assert!(
            (got - want).abs() <= room.max(1e-6),
            "{got} within {room}, not {want}"
        );
        assert!(room < 1e-3, "{room}");
    };
    let bare = 9152.0 - 1440.0 * PI;
    near(reference(90.0, Kind::Round, 0.0), bare);
    near(reference(90.0, Kind::Round, 0.5), 4_626.491_997_435);
    near(reference(90.0, Kind::Round, 1.0), 4_621.679_709_647);
    let held = |lean: f64, d: f64, want: f64| {
        let (got, room) = reference(lean, Kind::Chamfer, d);
        assert!(
            (got - want).abs() <= 1e-4 && room < 1e-4,
            "{lean} {d}: {got} within {room}, not {want}"
        );
    };
    held(90.0, 1.0, 4_596.729_36);
    held(63.5, 1.5, 4_461.653_70);
}

/// The equal bores at `lean` blended: sound, 16 faces with the neck gone at both ends, and the
/// reference's volume within the body's own reach.
fn takes_the_neck(lean: f64, kind: Kind, r: f64, proofs: Proofs) {
    let what = format!("lean {lean} {kind:?} {r} {proofs:?}");
    let body = bored(R, lean);
    let b = blend(&body, &[ask(between(&body), kind, r)], proofs)
        .unwrap_or_else(|e| panic!("{what}: {e}"));
    sound(&b, proofs, &what);
    let (want, slack) = reference(lean, kind, r);
    let (got, room) = (vol(&b), reach(&b) + slack);
    assert!(
        (got - want).abs() <= room,
        "{what}: {got}, not {want} within {room}"
    );
    assert!(!neck_gone(R, lean, &body), "{what}: no neck to take");
    assert!(neck_gone(R, lean, &b), "{what}: the neck stands");
}

/// The user's case.
#[test]
fn the_reported_round_builds() {
    takes_the_neck(63.5, Kind::Round, 1.5, Proofs::Sample);
}

#[test]
fn the_reported_round_builds_proved() {
    takes_the_neck(63.5, Kind::Round, 1.5, Proofs::Prove);
}

/// The same round picked on edges cut in two, a third along each: the filled part's edges are
/// joined again there (row `PF8082`) and it is the uncut pick's body. So with a smaller second
/// bore, whose edges are rings.
#[test]
fn a_round_picked_on_cut_edges_takes_the_neck_the_same() {
    for (rb, r) in [(R, 1.5), (5.9, 1.5)] {
        let whole = bored(rb, 63.5);
        let mut draft = whole.edit();
        for e in between(&whole) {
            let EdgeShape::Curve { interval, .. } = whole.edge(e).unwrap().shape() else {
                panic!("rb {rb}: an edge between the bores is a curve");
            };
            let t = interval.min() + interval.length() / 3.0;
            draft.split_edge(e, t).unwrap();
        }
        let body = draft.finish(&Document::default()).unwrap().0;
        let picks = between(&body);
        assert_eq!(picks.len(), 2 * between(&whole).len(), "rb {rb}");
        let round = |b: &Brep| {
            let b = blend(b, &[ask(between(b), Kind::Round, r)], Proofs::Sample)
                .unwrap_or_else(|e| panic!("rb {rb}: {e:?}"));
            sound(&b, Proofs::Sample, &format!("rb {rb}"));
            assert!(neck_gone(rb, 63.5, &b), "rb {rb}: the neck stands");
            b
        };
        let (cut, uncut) = (round(&body), round(&whole));
        let (got, want) = (vol(&cut), vol(&uncut));
        let room = reach(&cut) + reach(&uncut);
        assert!((got - want).abs() <= room, "rb {rb}: {got}, uncut {want}");
        if rb == R {
            let (want, slack) = reference(63.5, Kind::Round, r);
            assert!(
                (got - want).abs() <= reach(&cut) + slack,
                "{got}, not {want}"
            );
        }
    }
}

/// The body row PF5982 built, square bores and no face passed: what Prove leaves undecided on
/// it is what it may leave on the ones here ([`known_pair`]).
#[test]
fn the_square_bores_leave_the_same_pairs() {
    let body = bored(R, 90.0);
    let b = blend(
        &body,
        &[ask(between(&body), Kind::Round, 1.5)],
        Proofs::Prove,
    )
    .unwrap();
    sound(&b, Proofs::Prove, "lean 90");
}

/// The same bores chamfered 1.5, the two edges together (row `PF8082`, a user's report). Where the
/// bores touch, each chamfer narrows to the chord touching both walls, its feet on their rulings
/// there, so two chamfers share a ruling and meet in one edge along it. Before row `PF1992` the
/// chamfer's distance fell with the walls' angle (1.5 at the middle, 0.392 at 30 degrees from the
/// touch, none at it) and the part came out 35 mm^3 too large.
#[test]
fn the_reported_chamfer_builds() {
    takes_the_neck(63.5, Kind::Chamfer, 1.5, Proofs::Sample);
}

#[test]
fn the_reported_chamfer_builds_proved() {
    takes_the_neck(63.5, Kind::Chamfer, 1.5, Proofs::Prove);
}

/// The equal bores at `lean` chamfered `d`: sound and of the reference's volume.
fn chamfers_meet(body: &Brep, lean: f64, d: f64, proofs: Proofs) {
    let what = format!("lean {lean} chamfer {d} {proofs:?}");
    let b = blend(body, &[ask(between(body), Kind::Chamfer, d)], proofs)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    sound(&b, proofs, &what);
    let (want, slack) = reference(lean, Kind::Chamfer, d);
    let (got, room) = (vol(&b), reach(&b) + slack);
    assert!(
        (got - want).abs() <= room,
        "{what}: {got}, not {want} within {room}"
    );
}

/// Square bores and a lean with room under the top, where no face is passed.
#[test]
fn chamfers_meet_along_the_walls_where_the_bores_touch() {
    for (lean, d) in [(90.0, 0.5), (90.0, 1.0), (90.0, 2.0), (75.0, 1.5)] {
        chamfers_meet(&bored(R, lean), lean, d, Proofs::Sample);
    }
}

/// At lean 60 the edges run out through the top and bottom, and the two chamfers stop on their
/// ruling far apart (0.398 and 0.229 from the touch at 0.2).
#[test]
fn chamfers_meet_where_their_edges_leave_the_part() {
    for d in [0.2, 1.5] {
        chamfers_meet(&bored(R, 60.0), 60.0, d, Proofs::Sample);
    }
}

#[test]
fn chamfers_meet_along_the_walls_proved() {
    chamfers_meet(&bored(R, 90.0), 90.0, 1.0, Proofs::Prove);
}

/// The bores at `lean` with the leaning one of radius `rb` and its axis `dx` off along x, the whole
/// turned 0.7 about a skew axis and moved where `placed`.
fn bored_off(rb: f64, lean: f64, dx: f64, placed: bool) -> Brep {
    let mm = Length::from_mm;
    let axis = Vec3::new(0.36, 0.48, 0.8);
    let way = |p: [f64; 3]| {
        let v = Vec3::new(p[0], p[1], p[2]);
        if !placed {
            return v;
        }
        let (s, c) = (fmath::sin(0.7), fmath::cos(0.7));
        v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1.0 - c))
    };
    let shift = if placed {
        Vec3::new(13.1, -7.3, 21.7)
    } else {
        Vec3::new(0.0, 0.0, 0.0)
    };
    let from = |o: [f64; 3], z: [f64; 3]| {
        let o = way(o) + shift;
        Frame::new(Point3::new(o.x, o.y, o.z), way(z), way([1.0, 0.0, 0.0])).unwrap()
    };
    let (s, c) = (fmath::sin(lean.to_radians()), fmath::cos(lean.to_radians()));
    let up = [0.0, 0.0, 1.0];
    let [a, b] = [
        ([0.0, 0.0, -11.0], up, R, 22.0),
        ([dx, -20.0 * s, -20.0 * c], [0.0, s, c], rb, 40.0),
    ]
    .map(|(o, z, r, h)| {
        in_mode(Proofs::Sample, |cx| {
            scx_make::cylinder(&from(o, z), mm(r), mm(h), cx)
        })
        .unwrap()
        .body
    });
    let cube = in_mode(Proofs::Sample, |cx| {
        scx_make::block(&from([-HALF; 3], up), [mm(2.0 * HALF); 3], cx)
    })
    .unwrap()
    .body;
    op(&op(&cube, &a, BooleanOp::Subtract), &b, BooleanOp::Subtract)
}

/// Turned and moved, so that nothing at the touch is exact: the same bodies.
#[test]
fn chamfers_meet_on_a_turned_and_moved_part() {
    for (lean, d) in [(90.0, 1.0), (63.5, 1.5)] {
        chamfers_meet(&bored_off(R, lean, 0.0, true), lean, d, Proofs::Sample);
    }
}

/// The touch opened or closed by up to a few resolutions (a sliver of wall left between the bores,
/// or bores that just cross): the chamfers take off what they do at the touch, or the trace refuses
/// the edges; never another body.
#[test]
fn a_touch_off_by_a_few_resolutions_builds_right_or_refuses() {
    let (whole, _) = reference(90.0, Kind::Chamfer, 0.0);
    let (left, slack) = reference(90.0, Kind::Chamfer, 1.0);
    for (rb, dx) in [
        (R - 1e-6, 0.0),
        (R - 2e-5, 0.0),
        (R - 5e-5, 0.0),
        (R + 2e-5, 0.0),
        (R + 5e-5, 0.0),
        (R, 1e-6),
        (R, 2e-5),
        (R, 5e-5),
    ] {
        let what = format!("rb {rb} dx {dx}");
        let body = bored_off(rb, 90.0, dx, false);
        match blend(
            &body,
            &[ask(between(&body), Kind::Chamfer, 1.0)],
            Proofs::Sample,
        ) {
            Ok(b) => {
                sound(&b, Proofs::Sample, &what);
                let (got, want) = (vol(&body) - vol(&b), whole - left);
                let room = reach(&body) + reach(&b) + slack;
                assert!((got - want).abs() <= room, "{what}: off {got}, not {want}");
            }
            Err(e) => assert!(matches!(e, InsertError::Plan(_)), "{what}: {e:?}"),
        }
    }
}

/// The same walls written as NURBS surfaces, geometry promotion off: a net has no ruling to
/// read, so the trace refuses a station beside the touch by name, its root not proved. The edges run from
/// touch to touch, at the odd quarter turns; the chamfer is refused within its own width of one, not at
/// the middle of an edge, where the walls stand square and its section reads (row PF8946).
#[test]
fn equal_bores_written_as_nets_are_refused_at_the_touch() {
    let body = bored(R, 90.0);
    let edges = between(&body);
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let got = blend_nets(&twin, &edges, (Kind::Chamfer, 1.0), Proofs::Sample, false);
    let Err(e) = got else {
        panic!("built: hold it to the reference");
    };
    let InsertError::Plan(PlanError::Trace {
        cause:
            TraceError::Station {
                cause: StationError::Undecided { t, .. },
                ..
            },
        ..
    }) = e
    else {
        panic!("{e:?}");
    };
    let turns = (t - FRAC_PI_2) / PI;
    let off = (turns - turns.round()).abs() * PI * R;
    assert!(off < 1.0, "{off} from the touch: {e:?}");
}

/// Other leans across the band.
#[test]
fn rounds_across_the_band_build() {
    for (lean, r) in [(62.0, 1.5), (65.0, 1.5)] {
        takes_the_neck(lean, Kind::Round, r, Proofs::Sample);
    }
}

/// Either side of the size whose contact just reaches the top face (lean 70: 10 tan 35° - 6 =
/// 1.0021), and at it to the last place: the right volume, or refused, never another body.
/// Within the contact's bound of the face (some 3e-13) the plan reads no overflow and its body was
/// one side's or the other's by rounding, some pinched at a vertex (row `PF6126`): refused, and
/// not at 1e-6 short of it.
#[test]
fn a_contact_level_with_the_face_builds_right_or_refuses() {
    let lean = 70.0_f64;
    let level = HALF * fmath::tan((lean / 2.0).to_radians()) - R;
    let body = bored(R, lean);
    for r in [
        level - 1e-2,
        level - 1e-4,
        level - 1e-6,
        level - 1e-13,
        level - 1e-14,
        level,
        level + 1e-14,
        level + 1e-4,
        level + 1e-2,
    ] {
        match blend(
            &body,
            &[ask(between(&body), Kind::Round, r)],
            Proofs::Sample,
        ) {
            Ok(b) => {
                assert!(
                    (r - level).abs() > 5e-13,
                    "r {r}: built in the undecided band"
                );
                sound(&b, Proofs::Sample, &format!("r {r}"));
                let (want, slack) = reference(lean, Kind::Round, r);
                let (got, room) = (vol(&b), reach(&b) + slack);
                assert!((got - want).abs() <= room, "r {r}: {got}, not {want}");
            }
            Err(e) => {
                assert!((r - level).abs() < 1e-3, "r {r}: {e}");
                let why = matches!(
                    e,
                    InsertError::Unrolled {
                        why: RollWhy::Level { .. },
                        ..
                    }
                );
                assert!(why, "r {r}: {e:?}");
            }
        }
    }
}

/// Smaller second bores, where the four rounds are two rings: one contact past the face (the
/// pin builds these) and both.
#[test]
fn smaller_bores_build() {
    for (rb, r, pin) in [
        (5.9, 0.5, Some(4_567.569_713_799)),
        (5.5, 1.0, Some(4_734.450_041_302)),
        (5.9, 1.0, None),
        (5.9, 1.5, None),
        (5.99, 1.5, None),
    ] {
        let what = format!("rb {rb} r {r}");
        let body = bored(rb, 63.5);
        let b = blend(
            &body,
            &[ask(between(&body), Kind::Round, r)],
            Proofs::Sample,
        )
        .unwrap_or_else(|e| panic!("{what}: {e}"));
        sound(&b, Proofs::Sample, &what);
        assert_eq!(neck_gone(rb, 63.5, &b), pin.is_none(), "{what}");
        if let Some(pin) = pin {
            let (got, room) = (vol(&b), 2.0 * reach(&b));
            assert!((got - pin).abs() <= room, "{what}: {got}, the pin {pin}");
        }
    }
}

/// `body` rounded (or chamfered) by `r` along `edges` with geometry promotion on or off.
fn blend_nets(
    body: &Brep,
    edges: &[EdgeId],
    (kind, r): (Kind, f64),
    proofs: Proofs,
    promote: bool,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promote);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [ask(edges.to_vec(), kind, r)];
    blend_with(body, &asks, &BlendOptions::default(), &mut cx).map(|b| b.done.body)
}

/// The walls of `edges` written as NURBS surfaces, each once.
fn net_walls(b: &Brep, edges: &[EdgeId]) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = Vec::new();
    for f in edges.iter().flat_map(|&e| {
        b.edge(e)
            .unwrap()
            .fins()
            .map(|f| f.face)
            .collect::<Vec<_>>()
    }) {
        if matches!(b.face(f).unwrap().surface(), Surface::Nurbs(_)) && !out.contains(&f) {
            out.push(f);
        }
    }
    out
}

/// `body` with its faces written as NURBS surfaces and `nets` of the three walls among them:
/// the upright bore's alone, that and the leaning bore's wall whose trim stays within a turn,
/// or all. The others stay cylinders.
fn as_nets(body: &Brep, edges: &[EdgeId], nets: usize) -> Brep {
    let keep: Vec<FaceId> = body
        .faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(c) if Vec3::from(c.frame().z()).z.abs() < 0.999 => {
                let turn = c.radius().mm() * core::f64::consts::TAU;
                let past = f.uv_box().unwrap().x_length() > turn * (1.0 + 1e-6);
                nets == 1 || (nets == 2 && past)
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    let twin = scx_bodyq::nurbs_twin(body, &keep).unwrap().body;
    assert_eq!(net_walls(&twin, edges).len(), nets);
    twin
}

/// Smaller second bores with their faces written as NURBS surfaces give the body the
/// cylinders and planes do, geometry promotion off, and each wall keeps its net (row
/// `PF7262`): `nets` of the three walls ([`as_nets`]). `turn` turns the leaning bore's seam,
/// so its walls' trims run past the one turn their nets hold, or do not (row `PF6060`).
fn nets_give_the_same(rb: f64, turn: f64, how: (Kind, f64), nets: usize, proofs: Proofs) {
    nets_give_the_same_but(rb, turn, how, nets, proofs, |_| false);
}

/// [`nets_give_the_same`], what `open` names left undecided or not; how many faces, edges and
/// vertices the nets' body has.
fn nets_give_the_same_but(
    rb: f64,
    turn: f64,
    how: (Kind, f64),
    nets: usize,
    proofs: Proofs,
    open: impl Fn(&Undecided) -> bool,
) -> [usize; 3] {
    let what = format!("rb {rb} turn {turn} {how:?} {proofs:?}");
    let body = bored_turned(rb, 63.5, turn);
    // the edges keep their ids in the twin
    let edges = between(&body);
    let twin = as_nets(&body, &edges, nets);
    let exact = blend_nets(&body, &edges, how, proofs, false).unwrap();
    let b = blend_nets(&twin, &edges, how, proofs, false).unwrap_or_else(|e| panic!("{what}: {e}"));
    sound_but(&b, proofs, &what, open);
    assert_eq!(
        neck_gone(rb, 63.5, &b),
        neck_gone(rb, 63.5, &exact),
        "{what}"
    );
    let (got, want, room) = (vol(&b), vol(&exact), reach(&b) + reach(&exact));
    assert!((got - want).abs() <= room, "{what}: {got}, exact {want}");
    let planes = |b: &Brep| {
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .count()
    };
    assert_eq!(planes(&b), 0, "{what}: a plane in place of a net");
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The points the pin builds, and the one both rounds of which pass the face.
#[test]
fn smaller_bores_written_as_nets_build() {
    for (rb, r) in [(5.5, 1.0), (5.9, 0.5), (5.9, 1.5)] {
        for nets in [1, 3] {
            nets_give_the_same(rb, 0.0, (Kind::Round, r), nets, Proofs::Sample);
        }
    }
    // the seam where both leaning walls' trims cross it
    nets_give_the_same(5.9, 45.0, (Kind::Round, 1.5), 3, Proofs::Sample);
}

#[test]
fn a_smaller_bore_written_as_nets_builds_proved() {
    nets_give_the_same(5.5, 0.0, (Kind::Round, 1.0), 1, Proofs::Prove);
}

#[test]
fn a_nearly_equal_bore_written_as_nets_builds_proved() {
    nets_give_the_same(5.9, 0.0, (Kind::Round, 0.5), 1, Proofs::Prove);
}

#[test]
fn a_round_that_takes_the_neck_of_nets_builds_proved() {
    nets_give_the_same(5.9, 0.0, (Kind::Round, 1.5), 1, Proofs::Prove);
}

/// The check leaves one pair open at either radius, the two walls themselves, both nets: where they
/// would cross under the round, past both trims, the crossing traced is not certified (an owed proof,
/// row `PF8686`). At 5.5 it may leave a wall's net and the round beside it too: the trim of the edge
/// they share lies 1.06e-5 off it on the net, and the check's proof about that edge's end needs the
/// gap 1.5% under the allowance (row `PF8123`). Nothing else is open, and the two bodies have as many
/// faces, edges and vertices, and the cylinders' volume.
#[test]
fn both_walls_of_an_edge_written_as_nets_build_proved() {
    let how = (Kind::Round, 1.0);
    let [near, proved] = [(5.5, true), (5.500_001, false)].map(|(rb, beside_too)| {
        let body = bored_turned(rb, 63.5, 45.0);
        let edges = between(&body);
        let walls = net_walls(&as_nets(&body, &edges, 2), &edges);
        let [wall, round] = [22, 42].map(FaceId::from_raw);
        nets_give_the_same_but(rb, 45.0, how, 2, Proofs::Prove, |u| match u {
            Undecided::SsiRefused {
                a,
                b,
                cause: SsiError::Uncertified { .. },
            } => a != b && walls.len() == 2 && walls.contains(a) && walls.contains(b),
            Undecided::SsiRefused {
                a,
                b,
                cause: SsiError::Unresolved { .. },
            } => beside_too && [*a, *b] == [wall, round],
            _ => false,
        })
    });
    assert_eq!(near, proved);
}

/// `body`'s blend with `nets` of its walls written as nets, under Prove: the volume is the
/// cylinders' and Full finds nothing. The body and what Full leaves undecided.
fn right_under_prove(nets: usize, how: (Kind, f64)) -> (Brep, Vec<Undecided>) {
    let body = bored_turned(5.5, 63.5, 45.0);
    let edges = between(&body);
    let twin = as_nets(&body, &edges, nets);
    let exact = blend_nets(&body, &edges, how, Proofs::Prove, false).unwrap();
    let b = blend_nets(&twin, &edges, how, Proofs::Prove, false).unwrap();
    let report = in_mode(Proofs::Prove, |cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{how:?}: {report:?}");
    let (got, want, room) = (vol(&b), vol(&exact), reach(&b) + reach(&exact));
    assert!((got - want).abs() <= room, "{how:?}: {got}, exact {want}");
    (b, report.undecided)
}

/// All three walls nets, under Prove: Full leaves pairs of faces undecided (row `PF6973`).
/// Once it decides them these are cases of [`nets_give_the_same`].
#[test]
fn three_walls_written_as_nets_build_under_prove() {
    for how in [(Kind::Round, 1.0), (Kind::Chamfer, 1.0)] {
        right_under_prove(3, how);
    }
}

#[test]
fn a_chamfer_on_a_wall_written_as_a_net_builds_proved() {
    nets_give_the_same(5.5, 0.0, (Kind::Chamfer, 1.0), 1, Proofs::Prove);
}

#[test]
fn a_chamfer_on_two_walls_written_as_nets_builds_proved() {
    nets_give_the_same(5.5, 45.0, (Kind::Chamfer, 1.0), 2, Proofs::Prove);
}

/// A net that stops short of its face's trim. By less than the resolution (2e-8 mm) the part is
/// sound and the blend is the cylinders'. By more it is no part: the kernel closes no body whose
/// edges stand off their face, so no blend is ever asked for one.
#[test]
fn a_trim_past_its_nets_end_builds_right_or_is_no_part() {
    let body = bored(5.5, 63.5);
    let edges = between(&body);
    let how = (Kind::Round, 1.0);
    let twin = as_nets(&body, &edges, 1);
    let [wall] = net_walls(&twin, &edges)[..] else {
        panic!("one wall is a net");
    };
    let Surface::Nurbs(n) = twin.face(wall).unwrap().surface() else {
        panic!("a net");
    };
    let d = n.domain();
    let cut = |short: f64| {
        let at = d.y_min() + (d.y_max() - d.y_min()) * short;
        let (_, rest) = n.split(ParamAxis::V, at).unwrap();
        let mut draft = twin.edit();
        draft.face_mut(wall).unwrap().surface = Surface::Nurbs(rest.into());
        draft.finish(&Document::default()).map(|(b, _)| b)
    };
    for short in [1e-6, 1e-2] {
        assert!(cut(short).is_err(), "{short}");
    }
    let part = cut(1e-9).unwrap();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let plain = blend_nets(&body, &edges, how, proofs, false).unwrap();
        let b = blend_nets(&part, &edges, how, proofs, false).unwrap();
        sound(&b, proofs, "short");
        let (got, want, room) = (vol(&b), vol(&plain), reach(&b) + reach(&plain));
        assert!((got - want).abs() <= room, "{proofs:?}: {got}, {want}");
    }
}

/// The leaning bore's walls are nets too, so both walls of an edge are.
#[test]
fn both_walls_of_an_edge_written_as_nets_build() {
    nets_give_the_same(5.5, 45.0, (Kind::Round, 1.0), 3, Proofs::Sample);
}

#[test]
fn a_chamfer_on_a_wall_written_as_a_net_builds() {
    nets_give_the_same(5.5, 0.0, (Kind::Chamfer, 1.0), 1, Proofs::Sample);
}

#[test]
fn a_chamfer_on_two_walls_written_as_nets_builds() {
    nets_give_the_same(5.5, 45.0, (Kind::Chamfer, 1.0), 3, Proofs::Sample);
}

/// A wall that is no cylinder: the upright bore's net dented where no edge runs, opposite its
/// seam. The blend keeps the dent, so the net is what it was built on: the volume differs
/// from the plain one's by the dent's own.
#[test]
fn a_dented_net_wall_keeps_its_dent() {
    let body = bored(5.5, 63.5);
    let edges = between(&body);
    let twin = as_nets(&body, &edges, 1);
    let [wall] = net_walls(&twin, &edges)[..] else {
        panic!("one wall is a net");
    };
    let Surface::Nurbs(n) = twin.face(wall).unwrap().surface() else {
        panic!("a net");
    };
    // straight along the bore: of degree 3, so that the dent is smooth
    let mut n = n.elevate(ParamAxis::V, 2).unwrap();
    let d = n.domain();
    for (axis, lo, hi, at) in [
        (
            ParamAxis::U,
            d.x_min(),
            d.x_max(),
            vec![0.46, 0.48, 0.52, 0.54],
        ),
        (
            ParamAxis::V,
            d.y_min(),
            d.y_max(),
            vec![0.3, 0.4, 0.45, 0.55, 0.6, 0.7],
        ),
    ] {
        for t in at {
            n = n.insert_knot(axis, lo + (hi - lo) * t, 1).unwrap();
        }
    }
    // the points whose reach in the parameters is clear of every edge
    let inner = |axis: ParamAxis, k: usize, lo: f64, hi: f64| {
        let (p, t) = (n.degree(axis), n.knots(axis));
        t[k] >= lo - 1e-9 && t[k + p + 1] <= hi + 1e-9
    };
    let share = |a: f64, b: f64, t: f64| a + (b - a) * t;
    let (us, vs) = (
        [0.46, 0.54].map(|t| share(d.x_min(), d.x_max(), t)),
        [0.3, 0.7].map(|t| share(d.y_min(), d.y_max(), t)),
    );
    let (rows, cols) = (n.points().nrows(), n.points().ncols());
    let mut moved = 0;
    let points = (0..rows)
        .flat_map(|i| (0..cols).map(move |j| (i, j)))
        .map(|(i, j)| {
            let [x, y, z] = *n.points().get(i, j).unwrap();
            if inner(ParamAxis::U, i, us[0], us[1]) && inner(ParamAxis::V, j, vs[0], vs[1]) {
                moved += 1;
                [0.95 * x, 0.95 * y, z]
            } else {
                [x, y, z]
            }
        })
        .collect();
    assert!(moved > 0, "nothing dented");
    let dented = NurbsSurface::new(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        Net::new(rows, cols, points).unwrap(),
        n.weights().cloned(),
    )
    .unwrap();
    let mut draft = twin.edit();
    draft.face_mut(wall).unwrap().surface = Surface::Nurbs(dented.into());
    let (part, _) = draft.finish(&Document::default()).unwrap();
    let how = (Kind::Round, 1.0);
    let plain = blend_nets(&body, &edges, how, Proofs::Sample, false).unwrap();
    let b = blend_nets(&part, &edges, how, Proofs::Sample, false).unwrap();
    sound(&b, Proofs::Sample, "dented");
    let (got, dent) = (vol(&b) - vol(&plain), vol(&part) - vol(&body));
    let room = reach(&b) + reach(&plain);
    assert!(dent.abs() > 5.0 * room, "a dent of {dent}, {room} to spare");
    assert!((got - dent).abs() <= room, "{got}, the dent {dent}");
}

/// The reported round under `limit` units: its reported work or its error, and what the
/// scratch was charged.
fn under(body: &Brep, limit: u64) -> (Result<u64, InsertError>, u64) {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_budget(limit);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [ask(between(body), Kind::Round, 1.5)];
    // the blend alone: the read after it for cut edges refuses nothing (row PF6853)
    let made = scx_blend::blend_step(body, &asks, &BlendOptions::default(), &mut cx);
    (made.map(|b| b.done.report.work), scratch.charged())
}

/// The route runs on the caller's one budget: the work reported is what was charged, once, a
/// limit with a fiftieth to spare builds the same, and one short of it is exhaustion. (At the
/// work itself the last reading, of the cut body's edges, is exhausted: it gives each question
/// a share of what is left, `past_opening::cusps_healed`.)
#[test]
fn the_route_fits_its_budget() {
    let body = bored(R, 63.5);
    let (made, charged) = under(&body, 10_000_000_000);
    let full = made.unwrap();
    assert_eq!(full, charged);
    assert_eq!(under(&body, full + full / 50).0.unwrap(), full);
    for limit in [full - 1, full * 3 / 4, full / 2] {
        let e = under(&body, limit).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {full}: {e:?}");
    }
}

/// A part the neck alone holds together (the bored cube's quarter over z = 5 and y = 0, two
/// posts beside the bores joined between them) falls in two when the round takes the neck:
/// refused, naming the edge rounded.
#[test]
fn a_neck_that_holds_the_part_is_refused() {
    let mm = Length::from_mm;
    let quarter = in_mode(Proofs::Sample, |cx| {
        let f = frame([-HALF, 0.0, 5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::block(&f, [mm(2.0 * HALF), mm(HALF), mm(5.0)], cx)
    })
    .unwrap()
    .body;
    let body = op(&bored(R, 63.5), &quarter, BooleanOp::Intersect);
    let solids = |b: &Brep| b.regions().filter(|r| r.is_solid()).count();
    assert_eq!(solids(&body), 1);
    let edges = between(&body);
    assert_eq!(edges.len(), 1, "one edge under the neck");
    match blend(
        &body,
        &[ask(edges.clone(), Kind::Round, 1.5)],
        Proofs::Sample,
    ) {
        Err(InsertError::Unrolled {
            why: RollWhy::Loose { edge },
            ..
        }) => assert_eq!(edge, edges[0]),
        other => panic!("{:?}", other.map(|b| solids(&b))),
    }
}

/// The picks in the other order, and one ask per edge, give the same body.
#[test]
fn the_order_of_the_picks_changes_nothing() {
    let body = bored(R, 63.5);
    let edges = between(&body);
    let want = blend(
        &body,
        &[ask(edges.clone(), Kind::Round, 1.5)],
        Proofs::Sample,
    )
    .unwrap();
    let back: Vec<EdgeId> = edges.iter().rev().copied().collect();
    let each: Vec<BlendAsk> = back
        .iter()
        .map(|&e| ask(vec![e], Kind::Round, 1.5))
        .collect();
    for asks in [vec![ask(back, Kind::Round, 1.5)], each] {
        let got = blend(&body, &asks, Proofs::Sample).unwrap();
        assert_eq!(got.faces().len(), want.faces().len());
        assert!((vol(&got) - vol(&want)).abs() <= 2.0 * reach(&want));
    }
}

/// A boss on the top face away from the neck is kept whole; one standing where the blend
/// passes, and a small hole there, are refused, not cut or filled.
#[test]
fn what_stands_on_the_face_is_kept_or_refused() {
    let plain = bored(R, 63.5);
    let blended = blend(
        &plain,
        &[ask(between(&plain), Kind::Round, 1.5)],
        Proofs::Sample,
    )
    .unwrap();
    let boss = |x: f64, y: f64| cylinder([x, y, HALF - 1.0], [0.0, 0.0, 1.0], 1.0, 4.0);
    let away = op(&plain, &boss(-8.0, -8.0), BooleanOp::Union);
    let b = blend(
        &away,
        &[ask(between(&away), Kind::Round, 1.5)],
        Proofs::Sample,
    )
    .unwrap();
    sound(&b, Proofs::Sample, "boss away");
    let want = vol(&blended) + 3.0 * PI;
    assert!(
        (vol(&b) - want).abs() <= 2.0 * reach(&b),
        "{} not {want}",
        vol(&b)
    );
    let on = op(&plain, &boss(3.5, 7.0), BooleanOp::Union);
    let hole = op(
        &plain,
        &cylinder([3.5, 7.5, HALF - 1.0], [0.0, 0.0, 1.0], 0.5, 4.0),
        BooleanOp::Subtract,
    );
    for (what, body) in [("boss", on), ("hole", hole)] {
        let r = blend(
            &body,
            &[ask(between(&body), Kind::Round, 1.5)],
            Proofs::Sample,
        );
        assert!(r.is_err(), "{what} at the neck");
    }
}

/// A block 10 long whose top at 3.2 opens two bores of radius 4 along it, 6 apart, which cross in
/// an edge at `sqrt 7` under the top; with a ledge 0.5 wide on one side where `ledge`. A ball of
/// radius 1 rolled along that edge touches both bores at `4 * 4 / 5 = 3.2`, level with the top all
/// along. The body, that edge and the ledge's outer edge.
fn grooved(ledge: bool) -> (Brep, EdgeId, Option<EdgeId>) {
    let mm = Length::from_mm;
    let bar = |o: [f64; 3], size: [f64; 3]| {
        in_mode(Proofs::Sample, |cx| {
            scx_make::block(
                &frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                size.map(mm),
                cx,
            )
        })
        .unwrap()
        .body
    };
    let mut b = bar([0.0, -10.0, -10.0], [10.0, 20.0, 13.2]);
    if ledge {
        let more = bar([0.0, 10.0, -10.0], [10.0, 0.5, 5.0]);
        b = op(&b, &more, BooleanOp::Union);
    }
    for y in [-3.0, 3.0] {
        let bore = in_mode(Proofs::Sample, |cx| {
            let at = frame([-1.0, y, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
            scx_make::cylinder(&at, mm(4.0), mm(12.0), cx)
        })
        .unwrap()
        .body;
        b = op(&b, &bore, BooleanOp::Subtract);
    }
    let through = |y: f64, z: f64| {
        b.edges()
            .find(|e| {
                let [p, q] = [e.start().point(), e.end().point()];
                (p.x - q.x).abs() > 9.0
                    && [p, q]
                        .iter()
                        .all(|p| (p.y - y).abs() < 1e-6 && (p.z - z).abs() < 1e-6)
            })
            .map(scx_brep::Edge::id)
    };
    let edge = through(0.0, 7.0_f64.sqrt()).unwrap();
    let outer = through(10.5, -5.0);
    (b, edge, outer)
}

fn is_level(r: &Result<Brep, InsertError>) -> bool {
    matches!(
        r,
        Err(InsertError::Unrolled {
            why: RollWhy::Level { .. },
            ..
        })
    )
}

/// Row PF6126 (t2 1231F): a rail level with a face all along its edge rises nowhere between two
/// places of it. 1e-14 short of the level it is refused by name. At the level to the last place
/// and past it the plan may read the rail along the rims themselves: refused by name, or the right
/// body, whose section the lens under the ball's chord closes: 175.80779 square, 10 long. The bores
/// cut the wedge free, so the part is two solids and the walls are not carried on past the top:
/// the body is the crease trim's, and owes in both modes which side of the top the rail is on. At
/// 0.9 it builds and owes nothing of it.
#[test]
fn a_rail_level_with_a_face_all_along_is_refused_or_right() {
    let (b, edge, _) = grooved(false);
    assert_eq!(b.regions().filter(|r| r.is_solid()).count(), 2);
    let build = |r: f64, proofs: Proofs| {
        let asks = [ask(vec![edge], Kind::Round, r)];
        in_mode(proofs, |cx| {
            blend_with(&b, &asks, &BlendOptions::default(), cx)
        })
        .map(|got| {
            let owes = format!("{:?}", got.done.report.warnings).contains("ContactHeightSampled");
            (got.done.body, owes)
        })
    };
    // the block's section less both bores, less the wedge under the top but the ball's lens
    let (at, cusp) = (3.2_f64, 7.0_f64.sqrt());
    let disc = 16.0 * (PI - fmath::acos(0.8)) + at * 2.4;
    let both = 32.0 * fmath::acos(0.75) - 3.0 * 28.0_f64.sqrt();
    let under = |z: f64| {
        3.0 * z - 0.5 * z * (16.0 - z * z).sqrt() - 8.0 * (FRAC_PI_2 - fmath::acos(z / 4.0))
    };
    let wedge = 2.0 * (under(at) - under(cusp));
    let lens = fmath::acos(0.8) - 0.48;
    let want = 10.0 * (264.0 - (2.0 * disc - both) - wedge + lens);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for d in [-1e-14, 0.0, 1e-14] {
            let what = format!("{proofs:?} {d:e}");
            let (got, owes) = match build(1.0 + d, proofs) {
                Ok(built) if d >= 0.0 => built,
                other => {
                    let refused = other.map(|(b, _)| b);
                    assert!(is_level(&refused), "{what}: {:?}", refused.err());
                    continue;
                }
            };
            assert!(owes, "{what}");
            sound(&got, proofs, &what);
            let v = vol(&got);
            assert!((v - want).abs() <= reach(&got), "{what}: {v}, not {want}");
        }
        let (got, owes) = build(0.9, proofs).unwrap();
        assert!(!owes, "{proofs:?} 0.9");
        sound(&got, proofs, "0.9");
    }
}

/// Row PF6126 (t2 1231F): another chain's overflow does not hide it: the same edge asked with the
/// edge of a ledge narrower than its round.
#[test]
fn an_overflow_elsewhere_does_not_hide_a_level_contact() {
    let (b, edge, outer) = grooved(true);
    let one = |e, r| ask(vec![e], Kind::Round, r);
    let (outer, short) = (outer.unwrap(), 1.0 - 1e-14);
    for asks in [
        [one(edge, short), one(outer, 1.0)],
        [one(outer, 1.0), one(edge, short)],
    ] {
        let got = blend(&b, &asks, Proofs::Sample);
        assert!(is_level(&got), "{:?}", got.err());
    }
}
