// Written for solidcorex. Apache-2.0.
//! Row `PF12574`: the draft of a wall stored as a net, read from the net as it is. The wall is asked for
//! nothing but that the pull lies in it: its degrees, where its control points stand and which way its
//! directions run say nothing of the wall.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use crate::common::{class, doc, mm, plain, with_cx};
use scx_algo::bernstein::Bernstein2;
use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, FaceId};
use scx_check::{Class, Scope};
use scx_local::{
    DraftAngle, DraftRefusal, Drafted, LocalError, LocalRefusal, draft_faces, draft_picks,
};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

const TAN20: f64 = 0.363_970_234_266_202_36;
const ANGLE: f64 = PI / 9.0;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The draft of `faces` by 20 degrees along +Z about the plane `z = at`.
fn draft(
    b: &Brep,
    faces: &[FaceId],
    at: f64,
    angle: f64,
    proofs: Proofs,
) -> Result<Done<Drafted>, LocalError> {
    let (doc, settings) = (doc(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let neutral = Plane::new(Frame::new(Point3::new(0.0, 0.0, at), Vec3::Z, Vec3::X).unwrap());
    let angle = DraftAngle::FromPull(angle);
    draft_faces(b, faces, &neutral, UnitVec3::Z, angle, &mut cx)
}

/// `outline` extruded `h` up from z = 0, and its sides.
fn raised(outline: Vec<Segment>, h: f64) -> (Brep, Vec<FaceId>) {
    let region = Region::new(outline, vec![], doc().resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(h));
    let m = with_cx(|cx| scx_make::extrude(&region, &plain(), span, cx).unwrap());
    (m.body, m.faces.walls[0].clone())
}

const CORNERS: [[f64; 2]; 4] = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];

/// The block 10 x 10, `h` high; its side `i` goes from corner `i` to the next.
fn block(h: f64) -> (Brep, Vec<FaceId>) {
    let p = |i: usize| Point2::new(CORNERS[i % 4][0], CORNERS[i % 4][1]);
    raised((0..4).map(|i| Segment::line(p(i), p(i + 1))).collect(), h)
}

/// `b` with the face `f` on `net`, which holds it.
fn onto(b: &Brep, f: FaceId, net: NurbsSurface<3>) -> Brep {
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), doc());
    let mut d = b.edit();
    d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    d.write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
        .unwrap();
    let made = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    assert_eq!(class(&made), Class::Solid);
    made
}

/// Clamped knots of `degree` over `n` points, evenly spaced.
fn knots(degree: usize, n: usize) -> KnotVector {
    let spans = n - degree;
    let mut k = vec![0.0; degree];
    k.extend((0..=spans).map(|i| i as f64));
    k.extend(vec![spans as f64; degree]);
    KnotVector::new(degree, k).unwrap()
}

/// The flat net of the wall over side `i` of the block, `h` high: `at(j, k)` the place of a control point
/// along the side and up it, each from 0 to 1 over the wall, and its weight.
fn flat(
    i: usize,
    h: f64,
    [m, n]: [usize; 2],
    degrees: [usize; 2],
    at: impl Fn(usize, usize) -> [f64; 3],
) -> NurbsSurface<3> {
    let (a, b) = (CORNERS[i], CORNERS[(i + 1) % 4]);
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for j in 0..m {
        for k in 0..n {
            let [s, t, w] = at(j, k);
            points.push([a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1]), t * h]);
            weights.push(w);
        }
    }
    let rational = weights.iter().any(|w| *w != 1.0);
    NurbsSurface::new(
        knots(degrees[0], m),
        knots(degrees[1], n),
        Net::new(m, n, points).unwrap(),
        rational.then(|| Net::new(m, n, weights).unwrap()),
    )
    .unwrap()
}

/// One way of storing the flat wall over side `i` of the block, `h` high.
type Way = (&'static str, fn(usize, f64) -> NurbsSurface<3>);

fn even(i: usize, h: f64, d: usize) -> NurbsSurface<3> {
    let part = |j: usize| j as f64 / d as f64;
    flat(i, h, [d + 1; 2], [d; 2], |j, k| [part(j), part(k), 1.0])
}

const WAYS: [Way; 12] = [
    ("degree 1", |i, h| even(i, h, 1)),
    ("degree 2", |i, h| even(i, h, 2)),
    ("degree 3", |i, h| even(i, h, 3)),
    ("degree 1 along the side, 3 up it", |i, h| {
        flat(i, h, [2, 4], [1, 3], |j, k| [j as f64, k as f64 / 3.0, 1.0])
    }),
    ("three spans of degree 1", |i, h| {
        let at = [0.0, 0.2, 0.7, 1.0];
        flat(i, h, [4, 4], [1, 1], |j, k| [at[j], at[k], 1.0])
    }),
    ("uneven rows, two spans of degree 3", |i, h| {
        let (s, t) = ([0.0, 0.1, 0.5, 0.95, 1.0], [0.0, 0.4, 0.5, 0.6, 1.0]);
        flat(i, h, [5, 5], [3, 3], |j, k| [s[j], t[k], 1.0])
    }),
    ("weights that are a product", |i, h| {
        let (u, v) = ([1.0, 2.0, 1.0], [1.0, 0.5, 3.0]);
        flat(i, h, [3, 3], [2, 2], |j, k| {
            [j as f64 / 2.0, k as f64 / 2.0, u[j] * v[k]]
        })
    }),
    ("one weight of its own", |i, h| {
        flat(i, h, [3, 3], [2, 2], |j, k| {
            let w = if (j, k) == (1, 1) { 1.5 } else { 1.0 };
            [j as f64 / 2.0, k as f64 / 2.0, w]
        })
    }),
    ("a point moved within the wall", |i, h| {
        flat(i, h, [3, 3], [2, 2], |j, k| match (j, k) {
            (1, 1) => [0.58, 0.41, 1.0],
            _ => [j as f64 / 2.0, k as f64 / 2.0, 1.0],
        })
    }),
    ("the directions exchanged", |i, h| {
        flat(i, h, [3, 4], [2, 3], |j, k| {
            [k as f64 / 3.0, 1.0 - j as f64 / 2.0, 1.0]
        })
    }),
    ("a trapezoid around the wall", |i, h| {
        flat(i, h, [2, 2], [1, 1], |j, k| {
            let s = [[-0.4, -0.1], [1.3, 1.1]];
            [s[j][k], [-0.1, 1.1][k], 1.0]
        })
    }),
    ("a slanted net around the wall", |i, h| {
        flat(i, h, [3, 3], [2, 2], |j, k| {
            let (s, t) = (j as f64 / 2.0, k as f64 / 2.0);
            [-0.5 + 1.6 * s + 0.4 * t, -0.1 + 1.2 * t, 1.0]
        })
    }),
];

/// Holds `b`'s draft of `faces` about `z = at` to the volume `want`, clean, with both proofs, each with the picks
/// in another order, the nets left nets.
fn drafts_to(b: &Brep, faces: &[FaceId], (at, angle): (f64, f64), want: f64, what: &str) {
    let mut turned = faces.to_vec();
    turned.reverse();
    for (proofs, picks) in [(Proofs::Prove, faces), (Proofs::Sample, &turned)] {
        let done = draft(b, picks, at, angle, proofs)
            .unwrap_or_else(|e| panic!("{what}, {proofs:?}: {e:?}"));
        let got = vol(&done.body);
        assert!(
            (got - want).abs() <= 1e-7 * want,
            "{what}, {proofs:?}: {got} != {want}"
        );
        let check = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
        assert!(check.is_clean(), "{what}, {proofs:?}: {:?}", check.list);
        assert_eq!(check.class, Class::Solid, "{what}");
        for f in faces {
            if let (Some(was), Some(is)) = (b.face(*f), done.body.face(*f)) {
                let net = |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
                assert_eq!(net(was), net(is), "{what}");
            }
        }
    }
}

/// By hand: a side leaning in by `t = tan 20` about `at` takes `10 (h^2 / 2 - at h) t`; all four leave the
/// frustum between the squares of side `10 + 2 at t` and `10 - 2 (h - at) t`.
fn drafts_as_flat(ways: &[Way]) {
    let peak = 5.0 / TAN20;
    for (what, net) in ways {
        for (h, at) in [(5.0, 0.0), (peak, 0.0), (5.0, 2.0)] {
            let (b, sides) = block(h);
            let said = format!("{what}, {h} high about {at}");
            let (low, top) = (10.0 + 2.0 * at * TAN20, 10.0 - 2.0 * (h - at) * TAN20);
            let four = h / 3.0 * (low * low + low * top + top * top);
            // that wall alone, and beside three planes
            if h < peak {
                let one = onto(&b, sides[1], net(1, h));
                let want = 100.0 * h - 10.0 * (0.5 * h * h - at * h) * TAN20;
                drafts_to(&one, &[sides[1]], (at, ANGLE), want, &said);
                if at == 0.0 {
                    drafts_to(
                        &one,
                        &sides,
                        (at, ANGLE),
                        four,
                        &format!("{said}, beside planes"),
                    );
                }
            }
            let all = (0..4).fold(b, |b, i| onto(&b, sides[i], net(i, h)));
            drafts_to(
                &all,
                &sides,
                (at, ANGLE),
                four,
                &format!("{said}, all four"),
            );
        }
    }
}

#[test]
fn a_flat_wall_drafts_alike_whatever_its_degrees_and_spans() {
    drafts_as_flat(&WAYS[..6]);
}

#[test]
fn a_flat_wall_drafts_alike_whatever_its_weights_and_lines() {
    drafts_as_flat(&WAYS[6..]);
}

/// Leaning out the walls run on past the creases between them, also where a net is a little larger than
/// its wall already.
#[test]
fn a_flat_wall_leans_out_past_its_net() {
    let slack: Way = ("a net 0.05 larger", |i, h| {
        flat(i, h, [3, 3], [2, 2], |j, k| {
            let on = |j: usize| -0.005 + 1.01 * j as f64 / 2.0;
            [on(j), on(k), 1.0]
        })
    });
    for (what, net) in WAYS.into_iter().chain([slack]) {
        let (b, sides) = block(5.0);
        let all = (0..4).fold(b, |b, i| onto(&b, sides[i], net(i, 5.0)));
        let top = 10.0 + 10.0 * TAN20;
        let want = 5.0 / 3.0 * (100.0 + 10.0 * top + top * top);
        drafts_to(&all, &sides, (0.0, -ANGLE), want, what);
    }
}

/// The block whose side at x = 10 bulges to `x = 10 + 8 s (1 - s)`, `y = 10 s`.
fn bulged(h: f64) -> (Brep, FaceId) {
    let p = Point2::new;
    let bow = Segment::parabola(p(10.0, 0.0), p(14.0, 5.0), p(10.0, 10.0));
    let outline = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        bow,
        Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let (b, sides) = raised(outline, h);
    (b, sides[1])
}

/// The bulged side `h` high as the net of `s = u + bend v u (1 - u)`, the height being `v + rise v (1 - v)`
/// of `h`: with a bend no line of the net stands along the pull.
fn bent(h: f64, bend: f64, rise: f64) -> NurbsSurface<3> {
    let one = Bernstein2::constant(1.0);
    let form = |du, dv, c: Vec<f64>| Bernstein2::new(du, dv, c).unwrap();
    let u = form(1, 0, vec![0.0, 1.0]);
    let v = form(0, 1, vec![0.0, 1.0]);
    let hill = form(2, 0, vec![0.0, 0.5, 0.0]);
    let dale = form(0, 2, vec![0.0, 0.5, 0.0]);
    let s = u.add_scaled(&hill.mul(&v).unwrap(), bend).unwrap();
    let x = one
        .scale(10.0)
        .add_scaled(&s.mul(&one.sub(&s).unwrap()).unwrap(), 8.0)
        .unwrap();
    let z = v.add_scaled(&dale, rise).unwrap().scale(h);
    let (du, dv) = x.degrees();
    let dv = dv.max(2);
    let all = [x, s.scale(10.0), z].map(|c| c.elevate(du, dv).unwrap());
    let points = (0..(du + 1) * (dv + 1))
        .map(|i| [0, 1, 2].map(|k| all[k].coefficients()[i]))
        .collect();
    NurbsSurface::new(
        knots(du, du + 1),
        knots(dv, dv + 1),
        Net::new(du + 1, dv + 1, points).unwrap(),
        None,
    )
    .unwrap()
}

/// A wall that bends across the pull drafts as its own extrusion does, whatever the degree up it, and where
/// the lines of its net lean.
#[test]
fn a_wall_that_bends_across_the_pull_drafts_as_it_was_extruded() {
    let t = 5.0 * PI / 180.0;
    let (b, side) = bulged(5.0);
    let want = vol(&draft(&b, &[side], 0.0, t, Proofs::Prove).unwrap().body);
    for (what, bend, rise) in [
        ("straight lines", 0.0, 0.0),
        ("uneven heights", 0.0, 0.4),
        ("leaning lines", 0.3, 0.0),
        ("both", -0.3, 0.3),
    ] {
        let twin = onto(&b, side, bent(5.0, bend, rise));
        drafts_to(&twin, &[side], (0.0, t), want, what);
    }
    // the net of its extrusion, raised
    let Surface::Nurbs(n) = b.face(side).unwrap().surface() else {
        panic!("not a net")
    };
    let raised = [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .fold((**n).clone(), |n, a| n.elevate(a, 1).unwrap());
    drafts_to(&onto(&b, side, raised), &[side], (0.0, t), want, "raised");
}

/// A wall that curves along the pull is no such wall, however little past the zone, and is refused as that.
#[test]
fn a_wall_that_curves_along_the_pull_stays_refused() {
    // The block's side at x = 10 pushed out by `out` half way up: its middle row of points by 2 `out`.
    let curved = |out: f64| {
        let along = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Y, Vec3::Z).unwrap();
        // in the plane y = 0, first z then x
        let q = Point2::new;
        let bow = Segment::parabola(q(5.0, 10.0), q(2.5, 10.0 + 2.0 * out), q(0.0, 10.0));
        let outline = vec![
            Segment::line(q(0.0, 0.0), q(5.0, 0.0)),
            Segment::line(q(5.0, 0.0), q(5.0, 10.0)),
            bow,
            Segment::line(q(0.0, 10.0), q(0.0, 0.0)),
        ];
        let region = Region::new(outline, vec![], doc().resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(10.0));
        let m = with_cx(|cx| scx_make::extrude(&region, &along, span, cx).unwrap());
        (m.body, m.faces.walls[0][2])
    };
    for out in [1.0, 0.01, 1e-4] {
        let (b, side) = curved(out);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = draft(&b, &[side], 0.0, ANGLE, proofs);
            assert!(
                matches!(
                    got,
                    Err(LocalError::Refused(LocalRefusal::Draft(
                        DraftRefusal::NotSweptAlongPull { face }
                    ))) if face == side
                ),
                "{out}: {:?}",
                got.map(|d| vol(&d.body))
            );
        }
    }
}

/// Whether [`draft_picks`] refuses the face `f` as one the pull does not lie in.
fn not_swept(b: &Brep, f: FaceId) -> bool {
    let (doc, settings) = (doc(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let neutral = Plane::new(Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap());
    let angle = DraftAngle::FromPull(ANGLE);
    match draft_picks(b, &[f], &neutral, UnitVec3::Z, angle, &mut cx) {
        Err(LocalError::Refused(LocalRefusal::Draft(DraftRefusal::NotSweptAlongPull { face }))) => {
            assert_eq!(face, f);
            true
        }
        _ => false,
    }
}

/// The net of `m` by `n` points `[x, y, z, w]`, their weights times `by`.
fn grid(
    [m, n]: [usize; 2],
    degrees: [usize; 2],
    by: f64,
    at: impl Fn(usize, usize) -> [f64; 4],
) -> NurbsSurface<3> {
    let all: Vec<[f64; 4]> = (0..m)
        .flat_map(|i| (0..n).map(move |j| (i, j)))
        .map(|(i, j)| at(i, j))
        .collect();
    let places = all.iter().map(|q| [q[0], q[1], q[2]]).collect();
    let weights: Vec<f64> = all.iter().map(|q| q[3] * by).collect();
    let rational = weights.iter().any(|w| *w != 1.0);
    NurbsSurface::new(
        knots(degrees[0], m),
        knots(degrees[1], n),
        Net::new(m, n, places).unwrap(),
        rational.then(|| Net::new(m, n, weights).unwrap()),
    )
    .unwrap()
}

/// A wall whose net goes further off its section than the zone is not picked, whatever factor the net's
/// weights share: bowed half way up, by a point or by a weight, or moved at a crease alone.
#[test]
fn a_net_off_its_section_is_not_picked() {
    let (b, sides) = block(5.0);
    let (round, bulge) = bulged(5.0);
    for by in [1.0, 1.4, 1e-81, 1.3e-81, 1e-200, 1e200] {
        for (out, refused) in [(0.04, true), (0.0, false)] {
            let net = grid([3, 3], [2, 2], by, |i, j| {
                let x = if (i, j) == (1, 1) { 10.0 + out } else { 10.0 };
                [x, 5.0 * i as f64, 2.5 * j as f64, 1.0]
            });
            assert_eq!(
                not_swept(&onto(&b, sides[1], net), sides[1]),
                refused,
                "point {out} {by}"
            );
        }
        for (w, refused) in [(2.0, true), (1.0, false)] {
            let net = grid([3, 3], [2, 2], by, |i, j| {
                let w = if (i, j) == (1, 1) { w } else { 1.0 };
                [[10.0, 14.0, 10.0][i], 5.0 * i as f64, 2.5 * j as f64, w]
            });
            assert_eq!(
                not_swept(&onto(&round, bulge, net), bulge),
                refused,
                "weight {w} {by}"
            );
        }
        // the wall in one leg of a V 20 long, whose joint moves along that leg by `shift` half way up
        for (shift, refused) in [(3e-5, true), (0.0, false)] {
            let net = grid([3, 3], [1, 1], by, |i, j| {
                let [x, y] = [[10.0, -1.0], [10.0, 20.0], [8.0, 0.0]][i];
                let y = if (i, j) == (1, 1) { y - shift } else { y };
                [x, y, 2.5 * j as f64, 1.0]
            });
            assert_eq!(
                not_swept(&onto(&b, sides[1], net), sides[1]),
                refused,
                "joint {shift} {by}"
            );
        }
    }
}

/// A factor common to a net's weights says nothing of its wall: it drafts as without.
#[test]
fn a_flat_wall_drafts_alike_whatever_factor_its_weights_share() {
    let want = 500.0 - 10.0 * 12.5 * TAN20;
    let (b, sides) = block(5.0);
    for by in [1.4, 1e-81, 1e-200, 1e200] {
        // all the same; and one of its own
        for odd in [1.0, 1.5] {
            let net = flat(1, 5.0, [3, 3], [2, 2], |j, k| {
                let w = if (j, k) == (1, 1) { odd } else { 1.0 };
                [j as f64 / 2.0, k as f64 / 2.0, w * by]
            });
            let one = onto(&b, sides[1], net);
            let said = format!("{odd} by {by}");
            drafts_to(&one, &[sides[1]], (0.0, ANGLE), want, &said);
        }
    }
}

/// The reading of a net is paid for by its size, and a stop or a spent budget ends it as that.
#[test]
fn the_reading_of_a_net_is_paid_for() {
    let (b, sides) = block(5.0);
    let spent = |n: usize| {
        let net = flat(1, 5.0, [n, n], [3, 3], |j, k| {
            let part = |j: usize| j as f64 / (n - 1) as f64;
            let off = if (j, k) == (2, 2) { 0.01 } else { 0.0 };
            [part(j) + off, part(k), 1.0]
        });
        let twin = onto(&b, sides[1], net);
        let (doc, stop) = (doc(), Stop::new());
        let neutral = Plane::new(Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap());
        let picks = |limit: Option<u64>, stop: &Stop| {
            let mut settings = Settings::new();
            if let Some(units) = limit {
                settings = settings.with_budget(units);
            }
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let angle = DraftAngle::FromPull(ANGLE);
            draft_picks(&twin, &[sides[1]], &neutral, UnitVec3::Z, angle, &mut cx).map(|p| p.kept)
        };
        assert_eq!(picks(None, &stop).unwrap(), [sides[1]]);
        let halted = Stop::new();
        halted.set();
        assert!(matches!(picks(None, &halted), Err(LocalError::Stopped)));
        // the least grant that is enough: every smaller one ends as spent
        let (mut short, mut enough) = (0, 1 << 24);
        assert!(picks(Some(enough), &stop).is_ok());
        while short + 1 < enough {
            let middle = short.midpoint(enough);
            match picks(Some(middle), &stop) {
                Ok(_) => enough = middle,
                Err(e) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
                    short = middle;
                }
            }
        }
        enough
    };
    let (few, many) = (spent(5), spent(20));
    assert!(many >= 15 * few, "{few} {many}");
}
