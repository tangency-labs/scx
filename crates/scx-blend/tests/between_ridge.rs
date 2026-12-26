// Written for solidcorex. Apache-2.0.
//! The round between tapered bosses where it runs out in a ridge (issue 610): the rounds in front
//! and behind cross over the gap, and each ends in a sharp edge along the plane through both
//! axes, which runs out in a point on each wall.
//!
//! The volumes are [`Pair`]'s: the area between the walls and the balls in front, height by
//! height, and twice that. It knows a round by its balls alone and nothing of how scx builds it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BetweenError, BlendedBetween, MadeBetween, MadeBlend};
use scx_bodyq::{PointClass, Tangency, classify_point, tangent_all_along};
use scx_brep::op::{Outcome, Settings};
use scx_brep::{Brep, EdgeShape, FaceId, Located, RegionId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::between_tapered::{
    Pair, TURN, ask, ask_near, both, frustum, moved, named_as_asked, refused, run,
};
use crate::sc::b3::{
    blend, block, chain, close, faces, full_clean, mm, p3, round_ask, shells, union, vol,
};
use crate::sc::b5::{full_clean_sampled, with_settings};

/// The issue's bosses: 16 at the foot with a fall of 0.2, 40 apart.
fn issue() -> Pair {
    Pair::alike(16.0, 0.2, 40.0)
}

/// 18 and 14 at the foot with unlike tapers, 40 apart.
fn unlike() -> Pair {
    Pair {
        radius: [18.0, 14.0],
        fall: [0.3, 0.1],
        apart: 40.0,
    }
}

/// Whether `p` is in the solid.
fn inside(b: &Brep, p: Point3) -> bool {
    let at = classify_point(b, p, &mut Budget::unlimited(), &Stop::new()).unwrap();
    matches!(at, PointClass::In(r) if r != RegionId::OUTSIDE)
}

/// The rounds are tangent to the walls and to their own continuations along every whole edge,
/// and meet each other in sharp edges on the plane through both axes. Returns how many edges are
/// of each kind.
fn edges(b: &Brep, made: &[MadeBetween], r: f64, what: &str) -> [usize; 2] {
    let rounds: Vec<FaceId> = made.iter().map(MadeBetween::face).collect();
    let (mut smooth, mut sharp) = (0, 0);
    for m in made {
        let MadeBlend::Rolled(rolled) = m.blend() else {
            panic!("{what}: {:?}", m.blend());
        };
        assert_eq!(rolled.size().length(), mm(r), "{what}");
        for e in b.face(m.face()).unwrap().uses().map(scx_brep::Use::edge) {
            let over = e.fins().map(|f| f.face).find(|f| *f != m.face()).unwrap();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("{what}: a point for an edge");
            };
            let on_plane = [0.0, 0.3, 0.5, 0.8, 1.0].iter().all(|t| {
                let p = curve.point(interval.min() + interval.length() * t);
                p.y.abs() < 1e-5
            });
            let t = tangent_all_along(b, e.id(), TURN, &mut Budget::unlimited(), &Stop::new());
            let tangent = matches!(t.unwrap(), Tangency::Tangent { .. });
            if rounds.contains(&over) && on_plane {
                assert!(!tangent, "{what}: a ridge is sharp");
                sharp += 1;
            } else if !matches!(b.face(over).unwrap().surface(), Surface::Plane(_)) {
                assert!(tangent, "{what}: {:?} and {over:?}", m.face());
                smooth += 1;
            }
        }
    }
    [smooth, sharp]
}

/// Fills between the bosses of `pair` up to `tops` with a ball of `r`, and checks the body, the
/// volume added and the rounds' edges.
fn built(pair: &Pair, tops: [f64; 2], r: f64, rounds: usize, what: &str) -> (Brep, BlendedBetween) {
    let b = pair.body(tops, true);
    let out = run(&b, &[ask(&pair.sides(&b), r)]).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    full_clean(out.body(), what);
    let want = pair.volume([r; 2], [0.0, tops[0].min(tops[1])]);
    close(vol(out.body()) - vol(&b), want, 5e-7, what);
    assert_eq!(shells(out.body()), 1, "{what}");
    assert_eq!(out.made.len(), rounds, "{what}");
    let [smooth, sharp] = edges(out.body(), &out.made, r, what);
    assert!(smooth >= 4 && sharp >= 2, "{what}: {smooth} {sharp}");
    (b, out)
}

/// The sums against figures worked out apart from them, by the flux through the rounds' own
/// surface: an integral over the ball's path and its arc.
#[test]
fn the_volumes_agree_with_the_flux_through_the_rounds() {
    for (pair, high, want) in [
        (issue(), 30.0, 871.333_977_8),
        (issue(), 15.0, 863.477_065_2),
        (unlike(), 30.0, 891.663_007_9),
        (unlike(), 19.0, 891.608_944_4),
    ] {
        let got = pair.volume([8.0; 2], [0.0, high]);
        close(got, want, 1e-7, &format!("{pair:?} {high}"));
    }
}

/// The issue's example. Its lowest point is over the middle where `1.04 y^2 = 48`, by hand.
#[test]
fn the_ridge_of_the_issue() {
    let (b, out) = built(&issue(), [30.0; 2], 8.0, 6, "the issue");
    // six round faces, and nothing of the bosses is parted but the walls' own faces
    assert_eq!(faces(out.body()), faces(&b) + 6);
    let low = 10.955_91;
    assert!((issue().lowest(8.0) - low).abs() < 1e-5);
    assert!(inside(out.body(), p3(20.0, 0.0, low - 1e-3)));
    assert!(!inside(out.body(), p3(20.0, 0.0, low + 1e-3)));
    // a slope up to each wall, where the filling runs out in a point
    for (x, up) in [(16.0, 0.6), (24.0, 0.6)] {
        assert!(inside(out.body(), p3(x, 0.0, low + up)), "{x}");
    }
    assert!(out.made.iter().all(|m| m.ask() == 0));
}

#[test]
fn bosses_of_different_sizes_and_tapers() {
    built(&unlike(), [30.0, 26.0], 8.0, 6, "unlike");
    let mirrored = Pair {
        radius: [14.0, 18.0],
        fall: [0.1, 0.3],
        apart: 40.0,
    };
    built(&mirrored, [30.0; 2], 8.0, 6, "unlike, the other way round");
    // one of them straight
    let straight = Pair {
        radius: [18.0, 14.0],
        fall: [0.3, 0.0],
        apart: 40.0,
    };
    built(&straight, [30.0; 2], 6.0, 6, "beside a straight one");
}

/// Tops that cut the ridge off: where the crest already forks to the walls, and lower, where all
/// that is left of it is one stretch.
#[test]
fn tops_that_cut_the_ridge_off() {
    for (pair, tops) in [
        (issue(), [12.0; 2]),
        (issue(), [15.0, 30.0]),
        (unlike(), [19.0, 25.0]),
    ] {
        let what = format!("{pair:?} {tops:?}");
        let b = pair.body(tops, true);
        let out = run(&b, &[ask(&pair.sides(&b), 8.0)]).unwrap();
        full_clean(out.body(), &what);
        let want = pair.volume([8.0; 2], [0.0, tops[0].min(tops[1])]);
        close(vol(out.body()) - vol(&b), want, 5e-7, &what);
        edges(out.body(), &out.made, 8.0, &what);
    }
}

#[test]
fn seams_anywhere_and_no_plate() {
    let pair = issue();
    let want = pair.volume([8.0; 2], [0.0, 30.0]);
    let plate = block([-60.0, -60.0, -10.0], [100.0, 60.0, 0.0]);
    let below = [0.0, 40.0]
        .iter()
        .fold(block([-2.0, -2.0, -45.0], [42.0, 2.0, -38.0]), |b, &x| {
            union(&b, &frustum([x, 0.0, -40.0], [6.4, 6.4], 40.0, 0.0))
        });
    // in the plane the ridge lies in, under a rail, and away from the gap
    for (seams, on_plate) in [
        ([0.0, 0.5], true),
        ([0.1, 0.45], true),
        ([0.5, 0.25], false),
    ] {
        let what = format!("{seams:?}");
        let [one, two] = [0, 1].map(|i| {
            let x = [0.0, 40.0][i];
            frustum([x, 0.0, 0.0], [16.0, 10.0], 30.0, seams[i])
        });
        // without the plate the bosses touch nowhere: posts and a bar far below make one solid
        let under = if on_plate { &plate } else { &below };
        let b = union(&union(under, &one), &two);
        let out = run(&b, &[ask(&pair.sides(&b), 8.0)]).unwrap();
        full_clean(out.body(), &what);
        close(vol(out.body()) - vol(&b), want, 5e-7, &what);
        edges(out.body(), &out.made, 8.0, &what);
    }
}

#[test]
fn turned_far_and_upside_down() {
    let pair = unlike();
    let b = pair.body([30.0; 2], true);
    let sides = pair.sides(&b);
    let want = pair.volume([8.0; 2], [0.0, 30.0]);
    let turn = |axis: [f64; 3], by: f64| {
        Affine::rotation(p3(3.0, -2.0, 7.0), Vec3::new(axis[0], axis[1], axis[2]), by).unwrap()
    };
    for (what, map) in [
        ("turned", turn([1.0, 2.0, 3.0], 0.7)),
        ("upside down", turn([0.0, 1.0, 0.0], PI)),
        ("far", Affine::translation(Vec3::new(1e4, -2e4, 1.5e4))),
    ] {
        let b = moved(&b, &map);
        let out = run(&b, &[ask(&sides, 8.0)]).unwrap();
        full_clean(out.body(), what);
        let got = vol(out.body()) - vol(&b);
        assert!((got - want).abs() < 5e-3, "{what}: {got} {want}");
    }
}

/// Every face of a round is under the round's ask and names, however the sides are named.
#[test]
fn asks_and_names() {
    let pair = unlike();
    let b = pair.body([30.0; 2], true);
    let sides = pair.sides(&b);
    let swapped = [sides[1].clone(), sides[0].clone()];
    let want = pair.volume([8.0; 2], [0.0, 30.0]);
    for (asks, axes) in [
        (vec![ask(&sides, 8.0)], [0.0, 40.0]),
        (vec![ask(&swapped, 8.0)], [40.0, 0.0]),
        // the rounds in front and behind run together: a point has nothing to choose
        (
            vec![ask_near(&swapped, 8.0, p3(20.0, 5.0, 3.0))],
            [40.0, 0.0],
        ),
        (both(&pair, &sides, [8.0; 2]), [0.0, 40.0]),
    ] {
        let out = run(&b, &asks).unwrap();
        full_clean(out.body(), "names");
        close(vol(out.body()) - vol(&b), want, 5e-7, "names");
        assert_eq!(out.made.len(), 6);
        for m in &out.made {
            named_as_asked(m, &asks, axes);
        }
    }
}

/// Under sampled proofs too, the ones an application may run on.
#[test]
fn under_sampled_proofs() {
    let settings = Settings::new().with_proofs(Proofs::Sample);
    for (pair, tops) in [(issue(), [30.0; 2]), (unlike(), [19.0; 2])] {
        let b = pair.body(tops, true);
        let asks = [ask(&pair.sides(&b), 8.0)];
        let out = with_settings(&settings, |cx| scx_blend::blend_between(&b, &asks, cx)).unwrap();
        full_clean_sampled(out.body(), "sampled");
        full_clean(out.body(), "sampled, proved");
        let want = pair.volume([8.0; 2], [0.0, tops[0]]);
        close(vol(out.body()) - vol(&b), want, 5e-7, "sampled");
    }
}

/// An ordinary round goes on along the foot of the filling, over both walls and both rounds.
#[test]
fn a_later_round_runs_along_the_foot() {
    let pair = issue();
    let (_, out) = built(&pair, [30.0; 2], 8.0, 6, "before");
    let on = p3(20.0, pair.edge(8.0, 20.0, 0.0), 0.0);
    let later = blend(out.body(), &[round_ask(chain(out.body(), &[on]), 1.0)]).unwrap();
    full_clean(&later, "the round at the foot");
    assert!(vol(&later) > vol(out.body()));
}

/// Balls of two sizes leave no edge in one plane and are refused by name. A crest that is not one
/// falling line from each wall, or that has only just come up and is nearly flat, is refused with
/// its lowest point, never built wrong.
#[test]
fn what_is_not_built_is_named() {
    let pair = issue();
    let b = pair.body([30.0; 2], true);
    let sides = pair.sides(&b);
    let e = refused(&b, &both(&pair, &sides, [8.0, 8.5]));
    assert_eq!(e, BetweenError::AskedTwice { asks: [0, 1] });
    for (radius, fall, apart, high, r) in [
        ([5.81, 17.20], [-0.058, 0.639], 40.0, 21.05, 19.43),
        ([12.03, 13.90], [0.0, 0.752], 40.0, 16.28, 25.60),
        ([18.75, 4.75], [0.522, 0.102], 40.0, 21.52, 29.43),
        // the ridge begins at a ball of 15
        ([25.0; 2], [0.5; 2], 60.0, 30.0, 15.1),
        ([25.0; 2], [0.5; 2], 60.0, 30.0, 15.5),
    ] {
        let pair = Pair {
            radius,
            fall,
            apart,
        };
        let b = pair.body([high; 2], true);
        let e = refused(&b, &[ask(&pair.sides(&b), r)]);
        let BetweenError::Ridge { ask: 0, at, .. } = e else {
            panic!("{pair:?}: {e:?}");
        };
        assert_eq!(e.kind(), ErrorKind::Unsupported);
        assert!(!e.loci().is_empty());
        assert!(
            (at.z - pair.lowest(r)).abs() < 1e-3,
            "{at:?} {}",
            pair.lowest(r)
        );
    }
}
