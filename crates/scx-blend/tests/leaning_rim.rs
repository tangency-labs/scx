// Written for solidcorex. Apache-2.0.
//! solidcore's tests of #36890 (row `PF8003`): a corner edge between leaning walls rounded
//! smaller than the rim's rounds it runs into, held to what a rolling ball cannot reach; and
//! the same corners on moved copies and on NURBS twins (row `PF8694`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss,
    clippy::too_many_lines
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{
    BlendAsk, BlendOptions, InsertError, RollRefusedWhy, Size, TurnChoice, blend_with,
};
use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_planar::{Corner, Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_taper::Taper;
use scx_testkit::relations::{Map, mirrored, moved, turned};

use crate::sc::{
    block, common, cut, cylinder, edges_at, extrude_in, frame, mm, polygon, sound, vol, with_cx,
};

type V = [f64; 3];

/// The `(y, z)` profile along x from `x0` to `x1`.
fn laid_along_x(profile: Vec<Segment>, x0: f64, x1: f64) -> Brep {
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    extrude_in(&f, profile, vec![], x0, x1)
}

/// The `(x, z)` polygon along y from `y0` to `y1`.
fn prism_y(profile: &[[f64; 2]], y0: f64, y1: f64) -> Brep {
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    extrude_in(&f, polygon(profile), vec![], -y1, -y0)
}

/// The polygon drafted `lean` radians inward over `h`, up z from 0 or (`up` -1) down.
fn drafted(outline: &[[f64; 2]], lean: f64, h: f64, up: f64) -> Brep {
    let flat: Vec<[f64; 2]> = outline.iter().map(|p| [p[0], p[1] * up]).collect();
    let flat = if up < 0.0 {
        flat.into_iter().rev().collect()
    } else {
        flat
    };
    let f = frame([0.0; 3], [0.0, 0.0, up], [1.0, 0.0, 0.0]);
    with_cx(|cx| {
        let region = Region::new(polygon(&flat), vec![], cx.doc.resolution()).unwrap();
        let span = scx_taper::Span::new(mm(0.0), mm(h));
        scx_taper::extrude(&region, &f, span, Taper::new(lean, Corner::Extend), cx)
            .unwrap()
            .body
    })
}

/// The tangent chain of `picks` at one `angle` (radians).
fn chain_at(b: &Brep, picks: &[EdgeId], angle: f64) -> Vec<EdgeId> {
    tangent_edge_chain(
        b,
        picks,
        &[],
        ChainAngles::one(angle),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .edges
}

/// Each group of edges rounded at its radius, all in one blend under `options`.
fn rounds(
    b: &Brep,
    groups: &[(Vec<EdgeId>, f64)],
    options: &BlendOptions,
) -> Result<Brep, InsertError> {
    let asks: Vec<BlendAsk> = groups
        .iter()
        .map(|(edges, r)| BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(mm(*r)),
            section: Section::Circle,
        })
        .collect();
    with_cx(|cx| blend_with(b, &asks, options, cx).map(|d| d.done.body))
}

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The `n`-point Gauss rule on `[-1, 1]`: Newton on the Legendre polynomial.
fn gauss(n: u32) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = fmath::cos(PI * (f64::from(i) + 0.75) / (f64::from(n) + 0.5));
            let mut slope = 1.0;
            for _ in 0..100 {
                let (mut a, mut b) = (1.0, x);
                for k in 2..=n {
                    let k = f64::from(k);
                    (a, b) = (b, ((2.0 * k - 1.0) * x * b - (k - 1.0) * a) / k);
                }
                slope = f64::from(n) * (x * b - a) / (x * x - 1.0);
                x -= b / slope;
            }
            (x, 2.0 / ((1.0 - x * x) * slope * slope))
        })
        .collect()
}

/// The pin's `unreached_at_a_corner`: what a ball of `r` rolling inside a frustum 14 tall
/// cannot reach along one corner edge once the narrow face is rounded at `big_r > r`. The
/// ball's centre runs along the crease of the body moved in by `r`; the volume element beside
/// it is `rho (1 - rho e . K) ds drho dphi`, `K` its curvature vector. No kernel call.
fn unreached_with(draft: f64, big_r: f64, r: f64, n: u32) -> f64 {
    let nodes = gauss(n);
    let a = draft.to_radians();
    let (ca, sa, t) = (fmath::cos(a), fmath::sin(a), fmath::tan(a));
    let (xc, zc, q) = ((4.0 + big_r) * t - big_r / ca, 14.0 - big_r, big_r - r);
    let wall = ca * xc + sa * zc + big_r;
    let contact = zc + big_r * sa;
    let leaves = |c: V, e: V| -> f64 {
        (0..2)
            .map(|i| {
                let across = ca * e[i] + sa * e[2];
                if across > 1e-14 {
                    let out = (wall - ca * c[i] - sa * c[2]) / across;
                    if c[2] + out * e[2] <= contact + 1e-12 {
                        return out;
                    }
                }
                let (x, z) = (c[i] - xc, c[2] - zc);
                let square = e[i] * e[i] + e[2] * e[2];
                let half = x * e[i] + z * e[2];
                let gap = x * x + z * z - big_r * big_r;
                if square > 1e-30 {
                    ((half * half - square * gap).max(0.0).sqrt() - half) / square
                } else {
                    f64::INFINITY
                }
            })
            .fold(f64::INFINITY, f64::min)
    };
    let fan = |n1: V, n2: V| -> Vec<(V, f64)> {
        let cos = dot(n1, n2).clamp(-1.0, 1.0);
        let wide = fmath::acos(cos);
        if wide < 1e-9 {
            return Vec::new();
        }
        let v: V = std::array::from_fn(|i| n2[i] - cos * n1[i]);
        let len = dot(v, v).sqrt();
        let mut out = Vec::new();
        for half in 0..2 {
            for &(x, w) in &nodes {
                let p = wide / 2.0 * (f64::from(half) + (x + 1.0) / 2.0);
                let e: V =
                    std::array::from_fn(|i| fmath::cos(p) * n1[i] + fmath::sin(p) * v[i] / len);
                out.push((e, w * wide / 4.0));
            }
        }
        out
    };
    let cubes = |out: f64| out * out * out - r * r * r;
    let top = zc + q * sa;
    let split = top - if draft > 0.0 { r } else { 0.0 };
    let (n1, n2) = ([ca, 0.0, sa], [0.0, ca, sa]);
    let slant = (1.0 + 2.0 * t * t).sqrt();
    let mut sum = 0.0;
    for (e, w) in fan(n1, n2) {
        let out = r / dot(e, n1).max(dot(e, n2));
        let flat = (out * out - r * r) / 2.0 * split;
        sum += w * slant * (flat + cubes(out) / 3.0 * e[2]);
    }
    if draft > 0.0 {
        for part in 0..8 {
            for &(x, w) in &nodes {
                let z = split + r * (f64::from(part) + (x + 1.0) / 2.0) / 8.0;
                let o = xc + q * ca + (top - z) * t;
                for (e, g) in fan(n1, n2) {
                    let out = leaves([o, o, z], e);
                    sum += w * r / 16.0 * slant * g * (out * out - r * r).max(0.0) / 2.0;
                }
            }
        }
    }
    let piece = (PI / 2.0 - a) / 3.0;
    for part in 0..3 {
        for &(x, w) in &nodes {
            let f = a + piece * (f64::from(part) + (x + 1.0) / 2.0);
            let (c, s) = (fmath::cos(f), fmath::sin(f));
            let at = [xc + q * c, xc + q * c, zc + q * s];
            let (d1, d2) = ([-q * s, -q * s, q * c], [-q * c, -q * c, -q * s]);
            let speed = dot(d1, d1).sqrt();
            let along = dot(d2, d1) / speed;
            let bend: V =
                std::array::from_fn(|i| (d2[i] - along * d1[i] / speed) / (speed * speed));
            for (e, g) in fan([c, 0.0, s], [0.0, c, s]) {
                let out = leaves(at, e);
                let shell = (out * out - r * r) / 2.0 - dot(e, bend) * cubes(out) / 3.0;
                sum += w * piece / 2.0 * speed * g * shell.max(0.0);
            }
        }
    }
    sum
}

/// [`unreached_with`] 24 points, and how far that is from the 12-point rule's.
fn unreached(draft: f64, big_r: f64, r: f64) -> (f64, f64) {
    let fine = unreached_with(draft, big_r, r, 24);
    (fine, (fine - unreached_with(draft, big_r, r, 12)).abs())
}

/// The frustum, 50 x 30 where its walls' lines meet the plane 18 above its wide face, standing
/// on z = 0, or as a pocket 14 deep in a block's top at z = 0.
fn leaning_box(draft: f64, pocket: bool) -> Brep {
    let t = fmath::tan(draft.to_radians());
    let (hx, hy) = (25.0 + 18.0 * t, 15.0 + 18.0 * t);
    let p = [[-hx, -hy], [hx, -hy], [hx, hy], [-hx, hy]];
    let inside = drafted(
        &p,
        draft.to_radians(),
        14.0,
        if pocket { -1.0 } else { 1.0 },
    );
    if pocket {
        cut(&block([-70.0, -60.0, -20.0], [140.0, 120.0, 20.0]), &inside)
    } else {
        inside
    }
}

/// The middles of the four edges round the narrow face, and points 3 from the wide face on the
/// four corner edges.
fn picks(draft: f64, pocket: bool) -> ([V; 4], [V; 4]) {
    let t = fmath::tan(draft.to_radians());
    let up = if pocket { -1.0 } else { 1.0 };
    let (x, y, z) = (25.0 + 4.0 * t, 15.0 + 4.0 * t, 14.0 * up);
    let (cx, cy, cz) = (25.0 + 15.0 * t, 15.0 + 15.0 * t, 3.0 * up);
    (
        [[0.0, -y, z], [x, 0.0, z], [0.0, y, z], [-x, 0.0, z]],
        [[cx, -cy, cz], [cx, cy, cz], [-cx, cy, cz], [-cx, -cy, cz]],
    )
}

fn together(b: &Brep, groups: &[(&[V], f64)]) -> Result<Brep, String> {
    let asked: Vec<_> = groups.iter().map(|(p, r)| (edges_at(b, p), *r)).collect();
    let options = BlendOptions {
        turn: TurnChoice::MitreFirst,
        ..BlendOptions::default()
    };
    let got = rounds(b, &asked, &options).map_err(|e| format!("{e:?}"))?;
    sound("rounded", &got);
    Ok(got)
}

fn in_turn(b: &Brep, rim: &[V], big_r: f64, rest: &[V], r: f64) -> Result<Brep, String> {
    let b = together(b, &[(rim, big_r)])?;
    let edges = edges_at(&b, rest);
    let chain = chain_at(&b, &edges, PI / 90.0);
    if chain.len() <= edges.len() {
        return Err("the mitres are not in the chain".into());
    }
    let got = rounds(&b, &[(chain, r)], &BlendOptions::default())
        .map_err(|e| format!("second: {e:?}"))?;
    sound("in turn", &got);
    Ok(got)
}

/// The walls' rounds on the frustum of `draft` after its rim's: what they take off is what the
/// ball cannot reach, in one blend or (`turns`) with the rim rounded before.
fn runs_on(draft: f64, pocket: bool, [big_r, r]: [f64; 2], corners: usize, turns: bool) {
    let (corner, error) = unreached(draft, big_r, r);
    let (rim, walls) = picks(draft, pocket);
    // two corners are an open top's, three edges of the rim
    let (rim, walls) = match corners {
        1 => (&rim[..], &walls[1..2]),
        2 => (&rim[..3], &walls[..2]),
        _ => (&rim[..], &walls[..]),
    };
    let b = leaning_box(draft, pocket);
    let before = together(&b, &[(rim, big_r)]).unwrap();
    let after = if turns {
        in_turn(&b, rim, big_r, walls, r)
    } else {
        together(&b, &[(rim, big_r), (walls, r)])
    }
    .unwrap();
    let want = corners as f64 * corner;
    let off = (vol(&before) - vol(&after)).abs();
    assert!(
        (off - want).abs() < 1e-5 + corners as f64 * error,
        "{off}, want {want}"
    );
    // a round for each edge asked and one for each mitre
    assert_eq!(after.faces().len(), before.faces().len() + 2 * corners);
}

#[test]
fn the_ball_s_volume_is_the_reports() {
    for (r, known) in [(1.0, 7.926_424), (3.0, 71.769_826)] {
        let (corner, error) = unreached(25.0, 8.0, r);
        assert!((4.0 * corner - known).abs() < 5e-7 + 4.0 * error, "r {r}");
    }
}

#[test]
fn a_smaller_round_between_leaning_walls_runs_on_along_the_rims_mitre() {
    runs_on(25.0, false, [4.0, 1.0], 4, false);
    runs_on(25.0, false, [4.0, 1.0], 2, false);
    runs_on(25.0, false, [8.0, 3.0], 1, true);
}

/// solidcore refuses this radius at 5 degrees.
#[test]
fn a_round_nearly_the_rims_runs_on_between_walls_leaning_a_little() {
    runs_on(5.0, false, [8.0, 6.0], 1, false);
    runs_on(0.001, false, [4.0, 3.0], 1, true);
}

#[test]
fn a_smaller_round_between_a_pocket_s_walls_runs_on() {
    runs_on(10.0, true, [4.0, 3.0], 1, false);
    // a pocket's floor rounds are hollow, so its corner is no inside corner of a rim
    runs_on(10.0, true, [4.0, 3.0], 1, true);
    runs_on(0.0, true, [4.0, 1.0], 1, true);
}

#[test]
fn a_smaller_round_between_leaning_walls_meets_the_foot_s_round() {
    let b = leaning_box(15.0, false);
    let (rim, walls) = picks(15.0, false);
    let k = fmath::tan(15.0_f64.to_radians());
    let (x, y) = (25.0 + 18.0 * k, 15.0 + 18.0 * k);
    let foot = [[0.0, -y, 0.0], [x, 0.0, 0.0], [0.0, y, 0.0], [-x, 0.0, 0.0]];
    let rest: Vec<V> = walls.iter().chain(&foot).copied().collect();
    let one = together(&b, &[(&rim, 4.0), (&rest, 1.0)]).unwrap();
    let two = in_turn(&b, &rim, 4.0, &rest, 1.0).unwrap();
    assert!((vol(&one) - vol(&two)).abs() < 1e-5);
    assert_eq!(one.faces().len(), two.faces().len());
}

/// Square to the rim the corner is the ball's too, where solidcore's is 0.28 larger; a round
/// larger than the rim's keeps its setback, at solidcore's volume.
#[test]
fn a_square_corner_and_a_larger_round_keep_their_corners() {
    for (draft, r, removed) in [
        (0.0, 3.0, 4.0 * unreached(0.0, 4.0, 3.0).0),
        (25.0, 6.0, 319.715_579_194_9),
    ] {
        let b = leaning_box(draft, false);
        let (rim, walls) = picks(draft, false);
        let before = together(&b, &[(&rim, 4.0)]).unwrap();
        let after = together(&b, &[(&rim, 4.0), (&walls, r)]).unwrap();
        let taken = vol(&before) - vol(&after);
        assert!((taken - removed).abs() < 2e-5, "{taken}, want {removed}");
    }
}

/// Walls leaning 20 and 5 degrees: the two rounds of the rim reach down the wall edge by
/// different lengths, and a short edge joins it to their mitre. The volume is a count of a
/// grid's points no ball of 1 reaches, with no kernel in it.
#[test]
fn a_smaller_round_between_walls_leaning_apart_runs_on() {
    let (ta, tb) = (
        fmath::tan(20.0_f64.to_radians()),
        fmath::tan(5.0_f64.to_radians()),
    );
    let (hx, hy) = (20.0 + 14.0 * ta, 15.0 + 14.0 * tb);
    let along_y = prism_y(
        &[[-20.0, 14.0], [-hx, 0.0], [hx, 0.0], [20.0, 14.0]],
        -30.0,
        30.0,
    );
    let line = |a: [f64; 2], b: [f64; 2]| crate::sc::line(a, b);
    let p = [[-hy, 0.0], [hy, 0.0], [15.0, 14.0], [-15.0, 14.0]];
    let along_x = laid_along_x(
        (0..4).map(|i| line(p[i], p[(i + 1) % 4])).collect(),
        -40.0,
        40.0,
    );
    let b = common(&along_y, &along_x);
    let rim = [
        [0.0, -15.0, 14.0],
        [20.0, 0.0, 14.0],
        [0.0, 15.0, 14.0],
        [-20.0, 0.0, 14.0],
    ];
    let wall = [[20.0 + 11.0 * ta, 15.0 + 11.0 * tb, 3.0]];
    let before = together(&b, &[(&rim, 4.0)]).unwrap();
    let one = together(&b, &[(&rim, 4.0), (&wall, 1.0)]).unwrap();
    let two = in_turn(&b, &rim, 4.0, &wall, 1.0).unwrap();
    let off = [&one, &two].map(|b| vol(&before) - vol(b));
    // 4e8 points: 2.6835, a standard error of 0.0012
    assert!(off.iter().all(|x| (x - 2.6835).abs() < 0.004), "{off:?}");
    assert!((vol(&one) - vol(&two)).abs() < 1e-5);
}

#[test]
fn a_smaller_round_at_an_obtuse_leaning_corner_runs_on() {
    let (c, s) = (0.5, 3.0_f64.sqrt() / 2.0);
    let foot = [
        [0.0, 0.0],
        [60.0 * c, -60.0 * s],
        [150.0, 0.0],
        [60.0 * c, 60.0 * s],
    ];
    let lean = fmath::tan(3.0_f64.to_radians());
    let rim: Vec<V> = (0..4)
        .map(|i| {
            let (p, q) = (foot[i], foot[(i + 1) % 4]);
            let (dx, dy) = (q[0] - p[0], q[1] - p[1]);
            let inward = 14.0 * lean / fmath::hypot(dx, dy);
            [
                (p[0] + q[0]) / 2.0 - dy * inward,
                (p[1] + q[1]) / 2.0 + dx * inward,
                14.0,
            ]
        })
        .collect();
    let b = drafted(&foot, 3.0_f64.to_radians(), 14.0, 1.0);
    // the walls at the corner meet in x = z tan 3 / sin 60
    let corner = [[lean / s, 0.0, 1.0]];
    let one = together(&b, &[(&rim, 4.0), (&corner, 3.9)]).unwrap();
    let two = in_turn(&b, &rim, 4.0, &corner, 3.9).unwrap();
    assert!((vol(&one) - vol(&two)).abs() < 1e-5);
}

/// A hole drilled where the rim's rails cross at one corner takes that corner's mitre: of two
/// corners asked, the one without its mitre is named, whichever is picked first.
#[test]
fn of_two_leaning_corners_the_one_without_a_mitre_is_named() {
    let b = leaning_box(25.0, false);
    let (rim, walls) = picks(25.0, false);
    let t = fmath::tan(25.0_f64.to_radians());
    let (x, y) = (25.0 + 4.0 * t - 2.55, 15.0 + 4.0 * t - 2.55);
    for (own, other, side) in [(walls[1], walls[0], 1.0), (walls[0], walls[1], -1.0)] {
        let hole = cylinder([x, side * y, 11.0], [0.0, 0.0, 1.0], 0.5, 4.0);
        let holed = cut(&b, &hole);
        together(&holed, &[(&rim, 4.0)]).unwrap();
        let wall = holed.edge(edges_at(&holed, &[own])[0]).unwrap();
        let without = wall
            .ends()
            .into_iter()
            .find(|&v| holed.vertex(v).unwrap().point().z > 7.0)
            .unwrap();
        for pair in [[own, other], [other, own]] {
            let asked = [
                (edges_at(&holed, &rim), 4.0),
                (edges_at(&holed, &pair), 1.0),
            ];
            let refused = rounds(&holed, &asked, &BlendOptions::default()).unwrap_err();
            assert!(
                matches!(
                    refused,
                    InsertError::RollRefused { vertex, why: RollRefusedWhy::NoArc }
                        if vertex == without
                ),
                "{refused:?}, want {without:?}"
            );
        }
    }
}

/// The ids of the frustum's rim edges and corner edges ([`picks`]).
fn picked(b: &Brep, draft: f64) -> [Vec<EdgeId>; 2] {
    let (rim, walls) = picks(draft, false);
    [edges_at(b, &rim), edges_at(b, &walls)]
}

/// The edges that run down from the rounded rim: what is left of the corner edges, and the
/// mitres above them.
fn down(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let [p, q] = e.ends().map(|v| b.vertex(v).unwrap().point().z);
            (p - q).abs() > 0.05
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// `b` with each of its faces a NURBS image of itself over its own box.
fn on_nets(b: &Brep) -> Brep {
    let mut draft = b.clone().into_draft();
    let faces: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        let face = b.face(f).unwrap();
        let image = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    }
    let done = draft.finish(&Document::default());
    done.map_err(|u| u.cause).unwrap().0
}

/// What rounding the four corner edges of the frustum `b` at `r` takes off beside its rim's
/// rounds of `big_r`: in one blend, and after the rim, the rounded body carried by `map`.
fn both_ways(b: &Brep, draft: f64, [big_r, r]: [f64; 2], map: &Map) -> [f64; 2] {
    let [rim, walls] = picked(b, draft);
    let options = BlendOptions::default();
    let first = rounds(b, &[(rim.clone(), big_r)], &options).unwrap();
    let edges = down(&first);
    assert_eq!(edges.len(), 8);
    let one = rounds(
        &moved(b, map).unwrap(),
        &[(rim, big_r), (walls, r)],
        &options,
    );
    let two = rounds(&moved(&first, map).unwrap(), &[(edges, r)], &options);
    [one, two].map(|after| {
        let after = after.unwrap();
        sound(map.name, &after);
        assert_eq!(after.faces().len(), first.faces().len() + 8);
        vol(&first) - vol(&after)
    })
}

/// The report's box: 25 degrees, 8 round the top, then 1 or 3 down the corners. It lost
/// 103.717 and 166.471 mm3, and its moved copy was refused.
#[test]
fn a_drafted_box_and_its_moved_copies_lose_what_the_ball_cannot_reach() {
    let b = leaning_box(25.0, false);
    for (r, want, map) in [
        (1.0, 7.926_424_4, turned()),
        (3.0, 71.769_826_2, mirrored()),
    ] {
        for off in both_ways(&b, 25.0, [8.0, r], &map) {
            assert!((off - want).abs() < 1e-5, "{}, r {r}: {off}", map.name);
        }
    }
}

/// The same corner between NURBS faces: a setback took 103.717 mm3 where the ball leaves 7.926.
#[test]
fn a_smaller_round_between_leaning_nets_runs_on() {
    let b = on_nets(&leaning_box(25.0, false));
    for off in both_ways(&b, 25.0, [8.0, 1.0], &turned()) {
        assert!((off - 7.926_424_4).abs() < 1e-4, "{off}");
    }
}

/// The corner of 127 degrees between two walls leaning `lean` degrees, 30 high: the rim edges
/// that meet at it and the edge between the walls.
fn obtuse(lean: f64) -> (Brep, [V; 2], V) {
    let foot = [[0.0, 0.0], [90.0, -30.0], [100.0, 100.0], [-30.0, 90.0]];
    let b = drafted(&foot, lean.to_radians(), 30.0, 1.0);
    // the walls draw in `z tan(lean)`, and their edge that over sqrt(1.6) in x and in y
    let c = |z: f64| z * fmath::tan(lean.to_radians()) / 1.6_f64.sqrt();
    let t = c(30.0);
    (
        b,
        [[t + 45.0, t - 15.0, 30.0], [t - 15.0, t + 45.0, 30.0]],
        [c(10.0), c(10.0), 10.0],
    )
}

/// `asks` rounded on `b`, with no NURBS face read as the plane or cylinder it is where `bare`.
fn rounds_bare(
    b: &Brep,
    groups: &[(Vec<EdgeId>, f64)],
    bare: bool,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let asks: Vec<BlendAsk> = groups
        .iter()
        .map(|(edges, r)| BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(mm(*r)),
            section: Section::Circle,
        })
        .collect();
    let doc = Document::default();
    let settings = Settings::new()
        .with_geometry_promotion_disabled(bare)
        .with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &BlendOptions::default(), &mut cx).map(|d| d.done.body)
}

/// Row `PF8757`: beside an obtuse corner's walls stored as nets, their edges too, the smaller
/// round runs on along the rim's mitre as between planes, in one blend and in turn, where nets
/// may be read as the planes and cylinders they are. Where they may not, the corner is refused
/// (row `PF8757`, open) or right: never another body. Two of these took 10.427 and 2.910 mm3 too
/// much without a word, one 8.318. The volumes the ball cannot reach are integrated without a
/// kernel.
#[test]
fn a_smaller_round_at_an_obtuse_corner_of_nets_runs_on() {
    let mut wrong = Vec::new();
    for (lean, big_r, r, want) in [
        (15.0, 6.0, 3.0, 8.552_106_8),
        (15.0, 4.0, 1.0, 0.970_127_9),
        (15.0, 6.0, 1.0, 0.949_411_1),
        (35.0, 6.0, 3.0, 6.144_441_0),
        (25.0, 6.0, 1.0, 0.836_256_0),
    ] {
        let (b, rim, wall) = obtuse(lean);
        let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
        let before = rounds_bare(&b, &[(edges_at(&b, &rim), big_r)], false, Proofs::Prove).unwrap();
        let (whole, rounded) = (twin(&b), twin(&before));
        let one = [
            (edges_at(&whole, &rim), big_r),
            (edges_at(&whole, &[wall]), r),
        ];
        let turn = chain_at(&rounded, &edges_at(&rounded, &[wall]), PI / 90.0);
        let turn = [(turn, r)];
        for (bare, proofs) in [
            (false, Proofs::Prove),
            (false, Proofs::Sample),
            (true, Proofs::Prove),
            (true, Proofs::Sample),
        ] {
            for (what, on, asked) in [("one", &whole, &one[..]), ("turn", &rounded, &turn[..])] {
                let at = format!("lean {lean}, {big_r} then {r}, {what}, bare {bare}, {proofs:?}");
                let after = match rounds_bare(on, asked, bare, proofs) {
                    Ok(after) => after,
                    Err(_) if bare => continue,
                    Err(e) => {
                        wrong.push(format!("{at}: {e:?}"));
                        continue;
                    }
                };
                let off = vol(&before) - vol(&after);
                if (off - want).abs() > 2e-5 {
                    wrong.push(format!("{at}: {off} for {want}"));
                }
                if proofs == Proofs::Prove {
                    let report =
                        with_cx(|cx| scx_check::check(&after, cx, scx_check::Scope::Full)).unwrap();
                    if !report.is_clean() {
                        wrong.push(format!("{at}: {report:?}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
