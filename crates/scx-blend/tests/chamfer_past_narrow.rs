// Written for solidcorex. Apache-2.0.
//! Chamfers that reach over several narrow faces in a row (row `PF13048`): on two edges beside one
//! another and on one alone, up to the face behind the last narrow one, at every size.
//!
//! The truth: the part stands upright on its outline, so what is left is the outline less the
//! triangle each chamfer takes off, times the height. Between the places where two of the lines
//! meet or one ends, the length of an upright line inside is linear, so the area is a sum of
//! trapezoids.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::sc::{edge_at, extrude_xy, frame, mm, polygon, vol, with_cx};
use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::Scope;
use scx_make::loft::{Loft, LoftRules, Section as LoftSection, loft};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

type P = [f64; 2];
type Seg = [P; 2];

const HIGH: f64 = 10.0;
const WIDE: f64 = 25.0;
/// The picked corners: the first beside the narrow faces, the other across the flat between them.
const FIRST: P = [1.1, 0.9];
const OTHER: P = [0.0, 3.5];
/// The flat is 2.823 wide: the first size is narrower, the others go over it whole.
const SIZES: [f64; 5] = [2.2, 3.3, 3.7, 4.3, 4.9];

/// A 25 x 25 outline whose corner is cut by the flat from [`OTHER`] to [`FIRST`] and the narrow
/// faces from there over `past` to the long face it ends on.
fn outline(past: &[P]) -> Vec<P> {
    let (&last, between) = past.split_last().unwrap();
    let mut out = vec![
        last,
        [WIDE, last[1]],
        [WIDE, WIDE],
        [0.0, WIDE],
        OTHER,
        FIRST,
    ];
    out.extend(between);
    out
}

/// One to four narrow faces in a row.
fn rows() -> [Vec<P>; 4] {
    [
        vec![[3.4, 0.0]],
        vec![[2.3, 0.3], [3.6, 0.0]],
        vec![[2.0, 0.42], [3.0, 0.1], [4.2, 0.0]],
        vec![[1.8, 0.5], [2.6, 0.22], [3.6, 0.06], [4.8, 0.0]],
    ]
}

fn taken_by(outline: &[P], p: P, d: f64) -> [P; 3] {
    let n = outline.len();
    let i = outline.iter().position(|q| *q == p).unwrap();
    let along = |q: P| {
        let v = [q[0] - p[0], q[1] - p[1]];
        let long = fmath::hypot(v[0], v[1]);
        [p[0] + v[0] * d / long, p[1] + v[1] * d / long]
    };
    [
        p,
        along(outline[(i + 1) % n]),
        along(outline[(i + n - 1) % n]),
    ]
}

fn sides(points: &[P]) -> Vec<Seg> {
    (0..points.len())
        .map(|i| [points[i], points[(i + 1) % points.len()]])
        .collect()
}

/// Where the lines cross the upright line at `x`, upwards.
fn crossed(sides: &[Seg], x: f64) -> Vec<f64> {
    let mut out: Vec<f64> = sides
        .iter()
        .filter(|[a, b]| (a[0] < x) != (b[0] < x))
        .map(|[a, b]| a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0]))
        .collect();
    out.sort_by(f64::total_cmp);
    out
}

/// The volume left of the part over `points` with chamfers `d` on the corners `picks`.
fn left(points: &[P], picks: &[P], d: f64) -> f64 {
    let part = sides(points);
    let cuts: Vec<Vec<Seg>> = picks
        .iter()
        .map(|&p| sides(&taken_by(points, p, d)))
        .collect();
    let all: Vec<Seg> = part.iter().chain(cuts.iter().flatten()).copied().collect();
    let mut stops: Vec<f64> = all.iter().map(|s| s[0][0]).collect();
    for (i, [a, b]) in all.iter().enumerate() {
        for [p, q] in &all[i + 1..] {
            let (u, v) = ([b[0] - a[0], b[1] - a[1]], [q[0] - p[0], q[1] - p[1]]);
            let over = u[0] * v[1] - u[1] * v[0];
            if over.abs() > 1e-12 {
                let at = ((p[0] - a[0]) * v[1] - (p[1] - a[1]) * v[0]) / over;
                if (0.0..=1.0).contains(&at) {
                    stops.push(a[0] + at * u[0]);
                }
            }
        }
    }
    stops.sort_by(f64::total_cmp);
    let inside = |x: f64| -> f64 {
        let mut gone: Vec<[f64; 2]> = cuts
            .iter()
            .filter_map(|c| <[f64; 2]>::try_from(crossed(c, x)).ok())
            .collect();
        gone.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let mut sum = 0.0;
        for run in crossed(&part, x).as_chunks::<2>().0 {
            let mut from = run[0];
            for [lo, hi] in &gone {
                sum += (lo.min(run[1]) - from).max(0.0);
                from = from.max(*hi);
            }
            sum += (run[1] - from).max(0.0);
        }
        sum
    };
    let area: f64 = stops
        .windows(2)
        .filter(|w| w[1] - w[0] > 1e-13)
        .map(|w| (w[1] - w[0]) * inside(0.5 * (w[0] + w[1])))
        .sum();
    area * HIGH
}

fn part(points: &[P], nets: bool) -> Brep {
    let b = extrude_xy(polygon(points), Vec::new(), 0.0, HIGH);
    if !nets {
        return b;
    }
    let all: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
    scx_bodyq::nurbs_twin_of(&b, &all).unwrap().body
}

fn chamfered(b: &Brep, picks: &[P], d: f64, proofs: Proofs) -> Result<f64, InsertError> {
    let asks = [BlendAsk {
        edges: picks
            .iter()
            .map(|p| edge_at(b, [p[0], p[1], 0.5 * HIGH]))
            .collect(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }];
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(b, &asks, &BlendOptions::default(), &mut cx)?
        .done
        .body;
    let full = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert!(full.is_clean(), "{picks:?} {d} {proofs:?}: {full:?}");
    Ok(vol(&out))
}

/// Every wrong answer for `picks` on `points`, in both modes, on planes and on nets.
fn wrong(points: &[P], picks: &[P], sizes: &[f64]) -> Vec<String> {
    let mut out = Vec::new();
    for nets in [false, true] {
        let b = part(points, nets);
        for &d in sizes {
            let want = left(points, picks, d);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let what = || format!("{} faces, {picks:?}, {d}, nets {nets}", points.len());
                match chamfered(&b, picks, d, proofs) {
                    Ok(got) if (got - want).abs() <= 1e-6 => {}
                    Ok(got) => out.push(format!("{}: {got:.9}, not {want:.9}", what())),
                    Err(e) => out.push(format!("{}: {e:.160}", what())),
                }
            }
        }
    }
    out
}

/// The sum of trapezoids against closed forms: the square corner far from the narrow faces loses
/// `d^2 / 2`, and two corners that far apart lose it twice.
#[test]
fn the_truth_is_the_area_by_hand() {
    for past in rows() {
        let points = outline(&past);
        let whole = 0.5
            * sides(&points)
                .iter()
                .map(|[a, b]| a[0] * b[1] - a[1] * b[0])
                .sum::<f64>();
        let far = [[WIDE, WIDE], [0.0, WIDE]];
        for d in SIZES {
            for (n, far) in [(1_u8, &far[..1]), (2, &far[..])] {
                let want = HIGH * (whole - 0.5 * d * d * f64::from(n));
                let got = left(&points, far, d);
                assert!((got - want).abs() < 1e-9, "{n}, {d}: {got}, not {want}");
            }
        }
    }
}

#[test]
fn two_chamfers_reach_over_narrow_faces_in_a_row_in_both_orders() {
    let mut bad = Vec::new();
    for past in rows() {
        for picks in [[FIRST, OTHER], [OTHER, FIRST]] {
            bad.extend(wrong(&outline(&past), &picks, &SIZES));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

#[test]
fn one_chamfer_reaches_over_narrow_faces_in_a_row() {
    let mut bad = Vec::new();
    for past in rows() {
        bad.extend(wrong(&outline(&past), &[FIRST], &[1.4, 2.2, 3.3, 3.7, 4.9]));
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The third face ends at the foot of a wall that stands out: chamfers clear of it build, and those
/// that would cut under the wall are refused.
#[test]
fn a_wall_behind_the_narrow_faces_is_not_cut() {
    let points = [
        [4.8, -3.0],
        [WIDE, -3.0],
        [WIDE, WIDE],
        [0.0, WIDE],
        OTHER,
        FIRST,
        [2.3, 0.3],
        [3.6, 0.0],
        [4.8, 0.0],
    ];
    let bad = wrong(&points, &[FIRST, OTHER], &[3.3, 3.7]);
    assert!(bad.is_empty(), "{}", bad.join("\n"));
    let b = part(&points, false);
    for picks in [&[FIRST][..], &[FIRST, OTHER]] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            assert!(chamfered(&b, picks, 6.5, proofs).is_err(), "{picks:?}");
        }
    }
}

/// The wall after one narrow face is ruled from `(3.5, -0.03)` at the foot to `(3.5, -0.39)` at the top:
/// in the middle of the edge between them it turns away, and at the top it turns out. The two chamfers
/// are refused, whichever comes first and whichever way up the part stands.
#[test]
fn a_wall_that_turns_away_only_along_part_of_the_edge_is_no_way_on() {
    let section = |z: f64, y: f64| {
        let points = [
            [3.5, y],
            [WIDE, y],
            [WIDE, WIDE],
            [0.0, WIDE],
            OTHER,
            FIRST,
            [2.3, 0.3],
        ];
        LoftSection::new(
            frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            polygon(&points),
        )
    };
    for [low, high] in [[-0.03, -0.39], [-0.39, -0.03]] {
        let b = with_cx(|cx| {
            let sections = [section(0.0, low), section(HIGH, high)];
            loft(&sections, &Loft::new(LoftRules::for_new_loft()), cx)
                .unwrap()
                .body
        });
        for picks in [[FIRST, OTHER], [OTHER, FIRST]] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let got = chamfered(&b, &picks, 2.2, proofs);
                assert!(
                    matches!(got, Err(InsertError::TooLarge { .. })),
                    "{low}, {picks:?}: {got:?}"
                );
                // over the whole flat each is built by itself, and the one over the wall is refused
                assert!(
                    chamfered(&b, &picks, 3.7, proofs).is_err(),
                    "{low}, {picks:?}"
                );
            }
        }
    }
}
