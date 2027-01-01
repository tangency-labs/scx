// Written for solidcorex. Apache-2.0.
//! Rounds that end over a strip narrower than they are, where the end goes on past the strip as a
//! slope.
//!
//! The block is a profile in x and z, over y in [0, 11.83]. Its back is x = 0 down to z = 0, or
//! from z = 7.9 leans in to x = 2.3 at z = 0. There its end begins: a level strip 0.043 wide,
//! then a floor that falls away to x = 16.3. The back's edges on the side y = 0, or the leaning one
//! alone, are rounded by 1.37, so on that side the round ends past the strip.
//!
//! Asked to run on ([`EndStyle::RunOn`]) the rounds go down to the floor: strip and floor both cut them.
//! Under the rule before ([`EndStyle::AsBefore`]) the test holds the kernel's rule for a narrower end (row
//! PF8133), which is no claim that it is the right end there: a cap square to the edge at the strip's
//! far corner.
//!
//! **Truth.** At the depth `u` from the back the round takes `r - sqrt(r^2 - (r - u)^2)` off the
//! side. Below the lean `u` is the lesser of the depths from the back's two planes: the rounds meet
//! where they are equal. The leaning edge alone takes its own depth all the way up. [`taken`] sums
//! that over level rows of the profile, each row in closed form. A sum over lines alongside the edge
//! gives the same: 3.783858630 for the leaning edge alone and 5.931364492 for both, at 5 degrees.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, EndStyle, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, VertexId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{asin, hypot, tan};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

const TOP: f64 = 14.37;
/// Where the back starts to lean, and how far in it comes.
const LEAN_FROM: f64 = 7.9;
const LEAN: f64 = 2.3;
const STRIP: f64 = 0.043;
const LENGTH: f64 = 16.3;
const WIDTH: f64 = 11.83;
const R: f64 = 1.37;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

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

/// The back, and which of its edges are rounded.
#[derive(Clone, Copy, PartialEq)]
enum Back {
    Upright,
    LeansBoth,
    LeansLower,
}

/// What ends the round below.
#[derive(Clone, Copy, PartialEq)]
enum End {
    /// The strip and the floor.
    Both,
    /// The cap past the strip.
    Strip,
}

/// The back, the degrees the floor falls by, whether it is in two pieces, and what ends the round.
type Case = (Back, f64, bool, End);

/// The points of the back from the top down, then of the end, the floor falling by `slope` a unit.
fn profile(leans: bool, slope: f64, parted: bool) -> (Vec<[f64; 2]>, usize) {
    let mut out = vec![[0.0, TOP]];
    let foot = if leans { LEAN } else { 0.0 };
    if leans {
        out.push([0.0, LEAN_FROM]);
    }
    out.push([foot, 0.0]);
    let back = out.len();
    let from = foot + STRIP;
    out.push([from, 0.0]);
    // the floor's two pieces part under the round, 0.58 past the strip
    if parted {
        out.push([from + 0.58, -0.58 * slope]);
    }
    out.extend([[LENGTH, -(LENGTH - from) * slope], [LENGTH, TOP]]);
    (out, back)
}

fn block(profile: &[[f64; 2]]) -> Brep {
    let n = profile.len();
    let corners: Vec<Point3> = [0.0, WIDTH]
        .iter()
        .flat_map(|y| profile.iter().map(|[x, z]| Point3::new(*x, *y, *z)))
        .collect();
    let mut rings: Vec<Vec<usize>> = (0..n)
        .map(|i| vec![i, i + n, (i + 1) % n + n, (i + 1) % n])
        .collect();
    rings.push((0..n).collect());
    rings.push((n..2 * n).rev().collect());
    let rings: Vec<&[usize]> = rings.iter().map(Vec::as_slice).collect();
    with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx))
        .unwrap()
        .body
}

/// What the round takes at one place along the back, from the back to the depth `u`.
fn section(u: f64) -> f64 {
    let half =
        |w: f64| 0.5 * (w * (R * R - w * w).max(0.0).sqrt() + R * R * asin((w / R).min(1.0)));
    let u = u.clamp(0.0, R);
    R * u - half(R) + half(R - u)
}

/// The lean's direction: its rise and its run over its length.
fn lean() -> (f64, f64) {
    let long = hypot(LEAN_FROM, LEAN);
    (LEAN_FROM / long, LEAN / long)
}

/// What the rounds take at the height `z` past `x = from`.
fn row(back: Back, z: f64, from: f64) -> f64 {
    if back == Back::Upright {
        return section(R) - section(from);
    }
    // the depth from the leaning plane is `across x - down (LEAN_FROM - z)`
    let (across, down) = lean();
    let lean = |x: f64| across * x - down * (LEAN_FROM - z);
    // the upright plane is the nearer one up to here
    let meet = down * (z - LEAN_FROM) / (1.0 - across);
    if meet <= 0.0 || back == Back::LeansLower {
        return (section(R) - section(lean(from))) / across;
    }
    if meet >= R {
        return section(R);
    }
    section(meet) + (section(R) - section(lean(meet))) / across
}

/// Simpson's rule for `f` over `[a, b]`.
fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 4000;
    let h = (b - a) / f64::from(n);
    let weight = |i: i32| match i {
        i if i == 0 || i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    (0..=n)
        .map(|i| weight(i) * f(a + h * f64::from(i)))
        .sum::<f64>()
        * h
        / 3.0
}

/// What the rounds take of the block, ended below by `end`.
fn taken(back: Back, slope: f64, end: End) -> f64 {
    let leans = back != Back::Upright;
    let (across, down) = lean();
    let foot = if leans { LEAN } else { 0.0 };
    let edge = |z: f64| {
        if leans {
            LEAN * (1.0 - z / LEAN_FROM)
        } else {
            0.0
        }
    };
    let mut out = simpson(0.0, LEAN_FROM, |z| row(back, z, edge(z)));
    // above the bend, up to where the section is the same all the way
    let clear = match back {
        Back::Upright => LEAN_FROM,
        Back::LeansBoth => LEAN_FROM + R * (1.0 - across) / down,
        Back::LeansLower => TOP,
    };
    if clear > LEAN_FROM {
        out += simpson(LEAN_FROM, clear, |z| row(back, z, 0.0));
    }
    out += (TOP - clear) * section(R);
    let far = foot + STRIP;
    match end {
        // no deeper than the floor is three radii in, past every round
        End::Both => out + simpson(-3.0 * R * slope, 0.0, |z| row(back, z, far - z / slope)),
        End::Strip if leans => {
            // the cap rises from the strip's far corner square to the edge, to the round's depth
            let steep = LEAN_FROM / LEAN;
            let top = (R - across * far + down * LEAN_FROM) / (across * steep + down);
            out - simpson(0.0, top, |z| row(back, z, far + z * steep))
        }
        End::Strip => out,
    }
}

/// What the rounds take of the block whose floor falls by `degrees`, or how they are refused, where
/// that is not [`taken`] or the result no clean solid.
fn wrong((back, degrees, parted, end): Case, what: &str) -> Option<String> {
    let slope = tan(degrees.to_radians());
    let (points, foot) = profile(back != Back::Upright, slope, parted);
    let body = block(&points);
    let at = |[x, z]: [f64; 2]| -> VertexId {
        let p = Point3::new(x, 0.0, z);
        let v = body.vertices().find(|v| v.point().distance(p) < 1e-9);
        v.unwrap().id()
    };
    let corners: Vec<VertexId> = points.iter().take(foot).map(|p| at(*p)).collect();
    let edges = corners
        .windows(2)
        .skip(usize::from(back == Back::LeansLower))
        .map(|w| {
            let e = body
                .edges()
                .find(|e| w.iter().all(|v| e.ends().contains(v)));
            e.unwrap().id()
        })
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(R)),
        section: Section::Circle,
    };
    let want = taken(back, slope, end);
    let opts = BlendOptions {
        ends: match end {
            End::Both => EndStyle::RunOn,
            End::Strip => EndStyle::AsBefore,
        },
        ..BlendOptions::default()
    };
    let got = match with_cx(|cx| blend_with(&body, &[ask], &opts, cx)) {
        Ok(got) => got.done.body,
        Err(e) => return Some(format!("{what}: refused {}, by hand {want:.6}", e.name())),
    };
    let report = with_cx(|cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
    let clean = report.class == Class::Solid && report.list.is_empty();
    let took = vol(&body) - vol(&got);
    ((took - want).abs() >= 1e-6 || !clean)
        .then(|| format!("{what}: took {took:.6}, by hand {want:.6}, clean {clean}"))
}

fn holds(cases: &[(Case, &str)]) {
    let off: Vec<String> = cases.iter().filter_map(|(c, w)| wrong(*c, w)).collect();
    assert!(off.is_empty(), "{off:#?}");
}

/// The floor falling by 5 degrees, whole and in two pieces: strip and floor both cut the rounds
/// that run on.
#[test]
fn leaning_rounds_past_a_strip_are_cut_by_the_slope_in_all_its_pieces() {
    holds(&[
        ((Back::Upright, 5.0, false, End::Both), "upright"),
        ((Back::Upright, 5.0, true, End::Both), "upright, parted"),
        ((Back::LeansLower, 5.0, false, End::Both), "leaning alone"),
        (
            (Back::LeansLower, 5.0, true, End::Both),
            "leaning alone, parted",
        ),
        ((Back::LeansBoth, 5.0, false, End::Both), "both"),
        ((Back::LeansBoth, 5.0, true, End::Both), "both, parted"),
    ]);
}

/// The floor falling by 12 degrees, by the rule before a narrower end (row PF8133): the rounds end
/// square to the edge at the strip's far corner.
#[test]
fn leaning_rounds_past_a_strip_by_the_rule_before_are_capped_square_to_the_edge() {
    holds(&[
        ((Back::LeansLower, 12.0, false, End::Strip), "leaning alone"),
        ((Back::LeansBoth, 12.0, false, End::Strip), "both"),
    ]);
}
