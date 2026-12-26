// Written for solidcorex. Apache-2.0.
//! Two ovals that touch at one point, tapered alike and joined (row PF8602), at three fits of the
//! walls' nets. Each body is held to the integral of its section, worked here from the two ellipses.
//!
//! From the touch, one oval's foot rim runs beside the other's wall for some 0.0125 mm. Where it
//! leaves that wall it has already left the wall's own foot rim, which is `1 / cos(lean)` as far
//! off, by up to some 1e-4 mm along it.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, Face};
use scx_check::{Class, Scope};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Definition, DraftWall, Procedural, Surface};
use scx_taper::{Corner, Span, Taper, extrude};

/// An oval's semi-axes in `x` and `y`, and its centre on the `y` axis.
type Oval = ([f64; 2], f64);

/// The ovals' semi-axes in `x` and `y`, and their centres on the `y` axis: both end at (0, 15).
const TALL: Oval = ([10.0, 15.0], 0.0);
const WIDE: Oval = ([20.0, 7.5], 7.5);

/// `oval`, cut at its axis ends, raised `height` with the taper `degrees`, positive narrowing
/// upward.
fn raised(([a, b], y): Oval, height: f64, degrees: f64) -> Brep {
    let doc = Document::default();
    let ends = [[a, 0.0], [0.0, b], [-a, 0.0], [0.0, -b]].map(|[u, v]| Point2::new(u, v + y));
    // the major axis, and the minor's share of it
    let (major, ratio) = if a >= b {
        (Vec2::new(a, 0.0), b / a)
    } else {
        (Vec2::new(0.0, b), a / b)
    };
    let centre = Point2::new(0.0, y);
    let outer = (0..4)
        .map(|i| {
            let run = [ends[i], ends[(i + 1) % 4]];
            Segment::ellipse(centre, major, ratio, run, Sense::Forward)
        })
        .collect();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let frame = Frame::new(Point3::ORIGIN, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    extrude(
        &region,
        &frame,
        Span::new(Length::ZERO, Length::from_mm(height)),
        Taper::new(degrees.to_radians(), Corner::Extend),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// `body` with each wall's net fitted again, within `share` of the distance it was.
fn refitted(body: Brep, share: f64) -> Brep {
    let walls: Vec<_> = body.faces().map(Face::id).collect();
    let mut draft = body.into_draft();
    let mut fitted = 0;
    for id in walls {
        let face = draft.face_mut(id).unwrap();
        let Surface::Procedural(p) = &face.surface else {
            continue;
        };
        let Definition::DraftWall(w) = p.definition() else {
            panic!("a wall of another kind");
        };
        let (g, range) = (w.generator(), w.range());
        let finer =
            DraftWall::from_generator(&g, range, w.up(), w.slope(), w.heights(), w.aim() * share);
        face.surface = Surface::from(Procedural::new(finer.unwrap()).unwrap());
        fitted += 1;
    }
    assert_eq!(fitted, 4);
    draft.finish(&Document::default()).unwrap().0
}

/// 40-point Gauss-Legendre of `f` over `[lo, hi]`.
fn gauss(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    const N: u32 = 40;
    let n = f64::from(N);
    (0..N)
        .map(|i| {
            let mut x = fmath::cos(PI * (f64::from(i) + 0.75) / (n + 0.5));
            let mut slope = 0.0;
            for _ in 0..20 {
                let (mut p, mut q) = (1.0, x);
                for k in 2..=N {
                    let k = f64::from(k);
                    (p, q) = (q, ((2.0 * k - 1.0) * x * q - (k - 1.0) * p) / k);
                }
                slope = n * (x * q - p) / (x * x - 1.0);
                x -= q / slope;
            }
            let weight = 2.0 / ((1.0 - x * x) * slope * slope);
            weight * f(0.5 * (lo + hi) + 0.5 * (hi - lo) * x)
        })
        .sum::<f64>()
        * 0.5
        * (hi - lo)
}

fn halve(mut lo: f64, mut hi: f64, below: impl Fn(f64) -> bool) -> f64 {
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if below(m) { lo = m } else { hi = m }
    }
    0.5 * (lo + hi)
}

/// The point of `oval` at the angle `t`, moved in by `d` along the normal, and `dy/dt` there.
fn moved(([a, b], y): Oval, d: f64, t: f64) -> [f64; 3] {
    let (s, c) = (fmath::sin(t), fmath::cos(t));
    let n = fmath::hypot(b * c, a * s);
    let dn = (a * a - b * b) * s * c / n;
    [
        a * c - d * b * c / n,
        y + b * s - d * a * s / n,
        b * c - d * a * (c / n - s * dn / (n * n)),
    ]
}

/// The area of `oval` moved in by `d`, up to the angle `top` on both sides.
fn below(oval: Oval, d: f64, top: f64) -> f64 {
    // in eight pieces: over the wide oval's sharp end in one, the rule is 1e-6 off
    let step = (top + FRAC_PI_2) / 8.0;
    (0..8)
        .map(|i| {
            let from = step * f64::from(i) - FRAC_PI_2;
            gauss(from, from + step, |t| {
                let [x, _, dy] = moved(oval, d, t);
                2.0 * x * dy
            })
        })
        .sum()
}

/// The volume of the join: the wide oval 20 high whole, and the tall one 10 high below where the
/// two outlines cross. Above that the tall one is inside: they touch at its top.
fn volume(degrees: f64) -> f64 {
    let lean = fmath::tan(degrees.to_radians());
    let whole = |d: f64| below(WIDE, d, FRAC_PI_2);
    let union = |z: f64| {
        let d = z * lean;
        // the angle of `oval` at the height `y`
        let at = |oval, y: f64| halve(-FRAC_PI_2, FRAC_PI_2, |t| moved(oval, d, t)[1] < y);
        let wide = halve(-FRAC_PI_2, 0.0, |t| {
            let [x, y, _] = moved(WIDE, d, t);
            x < moved(TALL, d, at(TALL, y))[0]
        });
        let tall = at(TALL, moved(WIDE, d, wide)[1]);
        whole(d) + below(TALL, d, tall) - below(WIDE, d, wide)
    };
    gauss(0.0, 10.0, union) + gauss(10.0, 20.0, |z| whole(z * lean))
}

/// `a` and `b` joined under Sample: a solid nothing is found or left open in, `want` in volume.
fn joined(a: &Brep, b: &Brep, want: f64, what: &str) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body;
    let full = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    assert_eq!(full.class, Class::Solid, "{what}");
    assert!(full.list.is_empty() && full.undecided.is_empty(), "{what}");
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let got = mass(
        &body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .volume;
    // the integral is asked to 1e-10 of the volume, and its angles are halved to rounding
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{what}: {got} for {want}"
    );
}

/// The integral against the figures of a second one, worked apart from this file.
#[test]
fn the_integral_has_the_volumes_worked_apart() {
    for (degrees, want) in [
        (4.9, 10_255.414_378_4),
        (5.0, 10_224.064_765_7),
        (-5.0, 13_594.531_863_2),
    ] {
        let got = volume(degrees);
        assert!((got - want).abs() < 1e-6, "{degrees}: {got} for {want}");
    }
}

/// The walls fitted within a tenth of the zone as the taper gives them, and ten and a hundred
/// times closer: made at each, either body first, the walls' own or as NURBS. With the closer two
/// the join was refused (`LooseSpan`).
#[test]
fn touching_leaning_walls_join_at_each_of_three_fits() {
    for degrees in [4.9, -5.0] {
        let want = volume(degrees);
        let given = [raised(WIDE, 20.0, degrees), raised(TALL, 10.0, degrees)];
        for share in [1.0, 0.1, 0.01] {
            let own = given.clone().map(|b| refitted(b, share));
            let nets = own
                .each_ref()
                .map(|b| scx_bodyq::nurbs_twin(b, &[]).unwrap().body);
            for ([a, b], form) in [(&own, "own"), (&nets, "nets")] {
                let what = format!("{degrees} degrees, fit {share}, {form}");
                for (a, b, turned) in [(a, b, ""), (b, a, ", turned")] {
                    let what = format!("{what}{turned}");
                    joined(a, b, want, &what);
                }
            }
        }
    }
}
