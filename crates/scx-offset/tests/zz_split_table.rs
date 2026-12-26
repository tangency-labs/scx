// Written for solidcorex. Apache-2.0.
//! A look at PF10106: rounds and chamfers beside walls in several faces. Prints a table.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::print_stdout,
    clippy::type_complexity,
    clippy::disallowed_methods
)]
use core::f64::consts::PI;
use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;
use scx_surface::blend::Section;
fn mm(x: f64) -> Length {
    Length::from_mm(x)
}
fn cx<R>(s: &Settings, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, s, &mut scratch, &stop, &NoTrace))
}
fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_or(f64::NAN, |v| v.value)
}
#[derive(Clone, Copy, PartialEq, Debug)]
enum Kind {
    /// The top's front edge rounded.
    One,
    /// The top's front and left edges, mitred.
    Pair,
    /// The top's front and left edges beside an upright round: a chain.
    Chain,
    /// The top's front edge chamfered.
    Bevel,
}
/// 40/3, 10 and 20/3 rounds long, wide and high: the block of the row at round 3.
fn dims(r: f64) -> [f64; 3] {
    [40. / 3. * r, 10. * r, 20. / 3. * r]
}
fn blended(b: &Brep, size: Size2, on: impl Fn(Point3) -> bool) -> Brep {
    let edges: Vec<_> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8)
                .all(|i| on(curve.point(interval.min() + interval.length() * f64::from(i) / 8.))),
            EdgeShape::Collapsed => false,
        })
        .map(|e| e.id())
        .collect();
    let (size, section) = match size {
        Size2::R(r) => (Size::Radius(mm(r)), Section::Circle),
        Size2::C(c) => (Size::Chamfer(Chamfer::Equal(mm(c))), Section::Chord),
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    cx(&Settings::new(), |c| blend(b, &[ask], c))
        .unwrap()
        .done
        .body
        .compact()
        .0
}
#[derive(Clone, Copy)]
enum Size2 {
    R(f64),
    C(f64),
}
fn made(kind: Kind, r: f64) -> Brep {
    let [l, w, h] = dims(r);
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let b = cx(&Settings::new(), |c| scx_make::block(&f, [l, w, h].map(mm), c))
        .unwrap()
        .body;
    let e = 1e-9 * l;
    let front = move |p: Point3| p.y.abs() < e && (p.z - h).abs() < e;
    let left = move |p: Point3| p.x.abs() < e && (p.z - h).abs() < e;
    match kind {
        Kind::One => blended(&b, Size2::R(r), front),
        Kind::Bevel => blended(&b, Size2::C(r), front),
        Kind::Pair => blended(&b, Size2::R(r), move |p| front(p) || left(p)),
        Kind::Chain => {
            let up = blended(&b, Size2::R(2. * r), move |p| p.x.abs() < e && p.y.abs() < e);
            blended(&up, Size2::R(r), move |p| {
                (p.z - h).abs() < e && p.x < l - e && p.y < w - e
                    || (p.z - h).abs() < e && (p.y.abs() < e || p.x.abs() < e)
            })
        }
    }
}
/// The plane faces of `b` that lie at `at` along `n`.
fn flats(b: &Brep, n: Vec3, at: f64, tol: f64) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            f.uses()
                .all(|u| ((u.start().point() - Point3::ORIGIN).dot(n) - at).abs() < tol)
        })
        .map(|f| f.id())
        .collect()
}
fn cut(b: &Brep, faces: &[FaceId], at: Point3, n: Vec3, x: Vec3) -> Brep {
    let plane = Surface::Plane(scx_surface::Plane::new(Frame::new(at, n, x).unwrap()));
    cx(&Settings::new(), |c| {
        scx_boolean::split_faces(b, faces, &[scx_boolean::Tool::Surface(&plane)], c)
    })
    .unwrap()
    .body
    .compact()
    .0
}
/// `across`: where along x a wall is split, in parts of the block's length; `along`: how far from
/// the edge a split runs along the round, in rounds.
#[derive(Clone, Copy)]
struct Split {
    name: &'static str,
    lid: &'static [f64],
    front: &'static [f64],
    along: &'static [f64],
    /// the split along on the lid, on the front
    on: [bool; 2],
}
const fn s(
    name: &'static str,
    lid: &'static [f64],
    front: &'static [f64],
    along: &'static [f64],
    on: [bool; 2],
) -> Split {
    Split {
        name,
        lid,
        front,
        along,
        on,
    }
}
const SPLITS: &[Split] = &[
    s("none", &[], &[], &[], [false; 2]),
    s("lid1", &[0.5], &[], &[], [false; 2]),
    s("lid2", &[0.3, 0.7], &[], &[], [false; 2]),
    s("lid3", &[0.2, 0.5, 0.8], &[], &[], [false; 2]),
    s("front1", &[], &[0.5], &[], [false; 2]),
    s("both1", &[0.5], &[0.5], &[], [false; 2]),
    s("both1-off", &[0.4], &[0.6], &[], [false; 2]),
    s("both3-off", &[0.2, 0.5, 0.8], &[0.3, 0.6, 0.9], &[], [false; 2]),
    s("lid-along", &[], &[], &[1.5], [true, false]),
    s("both-along2", &[], &[], &[1.5, 2.5], [true; 2]),
    s("lid1-along", &[0.5], &[], &[1.5], [true, false]),
];
fn split(b: &Brep, r: f64, how: Split) -> Brep {
    let [l, _, h] = dims(r);
    let tol = 1e-7 * l;
    let y = Vec3::new(0., 1., 0.);
    let top = |b: &Brep| flats(b, Vec3::Z, h, tol);
    let front = |b: &Brep| flats(b, y, 0., tol);
    let mut b = b.clone();
    for &t in how.lid {
        b = cut(&b, &top(&b), Point3::new(t * l, 0., 0.), Vec3::X, y);
    }
    for &t in how.front {
        b = cut(&b, &front(&b), Point3::new(t * l, 0., 0.), Vec3::X, y);
    }
    for &t in how.along {
        if how.on[0] {
            b = cut(&b, &top(&b), Point3::new(0., t * r, 0.), y, Vec3::X);
        }
        if how.on[1] {
            b = cut(&b, &front(&b), Point3::new(0., 0., h - t * r), Vec3::Z, Vec3::X);
        }
    }
    b
}
/// What a mitre of two rounds takes twice: at each height the product of the two widths.
fn twice(a: f64, b: f64) -> f64 {
    let wide = |r: f64, t: f64| {
        if t < r {
            r - (r * r - (r - t) * (r - t)).sqrt()
        } else {
            0.
        }
    };
    let top = a.min(b);
    // (t = top u^2 takes out the root at the top)
    let n = 4000;
    let f = |u: f64| wide(a, top * u * u) * wide(b, top * u * u) * 2. * top * u;
    let step = 1. / f64::from(n);
    (0..=n)
        .map(|i| {
            let c = if i == 0 || i == n {
                1.
            } else if i % 2 == 1 {
                4.
            } else {
                2.
            };
            c * f(f64::from(i) * step)
        })
        .sum::<f64>()
        * step
        / 3.
}
/// By hand. `None` where the answer is a matter of choice, or not worked out.
fn truth(kind: Kind, r: f64, what: &str, d: f64) -> Option<f64> {
    let [l, w, h] = dims(r);
    let has = |x: &str| what.split('+').any(|p| p == x);
    if has("piece") {
        return None;
    }
    let by = |x: &str| if has(x) { d } else { 0. };
    let (w1, h1) = (w + by("front"), h + by("lid"));
    // asked itself: with both its walls about its own axis, else the way it is dragged
    let own = if !has("round") {
        r
    } else if has("lid") && has("front") {
        r + d
    } else {
        r - d
    }
    .max(0.);
    let a = (1. - PI / 4.) * own * own;
    match kind {
        Kind::One => Some(l * (w1 * h1 - a)),
        Kind::Bevel => {
            // the flat y + z' = c, z' down from the top; it moves out by `d` along its normal
            let c = r + by("front") + by("lid") - by("round") * 2_f64.sqrt();
            (c >= 0.).then_some(l * (w1 * h1 - c * c / 2.))
        }
        Kind::Pair => {
            // the front's round is asked; the left's keeps its size
            if has("round") && has("lid") && has("front") {
                return None;
            }
            let b = (1. - PI / 4.) * r * r;
            Some(l * w1 * h1 - a * l - b * w1 + twice(own, r))
        }
        Kind::Chain => {
            if has("round") || has("front") {
                return None;
            }
            // by Pappus round the upright of 2 r
            let big = 2. * r;
            let straight = (l - big) + (w - big);
            let turn = PI / 2. * (big * a - r * r * r * (5. / 6. - PI / 4.));
            Some((l * w - (1. - PI / 4.) * big * big) * h1 - a * straight - turn)
        }
    }
}
fn run(kind: Kind, r: f64, far: bool) {
    let [l, _, h] = dims(r);
    let tol = 1e-7 * l;
    let y = Vec3::new(0., 1., 0.);
    let s = || Settings::new().with_proofs(Proofs::Sample);
    for how in SPLITS {
        let b = split(&made(kind, r), r, *how);
        let (lid, front) = (flats(&b, Vec3::Z, h, tol), flats(&b, y, 0., tol));
        // the front edge's round: along x, above the front and before the lid
        let round: Vec<FaceId> = b
            .faces()
            .filter(|f| {
                let ps: Vec<_> = f.uses().map(|u| u.start().point()).collect();
                ps.iter().all(|p| p.y < r + tol && p.z > h - r - tol)
                    && ps.iter().any(|p| p.y > r - tol)
                    && ps.iter().any(|p| p.z < h - r + tol)
                    && ps.iter().any(|p| (p.x - l).abs() < tol)
                    && !lid.contains(&f.id())
                    && !front.contains(&f.id())
            })
            .map(|f| f.id())
            .collect();
        assert_eq!(round.len(), 1, "{kind:?} {}", how.name);
        let round_faces: Vec<FaceId> = b
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
            .map(|f| f.id())
            .collect();
        let mut asks = vec![
            ("round", round.clone()),
            ("round+lid", [&round[..], &lid].concat()),
            ("round+front", [&round[..], &front].concat()),
            ("round+lid+front", [&round[..], &lid, &front].concat()),
            ("lid", lid.clone()),
            ("front", front.clone()),
        ];
        if lid.len() > 1 {
            asks.push(("piece", vec![lid[0]]));
            asks.push(("round+piece", vec![round[0], lid[0]]));
        }
        let place = |b: &Brep| {
            if !far {
                return b.clone();
            }
            let doc = Document::default();
            let mut draft = b.edit();
            let by = Affine::translation(Vec3::new(1e5, 1e5, 1e5));
            draft.transform(&by, &doc).unwrap();
            draft.finish(&doc).unwrap().0
        };
        let mut bodies = vec![("plain", Some(place(&b)))];
        if !round_faces.is_empty() {
            let t = scx_bodyq::nurbs_twin_of(&b, &round_faces).ok();
            bodies.push(("only", t.map(|t| place(&t.body))));
        }
        let t = scx_bodyq::nurbs_twin(&b, &[]).ok();
        bodies.push(("nets", t.map(|t| place(&t.body))));
        for (what, faces) in &asks {
            for part in [0.1, 1. / 3., -0.1, -1. / 3., -1.] {
                let d = part * r;
                let want = truth(kind, r, what, d);
                for (label, body) in &bodies {
                    let Some(body) = body else {
                        println!("ROW {kind:?} {r} {far} {} {what} {part:.2} {label} - | NOTWIN", how.name);
                        continue;
                    };
                    for (mode, set) in [("prove", Settings::new()), ("sample", s())] {
                        let asked: Vec<_> = faces.iter().map(|&f| (f, mm(d))).collect();
                        let got = match cx(&set, |c| offset_faces(body, &asked, Join::Extend, c)) {
                            Ok(m) => {
                                let v = vol(&m.body);
                                let clean = cx(&Settings::new(), |c| {
                                    scx_check::check(&m.body, c, scx_check::Scope::Import)
                                        .is_ok_and(|r| r.is_clean())
                                });
                                let ok = want.map_or("UNKNOWN", |w| {
                                    if (v - w).abs() < 2e-7 * w { "RIGHT" } else { "WRONG" }
                                });
                                format!(
                                    "{ok}{} {v:.9e} {:.9e} f{}",
                                    if clean { "" } else { "-UNCLEAN" },
                                    want.unwrap_or(f64::NAN),
                                    m.body.faces().count()
                                )
                            }
                            Err(e) => format!(
                                "REFUSED {}",
                                format!("{e:?}").chars().take(110).collect::<String>()
                            ),
                        };
                        println!(
                            "ROW {kind:?} {r} {far} {} {what} {part:.2} {label} {mode} | {got}",
                            how.name
                        );
                    }
                }
            }
        }
    }
}
macro_rules! tables {
    ($($name:ident $kind:ident $r:literal $far:literal;)*) => {
        $(#[test] fn $name() { run(Kind::$kind, $r, $far); })*
    };
}
tables! {
    zz_one_3 One 3.0 false;
    zz_one_half One 0.5 false;
    zz_one_50 One 50.0 false;
    zz_one_3_far One 3.0 true;
    zz_one_50_far One 50.0 true;
    zz_pair_3 Pair 3.0 false;
    zz_pair_3_far Pair 3.0 true;
    zz_chain_3 Chain 3.0 false;
    zz_chain_50_far Chain 50.0 true;
    zz_bevel_3 Bevel 3.0 false;
    zz_bevel_half Bevel 0.5 false;
    zz_bevel_50_far Bevel 50.0 true;
}
