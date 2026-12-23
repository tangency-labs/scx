// Written for solidcorex. Apache-2.0.
//! Row `PF7072` (a case-lab report, `disc_rim_overflow`): a disc `r 50`, 20 high, with a bite
//! `r 10` cut through it about a point of its rim, its top rim blended. Where the bite leaves
//! the wall's own seam, the seam ends on the rim and the rim is two edges between the same top
//! and the same wall. Its blend is one band all the same: one face, running over the seam,
//! which ends on that face's rail. The seam stays where the body has it.
//!
//! The volumes are derived here, not read from scx: the part turned whole, `2 pi ∫ rho h(rho)`,
//! less the bite, `∫ 2 theta(rho) rho h(rho)` with `theta` the bite's half-angle at `rho`, both by
//! tanh-sinh quadrature over the smooth pieces of the height `h`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EdgeOverflow, Size, blend_with};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

/// The disc's radius and height, and the bite's radius.
const R: f64 = 50.0;
const H: f64 = 20.0;
const B: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_doc(Document::default(), proofs, f)
}

fn with_doc<T>(doc: Document, proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A disc about `(x, 0)` whose wall's seam stands at `seam` degrees, less a bite about each of
/// the rim's points at `bites` degrees.
fn disc(x: f64, seam: f64, bites: &[f64]) -> Brep {
    disc_in(Document::default(), x, seam, bites)
}

fn disc_in(doc: Document, x: f64, seam: f64, bites: &[f64]) -> Brep {
    with_doc(doc, Proofs::Sample, |cx| {
        let at = |x: f64, y: f64, z: f64, turn: f64| {
            let (s, c) = fmath::sin_cos(turn.to_radians());
            Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap()
        };
        let mut body = scx_make::cylinder(&at(x, 0.0, 0.0, seam), mm(R), mm(H), cx)
            .unwrap()
            .body;
        for a in bites {
            let (s, c) = fmath::sin_cos(a.to_radians());
            let hole = at(x + R * c, R * s, -1.0, 0.0);
            let bite = scx_make::cylinder(&hole, mm(B), mm(H + 2.0), cx)
                .unwrap()
                .body;
            body = boolean(&body, &bite, BooleanOp::Subtract, cx).unwrap().body;
        }
        body
    })
}

/// The top rim's edges: the arcs of the disc's radius at its height.
fn rim(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } => (c.radius().mm() - R).abs() < 1e-9 && (c.frame().origin().z - H).abs() < 1e-9,
            _ => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// What is asked of the rim.
#[derive(Debug, Clone, Copy)]
enum Ask {
    Round(f64, EdgeOverflow),
    Bevel(f64),
}

fn blended(body: &Brep, edges: Vec<EdgeId>, ask: Ask, proofs: Proofs) -> Result<Brep, String> {
    blended_in(Document::default(), body, edges, ask, proofs)
}

fn blended_in(
    doc: Document,
    body: &Brep,
    edges: Vec<EdgeId>,
    ask: Ask,
    proofs: Proofs,
) -> Result<Brep, String> {
    let (size, section, law) = match ask {
        Ask::Round(r, law) => (Size::Radius(mm(r)), Section::Circle, law),
        Ask::Bevel(d) => (
            Size::Chamfer(Chamfer::Equal(mm(d))),
            Section::Chord,
            EdgeOverflow::default(),
        ),
    };
    let asks = [BlendAsk {
        edges,
        size,
        section,
    }];
    let opts = BlendOptions {
        edge_overflow: law,
        ..BlendOptions::default()
    };
    with_doc(doc, proofs, |cx| blend_with(body, &asks, &opts, cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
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

/// `∫ g` over `[a, b]` by tanh-sinh quadrature, halving the step until two agree to 1e-14.
fn tanh_sinh(g: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let (c, m) = (f64::midpoint(a, b), (b - a) / 2.0);
    let sum = |h: f64| {
        let mut s = 0.0;
        for k in 0..100_000 {
            let t = f64::from(k) * h;
            let u = PI / 2.0 * fmath::sinh(t);
            let w = PI / 2.0 * fmath::cosh(t) / (fmath::cosh(u) * fmath::cosh(u));
            let x = fmath::tanh(u);
            if w < 1e-300 || 1.0 - x.abs() < 1e-17 {
                break;
            }
            s += w * g(c + m * x);
            if k > 0 {
                s += w * g(c - m * x);
            }
        }
        s * h * m
    };
    let (mut h, mut last) = (1.0, f64::NAN);
    for _ in 0..12 {
        let v = sum(h);
        if (v - last).abs() <= 1e-14 * v.abs() {
            return v;
        }
        last = v;
        h /= 2.0;
    }
    last
}

/// The blended disc's volume less `bites` bites that do not meet (module docs).
fn truth(ask: Ask, bites: f64) -> f64 {
    // where the blend leaves the top, where it leaves the part, and the height between
    let (from, to, h): (f64, f64, Box<dyn Fn(f64) -> f64>) = match ask {
        Ask::Round(r, law) => {
            let z = H - r;
            // past the wall the ball keeps the bottom rim, or rolls on to the bottom
            let run = if r > H { (r * r - z * z).sqrt() } else { r };
            let c = match law {
                EdgeOverflow::RollPast => R - r,
                _ => R - run,
            };
            let arc = move |x: f64| z + (r * r - (x - c) * (x - c)).max(0.0).sqrt();
            (c, c + run, Box::new(arc))
        }
        Ask::Bevel(d) => (R - d, R, Box::new(move |x: f64| H - (x - (R - d)))),
    };
    let theta = |x: f64| fmath::acos(((x * x + R * R - B * B) / (2.0 * R * x)).clamp(-1.0, 1.0));
    let ring = |x: f64| 2.0 * PI * x;
    let lost = |x: f64| bites * 2.0 * theta(x) * x;
    let reach = R - B;
    let mut v = PI * from * from * H;
    v += tanh_sinh(|x| ring(x) * h(x), from, to);
    if from > reach {
        v -= tanh_sinh(|x| lost(x) * H, reach, from);
    }
    v - tanh_sinh(|x| lost(x) * h(x), from.max(reach), to)
}

/// The blend's own faces: on neither a plane nor the disc's or a bite's upright cylinder.
fn bands(b: &Brep) -> usize {
    b.faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)))
        .count()
}

const KEEP: EdgeOverflow = EdgeOverflow::KeepEdges;

/// The faces, edges and vertices of `b`.
fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// A blend over the bite, one band: the top, the bottom, the wall, the bite and the band. The
/// top rail and its vertex; the band's seam from there to a vertex on the band's outline; the
/// outline's two curves (on the wall and on the bite) between the bite's two corners; the
/// bottom rim's two; the two uprights at the corners.
const ONE_BAND: [usize; 3] = [5, 9, 6];

/// Blends the whole top rim of `body` and holds the result to one band, a clean check and the
/// derived volume.
fn one_band(name: &str, body: &Brep, edges: Vec<EdgeId>, ask: Ask, proofs: Proofs) {
    let out = blended(body, edges, ask, proofs).unwrap_or_else(|e| panic!("{name} {ask:?}: {e}"));
    assert_eq!(bands(&out), 1, "{name} {ask:?} {proofs:?}: bands");
    assert_eq!(counts(&out), ONE_BAND, "{name} {ask:?} {proofs:?}");
    let r = with_cx(proofs, |cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(r.list.is_empty(), "{name} {ask:?}: {:?}", r.list);
    assert!(r.undecided.is_empty(), "{name} {ask:?}: {:?}", r.undecided);
    let (got, want) = (vol(&out), truth(ask, 1.0));
    assert!(
        (got - want).abs() < 1e-9 * want,
        "{name} {ask:?}: {got} for {want}"
    );
}

const ROUND: Ask = Ask::Round(12.0, KEEP);
const BEVEL: Ask = Ask::Bevel(12.0);

/// The report's point: the rim's bite at -30 degrees, round 12, which built two bands.
#[test]
fn a_round_over_a_bite_is_one_band() {
    let b = disc(0.0, 0.0, &[-30.0]);
    one_band("-30", &b, rim(&b), ROUND, Proofs::Sample);
    one_band("prove", &b, rim(&b), ROUND, Proofs::Prove);
    let far = disc(2000.0, 0.0, &[-30.0]);
    one_band("x 2000", &far, rim(&far), ROUND, Proofs::Sample);
}

/// As the round, for the chamfer of the same size.
#[test]
fn a_chamfer_over_a_bite_is_one_band() {
    let b = disc(0.0, 0.0, &[-30.0]);
    one_band("-30", &b, rim(&b), BEVEL, Proofs::Sample);
    one_band("prove", &b, rim(&b), BEVEL, Proofs::Prove);
    let far = disc(2000.0, 0.0, &[-30.0]);
    one_band("x 2000", &far, rim(&far), BEVEL, Proofs::Sample);
    // the wall's seam in the middle of the bite, which the Boolean refused (row PF7106)
    let within = disc(0.0, -30.0, &[-30.0]);
    one_band("seam -30", &within, rim(&within), BEVEL, Proofs::Sample);
}

/// Where the bite stands about the rim, and where the wall's seam does, change no count.
#[test]
fn the_band_is_one_wherever_the_bite_stands() {
    for at in [
        -170.0, -150.0, -120.0, -90.0, -60.0, -45.0, -33.0, -27.0, -20.0, -12.0, -8.34, 0.0, 11.0,
        30.0, 90.0, 170.0,
    ] {
        let b = disc(0.0, 0.0, &[at]);
        one_band(&format!("at {at}"), &b, rim(&b), ROUND, Proofs::Sample);
    }
    for seam in [70.0, -30.0, 200.0] {
        let b = disc(0.0, seam, &[-30.0]);
        one_band(&format!("seam {seam}"), &b, rim(&b), ROUND, Proofs::Sample);
    }
}

/// Where the two links' forms are not shown to be one within what the document allows (here a
/// resolution so fine that a thousandth of it is under the bound's own rounding), each link is
/// built on its own form as it was: two bands parted by a section, the same solid. The check is
/// Full's but its face pairs, which take two minutes a body at that resolution.
#[test]
fn links_whose_forms_are_not_shown_one_keep_their_own_bands() {
    let doc = Document::with_resolution(Resolution::new(mm(1e-10)).unwrap());
    let b = disc_in(doc, 0.0, 0.0, &[-30.0]);
    for ask in [ROUND, BEVEL] {
        let out = blended_in(doc, &b, rim(&b), ask, Proofs::Sample)
            .unwrap_or_else(|e| panic!("{ask:?}: {e}"));
        assert_eq!(bands(&out), 2, "{ask:?}");
        assert_eq!(counts(&out), [6, 12, 8], "{ask:?}");
        let r = with_doc(doc, Proofs::Sample, |cx| {
            scx_check::check(&out, cx, Scope::Feature)
        })
        .unwrap();
        assert!(r.list.is_empty(), "{ask:?}: {:?}", r.list);
        let (got, want) = (vol(&out), truth(ask, 1.0));
        assert!(
            (got - want).abs() < 1e-9 * want,
            "{ask:?}: {got} for {want}"
        );
    }
}

/// Every size between the bite's radius and the wall's height.
#[test]
fn the_band_is_one_at_every_size() {
    let b = disc(0.0, 0.0, &[-30.0]);
    for r in [10.1, 11.0, 13.0, 16.0, 16.2, 18.0, 19.0, 19.9] {
        one_band("-30", &b, rim(&b), Ask::Round(r, KEEP), Proofs::Sample);
    }
}

/// The wall cut into two faces on its one cylinder is the same solid: the blend takes such a
/// split out (`own_splits`), and its band is one, within the bite's radius and past it. The
/// vertices the split leaves on the bottom rim, where nothing is asked, are the body's own.
#[test]
fn a_split_of_the_wall_leaves_one_band() {
    let b = split_wall();
    for r in [5.0, 12.0] {
        let ask = Ask::Round(r, KEEP);
        let out = blended(&b, rim(&b), ask, Proofs::Sample).unwrap();
        assert_eq!((bands(&out), out.faces().count()), (1, ONE_BAND[0]), "{r}");
        // the top rail within it is a ring: it holds one vertex, where the band's seam ends
        let ring = |v: scx_brep::Vertex<'_>| v.edges().any(|e| e.start().id() == e.end().id());
        for v in out
            .vertices()
            .filter(|v| v.edges().count() == 2 && !ring(*v))
        {
            assert!(
                v.point().z.abs() < 1e-9,
                "{r}: a vertex left at {:?}",
                v.point()
            );
        }
        let (got, want) = (vol(&out), truth(ask, 1.0));
        assert!((got - want).abs() < 1e-9 * want, "{r}: {got} for {want}");
    }
}

/// The disc bitten at -30 degrees, its wall cut into two faces by the plane `y = 0`: at the
/// seam's place and across from it.
fn split_wall() -> Brep {
    let body = disc(0.0, 0.0, &[-30.0]);
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - R).abs() < 1e-9))
        .unwrap()
        .id();
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cut = Surface::Plane(Plane::new(f));
    with_cx(Proofs::Sample, |cx| {
        split_faces(&body, &[wall], &[Tool::Surface(&cut)], cx)
            .unwrap()
            .body
    })
}
