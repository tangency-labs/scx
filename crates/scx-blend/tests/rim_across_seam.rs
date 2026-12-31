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
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Proofs, Reads, Recorded};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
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
    band_surfaces(b).len()
}

/// The surfaces of those faces.
fn band_surfaces(b: &Brep) -> Vec<Surface> {
    b.faces()
        .map(|f| f.surface().clone())
        .filter(|s| !matches!(s, Surface::Plane(_) | Surface::Cylinder(_)))
        .collect()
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

/// The counts of a blend over `n` bites apart, one band ([`ONE_BAND`] for one): each more bite
/// parts the wall and the bottom rim again (its own face and one more of the wall's), with two
/// more curves on the band's outline, two on the bottom rim and two uprights.
fn over(n: usize) -> [usize; 3] {
    [3 + 2 * n, 3 + 6 * n, 2 + 4 * n]
}

/// Blends the whole top rim of `body` and holds the result to one band, a clean check and the
/// derived volume.
fn one_band(name: &str, body: &Brep, edges: Vec<EdgeId>, ask: Ask, proofs: Proofs) {
    one_band_over(1, name, body, edges, ask, proofs);
}

/// [`one_band`] over `n` bites apart.
fn one_band_over(n: u8, name: &str, body: &Brep, edges: Vec<EdgeId>, ask: Ask, proofs: Proofs) {
    let out = blended(body, edges, ask, proofs).unwrap_or_else(|e| panic!("{name} {ask:?}: {e}"));
    assert_eq!(bands(&out), 1, "{name} {ask:?} {proofs:?}: bands");
    assert_eq!(counts(&out), over(n.into()), "{name} {ask:?} {proofs:?}");
    let r = with_cx(proofs, |cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(r.list.is_empty(), "{name} {ask:?}: {:?}", r.list);
    assert!(r.undecided.is_empty(), "{name} {ask:?}: {:?}", r.undecided);
    let (got, want) = (vol(&out), truth(ask, f64::from(n)));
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

/// The rim of a disc at `x`, bitten at -30 degrees, under `ask` in a document so fine that a
/// thousandth of its resolution is under the rounding of the bound on two forms: no two links
/// are shown to be one there. Checked and measured; Full's check but its face pairs, which take
/// two minutes a body at that resolution.
fn over_a_bite_too_fine(x: f64, ask: Ask) -> Brep {
    let doc = Document::with_resolution(Resolution::new(mm(1e-10)).unwrap());
    let b = disc_in(doc, x, 0.0, &[-30.0]);
    let out = blended_in(doc, &b, rim(&b), ask, Proofs::Sample)
        .unwrap_or_else(|e| panic!("{ask:?}: {e}"));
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
    out
}

/// Where the two links' forms are not shown to be one ([`over_a_bite_too_fine`]) and their
/// records differ, each link is built on its own form: two bands parted by a section, the same
/// solid.
#[test]
fn links_whose_forms_are_not_shown_one_keep_their_own_bands() {
    for ask in [ROUND, BEVEL] {
        let out = over_a_bite_too_fine(100.0, ask);
        let on = band_surfaces(&out);
        assert!(
            matches!(&on[..], [a, b] if a != b),
            "{ask:?}: the case needs two records: {on:?}"
        );
        assert_eq!(counts(&out), [6, 12, 8], "{ask:?}");
    }
}

/// Two links read as one record are one band at any resolution: the section between them goes,
/// and its two ends stay on the rails.
#[test]
fn links_on_one_record_are_one_band_where_no_two_forms_are_shown_one() {
    for ask in [ROUND, BEVEL] {
        let out = over_a_bite_too_fine(0.0, ask);
        assert_eq!(bands(&out), 1, "{ask:?}");
        assert_eq!(counts(&out), [5, 11, 8], "{ask:?}");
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

/// Every size the bite's radius to the wall's height, and the chamfer.
const PAST_THE_BITE: [Ask; 4] = [Ask::Round(11.0, KEEP), ROUND, Ask::Round(19.0, KEEP), BEVEL];

/// Row PF7104: the wall's seam across from the bite, so that the rim is one edge with the
/// seam's end at its middle: the seam is not taken for the rim on the part filled again.
#[test]
fn a_seam_across_from_the_bite_is_not_the_rim() {
    for (x, seam, at) in [(0.0, 0.0, 180.0), (0.0, 150.0, -30.0), (2000.0, 0.0, 180.0)] {
        let b = disc(x, seam, &[at]);
        for ask in PAST_THE_BITE {
            let name = format!("x {x} seam {seam} at {at}");
            one_band(&name, &b, rim(&b), ask, Proofs::Sample);
        }
        one_band("prove", &b, rim(&b), ROUND, Proofs::Prove);
    }
}

/// Row PF7105: more bites than one, each larger than what the blend leaves of it on the top.
/// The rim is a run between each two of them, and the band is one all the same. The bites
/// across from each other hold one's own seam and the wall's within them; three leave the
/// wall's seam in a bite, on a run, or in the middle of one.
#[test]
fn a_blend_over_several_bites_is_one_band() {
    let bites: [&[f64]; 5] = [
        &[-30.0, 60.0],
        &[-30.0, 150.0],
        &[0.0, 180.0],
        &[-30.0, 90.0, 210.0],
        &[0.0, 40.0, 200.0],
    ];
    for at in bites {
        let n = u8::try_from(at.len()).unwrap();
        let b = disc(0.0, 0.0, at);
        for ask in PAST_THE_BITE {
            one_band_over(n, &format!("{at:?}"), &b, rim(&b), ask, Proofs::Sample);
        }
    }
    let b = disc(0.0, 0.0, &[-30.0, 60.0]);
    one_band_over(2, "prove", &b, rim(&b), ROUND, Proofs::Prove);
    let far = disc(2000.0, 0.0, &[-30.0, 60.0]);
    one_band_over(2, "x 2000", &far, rim(&far), ROUND, Proofs::Sample);
}

/// Row PF7107: the bitten disc as nets (its NURBS twin), its rim blended by every size: each is
/// built on the planes and cylinders the nets are proved to be, a small one too, so the solid,
/// its counts and its one band are the analytic disc's.
#[test]
fn a_bitten_discs_nurbs_twin_is_blended_as_the_disc() {
    let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let b = twin(&disc(0.0, 0.0, &[-30.0]));
    let small = [Ask::Round(5.0, KEEP), Ask::Bevel(5.0)];
    for ask in PAST_THE_BITE.into_iter().chain(small) {
        one_band("twin", &b, rim(&b), ask, Proofs::Sample);
    }
    one_band("twin, prove", &b, rim(&b), ROUND, Proofs::Prove);
    for law in [KEEP, EdgeOverflow::RollPast] {
        let ask = Ask::Round(22.0, law);
        let out = blended(&b, rim(&b), ask, Proofs::Sample).unwrap();
        assert_eq!((bands(&out), counts(&out)), (1, [4, 6, 4]), "{ask:?}");
        let (got, want) = (vol(&out), truth(ask, 1.0));
        assert!(
            (got - want).abs() < 1e-9 * want,
            "{ask:?}: {got} for {want}"
        );
    }
    let across = twin(&disc(0.0, 0.0, &[180.0]));
    one_band("twin, 180", &across, rim(&across), ROUND, Proofs::Sample);
    let two = twin(&disc(0.0, 0.0, &[-30.0, 60.0]));
    one_band_over(2, "twin", &two, rim(&two), ROUND, Proofs::Sample);
}

/// With geometry promotion off no net is read as the cylinder it is: the twin's round past the
/// bite keeps its named refusal, and a small one is built on the nets.
#[test]
fn a_twin_is_left_on_its_nets_with_promotion_off() {
    let b = scx_bodyq::nurbs_twin(&disc(0.0, 0.0, &[-30.0]), &[])
        .unwrap()
        .body;
    let run = |r: f64| {
        let doc = Document::default();
        let settings = Settings::new().with_geometry_promotion_disabled(true);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: rim(&b),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        blend_with(&b, &asks, &BlendOptions::default(), cx).map(|d| d.done.body)
    };
    let past = run(12.0).map(|b| counts(&b));
    assert!(
        matches!(
            past,
            Err(scx_blend::InsertError::Geom {
                cause: scx_blend::GeomError::RunOut { .. },
                ..
            })
        ),
        "{past:?}"
    );
    let small = run(5.0).unwrap();
    let nets = small
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)));
    assert!(nets.count() >= 4);
}

/// The disc bitten at -30 degrees with a blind elliptic pocket 3 deep in its underside, clear of the bite and of the rim. With
/// `mouth` the pocket's mouth is rounded by 0.5, four procedural faces beside the bottom. Then
/// its NURBS twin, those faces kept.
fn pocketed_twin(mouth: bool) -> Brep {
    use scx_make::{Span, extrude};
    use scx_num::frame::Sense;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_planar::{Region, Segment};

    let c = Point2::new(-20.0, 10.0);
    let ends = [(4.0, 0.0), (0.0, 3.0), (-4.0, 0.0), (0.0, -3.0)]
        .map(|(x, y)| Point2::new(c.x + x, c.y + y));
    let next = ends.into_iter().cycle().skip(1);
    let hole = ends
        .into_iter()
        .zip(next)
        .map(|(a, b)| {
            let to = [a, b];
            Segment::ellipse(c, Vec2::new(4.0, 0.0), 0.75, to, Sense::Forward)
        })
        .collect();
    let res = Document::default().resolution();
    let hole = Region::new(hole, vec![], res).unwrap();
    let body = with_cx(Proofs::Sample, |cx| {
        let part = disc(0.0, 0.0, &[-30.0]);
        let pocket = extrude(&hole, &Frame::WORLD, Span::new(mm(-1.0), mm(3.0)), cx)
            .unwrap()
            .body;
        boolean(&part, &pocket, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let body = if mouth {
        let edges = mouth_of(&body);
        assert_eq!(edges.len(), 4);
        blended(
            &body,
            edges,
            Ask::Round(0.5, EdgeOverflow::default()),
            Proofs::Sample,
        )
        .unwrap()
    } else {
        body
    };
    let keep: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(keep.len(), if mouth { 4 } else { 0 });
    scx_bodyq::nurbs_twin(&body, &keep).unwrap().body
}

/// `body` without its edges' records of zero, which say what no record does.
fn unrecorded(body: &Brep) -> Brep {
    let mut d = body.edit();
    for e in body.edges() {
        if e.accuracy().is_some_and(|r| r.acc.length() == mm(0.0)) {
            d.edge_mut(e.id()).unwrap().accuracy = None;
        }
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The edges about the pocket of [`pocketed_twin`] on the bottom.
fn mouth_of(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.mid(), interval.max()]
                    .iter()
                    .all(|&t| {
                        let q = curve.point(t);
                        q.z.abs() < 1e-9 && fmath::hypot(q.x + 20.0, q.y - 10.0) < 5.0
                    })
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// [`pocketed_twin`] with a rounded mouth, one edge of which, far from the rim, records `acc` mm
/// on `basis`, and that edge.
fn mouth_recorded(acc: f64, basis: Basis) -> (Brep, EdgeId) {
    let b = pocketed_twin(true);
    let e = *mouth_of(&b).first().unwrap();
    let mut d = b.edit();
    d.edge_mut(e).unwrap().accuracy = Some(std::sync::Arc::new(Recorded {
        acc: Accuracy::new(mm(acc)).unwrap(),
        basis,
    }));
    let b = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    (b, e)
}

/// A certificate that an edge lies on the intersection of its faces' surfaces exactly.
fn on_the_intersection() -> Cert {
    Cert {
        claim: Claim::CurveToIntersection,
        bound: mm(0.0),
        method: Method::Interval,
        reads: Reads::NONE,
    }
}

/// The bottom of `body`: the face with every pocket edge on it.
fn bottom_is_a_net(body: &Brep) -> bool {
    let mouth = mouth_of(body);
    body.faces()
        .filter(|f| f.loops().len() == 2 && f.uses().any(|u| mouth.contains(&u.edge().id())))
        .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
}

/// The rim of `b`, a [`pocketed_twin`], blended: one more face, on a torus or a cone, a clean
/// check, and the material the plain bitten disc loses.
fn blended_beside_the_pocket(name: &str, b: &Brep, ask: Ask) -> Brep {
    let out =
        blended(b, rim(b), ask, Proofs::Sample).unwrap_or_else(|e| panic!("{name} {ask:?}: {e}"));
    assert_eq!(out.faces().count(), b.faces().count() + 1, "{name} {ask:?}");
    let exact =
        |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Torus(_) | Surface::Cone(_));
    assert_eq!(out.faces().filter(exact).count(), 1, "{name} {ask:?}");
    let r = with_cx(Proofs::Sample, |cx| {
        scx_check::check(&out, cx, Scope::Feature)
    })
    .unwrap();
    assert!(r.list.is_empty(), "{name} {ask:?}: {:?}", r.list);
    // the disc less the bite, the lens of two circles
    let whole = {
        let t = fmath::acos(B / (2.0 * R));
        let lens = B * B * t + R * R * (PI - 2.0 * t) - B * (R * R - B * B / 4.0).sqrt();
        (PI * R * R - lens) * H
    };
    let (got, want) = (vol(b) - vol(&out), whole - truth(ask, 1.0));
    assert!(
        (got - want).abs() < 1e-9 * whole,
        "{name} {ask:?}: took {got} for {want}"
    );
    out
}

/// Row PF7107, t2 1246H: the faces beside the bite's wall go on their planes with no edge met
/// again, so what stands across their other edges is not asked: a pocket far from the blend,
/// whose rounded mouth is procedural, stops neither a small blend nor one past the bite.
#[test]
fn a_procedural_round_across_the_bottom_does_not_stop_the_rim() {
    let sizes = [Ask::Round(5.0, KEEP), Ask::Bevel(5.0), ROUND];
    let bodies = [
        ("sharp mouth", pocketed_twin(false)),
        ("round mouth", pocketed_twin(true)),
        // the pass before asked for edges with no record at all, and then failed the edit
        ("round mouth, no records", unrecorded(&pocketed_twin(true))),
    ];
    for (name, b) in bodies {
        for ask in sizes {
            let out = blended_beside_the_pocket(name, &b, ask);
            assert!(!bottom_is_a_net(&out), "{name} {ask:?}");
        }
    }
}

/// A face beside the wall with an edge not proved to stay on its plane (here one that records
/// an accuracy) is left on its net, chosen before anything is made: a small blend, which does
/// not need it, is made on the rest; one past the bite, which does, is the whole rim's blend cut off by
/// the bite (`past_opening::rim_past_edge`): the Booleans write the bottom as its plane, and the edge
/// still says how far from it it may be.
#[test]
fn a_bottom_not_proved_flat_to_its_edges_is_left_on_its_net() {
    let (b, e) = mouth_recorded(1e-6, Basis::Measured);
    for ask in [Ask::Round(5.0, KEEP), Ask::Bevel(5.0)] {
        let out = blended_beside_the_pocket("recorded", &b, ask);
        assert!(bottom_is_a_net(&out), "{ask:?}");
    }
    let past = blended_beside_the_pocket("recorded", &b, ROUND);
    let r = past.edge(e).unwrap().accuracy().unwrap();
    assert!(r.acc.length().mm() >= 1e-6, "{r:?}");
}

/// t2 1253F: a zero beside a debt states no accuracy, so the bottom goes on its plane, and the
/// edge keeps the mark: its debt is still owed.
#[test]
fn a_mark_alone_stays_on_an_edge_of_a_bottom_put_on_its_plane() {
    let owed = Owed::PcurveEdgeGap;
    let (b, e) = mouth_recorded(0.0, Basis::Deferred { owed });
    let out = blended_beside_the_pocket("a mark", &b, Ask::Round(5.0, KEEP));
    assert!(!bottom_is_a_net(&out));
    let r = out.edge(e).unwrap().accuracy().unwrap();
    assert_eq!((r.stated(), r.basis.owes()), (None, Some(owed)));
}

/// Row PF8011: a length a turn of the body left of a proof, inside the resolution, keeps no bottom on
/// its net, as no record does not. The edge still has it, for the volume to close its faces by,
/// now as its distance from each of them: the plane is not where they met.
#[test]
fn a_length_left_of_a_proof_stays_on_an_edge_of_a_bottom_put_on_its_plane() {
    let left = |claim| {
        Basis::Unproven(Cert {
            claim,
            bound: mm(1e-6),
            ..on_the_intersection()
        })
    };
    let (b, e) = mouth_recorded(1e-6, left(Claim::CurveToIntersection));
    let out = blended_beside_the_pocket("left of a proof", &b, Ask::Round(5.0, KEEP));
    assert!(!bottom_is_a_net(&out));
    let r = out.edge(e).unwrap().accuracy().unwrap();
    assert_eq!(
        (r.acc.length(), r.basis),
        (mm(1e-6), left(Claim::CurveOnSurfaces))
    );
}

/// Row PF8011: a turn leaves a certified zero unproven beside a procedural round, and the zero stays on the
/// edge. The bottom, which goes on its plane as made, is then left on its net, and the rim is
/// rounded the same.
#[test]
fn a_certified_zero_a_turn_leaves_unproven_keeps_the_bottom_on_its_net() {
    let (b, e) = mouth_recorded(0.0, Basis::Certified(on_the_intersection()));
    // about the pocket's own axis, so the mouth and the rim are found where they were
    let axis = Point3::new(-20.0, 10.0, 0.0);
    let turn = scx_num::math::Affine::rotation(axis, Vec3::Z, 0.7).unwrap();
    let mut d = b.edit();
    d.transform(&turn, &Document::default()).unwrap();
    let b = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    // of each surface: the map's rounding moves where they meet
    let zero = Recorded {
        acc: Accuracy::ZERO,
        basis: Basis::Unproven(Cert {
            claim: Claim::CurveOnSurfaces,
            ..on_the_intersection()
        }),
    };
    assert_eq!(b.edge(e).unwrap().accuracy(), Some(&zero));
    let out = blended_beside_the_pocket("turned", &b, Ask::Round(5.0, KEEP));
    assert!(bottom_is_a_net(&out));
    assert_eq!(out.edge(e).unwrap().accuracy(), Some(&zero));
}

/// t2 1253F: a stated zero says the edge lies on the net exactly. The plane the net is proved to
/// be may be off the edge within the tolerance, so the claim does not outlive the net. An
/// unproven zero is no such statement, and its missing proof is not dropped: the bottom stays.
#[test]
fn a_stated_zero_is_retired_from_an_edge_of_a_bottom_put_on_its_plane() {
    let ask = Ask::Round(5.0, KEEP);
    for basis in [Basis::Certified(on_the_intersection()), Basis::Measured] {
        let (b, e) = mouth_recorded(0.0, basis);
        assert!(b.edge(e).unwrap().accuracy().unwrap().stated().is_some());
        let out = blended_beside_the_pocket("a stated zero", &b, ask);
        assert!(!bottom_is_a_net(&out), "{basis:?}");
        assert_eq!(out.edge(e).unwrap().accuracy(), None, "{basis:?}");
    }
    let basis = Basis::Unproven(on_the_intersection());
    let (b, e) = mouth_recorded(0.0, basis);
    let out = blended_beside_the_pocket("an unproven zero", &b, ask);
    assert!(bottom_is_a_net(&out));
    assert_eq!(out.edge(e).unwrap().accuracy().unwrap().basis, basis);
}
