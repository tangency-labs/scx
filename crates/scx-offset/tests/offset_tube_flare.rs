// Written for solidcorex. Apache-2.0.
//! #21215: the tube joined to a flared ruled loft, shelled open at both ends (the pin's
//! `a_tube_joined_to_a_flared_loft_shells_open_at_both_ends`, solidcore-ops offset tests).
//!
//! At 6 the offset of the flare's round corner face comes within its radius of curvature
//! (about 6.17 at its tightest): the fold check's enclosures stop short there, and the
//! pin's Bernstein test of `(1 - k1 d)(1 - k2 d)` proves it (row PF1103). At the crease the
//! offsets of the tube's round and the flare's are tangent where both touch the side
//! x = 100's offset: that end of their section is a proved touch end of the march (row
//! PF1102). The pin's volume oracle is ported whole ([`erosion_wedge`]); it runs on each
//! thickness that builds. At 2 the two corners where the tube's top or side, its round and
//! the flare's top or side and round meet split, each into two vertices joined by an edge
//! on the tube round's and the flare round's offsets (the pin's `curved_corner_split`
//! topology, `scx_local` replace's `split`). The result is the pin's (volume 124206.875)
//! and a solid by the full check; the offset gate's face-crossing check decides the two
//! face pairs that share a tangent edge from a split corner by that edge's band (row
//! PF1213, scx-check `cross::corner`, 12-06). At 6 the section of the two rounds marches through
//! its touch end (PF1894), and the gate's face-crossing check then runs long (PF1931).
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::loft::Section;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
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

/// The frame of the plane `y`: 2D (u, v) is (x, y, z) = (u, y, v).
fn at_y(y: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, y, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn rounded([x0, x1, z0, z1]: [f64; 4]) -> Vec<Segment> {
    let r = 8.0;
    let p = Point2::new;
    vec![
        Segment::line(p(x0 + r, z0), p(x1 - r, z0)),
        Segment::arc(
            p(x1 - r, z0 + r),
            p(x1 - r, z0),
            p(x1, z0 + r),
            Sense::Forward,
        ),
        Segment::line(p(x1, z0 + r), p(x1, z1 - r)),
        Segment::arc(
            p(x1 - r, z1 - r),
            p(x1, z1 - r),
            p(x1 - r, z1),
            Sense::Forward,
        ),
        Segment::line(p(x1 - r, z1), p(x0 + r, z1)),
        Segment::arc(
            p(x0 + r, z1 - r),
            p(x0 + r, z1),
            p(x0, z1 - r),
            Sense::Forward,
        ),
        Segment::line(p(x0, z1 - r), p(x0, z0 + r)),
        Segment::arc(
            p(x0 + r, z0 + r),
            p(x0, z0 + r),
            p(x0 + r, z0),
            Sense::Forward,
        ),
    ]
}

const TUBE: [f64; 4] = [0.0, 100.0, 0.0, 100.0];
const FLARE: [f64; 4] = [-28.0, 100.0, 0.0, 128.0];

/// The rounded tube's section lofted to the flare's piece by piece ([`loft_piecewise`], the pin
/// kernel's own `loft`, on which #21215 and these tests' figures were made): each segment
/// skinned at its own parameter, the rounds' joints creasing. The extension and crossings
/// below are this body's. The ordinary loft (joins all `false`, walls tangent at the joints)
/// of the same sections is another body; its shells are PF5396's.
///
/// [`loft_piecewise`]: scx_make::loft::loft_piecewise
fn flare() -> Brep {
    let sections = [
        Section::new(at_y(-80.0), rounded(TUBE)),
        Section::new(at_y(-150.0), rounded(FLARE)),
    ];
    with_cx(|cx| {
        scx_make::loft::loft_piecewise(&sections, scx_make::loft::LoftRules::as_saved(), cx)
    })
    .unwrap()
    .body
}

fn tube() -> Brep {
    let region = Region::new(rounded(TUBE), vec![], Document::default().resolution()).unwrap();
    with_cx(|cx| {
        scx_make::extrude(
            &region,
            &at_y(0.0),
            scx_make::Span {
                start: mm(0.0),
                end: mm(80.0),
            },
            cx,
        )
    })
    .unwrap()
    .body
}

fn plane_through(b: &Brep, y: f64) -> FaceId {
    let fs: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin().y - y).abs() < 1e-9 && p.frame().z().as_vec().y.abs() > 0.99
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(fs.len(), 1, "the end at y {y}");
    fs[0]
}

/// The volume of the part of the tube's erosion by `t` (its inset section, swept along y)
/// past y = -80 that lies outside the flare's erosion: per slice y, the inset section's area
/// outside the flare's erosion section, integrated by Simpson's rule from y = -80 to
/// y = -80 - 0.4 t (past every crease's wedge, t tan(lean / 2) deep: under 0.27 t for the
/// steepest lean, atan(0.4 sqrt 2), where the round between the two flared sides leans both
/// ways). Both are convex: a section of an erosion is the intersection of the half-planes
/// the supporting planes moved in by t cut from it, here those at the outward normals of 65
/// angles a quarter turn (each straight side's among them). A ruling of the flare joins its
/// sections' points of one outward normal angle phi, and its supporting plane's normal is
/// (cos phi, a, sin phi), square to the ruling. The pin's oracle (`erosion_wedge`,
/// solidcore-ops offset tests), as it is.
fn erosion_wedge(t: f64) -> f64 {
    const STEPS: usize = 64;
    const SLICES: usize = 64;
    // the point of section `s` (x0, x1, z0, z1) whose outward normal is at angle phi
    let support = |s: [f64; 4], phi: f64| -> [f64; 2] {
        let (sin, cos) = phi.sin_cos();
        let pick = |c: f64, lo: f64, hi: f64| {
            if c > 1e-12 {
                hi - 8.0
            } else if c < -1e-12 {
                lo + 8.0
            } else {
                (lo + hi) / 2.0
            }
        };
        [
            pick(cos, s[0], s[1]) + 8.0 * cos,
            pick(sin, s[2], s[3]) + 8.0 * sin,
        ]
    };
    let angles: Vec<f64> = (0..4)
        .flat_map(|q| (0..=STEPS).map(move |i| (q * STEPS + i) as f64 * PI / (2 * STEPS) as f64))
        .collect();
    // the half-planes a x + b z <= c
    let tube: Vec<[f64; 3]> = angles
        .iter()
        .map(|&phi| {
            let p = support(TUBE, phi);
            [
                phi.cos(),
                phi.sin(),
                phi.cos() * p[0] + phi.sin() * p[1] - t,
            ]
        })
        .collect();
    let flare_at = |y: f64| -> Vec<[f64; 3]> {
        angles
            .iter()
            .map(|&phi| {
                let (p, q) = (support(TUBE, phi), support(FLARE, phi));
                let (cos, sin) = (phi.cos(), phi.sin());
                let a = (cos * (q[0] - p[0]) + sin * (q[1] - p[1])) / 70.0;
                let n = (1.0 + a * a).sqrt();
                let at = (cos * p[0] + a * -80.0 + sin * p[1]) / n - t - a / n * y;
                [cos / n, sin / n, at]
            })
            .collect()
    };
    let clip = |poly: Vec<[f64; 2]>, [a, b, c]: [f64; 3]| -> Vec<[f64; 2]> {
        let mut out = Vec::new();
        for (k, &p) in poly.iter().enumerate() {
            let q = poly[(k + 1) % poly.len()];
            let (fp, fq) = (a * p[0] + b * p[1] - c, a * q[0] + b * q[1] - c);
            if fp <= 0.0 {
                out.push(p);
            }
            if (fp < 0.0 && fq > 0.0) || (fq < 0.0 && fp > 0.0) {
                let u = fp / (fp - fq);
                out.push([p[0] + u * (q[0] - p[0]), p[1] + u * (q[1] - p[1])]);
            }
        }
        out
    };
    let shoelace = |poly: &[[f64; 2]]| -> f64 {
        (0..poly.len())
            .map(|k| {
                let (p, q) = (poly[k], poly[(k + 1) % poly.len()]);
                p[0] * q[1] - q[0] * p[1]
            })
            .sum::<f64>()
            / 2.0
    };
    let big = vec![[-1e3, -1e3], [1e3, -1e3], [1e3, 1e3], [-1e3, 1e3]];
    let inset = tube.iter().fold(big, |poly, &h| clip(poly, h));
    let outside = |y: f64| {
        let both = flare_at(y).into_iter().fold(inset.clone(), |poly, h| {
            if poly.is_empty() { poly } else { clip(poly, h) }
        });
        shoelace(&inset) - shoelace(&both)
    };
    let h = 0.4 * t / SLICES as f64;
    (0..=SLICES)
        .map(|k| {
            let weight = if k == 0 || k == SLICES {
                1.0
            } else if k % 2 == 1 {
                4.0
            } else {
                2.0
            };
            weight * outside(-80.0 - k as f64 * h)
        })
        .sum::<f64>()
        * h
        / 3.0
}

/// The tube's inset section's area at thickness `t`: the square `100 - 2t` less its four
/// corners rounded at radius `8 - t`.
fn inset(t: f64) -> f64 {
    (100.0 - 2.0 * t).powi(2) - (4.0 - PI) * (8.0 - t).powi(2)
}

/// #21215, the tube unioned with the flare, and its two open ends (y = 0 and y = -150).
fn joined() -> (Brep, [FaceId; 2]) {
    let f = flare();
    let t = tube();
    let b = with_cx(|cx| boolean(&t, &f, BooleanOp::Union, cx))
        .unwrap()
        .body;
    assert!((vol(&b) - vol(&f) - vol(&t)).abs() < 1e-6 * vol(&b));
    let ends = [plane_through(&b, 0.0), plane_through(&b, -150.0)];
    (b, ends)
}

/// #21215 shelled 2 inward, open at both ends (y = 0 and y = -150), is a solid of the
/// pin's volume: the tube's shell (open at y = 0, with a wall `t` thick at y = -80) and the
/// flare's (open at both ends), less that wall (`t` times the tube's inset section) and
/// less the part of the tube's erosion past y = -80 outside the flare's
/// ([`erosion_wedge`]). The pin's `a_tube_joined_to_a_flared_loft_shells_open_at_both_ends`
/// at t 2: 124206.8753 there, scx 124206.8759 (relative 5e-12). The pin's body has 28
/// faces, 74 edges and 48 vertices, scx's 30, 78 and 50: scx keeps the tube's and the
/// flare's rounds at x = 100, z = 0 as two faces (the flare's is its loft's ruled face; the
/// pin's union merges it into the tube's cylinder), 2 faces, 6 edges and 4 vertices more
/// over the outer and inner walls; the pin's split leaves a 2-valent point on one edge at
/// each split corner, which scx does not make, 2 edges and 2 vertices fewer.
#[test]
fn a_tube_joined_to_a_flared_loft_shells_two_thick_open_at_both_ends() {
    let th = 2.0;
    let (b, ends) = joined();
    let s = with_cx(|cx| scx_offset::shell(&b, &ends, mm(-th), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("t {th}: {e:?}"))
        .body;
    let class = with_cx(|cx| scx_check::check(&s, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert_eq!(
        (s.faces().count(), s.edges().count(), s.vertices().count()),
        (30, 78, 50)
    );
    // The split corner on the tube's top: the two vertices the pin makes there.
    for p in [
        Point3::new(8.0, -80.389_402_913_704_66, 98.0),
        Point3::new(8.143_046_407_239_108, -80.385_164_807_134_54, 98.0),
    ] {
        assert!(
            s.vertices().any(|v| v.point().distance(p) <= 1e-6),
            "no corner at {p:?}"
        );
    }
    let f = flare();
    let flare_ends = [plane_through(&f, -80.0), plane_through(&f, -150.0)];
    let alone = with_cx(|cx| scx_offset::shell(&f, &flare_ends, mm(-th), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("flare t {th}: {e:?}"))
        .body;
    let tube = 80.0 * inset(0.0) - (80.0 - th) * inset(th);
    let want = tube + vol(&alone) - th * inset(th) - erosion_wedge(th);
    let got = vol(&s);
    assert!((got - want).abs() < 1e-7 * want, "{got} vs {want}");
    assert!(
        (got - 124_206.875_307_543).abs() < 1e-6 * got,
        "{got} vs the pin's"
    );
}

/// #21215 shelled 6 inward, open at both ends, is a solid of the pin's volume (360745.920), by
/// the oracle of the 2 thick test, as the pin's test runs both. The section of the tube's and
/// the flare's round offsets (edge 16) now marches through its tangent crossing (PF1894,
/// [`the_rounds_section_marches_through_its_tangent_crossing`]); the shell then reaches the
/// end of the offset gate (about a minute) and is refused `Exhausted`. The four pairs of a
/// plane face and the flare round's offset net that share a smooth line edge, whose traced
/// branches run beside the edge at 3.5e-5 outside the plane face, are now decided by the
/// crossing search's plane-face sign bound (PF1931 part 2). The flare shelled alone (the
/// oracle's term) then left its side plane against its round's offset net, which meet
/// tangentially along a line edge, at the allowance (possible depth 3.7e-5 against 1e-5),
/// and the round's net against its other side and top refused `Unresolved` by SSI: the
/// band's tube along the plane dropped end runs of one piece in eight (9.4 mm) at the open
/// ends, where no corner ball reaches past 0.26 mm, so the asks met the faces along the
/// joint. The tube's end pieces are now cut finer until its runs lie within the ball, and
/// the search reads the same ball (PF1983, PF1931 part 3).
/// The pin's whole test takes 116G instructions.
#[test]
fn a_tube_joined_to_a_flared_loft_shells_six_thick_open_at_both_ends() {
    let th = 6.0;
    let (b, ends) = joined();
    let s = with_cx(|cx| scx_offset::shell(&b, &ends, mm(-th), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("t {th}: {e:?}"))
        .body;
    let class = with_cx(|cx| scx_check::check(&s, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    let f = flare();
    let flare_ends = [plane_through(&f, -80.0), plane_through(&f, -150.0)];
    let alone = with_cx(|cx| scx_offset::shell(&f, &flare_ends, mm(-th), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("flare t {th}: {e:?}"))
        .body;
    let tube = 80.0 * inset(0.0) - (80.0 - th) * inset(th);
    let want = tube + vol(&alone) - th * inset(th) - erosion_wedge(th);
    let got = vol(&s);
    assert!((got - want).abs() < 1e-7 * want, "{got} vs {want}");
    assert!((got - 360_745.920).abs() < 1e-6 * got, "{got} vs the pin's");
}

/// #21215 shelled 6: the section of the tube's and the flare's top-left round offsets (edge 16
/// of the replacement), on the flare offset's net exactly as the join fits it (its face box
/// grown by the extension margins, 460 by 30 spans), against the tube round's offset, the
/// cylinder r 2 about (8, y, 92). The two touch at the crease y = -80 at the closed form's
/// point (8 + sqrt 2, -80, 92 + sqrt 2), a proved crossing (row PF1894 part 1): the march
/// arrives there from both sides. The survey's seeds lie about 3e-4 apart along the arms near
/// it, and a walk's last span into the touch end, from 0.33 out, passed a run of them in its
/// middle, which a later walk from one of them then met used ("traced twice", `Stalled`).
/// The span into a touch end now takes a step's seed test (row PF1894 part 2): main refuses
/// the pair `Unresolved` at the tangency.
#[test]
fn the_rounds_section_marches_through_its_tangent_crossing() {
    use scx_num::extent2d::Extent2d;
    use scx_num::units::{Accuracy, Resolution};
    use scx_nurbs::Approach;
    use scx_ssi::general::{End, Ends, NodeKind};
    let (b, _) = joined();
    let aim = b.resolution().approx().mm();
    // The flare's round under the tube's top-left one: the loft's face over u in [5, 6].
    let face = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Nurbs(_)) && f.uv_box().is_some_and(|x| x.x_min() == 5.0)
        })
        .unwrap();
    let along = scx_offset::offset_surfaces(
        &b,
        &[(face.id(), mm(-6.0))],
        aim,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()[0]
        .along;
    // The face's box grown by its extension margins, as the join reads it.
    let be = Extent2d::from_bounds(
        4.243_380_505_273_254_5,
        -0.094_243_851_043_131_34,
        6.756_619_494_726_745_5,
        1.116_807_506_602_499,
    )
    .unwrap();
    let base = scx_surface::extend(face.surface(), be).unwrap().surface;
    let made = scx_offset::offset_surface(
        &base,
        along,
        Some(be),
        aim,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let Surface::Procedural(p) = &made.surface else {
        panic!("the offset is not defined");
    };
    let scx_surface::Definition::Offset(o) = p.definition() else {
        panic!("the offset is not defined");
    };
    let net = Surface::Nurbs(std::sync::Arc::new(o.net().clone()));
    let tube = Surface::Cylinder(
        scx_surface::Cylinder::new(
            Frame::new(
                Point3::new(8.0, 0.0, 92.0),
                Vec3::new(0.0, -1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
            mm(2.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let ae = Extent2d::from_bounds(
        0.0,
        -2_741.936_675_497_234,
        4.0 * PI,
        2_891.936_675_497_234_3,
    )
    .unwrap();
    let t = scx_ssi::general::intersect(
        &tube,
        &ae,
        &net,
        &be,
        [Accuracy::new(mm(0.0)).unwrap(); 2],
        Resolution::new(mm(1e-5)).unwrap(),
        mm(1.25e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let touch = Point3::new(8.0 + 2f64.sqrt(), -80.0, 92.0 + 2f64.sqrt());
    let at: Vec<usize> = (0..t.nodes.len())
        .filter(|&i| {
            t.nodes[i].kind == NodeKind::Crossing && t.nodes[i].point.distance(touch) <= 1e-4
        })
        .collect();
    assert_eq!(at.len(), 1, "{:?}", t.nodes);
    let arcs = t
        .branches
        .iter()
        .flat_map(|br| match br.ends {
            Ends::Open { start, end } => vec![start, end],
            Ends::Closed => vec![],
        })
        .filter(|e| *e == End::Node(at[0]))
        .count();
    assert_eq!(arcs, 4, "four arcs leave a crossing");
    // Every vertex of every branch is on the tube's offset, r 2 about its axis.
    for br in &t.branches {
        for &k in br.curve.knots() {
            let [x, _, z] = br.curve.point(k, Approach::Above).unwrap();
            let r = (x - 8.0).hypot(z - 92.0);
            assert!((r - 2.0).abs() <= 1e-5, "r {r}");
        }
    }
}
