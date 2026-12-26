// Written for solidcorex. Apache-2.0.
//! Chamfers of distances hold them at every station (row PF1992, Brett's ruling D70 = B, D59):
//! each foot the asked distance from the edge along its face's section in the plane square to
//! the edge, on a single closed edge whose wedge varies, and unchanged where the sections are
//! straight at one wedge (the constant offsets' perf shortcut gives the same feet).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, Origin};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn full_clean(b: &Brep, what: &str) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    assert!(report.is_clean(), "{what}: {report:?}");
}

/// How near a held chamfer round a closed rim comes to its derivation: its sections are fitted
/// nets round the whole rim (sampled, `Owed::ChamferAlong`), 1.9e-5 over on the slanted rim
/// (1.3e-6 of the volume removed).
const TOL: f64 = 5e-5;

/// An upright cylinder of radius 5 on the axis z, its top cut by the plane
/// z = 10 - y tan `tilt` (degrees): the top's rim (its edges on the cylinder and the plane) and
/// the top.
fn slanted(tilt: f64) -> (Brep, Vec<EdgeId>, FaceId) {
    let t = tilt.to_radians();
    let (sn, cs) = (fmath::sin(t), fmath::cos(t));
    let axis = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let rod = with_cx(|cx| scx_make::cylinder(&axis, mm(5.0), mm(20.0), cx))
        .unwrap()
        .body;
    let b = if tilt == 0.0 {
        with_cx(|cx| scx_make::cylinder(&axis, mm(5.0), mm(10.0), cx))
            .unwrap()
            .body
    } else {
        // the cutter's frame: z the plane's normal (0, sin, cos), its corner at (-10, -10) in
        // the plane through (0, 0, 10)
        let corner = Point3::new(-10.0, -10.0 * cs, 10.0 + 10.0 * sn);
        let f = Frame::new(corner, Vec3::new(0.0, sn, cs), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let cutter = with_cx(|cx| scx_make::block(&f, [20.0, 20.0, 30.0].map(mm), cx))
            .unwrap()
            .body;
        with_cx(|cx| boolean(&rod, &cutter, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let rim: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 4.0);
                (p.z - (10.0 - p.y * fmath::tan(t))).abs() < 1e-7
                    && (fmath::hypot(p.x, p.y) - 5.0).abs() < 1e-7
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!rim.is_empty());
    let top = b
        .edge(rim[0])
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|&f| matches!(b.face(f).unwrap().surface(), Surface::Plane(_)))
        .unwrap();
    (b, rim, top)
}

fn chamfered((b, rim, top): &(Brep, Vec<EdgeId>, FaceId), d1: f64, d2: f64) -> Brep {
    let ask = BlendAsk {
        edges: rim.clone(),
        size: Size::Chamfer(Chamfer::Distances {
            first: mm(d1),
            second: mm(d2),
            along: *top,
        }),
        section: Section::Chord,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{d1} / {d2}: {e:?}"))
        .done
        .body
}

/// The distance from `p` to the rim of [`slanted`]`(tilt)`, the ellipse
/// `(5 cos u, 5 sin u, 10 - 5 sin u tan tilt)`: its nearest point found on a fine grid, then by
/// golden section about it.
fn from_rim(p: Point3, tilt: f64) -> f64 {
    let k = fmath::tan(tilt.to_radians());
    let at = |u: f64| {
        let (s, c) = (fmath::sin(u), fmath::cos(u));
        (p - Point3::new(5.0 * c, 5.0 * s, 10.0 - 5.0 * s * k)).length()
    };
    let n = 3600;
    let step = 2.0 * PI / f64::from(n);
    let best = (0..n)
        .map(|i| f64::from(i) * step)
        .min_by(|a, b| at(*a).total_cmp(&at(*b)))
        .unwrap();
    let (mut lo, mut hi) = (best - step, best + step);
    let g = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..100 {
        let (a, b) = (hi - g * (hi - lo), lo + g * (hi - lo));
        if at(a) < at(b) {
            hi = b;
        } else {
            lo = a;
        }
    }
    at(0.5 * (lo + hi))
}

/// A cylinder of radius 5 whose top is cut 30 degrees from square (the rim one closed edge, its
/// wedge 60 degrees at y = -5 and 120 at y = 5), chamfered 1 on the top and 1 on the wall. Held at
/// every station (D70 = B), the chamfer's foot on the top lies 1 from the rim at its sharp,
/// middle and wide stations alike, and it removes 14.961742347, derived independently of scx
/// (notes d70-examples-1, t2 1218zz90: sections square to the edge round the closed edge, each
/// foot its distance along its face's section, the chord between them, swept). Before D70 the
/// chamfer took one pair of offsets at the narrowest wedge (pin #25530): the setbacks fell from
/// 1 at 60 degrees to 0.333 at 120 and it removed 6.539948388
/// (`bug:equal-chamfer-distance-held-at-one-station`).
#[test]
fn a_slanted_cylinders_rim_holds_its_distance_at_its_sharp_middle_and_wide_stations() {
    let base = slanted(30.0);
    let before = vol(&base.0);
    let b = chamfered(&base, 1.0, 1.0);
    full_clean(&b, "slanted rim 1 / 1");
    let removed = before - vol(&b);
    assert!(
        (removed - 14.961742347).abs() < TOL,
        "{removed} ({:+e})",
        removed - 14.961742347
    );
    // the foot on the top: the chamfered body's edges in the top's plane inside the cylinder
    let (sn, cs) = (0.5, 0.75f64.sqrt());
    let on_top = |p: Point3| (p.y * sn + (p.z - 10.0) * cs).abs() < 1e-5;
    let mut feet = Vec::new();
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let pts: Vec<Point3> = (0..=64)
            .map(|i| curve.point(interval.min() + interval.length() * f64::from(i) / 64.0))
            .collect();
        if pts
            .iter()
            .all(|p| on_top(*p) && fmath::hypot(p.x, p.y) < 4.9)
        {
            feet.extend(pts);
        }
    }
    // the sharp (y = -5), middle (x = +-5) and wide (y = 5) sides each have feet
    for (x, y) in [(0.0, -1.0), (1.0, 0.0), (-1.0, 0.0), (0.0, 1.0)] {
        assert!(
            feet.iter().any(|p| (p.x * x + p.y * y) > 3.9),
            "no foot towards ({x}, {y})"
        );
    }
    for p in &feet {
        let d = from_rim(*p, 30.0);
        assert!((d - 1.0).abs() < 1e-5, "{p:?}: {d}");
    }
}

/// Two leaning walls whose level rim is chamfered 1 (row `PF7481`): a bar of radius 8 leaning 25
/// degrees, cut level at z = 0 and 20, and a plate 40 x 40 x 10 with a bore of radius 5 leaning 30
/// degrees. What is removed is the integral round the rim (an ellipse) of the sections' area, 1
/// along the plane and 1 of arc along the wall in the plane square to the rim, less its moment
/// times the rim's curvature: 24.304844276 and 16.751347649 mm3, the same at 200 and 400 steps an
/// arc; the same integral gives the slanted top's 14.961742347 above. One offset round the whole
/// rim removes 11.934 and 5.374. The plate's rim takes 1 along the plane and 0.8 along the bore as
/// well, and the other way round: 13.427791238 and 13.229719642 by the same integral.
#[test]
fn a_leaning_bars_and_a_leaning_bores_level_rim_hold_their_distance() {
    let block = |at: [f64; 3], size: [f64; 3]| {
        let at = Point3::new(at[0], at[1], at[2]);
        let f = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        with_cx(|cx| scx_make::block(&f, size.map(mm), cx).unwrap().body)
    };
    // a cylinder about the axis through the origin leaning `lean` degrees from z towards x
    let leaning = |r: f64, lean: f64| {
        let (sn, cs) = fmath::sin_cos(lean.to_radians());
        let axis = Vec3::new(sn, 0.0, cs);
        let from = Point3::ORIGIN - axis * 40.0;
        let f = Frame::new(from, axis, Vec3::Y).unwrap();
        with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(100.0), cx).unwrap().body)
    };
    let op = |a: &Brep, b: &Brep, o| with_cx(|cx| boolean(a, b, o, cx).unwrap().body);
    let bar = op(
        &leaning(8.0, 25.0),
        &block([-60.0, -60.0, 0.0], [120.0, 120.0, 20.0]),
        BooleanOp::Intersect,
    );
    let plate = op(
        &block([-20.0, -20.0, -10.0], [40.0, 40.0, 10.0]),
        &leaning(5.0, 30.0),
        BooleanOp::Subtract,
    );
    let (bar_full, plate_full) = (4_436.945_874_3, 15_093.100_317_5);
    for (what, body, z, full, on_plane, on_wall, removed) in [
        ("bar", &bar, 20.0, bar_full, 1.0, 1.0, 24.304_844_276),
        ("plate", &plate, 0.0, plate_full, 1.0, 1.0, 16.751_347_649),
        (
            "plate 1 / 0.8",
            &plate,
            0.0,
            plate_full,
            1.0,
            0.8,
            13.427_791_238,
        ),
        (
            "plate 0.8 / 1",
            &plate,
            0.0,
            plate_full,
            0.8,
            1.0,
            13.229_719_642,
        ),
    ] {
        let before = vol(body);
        assert!((before - full).abs() < 1e-6, "{what}: {before}");
        let level = |f: FaceId| match body.face(f).unwrap().surface() {
            Surface::Plane(p) => {
                p.frame().z().as_vec().z.abs() > 0.5 && (p.frame().origin().z - z).abs() < 1e-9
            }
            _ => false,
        };
        let wall = |f: FaceId| matches!(body.face(f).unwrap().surface(), Surface::Cylinder(_));
        let rim: Vec<EdgeId> = body
            .edges()
            .filter(|e| e.fins().any(|f| level(f.face)) && e.fins().any(|f| wall(f.face)))
            .map(scx_brep::Edge::id)
            .collect();
        assert!(!rim.is_empty(), "{what}");
        let size = if on_plane == on_wall {
            Chamfer::Equal(mm(on_plane))
        } else {
            Chamfer::Distances {
                first: mm(on_plane),
                second: mm(on_wall),
                along: body
                    .faces()
                    .map(scx_brep::Face::id)
                    .find(|&f| level(f))
                    .unwrap(),
            }
        };
        let ask = BlendAsk {
            edges: rim.clone(),
            size: Size::Chamfer(size),
            section: Section::Chord,
        };
        let out = with_cx(|cx| blend(body, &[ask], cx).unwrap_or_else(|e| panic!("{what}: {e:?}")));
        full_clean(&out.done.body, what);
        // its history: each made face comes from the rim's edges, all of them named, and each
        // face the body had is one face still
        let origins = |f: FaceId| match out.done.changes.faces.origins(f) {
            Some(o) => o.as_slice().to_vec(),
            None => vec![Origin::Face(f)],
        };
        let made: Vec<FaceId> = out.made.iter().map(scx_blend::MadeFace::face).collect();
        let mut named: Vec<EdgeId> = Vec::new();
        let mut kept: Vec<FaceId> = Vec::new();
        for f in out.done.body.faces().map(scx_brep::Face::id) {
            for o in origins(f) {
                match o {
                    Origin::Edge(e) if made.contains(&f) => named.push(e),
                    Origin::Face(old) if !made.contains(&f) => kept.push(old),
                    o => panic!("{what}: {f:?} from {o:?}"),
                }
            }
        }
        named.sort_unstable();
        named.dedup();
        kept.sort_unstable();
        let (mut asked, mut had) = (
            rim,
            body.faces().map(scx_brep::Face::id).collect::<Vec<_>>(),
        );
        asked.sort_unstable();
        had.sort_unstable();
        assert_eq!(named, asked, "{what}: the edges its made faces name");
        assert_eq!(kept, had, "{what}: the faces kept");
        let got = before - vol(&out.done.body);
        assert!(
            (got - removed).abs() < TOL,
            "{what}: {got} ({:+e})",
            got - removed
        );
    }
}

/// A plain cylinder of radius 5, its flat top's rim chamfered 1 on the top and 0.8 on the wall:
/// a plane square to the circle's axis beside a coaxial cylinder, both sections straight at one
/// wedge, so constant offsets at its own wedge are the held chamfer (the perf shortcut) and the
/// result is unchanged by D70: the ring of the triangle of legs 1 and 0.8 whose centroid lies
/// 5 - 1/3 from the axis, 2 pi (5 - 1/3) 0.4 = 11.728612573 (Pappus).
#[test]
fn a_flat_cylinder_rim_keeps_its_closed_form() {
    let base = slanted(0.0);
    let before = vol(&base.0);
    let b = chamfered(&base, 1.0, 0.8);
    full_clean(&b, "flat rim 1 / 0.8");
    let removed = before - vol(&b);
    let expect = 2.0 * PI * (5.0 - 1.0 / 3.0) * 0.4;
    assert!((removed - expect).abs() < 1e-7, "{removed} vs {expect}");
}

/// A half cylinder of radius 5 and height 10, chamfered 1 and 1 along the ruling where its flat
/// wall meets the round one: the section square to the edge is a circle and a line, the same all
/// along it, so the held chamfer is one plane, not a net fitted to its stations. It removes the
/// triangle of the edge and the two feet (1 down the flat; 1 of arc round the wall, 0.2 rad) and
/// the arc's sliver outside the chord to its foot, `5 sin(0.2) / 2 + 25 (0.2 - sin 0.2) / 2`,
/// times the height.
#[test]
fn a_chamfer_along_a_cylinders_ruling_is_one_plane() {
    let axis = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let corner = Frame::new(
        Point3::new(-10.0, -10.0, -5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let half = with_cx(|cx| {
        let rod = scx_make::cylinder(&axis, mm(5.0), mm(10.0), cx)
            .unwrap()
            .body;
        let cutter = scx_make::block(&corner, [10.0, 20.0, 20.0].map(mm), cx)
            .unwrap()
            .body;
        boolean(&rod, &cutter, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let edge = half
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                p.x.abs() < 1e-9 && (p.y - 5.0).abs() < 1e-9
            })
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Chord,
    };
    let b = with_cx(|cx| blend(&half, &[ask], cx)).unwrap().done.body;
    full_clean(&b, "ruling 1");
    let slanted = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z();
                let n = Vec3::from(n);
                n.x.abs() > 0.1 && n.y.abs() > 0.1
            }
            _ => false,
        })
        .count();
    assert_eq!((b.faces().len(), slanted), (5, 1));
    let sn = fmath::sin(0.2);
    let expect = 10.0 * (2.5 * sn + 12.5 * (0.2 - sn));
    let removed = vol(&half) - vol(&b);
    assert!((removed - expect).abs() < 1e-8, "{removed} vs {expect}");
}

/// Row `PF7088`: the mouth of one radial bore (radius 2) in a post of radius 10, chamfered 1,
/// with the post's seam off the mouth, through its middle, and beside the middle where it splits
/// the chamfer in two. One solid whatever the seam, so one volume. The feet stood at constant
/// offsets gave 0.80 more material wherever the seam left the chamfer whole.
///
/// Truth, apart from the kernel: in the plane square to the mouth's edge at each station, 1 of arc
/// along the post and 1 along the bore's wall closed by the chord, that area carried round the
/// edge (its centroid's shift with the edge's curvature counted). It takes 7.317765406 off, the
/// same to 1e-8 as the sections' steps are halved.
#[test]
fn a_bores_mouth_is_chamfered_the_same_wherever_the_posts_seam_runs() {
    const REMOVED: f64 = 7.317_765_406;
    let cylinder = |at: Point3, axis: Vec3, seam: Vec3, r: f64, h: f64| {
        let frame = Frame::new(at, axis, seam).unwrap();
        with_cx(|cx| scx_make::cylinder(&frame, mm(r), mm(h), cx))
            .unwrap()
            .body
    };
    let up = Vec3::new(0.0, 0.0, 1.0);
    let out = Vec3::new(1.0, 0.0, 0.0);
    let bore = cylinder(Point3::new(5.0, 0.0, 12.0), out, up, 2.0, 20.0);
    for seam in [0.0_f64, 10.0, 100.0] {
        let a = seam.to_radians();
        let to = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
        let post = cylinder(Point3::ORIGIN, up, to, 10.0, 20.0);
        let body = with_cx(|cx| boolean(&post, &bore, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let on = |f: FaceId, r: f64| {
            matches!(body.face(f).unwrap().surface(), Surface::Cylinder(c)
                if (c.radius().mm() - r).abs() < 1e-9)
        };
        let mouth: Vec<EdgeId> = body
            .edges()
            .filter(|e| [10.0, 2.0].iter().all(|&r| e.fins().any(|x| on(x.face, r))))
            .map(scx_brep::Edge::id)
            .collect();
        let ask = BlendAsk {
            edges: mouth,
            size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
            section: Section::Chord,
        };
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = blend(&body, core::slice::from_ref(&ask), &mut cx)
                .unwrap()
                .done
                .body;
            full_clean(&got, &format!("seam at {seam} {proofs:?}"));
            let removed = vol(&body) - vol(&got);
            assert!(
                (removed - REMOVED).abs() < TOL,
                "seam at {seam} {proofs:?}: {removed}"
            );
        }
    }
}
