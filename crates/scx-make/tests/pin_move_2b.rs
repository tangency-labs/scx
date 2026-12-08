// Written for solidcorex. Apache-2.0.
//! The pin's boolean regressions moved in at 3f041184c1 (PM1-2b), as truth tests on bodies
//! scx makes: a dome on a tall cylinder cut by two rods (#23012) and a right-handed V coil cut
//! on a grooved rod beside its twin turned half a turn (#22622).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Screw, ScrewAxis, Turn, cylinder, revolve, screw, sphere};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn run(a: &Brep, b: &Brep, which: BooleanOp) -> Brep {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, which, &mut cx)
        .unwrap_or_else(|e| panic!("{which:?}: {e:?}"))
        .body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .value
}

fn solids(body: &Brep) -> usize {
    body.regions().filter(|r| r.is_solid()).count()
}

fn widest_edge(body: &Brep) -> f64 {
    body.edges()
        .map(|e| e.accuracy().map_or(0.0, |r| r.acc.reveal_length().mm()))
        .fold(0.0, f64::max)
}

fn valid(what: &str, body: &Brep) {
    let zone = Tolerance {
        space: 1e-5,
        uv: 1e-9,
    };
    let bad = violations(&body.edit(), zone);
    assert!(bad.is_empty(), "{what}: {bad:?}");
}

/// `body` has no finding of `scx_check`: the import scope clean, the full scope with no
/// finding (its undecided pairs are the check's own: procedural faces it does not
/// intersect), and the contract kept. The arc-root coil's cut takes this bar, not
/// [`valid`]'s fixed `uv` zone of 1e-9: the joins of its procedural sweep face's pcurves
/// are 1.7e-8 apart in `v` at one vertex, and those of its end cone 3.2e-9, where the
/// import scope finds nothing.
fn checked(what: &str, body: &Brep) {
    let doc = Document::default();
    let found = |scope| scx_check::check(body, &mut PlainCx::new().cx(&doc), scope).unwrap();
    let import = found(scx_check::Scope::Import);
    assert!(
        import.list.is_empty() && import.undecided.is_empty(),
        "{what}: {import:?}"
    );
    let full = found(scx_check::Scope::Full);
    assert!(full.list.is_empty(), "{what}: {full:?}");
    scx_check::contract(
        body,
        &mut PlainCx::new().cx(&doc),
        scx_check::Contacts::Refused,
    )
    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
}

fn rod(o: [f64; 3], r: f64, h: f64) -> Brep {
    let f = frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    cylinder(
        &f,
        Length::from_mm(r),
        Length::from_mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// #23012 (pin `end_row`, `pure_nurbs_flags`): a cylinder r600 h2400 on the z axis joined
/// to a sphere r120 about its top's centre, then cut twice by rods r40 h2500 from z = -50
/// standing inside the wall. Each volume is the closed form, every result one valid solid,
/// and no edge's accuracy grows past the first join's.
#[test]
fn a_domed_cylinder_cut_by_two_rods_keeps_its_closed_form() {
    let body = rod([0.0; 3], 600.0, 2400.0);
    let ball = sphere(
        &frame([0.0, 0.0, 2400.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(120.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let joined = run(&body, &ball, BooleanOp::Union);
    let mut want = PI * 600.0 * 600.0 * 2400.0 + 2.0 / 3.0 * PI * 120.0 * 120.0 * 120.0;
    valid("joined", &joined);
    assert_eq!(solids(&joined), 1);
    let v = volume(&joined);
    assert!((v - want).abs() <= 1e-6 * want, "joined: {v} vs {want}");
    let widest = widest_edge(&joined);
    let mut cut = joined;
    for (i, y) in [0.0, 150.0].into_iter().enumerate() {
        cut = run(
            &cut,
            &rod([350.0, y, -50.0], 40.0, 2500.0),
            BooleanOp::Subtract,
        );
        want -= PI * 40.0 * 40.0 * 2400.0;
        valid(&format!("cut {i}"), &cut);
        assert_eq!(solids(&cut), 1, "cut {i}");
        let v = volume(&cut);
        assert!((v - want).abs() <= 1e-6 * want, "cut {i}: {v} vs {want}");
        assert!(
            widest_edge(&cut) <= widest.max(1e-6),
            "cut {i}: {} past {widest}",
            widest_edge(&cut)
        );
    }
}

/// The rod of #22622 in (radius, axial) coordinates: x 0 to 72, radius 4, chamfered ends,
/// relief grooves of radius 3.25 at x 25 to 25.5 and 46.5 to 47.
const ROD: [[f64; 2]; 14] = [
    [0.0, 0.0],
    [0.0, 72.0],
    [3.375, 72.0],
    [4.0, 71.375],
    [4.0, 47.75],
    [3.2500000000000027, 46.99999999999999],
    [3.250000000000003, 46.49999999999999],
    [4.0, 45.750000000000014],
    [4.0, 26.25],
    [3.2500000000000013, 25.500000000000004],
    [3.2500000000000013, 25.0],
    [4.0, 24.250000000000007],
    [4.0, 0.6250000000000021],
    [3.375, 0.0],
];

/// The rod of #22622 revolved about x (its seam on the half plane the coil starts in) less
/// a 60 degree V thread, pitch 1.25, 21.25 turns from x = -1.25 along +x, its top on the
/// rod's radius; its root the pin's arc of radius 0.1 about radius 3.475 when `arc`, else
/// that arc's chord at radius 3.425. The `twin` is the whole design turned half a turn about
/// the line x = 36 along the seam's normal: the same cut from x = 73.25 along -x. The result
/// is one valid solid with both end discs whole (area pi 3.375^2); gives its volume and
/// counts.
fn coil_cut(arc: bool, twin: bool) -> (f64, (usize, usize, usize)) {
    let doc = Document::default();
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    // x radial (the seam), y the axis: world +x, or -x from x = 72 for the twin.
    let f = if twin {
        frame([72.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0])
    } else {
        frame([0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0])
    };
    let n = ROD.len();
    let segs = (0..n)
        .map(|i| Segment::line(p(ROD[i]), p(ROD[(i + 1) % n])))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let stock = revolve(&region, &f, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let (a, b) = (
        [3.425, -1.336_602_540_378_443_4],
        [3.425, -1.163_397_459_621_557],
    );
    let (c, d) = (
        [4.0, -0.831_421_054_837_520_5],
        [4.0, -1.668_578_945_162_48],
    );
    let centre = [3.474_999_999_999_999_6, -1.250_000_000_000_000_2];
    let root = if arc {
        Segment::arc(p(centre), p(a), p(b), Sense::Reversed)
    } else {
        Segment::line(p(a), p(b))
    };
    let segs = vec![
        root,
        Segment::line(p(b), p(c)),
        Segment::line(p(c), p(d)),
        Segment::line(p(d), p(a)),
    ];
    let section = Region::new(segs, vec![], doc.resolution()).unwrap();
    let motion = Screw {
        pitch: 1.25,
        turns: 21.25,
        law: vec![],
    };
    let coil = screw(
        &section,
        &f,
        ScrewAxis::of(&f),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let r = run(&stock, &coil, BooleanOp::Subtract);
    let what = format!("twin {twin}");
    if arc {
        checked(&what, &r);
    } else {
        valid(&what, &r);
    }
    assert_eq!(solids(&r), 1, "twin {twin}");
    let disc = PI * 3.375 * 3.375;
    let discs: Vec<f64> = r
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(|f| {
            scx_mass::face_area(
                f,
                RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .collect();
    assert_eq!(discs.len(), 2, "twin {twin}: {discs:?}");
    assert!(
        discs.iter().all(|a| (a - disc).abs() <= 1e-9 * disc),
        "twin {twin}: {discs:?}"
    );
    (
        volume(&r),
        (r.faces().len(), r.edges().len(), r.vertices().len()),
    )
}

/// The rod's volume, Pappus over its polygon: `2 pi` times the sum over its edges of
/// `(z1 - z0) (r0^2 + r0 r1 + r1^2) / 3` (radius `r`, axial `z`), the polygon clockwise in
/// (r, z) giving it positive.
fn rod_volume() -> f64 {
    let n = ROD.len();
    let s: f64 = (0..n)
        .map(|i| {
            let ([r0, z0], [r1, z1]) = (ROD[i], ROD[(i + 1) % n]);
            (z0 - z1) * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0
        })
        .sum();
    PI * s
}

/// #22622 (pin `sector_classify_curve_on`, the classification at a seam vertex the coil's
/// walls meet in sectors a period apart), with the V's root a flat: the cut and its twin are
/// one valid solid each with the same counts and the same volume (to 1e-9), which lies
/// between the rod's and the rod's less the whole thread's (Pappus over the section, `turns`
/// times `2 pi` times its first moment about the axis).
#[test]
fn a_right_handed_flat_root_coil_cut_on_a_rod_builds_like_its_twin() {
    let (vt, ct) = coil_cut(false, true);
    let (v, c) = coil_cut(false, false);
    assert_eq!(c, ct);
    // The thread's crests cross the rod's seam once a turn and run on there as one edge, as
    // far as a body's edge may turn (PF605: 228 edges while each crossing kept its vertex).
    // The flat root is one cylinder face round all 21.25 turns (`PF1713`), its two helices
    // one edge each as the arc root's are: (16, 39, 25), the arc root's counts. (16, 43, 29)
    // while the screw broke the root at half turns and the Boolean joined the pieces' helices
    // only as far as an edge may turn; (56, 159, 105) while the Boolean kept the pieces
    // (`PF1686`).
    assert_eq!(c, (16, 39, 25));
    assert!((v - vt).abs() <= 1e-9 * vt, "{v} vs twin {vt}");
    // the section's first moment about the axis, int r dA over the quadrilateral a b c d
    let q = [
        [3.425, -1.336_602_540_378_443_4],
        [3.425, -1.163_397_459_621_557],
        [4.0, -0.831_421_054_837_520_5],
        [4.0, -1.668_578_945_162_48],
    ];
    let moment: f64 = (0..4)
        .map(|i| {
            let ([r0, z0], [r1, z1]) = (q[i], q[(i + 1) % 4]);
            (z0 - z1) * (r0 * r0 + r0 * r1 + r1 * r1) / 6.0
        })
        .sum::<f64>()
        .abs();
    let whole = 21.25 * 2.0 * PI * moment;
    let rod = rod_volume();
    assert!(
        v < rod && v > rod - whole,
        "{v} outside ({}, {rod})",
        rod - whole
    );
}

/// #22622 as the pin poses it, the V's root an arc: the volume within 1e-7 of the pin test's
/// own integral of the rod less the thread inside it (3430.968886633128, a quadrature, not a
/// kernel output) and equal to its twin's. Both are 16 faces, 39 edges and 25 vertices, and
/// both volumes land within 2e-15 of the integral (PF12).
#[test]
fn a_right_handed_coil_cut_on_a_rod_builds_like_its_twin() {
    let exact = 3_430.968_886_633_128;
    let (vt, ct) = coil_cut(true, true);
    let (v, c) = coil_cut(true, false);
    assert_eq!(c, ct);
    assert!((vt - exact).abs() <= 1e-7 * exact, "twin: {vt} vs {exact}");
    assert!((v - exact).abs() <= 1e-7 * exact, "{v} vs {exact}");
}
