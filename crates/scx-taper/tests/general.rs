// Written for solidcorex. Apache-2.0.
//! `scx_taper::extrude` of regions with ellipse arcs and cubics (research 78 `TA3b`)
//! against closed-form truth: the ellipse prism's volume by Steiner's formula (perimeter
//! by the arithmetic-geometric mean) both ways, on a descending span and a tilted frame;
//! the ellipse with a round hole; a mixed line, arc and cubic profile by the offset area
//! `A - L d + c d^2` (`c` its corners' and turning's sum); the refusal past the fold
//! height `b^2 / (a t)`. Every body is checked as a closed solid.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId, UseGeom};
use scx_check::{Class, Scope};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{PlanarError, Region, Segment};
use scx_taper::{
    Corner, FootedError, Span, Taper, TaperError, TaperFaces, TaperRefusal, TaperUnsupported,
    extrude, extrude_footed_joined, extrude_joined,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn doc() -> Document {
    Document::default()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

/// The taper at slope `t` (the angle `atan t`).
fn taper(
    r: &Region,
    frame: &Frame,
    span: [f64; 2],
    t: f64,
) -> Result<(Brep, TaperFaces), TaperError> {
    let doc = doc();
    extrude(
        r,
        frame,
        Span::new(Length::from_mm(span[0]), Length::from_mm(span[1])),
        Taper::new(fmath::atan(t), Corner::Extend),
        &mut PlainCx::new().cx(&doc),
    )
    .map(|m| (m.body, m.faces))
}

fn built(r: &Region, frame: &Frame, span: [f64; 2], t: f64) -> (Brep, TaperFaces) {
    let (b, f) = taper(r, frame, span, t).unwrap();
    for e in b.edges() {
        let fins: Vec<_> = e.fins().collect();
        assert_eq!(fins.len(), 2, "{:?}", e.id());
        assert_ne!(fins[0].sense, fins[1].sense, "{:?}", e.id());
    }
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let doc = doc();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(&b, &mut cx, Scope::Import).unwrap().class;
    assert_eq!(class, Class::Solid);
    (b, f)
}

fn volume(b: &Brep, about: Point3) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(about);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn close(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "got {got}, want {want}"
    );
}

/// The ellipse `a` by `b` about `c` as two half arcs split at the major vertices.
fn ellipse(c: Point2, a: f64, b: f64) -> Vec<Segment> {
    let m = Vec2::new(a, 0.0);
    let (e, w) = (p(c.x + a, c.y), p(c.x - a, c.y));
    vec![
        Segment::ellipse(c, m, b / a, [e, w], Sense::Forward),
        Segment::ellipse(c, m, b / a, [w, e], Sense::Forward),
    ]
}

/// The ellipse's perimeter `4 a E(e)` by the arithmetic-geometric mean.
fn ellipse_perimeter(a: f64, b: f64) -> f64 {
    let (mut x, mut y) = (1.0, b / a);
    let mut c = f64::sqrt(1.0 - y * y);
    let (mut sum, mut pow) = (0.5 * c * c, 1.0);
    for _ in 0..16 {
        (x, y, c) = ((x + y) / 2.0, f64::sqrt(x * y), (x - y) / 2.0);
        pow *= 2.0;
        sum += 0.5 * pow * c * c;
    }
    4.0 * a * PI / (2.0 * x) * (1.0 - sum)
}

/// A section with area `area`, perimeter `len` and offset coefficient `c` moved in by
/// `z t` over `[0, h]`: `∫ (A - L z t + c z² t²) dz`.
fn offset_volume(area: f64, len: f64, c: f64, t: f64, h: f64) -> f64 {
    area * h - len * t * h * h / 2.0 + c * t * t * h * h * h / 3.0
}

/// The net is within half the resolution (1e-5 mm) of the wall (a drafted wall's within a
/// tenth of it since PF2460), so a volume is good to about that times the wall's area
/// over the volume.
const REL: f64 = 1e-7;

#[test]
fn a_tapered_ellipse_prism_has_steiners_volume() {
    let (a, b) = (4.0, 2.0);
    let r = region(ellipse(p(0.0, 0.0), a, b), vec![]);
    let (area, len) = (PI * a * b, ellipse_perimeter(a, b));
    for (t, h) in [(0.5, 1.8), (-0.3, 2.0)] {
        let (body, f) = built(&r, &plain(), [0.0, h], t);
        assert_eq!(body.faces().len(), 4, "{t}");
        assert_eq!(f.walls[0].len(), 2);
        assert!(!f.ends.is_empty());
        close(
            volume(&body, Point3::new(0.0, 0.0, h / 2.0)),
            offset_volume(area, len, PI, t, h),
            REL,
        );
    }
    // Descending, and on a tilted frame both ways: the same solid's volume.
    let want = offset_volume(area, len, PI, 0.5, 1.8);
    let (body, _) = built(&r, &plain(), [1.0, -0.8], 0.5);
    close(volume(&body, Point3::ORIGIN), want, REL);
    for span in [[0.0, 1.8], [1.8, 0.0]] {
        let (body, _) = built(&r, &tilted(), span, 0.5);
        close(volume(&body, tilted().origin()), want, REL);
    }
}

/// PF8349: an outline cut anywhere, as where it crosses another of its sketch, is the same
/// solid. Each wall's generator is the ellipse itself and not a rational image of the arc,
/// whose certified fit costs many times as much. The cuts stand off the axes by much, by a
/// little and by next to nothing (a first span of a billionth of a turn).
#[test]
fn an_ellipse_cut_off_its_axes_has_steiners_volume() {
    let (a, b, t, h) = (4.0, 2.0, 0.3, 1.8);
    let want = offset_volume(PI * a * b, ellipse_perimeter(a, b), PI, t, h);
    let at = |phi: f64| p(a * fmath::cos(phi), b * fmath::sin(phi));
    for cuts in [
        vec![0.3, 2.0, 4.1],
        vec![0.3, 3.5],
        vec![1e-4, PI - 1e-6, 4.0],
        vec![6e-9, 0.5 * PI + 3e-7, PI - 6e-9],
    ] {
        let n = cuts.len();
        let mut segs = Vec::new();
        for k in 0..n {
            let (from, to) = (at(cuts[k]), at(cuts[(k + 1) % n]));
            let m = Vec2::new(a, 0.0);
            segs.push(Segment::ellipse(
                Point2::ORIGIN,
                m,
                b / a,
                [from, to],
                Sense::Forward,
            ));
        }
        let r = region(segs, vec![]);
        for span in [[0.0, h], [h, 0.0]] {
            let (body, f) = built(&r, &plain(), span, t);
            assert_eq!(f.walls[0].len(), n, "{cuts:?}");
            close(volume(&body, Point3::new(0.0, 0.0, h / 2.0)), want, REL);
            let mut walls = 0;
            for face in body.faces() {
                let scx_surface::Surface::Procedural(s) = face.surface() else {
                    continue;
                };
                let scx_surface::Definition::DraftWall(w) = s.definition() else {
                    continue;
                };
                walls += 1;
                assert!(
                    matches!(w.generator(), scx_surface::Generator::Conic { .. }),
                    "{cuts:?}: {:?}",
                    w.generator()
                );
                assert!(
                    matches!(s.proof(), scx_surface::NetProof::Certified { .. }),
                    "{cuts:?}: {:?}",
                    s.proof()
                );
            }
            assert_eq!(walls, n, "{cuts:?}");
        }
    }
}

/// PF2460: each drafted wall's net is certified within a tenth of the zone, solidcore's
/// bound for a drafted extrusion's wall (`wall_target`, `offset/draft/definition.rs`).
/// Fitted at half the zone, as before, a wall's net stood half the full check's allowance
/// from its definition and nothing read on it could settle a pair. The ellipse's walls and the mixed profile's cubic, on the plain
/// and the tilted frame; the cubic's wall (row PF2469) within a thousandth of the zone.
#[test]
fn a_drafted_walls_net_is_fitted_within_a_tenth_of_the_zone() {
    let zone = doc().resolution().zone().mm();
    let ellipse_region = region(ellipse(p(0.0, 0.0), 4.0, 2.0), vec![]);
    let mixed_region = region(mixed(), vec![]);
    // each profile, its slope and whether it has a polynomial edge to rule
    for (r, t, cubic) in [
        (&ellipse_region, 0.5, false),
        (&ellipse_region, -0.3, false),
        (&mixed_region, 0.1, true),
    ] {
        for frame in [plain(), tilted()] {
            let (body, _) = built(r, &frame, [0.0, 1.0], t);
            let mut walls = 0;
            let mut ruled = 0;
            for face in body.faces() {
                let scx_surface::Surface::Procedural(s) = face.surface() else {
                    continue;
                };
                let scx_surface::Definition::DraftWall(w) = s.definition() else {
                    continue;
                };
                walls += 1;
                let scx_surface::NetProof::Certified { bound } = s.proof() else {
                    panic!("t {t}: {:?}", s.proof());
                };
                assert!(bound <= 0.1 * zone, "t {t}: {bound}");
                // PF2469: the cubic's wall is ruled between offset rows fitted within the
                // pin's thousandth of the zone, exact in `v`
                if matches!(w.generator(), scx_surface::Generator::Nurbs(_)) {
                    ruled += 1;
                    assert!(bound <= 0.001 * zone, "t {t}: {bound}");
                    assert_eq!(s.net().knots(scx_nurbs_surface::ParamAxis::V).len(), 4);
                }
            }
            assert!(walls > 0, "t {t}");
            assert_eq!(ruled > 0, cubic, "t {t}");
        }
    }
}

#[test]
fn an_ellipse_with_a_round_hole_matches_its_integral() {
    let (a, b, rho, t, h) = (4.0, 2.0, 0.3, 0.5, 1.0);
    let hole = vec![Segment::circle(p(1.0, 0.0), rho, Sense::Reversed)];
    let r = region(ellipse(p(0.0, 0.0), a, b), vec![hole]);
    let (body, f) = built(&r, &plain(), [0.0, h], t);
    assert_eq!(f.walls.len(), 2);
    // The hole widens by `z t`: its frustum `pi ∫ (rho + z t)^2 dz` comes off.
    let frustum = PI * (rho * rho * h + rho * t * h * h + t * t * h * h * h / 3.0);
    let want = offset_volume(PI * a * b, ellipse_perimeter(a, b), PI, t, h) - frustum;
    close(volume(&body, Point3::new(0.0, 0.0, 0.5)), want, REL);
}

/// PF5640: [`an_ellipse_with_a_round_hole_matches_its_integral`] with the hole seamed off
/// angle 0 (the drafted-wall build's own whole-circle wall): the same volume, the Full check
/// finding what it finds for the plain hole, and the top vertex at `centre + (rho + h t) seam`.
#[test]
fn an_ellipse_with_a_seamed_round_hole_matches_its_integral() {
    let (a, b, rho, t, h) = (4.0, 2.0, 0.3, 0.5, 1.0);
    let frustum = PI * (rho * rho * h + rho * t * h * h + t * t * h * h * h / 3.0);
    let want = offset_volume(PI * a * b, ellipse_perimeter(a, b), PI, t, h) - frustum;
    // The drafted ellipse walls leave radial orders undecided under the Full check whatever
    // the hole's seam; the hole seamed anywhere finds what the plain hole finds.
    let full = |seam: UnitVec2| {
        let hole = vec![Segment::circle_from(
            p(1.0, 0.0),
            rho,
            seam,
            Sense::Reversed,
        )];
        let r = region(ellipse(p(0.0, 0.0), a, b), vec![hole]);
        let (body, _) = built(&r, &plain(), [0.0, h], t);
        let doc = doc();
        let report = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        (body, report)
    };
    let (_, plain_report) = full(UnitVec2::X);
    for deg in [45.0_f64, 90.0, 180.0, 270.0] {
        let seam = UnitVec2::from_angle(deg.to_radians()).unwrap();
        let (body, report) = full(seam);
        assert!(
            report.list.is_empty()
                && report.class == Class::Solid
                && report.undecided.len() == plain_report.undecided.len(),
            "seam {deg}: {report:?} against {plain_report:?}"
        );
        close(volume(&body, Point3::new(0.0, 0.0, 0.5)), want, REL);
        let top = rho + h * t;
        let on = Point3::new(1.0 + top * seam.x, top * seam.y, h);
        assert!(
            body.vertices().any(|v| v.point().distance(on) < 1e-9),
            "seam {deg}: no top vertex at {on:?}"
        );
    }
}

/// Line, quarter arc, line, cubic, line, line: smooth joints but at `(0, 4)` and `(0, 0)`.
fn mixed() -> Vec<Segment> {
    vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        Segment::arc(p(4.0, 1.0), p(4.0, 0.0), p(5.0, 1.0), Sense::Forward),
        Segment::line(p(5.0, 1.0), p(5.0, 2.0)),
        Segment::cubic(p(5.0, 2.0), p(5.0, 3.0), p(3.0, 4.0), p(2.0, 4.0)),
        Segment::line(p(2.0, 4.0), p(0.0, 4.0)),
        Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
    ]
}

/// The cubic's length by Simpson's rule on 4000 panels.
fn cubic_length(q: [Point2; 4]) -> f64 {
    let speed = |s: f64| {
        let u = 1.0 - s;
        let w = [
            -3.0 * u * u,
            3.0 * u * u - 6.0 * u * s,
            6.0 * u * s - 3.0 * s * s,
            3.0 * s * s,
        ];
        let dx: f64 = q.iter().zip(w).map(|(c, w)| c.x * w).sum();
        let dy: f64 = q.iter().zip(w).map(|(c, w)| c.y * w).sum();
        fmath::hypot(dx, dy)
    };
    let n = 4000;
    let h = 1.0 / f64::from(n);
    let mut sum = speed(0.0) + speed(1.0);
    for i in 1..n {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * speed(f64::from(i) * h);
    }
    sum * h / 3.0
}

/// Moved in by `d` (below the cubic's least radius of curvature), the section's area is
/// `A - L d + c d^2`, where `c` sums `tan(θ/2)` over the mitred corners (two right angles:
/// 2) and half the smooth turning (a half turn: `pi / 2`). The same holds moved out.
#[test]
fn a_mixed_line_arc_cubic_profile_matches_its_offset_integral() {
    let r = region(mixed(), vec![]);
    let q = [p(5.0, 2.0), p(5.0, 3.0), p(3.0, 4.0), p(2.0, 4.0)];
    let len = 11.0 + FRAC_PI_2 + cubic_length(q);
    let c = 2.0 + FRAC_PI_2;
    for (t, h) in [(0.1, 2.0), (-0.2, 1.5)] {
        let (body, f) = built(&r, &plain(), [0.0, h], t);
        assert_eq!(body.faces().len(), 8, "{t}");
        assert_eq!(f.walls[0].len(), 6);
        close(
            volume(&body, Point3::new(2.5, 2.0, h / 2.0)),
            offset_volume(r.area(), len, c, t, h),
            REL,
        );
    }
}

/// Four cubics near a circle of radius 10, tapered in at 5 degrees over 10: every wall a
/// drafted wall, affine along `v` (SD221). At a loose and a tight accuracy the volume is
/// the offset integral `A h - L t h²/2 + π t² h³/3` to the top's fit (`REL`), and within
/// its reported error of the volume at `1e-12`, which the error holds; so is a volume
/// alone (one 3-point Gauss piece across each wall's inner integral) of its own at `1e-12`.
#[test]
fn a_drafted_round_holds_its_offset_integral_at_each_accuracy() {
    let k = 10.0 * 0.552_284_749_8;
    let quarters = [
        [p(10.0, 0.0), p(10.0, k), p(k, 10.0), p(0.0, 10.0)],
        [p(0.0, 10.0), p(-k, 10.0), p(-10.0, k), p(-10.0, 0.0)],
        [p(-10.0, 0.0), p(-10.0, -k), p(-k, -10.0), p(0.0, -10.0)],
        [p(0.0, -10.0), p(k, -10.0), p(10.0, -k), p(10.0, 0.0)],
    ];
    let segs = quarters
        .iter()
        .map(|q| Segment::cubic(q[0], q[1], q[2], q[3]))
        .collect();
    let r = region(segs, vec![]);
    let len: f64 = quarters.iter().map(|q| cubic_length(*q)).sum();
    let (t, h) = (fmath::tan(5f64.to_radians()), 10.0);
    let (body, _) = built(&r, &plain(), [0.0, h], t);
    for f in body.faces() {
        let s = f.surface();
        assert!(
            matches!(s, scx_surface::Surface::Plane(_)) || s.affine_along_v(),
            "{:?}",
            f.id()
        );
    }
    let at = |acc: f64| {
        let spec = MassSpec::new(RelAccuracy::new(acc).unwrap()).with_about(Point3::ORIGIN);
        mass(
            &body,
            &spec,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let alone = |acc: f64| {
        let v = scx_mass::volume(
            &body,
            RelAccuracy::new(acc).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        (v.value, v.error)
    };
    // The mass about the origin and a volume alone about the body's reference differ by
    // 2e-5 here, each stating about 1e-9 (PF2371: the walls meet the top's fit only to
    // the fit, so the volume moves with the reference). Until that is fixed each request
    // is held to its own at `1e-12`.
    let want = offset_volume(r.area(), len, PI, t, h);
    let fine = (at(1e-12).volume, alone(1e-12).0);
    for acc in [1e-6, 1e-9] {
        let (m, (v, ve)) = (at(acc), alone(acc));
        for (what, got, err, fine) in [
            ("mass", m.volume, m.error.volume, fine.0),
            ("volume alone", v, ve, fine.1),
        ] {
            close(got, want, REL);
            let miss = (got - fine).abs();
            assert!(miss <= acc * want, "{acc:e} {what}: {got} against {fine}");
            assert!(
                miss <= err.max(1e-13 * want),
                "{acc:e} {what}: miss {miss:e} not covered by the error {err:e}"
            );
        }
    }
}

/// The drafted round's surface area against its closed form: each cap's offset area
/// `A0 - L0 d + pi d^2` (`d = t z`) and the walls' `(L0 h - pi t h^2) sqrt(1 + t^2)`, the
/// offset perimeter `L0 - 2 pi d` over the slant. The walls are affine along `v` and read
/// from their definition, so their fitted nets' `v` knots cut nothing (SD221); each accuracy
/// is held to the request at `1e-12` and its miss covered by its stated error.
#[test]
fn a_drafted_round_holds_its_surface_area_at_each_accuracy() {
    let k = 10.0 * 0.552_284_749_8;
    let quarters = [
        [p(10.0, 0.0), p(10.0, k), p(k, 10.0), p(0.0, 10.0)],
        [p(0.0, 10.0), p(-k, 10.0), p(-10.0, k), p(-10.0, 0.0)],
        [p(-10.0, 0.0), p(-10.0, -k), p(-k, -10.0), p(0.0, -10.0)],
        [p(0.0, -10.0), p(k, -10.0), p(10.0, -k), p(10.0, 0.0)],
    ];
    let segs = quarters
        .iter()
        .map(|q| Segment::cubic(q[0], q[1], q[2], q[3]))
        .collect();
    let r = region(segs, vec![]);
    let len: f64 = quarters.iter().map(|q| cubic_length(*q)).sum();
    let (t, h) = (fmath::tan(5f64.to_radians()), 10.0);
    let (body, _) = built(&r, &plain(), [0.0, h], t);
    let at = |acc: f64| {
        let spec = MassSpec::new(RelAccuracy::new(acc).unwrap());
        mass(
            &body,
            &spec,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let a0 = r.area();
    let top = a0 - len * t * h + PI * t * t * h * h;
    let walls = (len * h - PI * t * h * h) * (1.0 + t * t).sqrt();
    let want = a0 + top + walls;
    let fine = at(1e-12).area;
    close(fine, want, REL);
    for acc in [1e-6, 1e-9] {
        let m = at(acc);
        close(m.area, want, REL);
        let miss = (m.area - fine).abs();
        assert!(miss <= acc * want, "{acc:e}: {} against {fine}", m.area);
        assert!(
            miss <= m.error.area.max(1e-13 * want),
            "{acc:e}: miss {miss:e} not covered by the error {:e}",
            m.error.area
        );
    }
}

/// The ellipse 4 by 2 has least radius of curvature `b^2 / a = 1`: leaning in at slope
/// `t` its wall folds at height `1 / t`, and is refused there by name.
#[test]
fn past_the_fold_height_the_taper_is_refused() {
    let r = region(ellipse(p(0.0, 0.0), 4.0, 2.0), vec![]);
    for t in [1.0, 0.5] {
        let _ = built(&r, &plain(), [0.0, 0.95 / t], t);
        let e = taper(&r, &plain(), [0.0, 1.05 / t], t).unwrap_err();
        assert_eq!(e.name(), "Folds", "{e}");
        let TaperError::Refused(TaperRefusal::Folds { at, radius, .. }) = e else {
            panic!("{e}");
        };
        assert!((1.0..=1.05).contains(&radius.mm()), "{}", radius.mm());
        assert!((1.0 / t..=1.05 / t).contains(&at.mm()), "{}", at.mm());
    }
    // Leaning out a convex wall does not fold.
    let _ = built(&r, &plain(), [0.0, 3.0], -1.0);
}

/// The cubic's area term `∫ (x y' - y x') / 2` (exact by three-point Gauss-Legendre: the
/// integrand is of degree 5) and its length (by the same rule on 64 panels).
fn cubic_area_length(c: [Point2; 4]) -> (f64, f64) {
    let at = |s: f64| {
        let r = 1.0 - s;
        let b = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
        let d = [
            -3.0 * r * r,
            3.0 * r * (r - 2.0 * s),
            3.0 * s * (2.0 * r - s),
            3.0 * s * s,
        ];
        let mut q = [0.0; 4];
        for k in 0..4 {
            q[0] += b[k] * c[k].x;
            q[1] += b[k] * c[k].y;
            q[2] += d[k] * c[k].x;
            q[3] += d[k] * c[k].y;
        }
        q
    };
    let g = f64::sqrt(0.6) / 2.0;
    let rule = [
        (0.5 - g, 5.0 / 18.0),
        (0.5, 8.0 / 18.0),
        (0.5 + g, 5.0 / 18.0),
    ];
    let mut area = 0.0;
    for (s, w) in rule {
        let [x, y, dx, dy] = at(s);
        area += w * (x * dy - y * dx) / 2.0;
    }
    let panels = 64;
    let mut len = 0.0;
    for i in 0..panels {
        for (s, w) in rule {
            let [_, _, dx, dy] = at((f64::from(i) + s) / f64::from(panels));
            len += w * fmath::hypot(dx, dy) / f64::from(panels);
        }
    }
    (area, len)
}

/// The stadium of [`a_drafted_nearly_straight_spline_keeps_its_walls_on_their_corners`]
/// with its top the cubics `top`, and its area and length.
fn stadium(top: [[Point2; 4]; 2]) -> (Vec<Segment>, f64, f64) {
    let r = 24.3;
    let (start, end) = (top[0][0], top[1][3]);
    let (left, right) = (p(end.x, end.y - r), p(start.x, start.y - r));
    let (bl, br) = (p(end.x, end.y - 2.0 * r), p(start.x, start.y - 2.0 * r));
    let mut outer: Vec<Segment> = top
        .iter()
        .map(|c| Segment::cubic(c[0], c[1], c[2], c[3]))
        .collect();
    outer.push(Segment::arc(left, end, bl, Sense::Forward));
    outer.push(Segment::line(bl, br));
    outer.push(Segment::arc(right, br, start, Sense::Forward));
    let (mut area, mut len) = (0.0, 0.0);
    for c in top {
        let (a, l) = cubic_area_length(c);
        area += a;
        len += l;
    }
    // Each half circle: `∫ (x y' - y x') / 2 = r² π / 2 + (centre × chord) / 2`.
    for (centre, a, b) in [(left, end, bl), (right, br, start)] {
        area += r * r * PI / 2.0 + (centre.x * (b.y - a.y) - centre.y * (b.x - a.x)) / 2.0;
        len += PI * r;
    }
    area += (bl.x * br.y - bl.y * br.x) / 2.0;
    len += br.x - bl.x;
    (outer, area, len)
}

/// Pin #23378 and #23598 (`a_drafted_nearly_straight_spline_keeps_its_walls_on_their_corners`):
/// a stadium whose top is two cubics within `3e-7` of the line `y = 108.6` (from an imported
/// spline), the half circles of radius 24.3 at its ends and a line along the bottom, drafted
/// 10° outward over 80. Within the resolution of their chords the cubics are those lines, as
/// the pin's profile read takes them (row PF1126; `Region::lines_within`, the read the taper
/// takes its profile by, since a region keeps a cubic bent past rounding, #26596): their walls are drafted
/// planes, meeting the arcs' cones on their corners, and the solid is closed at the offset
/// volume `A h - L t h² / 2 + π t² h³ / 3` of the line stadium. So it is with the cubics' end
/// tangents along the line too (their inner control points at either end moved onto it, by
/// at most `3e-7`), `A` and `L` summed from the pieces (the cubics' by Gauss-Legendre).
#[test]
fn a_drafted_nearly_straight_spline_keeps_its_walls_on_their_corners() {
    let y = 108.60000000000001;
    let mut top = [
        [
            p(22.9046875, y),
            p(22.1226345485602, 108.59999969569137),
            p(21.340581597201535, 108.59999991448386),
            p(20.558528645833334, y),
        ],
        [
            p(20.558528645833334, y),
            p(19.740407986132755, 108.60000008946011),
            p(18.922287326421745, 108.60000003306719),
            p(18.104166666666668, y),
        ],
    ];
    let t = -fmath::tan(10.0_f64.to_radians());
    let h = 80.0;
    let (outer, area, len) = stadium(top);
    let r = region(outer, vec![]);
    assert!(
        r.lines_within(doc().resolution().zone().mm())
            .outer()
            .segments()[..2]
            .iter()
            .all(|s| matches!(s, Segment::Line { .. })),
        "{:?}",
        r.outer().segments()
    );
    let (body, _) = built(&r, &plain(), [0.0, h], t);
    let want = offset_volume(area, len, PI, t, h);
    close(volume(&body, Point3::ORIGIN), want, REL);
    top[0][1].y = y;
    top[1][2].y = y;
    let (outer, area, len) = stadium(top);
    let (body, _) = built(&region(outer, vec![]), &plain(), [0.0, h], t);
    let want = offset_volume(area, len, PI, t, h);
    close(volume(&body, Point3::ORIGIN), want, REL);
}

/// A segment's length by Simpson's rule on 4000 panels of its own derivative.
fn segment_length(s: &Segment) -> f64 {
    let speed = |t: f64| s.derivative_at(t).length();
    let n = 4000;
    let h = 1.0 / f64::from(n);
    let mut sum = speed(0.0) + speed(1.0);
    for i in 1..n {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * speed(f64::from(i) * h);
    }
    sum * h / 3.0
}

/// The mixed profile with its cubic replaced by a hyperbola arc or a quartic Bezier
/// (area-sweep-surf3 slice 2) leaving and reaching the same tangents, so its corners, and
/// the offset coefficient, are the same.
#[test]
fn a_hyperbola_arc_or_a_bezier_profile_matches_its_offset_integral() {
    let kinds = [
        Segment::rational(p(5.0, 2.0), p(5.0, 4.0), p(2.0, 4.0), 1.5).unwrap(),
        Segment::bezier(&[
            p(5.0, 2.0),
            p(5.0, 2.7),
            p(4.5, 3.6),
            p(2.7, 4.0),
            p(2.0, 4.0),
        ])
        .unwrap(),
    ];
    for curve in kinds {
        let mut segs = mixed();
        segs[3] = curve;
        let r = region(segs.clone(), vec![]);
        // the region's exact area against the shoelace sum over 4000 chords of every segment
        let green: f64 = segs
            .iter()
            .map(|g| {
                (0..4000)
                    .map(|i| {
                        let (a, b) = (
                            g.point_at(f64::from(i) / 4000.0),
                            g.point_at(f64::from(i + 1) / 4000.0),
                        );
                        0.5 * (a.x * b.y - a.y * b.x)
                    })
                    .sum::<f64>()
            })
            .sum();
        close(r.area(), green, 1e-6);
        let len = 11.0 + FRAC_PI_2 + segment_length(&curve);
        let c = 2.0 + FRAC_PI_2;
        for (t, h) in [(0.1, 2.0), (-0.2, 1.5)] {
            let (body, f) = built(&r, &plain(), [0.0, h], t);
            assert_eq!(body.faces().len(), 8, "{curve:?} {t}");
            assert_eq!(f.walls[0].len(), 6);
            close(
                volume(&body, Point3::new(2.5, 2.0, h / 2.0)),
                offset_volume(r.area(), len, c, t, h),
                // the hyperbola's drafted wall comes within 2e-7 relative: inside `REL`'s own
                // estimate (half the resolution times a wall of about 30 over a volume of about
                // 30, 5e-6) but past `REL`'s margin, which the cubic happens to meet
                5e-7,
            );
        }
    }
}

/// The area and length of a closed loop of segments by its points alone: the shoelace sum
/// and the chord sum over `n` and `2 n` points a segment, extrapolated (Richardson; both
/// errors fall as `n⁻²`).
fn area_length(segments: &[Segment]) -> (f64, f64) {
    let sums = |n: u32| {
        let (mut a, mut l) = (0.0, 0.0);
        for s in segments {
            for i in 0..n {
                let (q, r) = (
                    s.point_at(f64::from(i) / f64::from(n)),
                    s.point_at(f64::from(i + 1) / f64::from(n)),
                );
                a += q.x * r.y - q.y * r.x;
                l += (r - q).length();
            }
        }
        (0.5 * a, l)
    };
    let ((a1, l1), (a2, l2)) = (sums(4000), sums(8000));
    ((4.0 * a2 - a1) / 3.0, (4.0 * l2 - l1) / 3.0)
}

/// Swap seg2: profile pieces as `scx_planar::nurbs_segments` cuts them from a traced curve
/// take the general taper route, their joints smooth. A closed uniform cubic B-spline round a
/// hexagon (written clamped, each span a Bézier on a triple knot, as SolidCraft traces a
/// joined run) is six cubics meeting C2; an ellipse traced as four rational quarters is four
/// ellipse arcs. Each tapers to a solid whose volume is the convex offset's integral
/// (`c = π` for a smooth convex loop), from the loop's own area and length.
#[test]
fn traced_nurbs_pieces_taper_as_their_offset_integral() {
    // The uniform cubic B-spline of the closed hexagon P: span k's Bézier controls are
    // (P[k-1] + 4 P[k] + P[k+1]) / 6, (2 P[k] + P[k+1]) / 3, (P[k] + 2 P[k+1]) / 3, and
    // (P[k] + 4 P[k+1] + P[k+2]) / 6.
    let hex: Vec<Point2> = (0..6)
        .map(|k| {
            let (s, c) = fmath::sin_cos(f64::from(k) * PI / 3.0);
            p(10.0 * c + 2.0, 8.0 * s - 1.0)
        })
        .collect();
    let at = |k: usize| hex[k % 6];
    let mix = |a: Point2, wa: f64, b: Point2, wb: f64, c: Point2, wc: f64| {
        p(
            (wa * a.x + wb * b.x + wc * c.x) / (wa + wb + wc),
            (wa * a.y + wb * b.y + wc * c.y) / (wa + wb + wc),
        )
    };
    let mut pts = Vec::new();
    for k in 0..6 {
        let (a, b, c, d) = (at(k + 5), at(k), at(k + 1), at(k + 2));
        if k == 0 {
            pts.push(mix(a, 1.0, b, 4.0, c, 1.0));
        }
        pts.push(mix(b, 2.0, c, 1.0, c, 0.0));
        pts.push(mix(b, 1.0, c, 2.0, c, 0.0));
        pts.push(mix(b, 1.0, c, 4.0, d, 1.0));
    }
    let first = pts[0];
    *pts.last_mut().unwrap() = first;
    let mut knots = vec![0.0; 4];
    for k in 1..6 {
        knots.extend([f64::from(k); 3]);
    }
    knots.extend([6.0; 4]);
    let spline = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(3, knots).unwrap(),
        pts.iter().map(|q| [q.x, q.y]).collect(),
        None,
    )
    .unwrap();

    let (a, b) = (6.0, 3.5);
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let quarters: Vec<[f64; 2]> = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ]
    .iter()
    .map(|q| [q[0] * a, q[1] * b])
    .collect();
    let ellipse = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        )
        .unwrap(),
        quarters,
        Some(vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0]),
    )
    .unwrap();

    // The spline's drafted cubics are the slow part: it is built in the plain frame only.
    for (curve, pieces, frames) in [
        (spline, 6, vec![plain()]),
        (ellipse, 4, vec![plain(), tilted()]),
    ] {
        let segs = scx_planar::nurbs_segments(&curve).unwrap();
        assert_eq!(segs.len(), pieces);
        let (area, len) = area_length(&segs);
        let r = region(segs, vec![]);
        let (t, height) = (0.1, 5.0);
        for frame in frames {
            let (body, faces) = built(&r, &frame, [0.0, height], t);
            assert_eq!(faces.walls[0].len(), pieces);
            let want = offset_volume(area, len, PI, t, height);
            // The drafted walls' nets are within half the resolution (`REL`'s model): a
            // volume good to that times the walls' area.
            let rel = 0.5e-5 * len * height / want;
            close(volume(&body, frame.origin()), want, rel);
        }
    }
}

/// The pin's `an_offset_trim_whose_solve_runs_past_the_branch_bound_is_refused` (#36091, a
/// panic-fuzz case that ran for minutes): an ellipse of radii 0.95 and 6.73 centred at
/// x = 1e15, to be drafted 36 degrees over 1e12. The pin refuses it in the offset's trim; here
/// the profile is out of range and never reaches a draft.
#[test]
fn an_ellipse_too_far_out_to_draft_is_no_region() {
    let c = p(1e15, 4.550_510_229_637_899);
    let (rx, ry) = (0.952_436_106_859_052_4, 6.732_762_202_420_514);
    let m = Vec2::new(0.0, ry);
    let (n, s) = (p(c.x, c.y + ry), p(c.x, c.y - ry));
    let ring = vec![
        Segment::ellipse(c, m, rx / ry, [n, s], Sense::Forward),
        Segment::ellipse(c, m, rx / ry, [s, n], Sense::Forward),
    ];
    let got = Region::new(ring, Vec::new(), doc().resolution());
    assert!(
        matches!(got, Err(PlanarError::OutOfRange { .. })),
        "{got:?}"
    );
}

// ---- PF1473: sharp corners of Béziers (the pin's offset method) ----------------------------

/// The taper at slope `t` with the corner rule `corner`.
fn cornered_taper(
    r: &Region,
    h: f64,
    t: f64,
    corner: Corner,
) -> Result<(Brep, TaperFaces), TaperError> {
    let doc = doc();
    extrude(
        r,
        &plain(),
        Span::new(Length::from_mm(0.0), Length::from_mm(h)),
        Taper::new(fmath::atan(t), corner),
        &mut PlainCx::new().cx(&doc),
    )
    .map(|m| (m.body, m.faces))
}

/// [`built`] for [`cornered_taper`].
fn cornered_built(r: &Region, h: f64, t: f64, corner: Corner) -> (Brep, TaperFaces) {
    let (b, f) = cornered_taper(r, h, t, corner).unwrap();
    for e in b.edges() {
        let fins: Vec<_> = e.fins().collect();
        if matches!(e.shape(), EdgeShape::Collapsed) {
            // a round corner's apex: one use, by the cone round it
            assert_eq!(fins.len(), 1, "{:?}", e.id());
            continue;
        }
        assert_eq!(fins.len(), 2, "{:?}", e.id());
        assert_ne!(fins[0].sense, fins[1].sense, "{:?}", e.id());
    }
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let doc = doc();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(&b, &mut cx, Scope::Import).unwrap().class;
    assert_eq!(class, Class::Solid);
    (b, f)
}

/// The cubic of [`cornered`]: it leaves the line below it at a sharp corner of
/// `atan(1/2)` and reaches the line after it smoothly.
const CORNER_CUBIC: [Point2; 4] = [
    Point2::new(5.0, 2.0),
    Point2::new(4.5, 3.0),
    Point2::new(3.0, 4.0),
    Point2::new(2.0, 4.0),
];

/// Line, quarter arc, line, cubic, line, line: a sharp corner of a line and a cubic at
/// `(5, 2)`, two right angles of lines at `(0, 4)` and `(0, 0)`, the other joints smooth.
fn cornered() -> Vec<Segment> {
    let [a, b, c, d] = CORNER_CUBIC;
    vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        Segment::arc(p(4.0, 1.0), p(4.0, 0.0), p(5.0, 1.0), Sense::Forward),
        Segment::line(p(5.0, 1.0), p(5.0, 2.0)),
        Segment::cubic(a, b, c, d),
        Segment::line(p(2.0, 4.0), p(0.0, 4.0)),
        Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
    ]
}

/// The offset coefficient of [`cornered`]: `tan(θ/2)` over its mitred corners (two right
/// angles and the cubic's turn `θ = atan(1/2)`) and half the smooth turning, `(π - θ) / 2`.
fn cornered_c() -> f64 {
    let theta = fmath::atan(0.5);
    2.0 + fmath::tan(0.5 * theta) + 0.5 * (PI - theta)
}

/// Leaning out under the tangent rule, the line and the cubic part at their sharp corner:
/// the gap is closed by the two walls' tangent planes, which meet on the meet of the moved
/// end tangents (the pin's `LinearExtension` corner pieces). Every section is then exactly
/// the offset with that corner mitred, so the volume is the offset integral to the net's
/// accuracy, and the two planes are two faces more, listed as corners.
#[test]
fn a_cubic_parting_from_a_line_at_a_corner_closes_by_tangent_planes() {
    let r = region(cornered(), vec![]);
    // the profile's length: lines 4 + 1 + 2 + 4, the quarter arc, the cubic
    let len = 11.0 + FRAC_PI_2 + cubic_length(CORNER_CUBIC);
    let (t, h) = (-0.2, 1.5);
    let (body, f) = cornered_built(&r, h, t, Corner::Tangent);
    assert_eq!(body.faces().len(), 10);
    assert_eq!(f.walls[0].len(), 6);
    assert_eq!(f.corners.len(), 2);
    let planes = f
        .corners
        .iter()
        .filter(|(_, c)| {
            matches!(
                body.face(*c).unwrap().surface(),
                scx_surface::Surface::Plane(_)
            )
        })
        .count();
    assert_eq!(planes, 2);
    close(
        volume(&body, Point3::new(2.5, 2.0, h / 2.0)),
        offset_volume(r.area(), len, cornered_c(), t, h),
        REL,
    );
}

/// PF1692: leaning out under the round rule, the profile's three sharp corners (two right
/// angles of lines and the line meeting the cubic) part, and each gap is closed by the cone
/// with its apex at the joint through the arc of radius `|d|` about it (the pin's arc about
/// the corner ruled to the corner; before, refused `Seam`). Every section is then exactly
/// the offset with rounded corners, `c = pi` (half the whole turning), so the volume is the
/// offset integral to the net's accuracy; the three cones are faces more, listed as corners.
#[test]
fn leaning_out_under_the_round_rule_each_corner_is_a_cone() {
    let r = region(cornered(), vec![]);
    let len = 11.0 + FRAC_PI_2 + cubic_length(CORNER_CUBIC);
    let (t, h) = (-0.2, 1.5);
    let (body, f) = cornered_built(&r, h, t, Corner::Round);
    assert_eq!(body.faces().len(), 11);
    assert_eq!(f.walls[0].len(), 6);
    assert_eq!(f.corners.len(), 3);
    for (_, c) in &f.corners {
        assert!(matches!(
            body.face(*c).unwrap().surface(),
            scx_surface::Surface::Cone(_)
        ));
    }
    close(
        volume(&body, Point3::new(2.5, 2.0, h / 2.0)),
        offset_volume(r.area(), len, PI, t, h),
        REL,
    );
}

/// The largest distance, over a grid of the face's surface, from the drafted wall it
/// stands for: a point at height `z` is off the wall by how far its distance from the
/// segment `seg` (its foot found by Newton from the nearest of 2000 samples) differs from
/// `|t| z`.
fn off_wall(n: &scx_nurbs_surface::NurbsSurface<3>, t: f64, seg: &Segment) -> f64 {
    let dom = n.domain();
    let (u0, u1) = (dom.x_interval().min(), dom.x_interval().max());
    let (v0, v1) = (dom.y_interval().min(), dom.y_interval().max());
    let mut worst: f64 = 0.0;
    for i in 0..=40 {
        for k in 0..=10 {
            let u = u0 + (u1 - u0) * f64::from(i) / 40.0;
            let v = v0 + (v1 - v0) * f64::from(k) / 10.0;
            let q = n
                .point(
                    [u, v],
                    [scx_nurbs::Approach::Above, scx_nurbs::Approach::Above],
                )
                .unwrap();
            let x = p(q[0], q[1]);
            let mut s = (0..=2000)
                .map(|j| f64::from(j) / 2000.0)
                .min_by(|a, b| {
                    (seg.point_at(*a) - x)
                        .length()
                        .total_cmp(&(seg.point_at(*b) - x).length())
                })
                .unwrap();
            for _ in 0..20 {
                let (g, d1) = (seg.point_at(s), seg.derivative_at(s));
                let w = g - x;
                let ds = (w.x * d1.x + w.y * d1.y) / (d1.x * d1.x + d1.y * d1.y);
                s = (s - ds).clamp(0.0, 1.0);
            }
            let dist = (seg.point_at(s) - x).length();
            worst = worst.max((dist - t.abs() * q[2]).abs());
        }
    }
    worst
}

/// [`off_wall`] of a face that is a ruled net.
fn ruled_off_wall(body: &Brep, face: FaceId, t: f64, seg: &Segment) -> f64 {
    let scx_surface::Surface::Nurbs(n) = body.face(face).unwrap().surface() else {
        panic!("not ruled");
    };
    off_wall(n, t, seg)
}

/// Leaning in, the line and the cubic cross at their sharp corner: the cubic's wall keeps its
/// draft up to the curve it meets the line's wall in (row `PF8846`; ruled to the crossing, as the
/// pin builds it, it stood up to 1.43e-4 mm off). The volume is the mitred offset integral, which
/// leaves out the cubic's bend at the corner, and under the round rule the closing corner is
/// built the same way.
#[test]
fn a_cubic_crossing_a_line_at_a_corner_keeps_its_draft() {
    let r = region(cornered(), vec![]);
    let len = 11.0 + FRAC_PI_2 + cubic_length(CORNER_CUBIC);
    let (t, h) = (0.1, 2.0);
    let [a, b, c, d] = CORNER_CUBIC;
    let cubic = Segment::cubic(a, b, c, d);
    let mut vols = Vec::new();
    for corner in [Corner::Tangent, Corner::Round] {
        let (body, f) = cornered_built(&r, h, t, corner);
        assert_eq!(body.faces().len(), 8);
        assert!(f.corners.is_empty());
        let scx_surface::Surface::Procedural(wall) = body.face(f.walls[0][3][0]).unwrap().surface()
        else {
            panic!("not drafted");
        };
        let off = off_wall(wall.net(), t, &cubic);
        assert!(off < 1e-7, "{off}");
        let v = volume(&body, Point3::new(2.5, 2.0, h / 2.0));
        close(v, offset_volume(r.area(), len, cornered_c(), t, h), 1e-4);
        vols.push(v);
    }
    assert_eq!(vols[0], vols[1]);
}

/// The lens two ellipses of semi-axes 5 and 3 cross in, their centres 1.5 below and above the
/// origin: an arc of each, meeting at two sharp corners on the x axis, from the one on the
/// right or (`from_left`) the one on the left.
fn lens(from_left: bool) -> Vec<Segment> {
    let x = 5.0 * f64::sqrt(0.75);
    let (e, w) = (p(x, 0.0), p(-x, 0.0));
    let arc =
        |y: f64, ends| Segment::ellipse(p(0.0, y), Vec2::new(5.0, 0.0), 0.6, ends, Sense::Forward);
    let mut segs = vec![arc(-1.5, [e, w]), arc(1.5, [w, e])];
    if from_left {
        segs.reverse();
    }
    segs
}

/// The lens's area with each outline moved in by `d` along its normal, from the ellipses alone:
/// the moved upper one from where it meets the x axis on the right round to the left, twice.
fn lens_area(d: f64) -> f64 {
    let at = |u: f64| {
        let (s, c) = (fmath::sin(u), fmath::cos(u));
        let n = fmath::hypot(3.0 * c, 5.0 * s);
        (5.0 * c - 3.0 * d * c / n, 3.0 * s - 1.5 - 5.0 * d * s / n)
    };
    let (mut lo, mut hi) = (0.0, FRAC_PI_2);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if at(m).1 < 0.0 { lo = m } else { hi = m }
    }
    // the trapezia under the moved curve; each halving of the step quarters the error
    let sum = |n: u32| {
        (0..n)
            .map(|i| {
                let u = |i: u32| lo + (FRAC_PI_2 - lo) * f64::from(i) / f64::from(n);
                let (a, b) = (at(u(i)), at(u(i + 1)));
                0.5 * (a.0 - b.0) * (a.1 + b.1)
            })
            .sum::<f64>()
    };
    4.0 * (4.0 * sum(2000) - sum(1000)) / 3.0
}

/// PF7703: two ellipse arcs meeting at a sharp corner, leaning in, are cut where their moved
/// curves cross, as a cubic's is and as the pin's offset method cuts them: each wall is ruled
/// from its arc to what is left of the moved one, and says it owes the constant lean
/// (`RuledCorner`). Held here to the walls' measured distance from that lean, and the volume to
/// the lens moved in at every height, within that distance over the walls. From either corner,
/// and going down.
#[test]
fn two_ellipse_arcs_crossing_at_a_corner_are_ruled_to_the_crossing() {
    let (t, h) = (0.1, 2.0);
    // the section's area is smooth in the height: Simpson on 16 panels
    let want = (0..=16).fold(0.0, |sum, i| {
        let w = match i {
            0 | 16 => 1.0,
            i if i % 2 == 1 => 4.0,
            _ => 2.0,
        };
        sum + w * lens_area(t * h * f64::from(i) / 16.0) * h / 48.0
    });
    for from_left in [false, true] {
        let segs = lens(from_left);
        let length: f64 = segs.iter().map(segment_length).sum();
        let r = region(segs, vec![]);
        // going down makes the mirror image of the body, so its walls are as far off
        let mut off: f64 = 0.0;
        for (corner, height) in [
            (Corner::Tangent, h),
            (Corner::Round, h),
            (Corner::Tangent, -h),
        ] {
            let (body, f) = cornered_built(&r, height, t, corner);
            assert_eq!(body.faces().len(), 4);
            assert!(f.corners.is_empty());
            if height > 0.0 {
                for (wall, seg) in f.walls[0].iter().zip(r.outer().segments()) {
                    off = off.max(ruled_off_wall(&body, wall[0], t, seg));
                }
                eprintln!("ruled walls off the drafted ones by at most {off:e} mm");
            }
            assert!(off < 2e-3, "{off}");
            let v = volume(&body, Point3::new(0.0, 0.0, height / 2.0));
            eprintln!("volume {v} for {want}");
            assert!((v - want).abs() <= off * length * h, "{v} for {want}");
            let owed: Vec<_> = scx_brep::op::sampled_warnings(&body)
                .into_iter()
                .filter_map(|w| match w.kind {
                    scx_brep::op::WarningKind::Sampled { owed } => Some(owed),
                    _ => None,
                })
                .collect();
            assert!(owed.contains(&scx_num::cert::Owed::RuledCorner), "{owed:?}");
        }
        let e = cornered_taper(&r, h, t, Corner::Extend).unwrap_err();
        assert_eq!(e.name(), "Seam", "{e}");
    }
}

/// The sector between the axes and a quarter of the ellipse of semi-axes 5 and 3, its first
/// segment the `first`th of the line along x, the arc and the line along y.
fn sector(first: usize) -> Vec<Segment> {
    let (o, x, y) = (p(0.0, 0.0), p(5.0, 0.0), p(0.0, 3.0));
    let mut segs = vec![
        Segment::line(o, x),
        Segment::ellipse(o, Vec2::new(5.0, 0.0), 0.6, [x, y], Sense::Forward),
        Segment::line(y, o),
    ];
    segs.rotate_left(first);
    segs
}

/// The [`sector`] moved in by `d`, from the ellipse alone: its area, and the area of the outline
/// midway between it and the sector where each wall is ruled (`RuledCorner`). The moved arc runs
/// from where it meets `y = d` to where it meets `x = d`; the ruling joins the points at one
/// part of the way along the two in the wall's quarter-arc parameter `x`, the ellipse's angle
/// `pi/4 + 2 atan((2 x - 1) tan(pi/8))`.
fn sector_areas(d: f64) -> [f64; 2] {
    let tan = fmath::tan(PI / 8.0);
    let angle = |x: f64| PI / 4.0 + 2.0 * fmath::atan((2.0 * x - 1.0) * tan);
    let at = |x: f64, d: f64| {
        let (s, c) = (fmath::sin(angle(x)), fmath::cos(angle(x)));
        let n = fmath::hypot(3.0 * c, 5.0 * s);
        (5.0 * c - 3.0 * d * c / n, 3.0 * s - 5.0 * d * s / n)
    };
    // where `past` turns from false to true along the quarter
    let turn = |past: &dyn Fn(f64) -> bool| {
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if past(m) { hi = m } else { lo = m }
        }
        lo
    };
    let (from, to) = (turn(&|x| at(x, d).1 > d), turn(&|x| at(x, d).0 < d));
    // the area under a curve over `[0, 1]` above `y = floor`, by its trapezia; each halving of
    // the step quarters the error
    let under = |curve: &dyn Fn(f64) -> (f64, f64), floor: f64| {
        let sum = |n: u32| {
            (0..n)
                .map(|i| {
                    let x = |i: u32| f64::from(i) / f64::from(n);
                    let (a, b) = (curve(x(i)), curve(x(i + 1)));
                    (a.0 - b.0) * (0.5 * (a.1 + b.1) - floor)
                })
                .sum::<f64>()
        };
        (4.0 * sum(2000) - sum(1000)) / 3.0
    };
    let moved = |x: f64| at(from + x * (to - from), d);
    let midway = |x: f64| {
        let (a, b) = (at(x, 0.0), moved(x));
        (0.5 * (a.0 + b.0), 0.5 * (a.1 + b.1))
    };
    [under(&moved, d), under(&midway, 0.5 * d)]
}

/// PF8650: a line that runs from a corner with another line to a corner with a curve, leaning
/// in. At slope 0.1 its wall was not proved clear of the curve's: it was held by twice the
/// farthest travel alone, and the corner's proof took in too short a part of the curve. From
/// each segment, up and down, over slopes up to a half, against two integrals from the ellipse:
/// the walls ruled to the cut offset (the body asked for by the corner rule, to rounding), and
/// the constant lean, within the ruled wall's measured distance from it, which its warning says.
#[test]
fn a_line_between_a_line_and_an_ellipse_arc_tapers_at_every_slope() {
    let h = 2.0;
    let length = ellipse_perimeter(5.0, 3.0) / 4.0;
    for t in [0.01, 0.1, 0.2, 0.3, 0.5] {
        let [top, midway] = sector_areas(t * h);
        // a ruled body's section is quadratic in the height
        let ruled = h * (15.0 * PI / 4.0 + 4.0 * midway + top) / 6.0;
        // the leaning body's is smooth in it: Simpson on 16 panels
        let lean = (0..=16).fold(0.0, |sum, i| {
            let w = match i {
                0 | 16 => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            sum + w * sector_areas(t * h * f64::from(i) / 16.0)[0] * h / 48.0
        });
        for first in 0..3 {
            let r = region(sector(first), vec![]);
            let mut off: f64 = 0.0;
            for (corner, height) in [
                (Corner::Tangent, h),
                (Corner::Round, h),
                (Corner::Tangent, -h),
            ] {
                let (body, f) = cornered_built(&r, height, t, corner);
                let case = format!("{t} from {first}, {corner:?}, {height}");
                assert_eq!(body.faces().len(), 5, "{case}");
                assert!(f.corners.is_empty(), "{case}");
                if height > 0.0 {
                    let (wall, seg) = f.walls[0]
                        .iter()
                        .zip(r.outer().segments())
                        .find(|(_, s)| matches!(s, Segment::Ellipse { .. }))
                        .unwrap();
                    off = off.max(ruled_off_wall(&body, wall[0], t, seg));
                }
                let v = volume(&body, Point3::new(0.0, 0.0, height / 2.0));
                eprintln!("{case}: {v}, ruled {ruled}, lean {lean}, off {off:e}");
                // the wall's rows are fitted within the zone
                assert!(
                    (v - ruled).abs() <= 1e-5 * length * h,
                    "{case}: {v} for {ruled}"
                );
                assert!(
                    (v - lean).abs() <= off * length * h,
                    "{case}: {v} for {lean}"
                );
                let owed = scx_brep::op::sampled_warnings(&body);
                assert!(
                    owed.iter().any(|w| matches!(
                        w.kind,
                        scx_brep::op::WarningKind::Sampled {
                            owed: scx_num::cert::Owed::RuledCorner
                        }
                    )),
                    "{case}"
                );
            }
        }
    }
}

/// PF8650, far from the origin: the [`sector`] moved by 1e6 both ways, its line along x broken in
/// two that turn by `2^-21`. The built corner stands where the moved lines meet, to the rounding
/// of its coordinates, and the body is the plain sector's but for the sliver under the break.
#[test]
fn a_sector_far_from_the_origin_tapers_to_where_its_lines_meet() {
    let (h, t, k) = (2.0, 0.5, fmath::exp2(-21.0));
    let o = p(999_997.499_93, 1_000_000.0);
    let by = Vec2::new(o.x, o.y);
    let (x, y) = (p(5.0, 0.0) + by, p(0.0, 3.0) + by);
    let broken = p(2.5, -1.25 * k) + by;
    let r = region(
        vec![
            Segment::line(o, broken),
            Segment::line(broken, x),
            Segment::ellipse(o, Vec2::new(5.0, 0.0), 0.6, [x, y], Sense::Forward),
            Segment::line(y, o),
        ],
        vec![],
    );
    let (body, _) = cornered_built(&r, h, t, Corner::Tangent);
    // the stored joint's own two directions: its coordinates round
    let (a, c) = (broken - o, x - broken);
    let half = 0.5 * (c.y / c.x - a.y / a.x);
    let d = t * h;
    let lean = 0.5 * (a.y / a.x + c.y / c.x);
    let want = Point3::new(broken.x - d * lean, broken.y + d, h);
    assert!(half > 0.0);
    let nearest = body
        .vertices()
        .map(|v| v.point().distance(want))
        .fold(f64::INFINITY, f64::min);
    assert!(nearest < 1e-9, "{nearest:e}");
    let [top, midway] = sector_areas(d);
    let ruled = h * (15.0 * PI / 4.0 + 4.0 * midway + top) / 6.0;
    let v = volume(&body, Point3::new(o.x + 1.0, o.y + 1.0, h / 2.0));
    let length = ellipse_perimeter(5.0, 3.0) / 4.0;
    assert!((v - ruled).abs() <= 1e-5 * length * h, "{v} for {ruled}");
}

/// The [`sector`] leaning out: Steiner's area at every height, its three right angles closed by
/// planes that meet, and one arc turning a quarter.
#[test]
fn a_line_between_a_line_and_an_ellipse_arc_leans_out_at_every_slope() {
    let (h, c) = (2.0, 3.0 + PI / 4.0);
    let (area, len) = (15.0 * PI / 4.0, 8.0 + ellipse_perimeter(5.0, 3.0) / 4.0);
    for t in [-0.01, -0.1, -0.3, -0.5] {
        for first in 0..3 {
            let r = region(sector(first), vec![]);
            let (body, f) = cornered_built(&r, h, t, Corner::Tangent);
            assert_eq!(f.corners.len(), 4, "{t} from {first}");
            close(
                volume(&body, Point3::new(0.0, 0.0, h / 2.0)),
                offset_volume(area, len, c, t, h),
                REL,
            );
        }
    }
}

/// A wall ruled to its cut joins the points the clearance reads it by (PF7703,
/// `walls_apart_cut`): the ellipse arc's quarter-arc parameter, broken at its ellipse's axes, at
/// `s` and at the affine image of `s` in the part kept, going up and, `u` turned round, going
/// down. An arc of the ellipse of semi-axes 5 and 3 and the same turned half round about the
/// middle of its chord: over parts of two quarters, a whole one, and one with its ends 8e-13 and
/// 1.6e-12 past the axes, which counted by its own sweep is one piece going up and two going
/// down.
#[test]
fn an_ellipse_arcs_wall_is_ruled_in_its_quarters_parameter() {
    let (t, h) = (0.1, 2.0);
    let d = t * h;
    let below = |mut lo: f64, mut hi: f64, f: &dyn Fn(f64) -> bool| {
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if f(m) { lo = m } else { hi = m }
        }
        0.5 * (lo + hi)
    };
    let mid = |k: f64| (k + 0.5) * FRAC_PI_2;
    let eighth = fmath::tan(PI / 8.0);
    let quarters = |t: f64| {
        let k = (t / FRAC_PI_2).floor();
        k + 0.5 + 0.5 * fmath::tan(0.5 * (t - mid(k))) / eighth
    };
    for ends in [
        [PI / 6.0, 5.0 * PI / 6.0],
        [0.3, 2.2],
        [0.0, FRAC_PI_2],
        [8e-13, FRAC_PI_2 + 1.6e-12],
    ] {
        let [x0, x1] = ends.map(quarters);
        let at = |s: f64, d: f64| {
            let x = x0 + s * (x1 - x0);
            let k = x.floor();
            let phi = mid(k) + 2.0 * fmath::atan((2.0 * (x - k) - 1.0) * eighth);
            let (sn, c) = fmath::sin_cos(phi);
            let l = fmath::hypot(3.0 * c, 5.0 * sn);
            p(5.0 * c - 3.0 * d * c / l, 3.0 * sn - 5.0 * d * sn / l)
        };
        let (a, b) = (at(0.0, 0.0), at(1.0, 0.0));
        let arc =
            |c: Point2, ends| Segment::ellipse(c, Vec2::new(5.0, 0.0), 0.6, ends, Sense::Forward);
        let other = p(a.x + b.x, a.y + b.y);
        let segs = vec![arc(p(0.0, 0.0), [a, b]), arc(other, [b, a])];
        // the moved curves cross where two points of this one have the corners' sum: along the
        // chord the partner's, across it the crossing's
        let across = |s: f64, q: f64| {
            let sum = (at(s, d) - a) + (at(q, d) - b);
            let chord = b - a;
            (
                sum.x * chord.x + sum.y * chord.y,
                sum.y * chord.x - sum.x * chord.y,
            )
        };
        let partner = |s: f64| below(0.5, 1.0, &|q| across(s, q).0 < 0.0);
        let first = below(0.0, 0.5, &|s| across(s, partner(s)).1 > 0.0);
        let last = partner(first);
        assert!(
            first > 1e-3 && last < 1.0 - 1e-3,
            "{ends:?}: {first} {last}"
        );
        let r = region(segs, vec![]);
        for height in [h, -h] {
            let (body, f) = cornered_built(&r, height, t, Corner::Tangent);
            let arc = (r.outer().segments().iter())
                .position(
                    |s| matches!(*s, Segment::Ellipse { centre, .. } if centre == p(0.0, 0.0)),
                )
                .unwrap();
            let wall = f.walls[0][arc][0];
            let scx_surface::Surface::Nurbs(net) = body.face(wall).unwrap().surface() else {
                panic!("not ruled");
            };
            let dom = net.domain();
            let (u, v) = (dom.x_interval(), dom.y_interval());
            for i in 0..=32 {
                let s = f64::from(i) / 32.0;
                let along = if height > 0.0 { s } else { 1.0 - s };
                let read = |v: f64| {
                    net.point(
                        [u.min() + along * u.length(), v],
                        [scx_nurbs::Approach::Above, scx_nurbs::Approach::Above],
                    )
                    .unwrap()
                };
                // the wall runs from its foot, whichever end of `v` that is
                let rows = [read(v.min()), read(v.max())];
                let (foot, top) = if rows[0][2].abs() < rows[1][2].abs() {
                    (rows[0], rows[1])
                } else {
                    (rows[1], rows[0])
                };
                for (got, want) in [(foot, at(s, 0.0)), (top, at(first + s * (last - first), d))] {
                    let off = fmath::hypot(got[0] - want.x, got[1] - want.y);
                    // the net's rows are within a tenth of the zone, 1e-6
                    assert!(off <= 2e-6, "{ends:?} {height} {s}: {off:e}");
                }
            }
        }
    }
}

/// Leaning out, the same two arcs part at each corner and tangent planes close the gap (as they
/// did before): every section is the lens moved out with its two corners mitred.
#[test]
fn two_ellipse_arcs_parting_at_a_corner_close_by_tangent_planes() {
    let segs = lens(false);
    let len: f64 = segs.iter().map(segment_length).sum();
    // the arc's end tangent at the right corner is at `u = pi/6`: (-5/2, 3 sqrt(3)/2)
    let turn = PI - 2.0 * fmath::atan(0.6 * f64::sqrt(3.0));
    let c = 2.0 * fmath::tan(0.5 * turn) + (PI - turn);
    let r = region(segs, vec![]);
    let (t, h) = (-0.1, 2.0);
    let (body, f) = cornered_built(&r, h, t, Corner::Tangent);
    assert_eq!(body.faces().len(), 8);
    assert_eq!(f.corners.len(), 4);
    close(
        volume(&body, Point3::new(0.0, 0.0, h / 2.0)),
        offset_volume(r.area(), len, c, t, h),
        REL,
    );
}

/// Under the curvature rule a cubic's sharp corner is refused as the pin's
/// `CurveExtension` refuses a curve that is neither a line nor an arc.
#[test]
fn a_cubic_corner_under_the_curvature_rule_is_refused() {
    let r = region(cornered(), vec![]);
    for t in [0.1, -0.2] {
        let e = cornered_taper(&r, 1.0, t, Corner::Extend).unwrap_err();
        assert_eq!(e.name(), "Seam", "{e}");
    }
}

/// The D of [`a_kink_within_the_zone_at_the_top_is_smooth_and_one_past_it_a_corner`]: the
/// right half of the circle of radius 5 about the origin, then two cubics round the left
/// through `(-6, 0)`, the first leaving `(0, 5)` turned `kink` radians off the arc's end
/// tangent (to the left, a positive `kink`), or the second turned so at `(-6, 0)` (`at_arc`
/// false). Returns it and its area and length.
fn kinked_d(kink: f64, at_arc: bool) -> (Vec<Segment>, f64, f64) {
    let k = 3.3;
    let (s, c) = (fmath::sin(kink), fmath::cos(kink));
    let mut first = [p(0.0, 5.0), p(-k, 5.0), p(-6.0, k), p(-6.0, 0.0)];
    let mut second = [p(-6.0, 0.0), p(-6.0, -k), p(-k, -5.0), p(0.0, -5.0)];
    if at_arc {
        // the arc arrives along (-1, 0); turned left by `kink`
        first[1] = p(-k * c, 5.0 - k * s);
    } else {
        // the first cubic arrives along (0, -1); turned left by `kink`
        second[1] = p(-6.0 + k * s, -k * c);
    }
    let arc = Segment::arc(p(0.0, 0.0), p(0.0, -5.0), p(0.0, 5.0), Sense::Forward);
    let segs = vec![
        arc,
        Segment::cubic(first[0], first[1], first[2], first[3]),
        Segment::cubic(second[0], second[1], second[2], second[3]),
    ];
    let (mut area, mut len) = (25.0 * PI / 2.0, 5.0 * PI);
    for q in [first, second] {
        let (a, l) = cubic_area_length(q);
        area += a;
        len += l;
    }
    (segs, area, len)
}

/// PF19-a2: a kink between a cubic and an arc (or two cubics) whose turn is too small for
/// the resolution to tell from none at the top: the two walls' moved ends there,
/// `d |t_a - t_b|` apart for the top's offset `d`, within the zone (`1e-5`). Just inside
/// that rule the joint is smooth under every corner rule (each tried once over the four
/// kinks): the walls share the seam along
/// their normals' bisector, and the body is a valid solid of the smooth D's offset volume
/// (`c = pi`; the kink's own wedge, `|t_a - t_b| t^2 h^3 / 6` at most, is about `1e-8` of
/// it). Just
/// past it the joint is a corner, which under the curvature rule neither an arc's wall
/// nor a cubic's can take: refused `Seam`, as before (the other rules close it by one
/// plane: [`a_kink_just_past_the_zone_closes_its_gap_by_one_plane`]).
#[test]
fn a_kink_within_the_zone_at_the_top_is_smooth_and_one_past_it_a_corner() {
    let zone = doc().resolution().zone().mm();
    let (t, h) = (0.2, 2.0);
    let d = t * h;
    // `|t_a - t_b| = 2 sin(kink / 2)`
    let kink_for = |gap: f64| 2.0 * fmath::asin(0.5 * gap / d);
    // each corner rule once over the four kinks (a build takes seconds)
    let cases = [
        (true, 1.0, Corner::Extend),
        (true, -1.0, Corner::Tangent),
        (false, 1.0, Corner::Round),
        (false, -1.0, Corner::Extend),
    ];
    for (at_arc, side, corner) in cases {
        let under = side * kink_for(0.9 * zone);
        let (segs, area, len) = kinked_d(under, at_arc);
        let r = region(segs, vec![]);
        let j = usize::from(!at_arc);
        let segs = r.outer().segments();
        assert!(!scx_planar::smooth_joint(&segs[j], &segs[j + 1]));
        let (body, f) = cornered_built(&r, h, t, corner);
        assert_eq!(body.faces().len(), 5, "{at_arc} {side} {corner:?}");
        assert!(f.corners.is_empty());
        let v = volume(&body, Point3::new(-1.0, 0.0, h / 2.0));
        close(v, offset_volume(area, len, PI, t, h), REL);
        let over = side * kink_for(1.1 * zone);
        let r = region(kinked_d(over, at_arc).0, vec![]);
        let e = cornered_taper(&r, h, t, Corner::Extend).unwrap_err();
        assert_eq!(e.name(), "Seam", "{at_arc} {side}: {e}");
    }
}

/// PF19-a2: a kink between an arc and a cubic (or two cubics) just past the smooth rule,
/// on the side where the moved segments part: the moved ends `g` apart at the top for
/// `g` from just past the zone to twice it, where the tangent planes' top edges (moved end
/// to the moved tangents' meet, `g / (2 cos(theta / 2))`) are no longer than the zone, so
/// no edge can be built on them (before, two cubics broke the body there, a `Build`
/// defect, and an arc was refused `Seam`). The gap is closed under the tangent and the
/// round rules by the one plane through the joint and the two moved ends, which holds
/// both walls' end rulings: a valid solid of 6 faces, the plane one corner face, of the
/// smooth D's offset volume (the kink's wedge is under `1e-7` of it). Twice the zone
/// apart for two cubics (the edges the zone to rounding) builds either way. Past it two
/// cubics take their tangent planes (7 faces). The pin builds all of these (5 faces
/// within its section tolerance, twice the zone; 303f928276).
#[test]
fn a_kink_just_past_the_zone_closes_its_gap_by_one_plane() {
    let zone = doc().resolution().zone().mm();
    let (t, h) = (0.2, 2.0);
    let d = t * h;
    let kink_for = |gap: f64| 2.0 * fmath::asin(0.5 * gap / d);
    let cases = [
        (true, 1.1, Corner::Tangent),
        (true, 1.9, Corner::Round),
        (false, 1.5, Corner::Tangent),
        (false, 1.1, Corner::Round),
    ];
    for (at_arc, gap, corner) in cases {
        let (segs, area, len) = kinked_d(-kink_for(gap * zone), at_arc);
        let (body, f) = cornered_built(&region(segs, vec![]), h, t, corner);
        assert_eq!(body.faces().len(), 6, "{at_arc} {gap} {corner:?}");
        assert_eq!(f.corners.len(), 1);
        let v = volume(&body, Point3::new(-1.0, 0.0, h / 2.0));
        close(v, offset_volume(area, len, PI, t, h), REL);
    }
    let (segs, ..) = kinked_d(-kink_for(2.0 * zone), false);
    let (body, _) = cornered_built(&region(segs, vec![]), h, t, Corner::Tangent);
    assert!([6, 7].contains(&body.faces().len()));
    let (segs, ..) = kinked_d(-kink_for(2.5 * zone), false);
    let (body, f) = cornered_built(&region(segs, vec![]), h, t, Corner::Tangent);
    assert_eq!(body.faces().len(), 7);
    assert_eq!(f.corners.len(), 2);
}

/// PF1692: a kink between an arc and a cubic (or two cubics) past the chord's band, on the
/// side where the moved segments part. Under the tangent rule the gap is closed by the two
/// walls' tangent planes (an arc's wall is its cone, whose tangent plane along its end
/// ruling holds the arc's end tangent): 7 faces, two corner faces. Under the round rule it
/// is closed by the cone with its apex at the joint through the arc of radius `|d|` about
/// it, tangent to both walls: 6 faces, one corner face. The pin builds these with the same
/// faces (303f928276); before, an arc's gap and every round gap past the band were refused
/// `Seam`. The volume is the offset integral: the corner turns `theta` (the kink), which a
/// round corner keeps (`c = pi`) and the tangent planes' kite takes from the section moving
/// in, `c = pi + theta/2 - tan(theta/2)`; at `theta = 0.3` it is also the pin's volume
/// (303f928276, `solidcore_ops::sweep::extrude`, 1e-9 relative) to 1e-7.
#[test]
fn a_kink_past_the_band_closes_by_tangent_planes_or_a_round_cone() {
    let zone = doc().resolution().zone().mm();
    let (t, h) = (0.2, 2.0);
    let d = t * h;
    let kink_for = |gap: f64| 2.0 * fmath::asin(0.5 * gap / d);
    let cases = [
        (true, kink_for(2.5 * zone), Corner::Tangent, None),
        (true, 0.3, Corner::Tangent, Some(165.6762825542724)),
        (true, kink_for(2.5 * zone), Corner::Round, None),
        (true, 0.3, Corner::Round, Some(165.67640364419825)),
        (false, 0.3, Corner::Round, Some(165.00094738741402)),
        (false, kink_for(5.0 * zone), Corner::Round, None),
    ];
    for (at_arc, theta, corner, pin) in cases {
        let (segs, area, len) = kinked_d(-theta, at_arc);
        let (body, f) = cornered_built(&region(segs, vec![]), h, t, corner);
        let (faces, c) = if corner == Corner::Round {
            (6, PI)
        } else {
            (7, PI + theta / 2.0 - fmath::tan(theta / 2.0))
        };
        assert_eq!(body.faces().len(), faces, "{at_arc} {theta} {corner:?}");
        assert_eq!(f.corners.len(), faces - 5);
        let v = volume(&body, Point3::new(-1.0, 0.0, h / 2.0));
        close(v, offset_volume(area, len, c, t, h), REL);
        if let Some(pin) = pin {
            close(v, pin, REL);
        }
    }
}

/// PF2477 (check-walls-5): the drafted walls' crease radial orders are decided on their
/// definitions' partials. A kink between two cubics past the band, closed by a round cone,
/// left the order along the joint's edge `Enclosure` while a drafted wall's normal had no
/// enclosure; now the full check leaves nothing undecided.
#[test]
fn a_kinks_drafted_walls_have_their_radial_orders_decided() {
    let (segs, ..) = kinked_d(-0.3, false);
    let (body, _) = cornered_built(&region(segs, vec![]), 2.0, 0.2, Corner::Round);
    let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
}

/// PF2470: a kink between two cubics just past the band, closed by a corner face, leaves
/// the two drafted walls meeting only at its bottom vertex, within a wedge about `1e-5`
/// radians wide. Their strips along the corner edges ending there are now cut wide (the
/// rim-strip proof), so the full check decides the pair; before, each of these refused the
/// pair `Unresolved` at the vertex.
#[test]
fn drafted_walls_meeting_only_at_a_kinks_vertex_are_decided() {
    let zone = doc().resolution().zone().mm();
    let (t, h) = (0.2, 2.0);
    let d = t * h;
    let kink_for = |gap: f64| 2.0 * fmath::asin(0.5 * gap / d);
    let cases = [
        (1.5, Corner::Tangent),
        (1.1, Corner::Round),
        (2.0, Corner::Tangent),
        (2.5, Corner::Tangent),
        (5.0, Corner::Round),
    ];
    for (gap, corner) in cases {
        let (segs, ..) = kinked_d(-kink_for(gap * zone), false);
        let (body, _) = cornered_built(&region(segs, vec![]), h, t, corner);
        let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{gap} {corner:?}: {found:?}");
        assert!(
            found.undecided.is_empty(),
            "{gap} {corner:?}: {:?}",
            found.undecided
        );
    }
}

/// PF1722: a kink between an arc and a cubic on the side where the moved segments cross
/// (the closing side). As the pin's offset method builds it, the arc's wall is ruled from
/// the arc to its moved arc cut at the crossing (exact rational quadratic rows, the pin's
/// `ruled_surface_from_offset`), the cubic's from the cubic to its moved curve cut there,
/// and the two share the straight seam from the joint to the crossing: 5 faces, no corner
/// face, under the tangent and the round rules alike (a closing corner has no gap to
/// fill). Before, the arc's side was refused `Seam`. The pin builds these with the same
/// faces and these volumes (303f928276, `solidcore_ops::sweep::extrude`, 1e-9 relative).
#[test]
fn an_arc_crossing_a_cubic_at_a_kink_is_ruled_to_the_crossing() {
    let zone = doc().resolution().zone().mm();
    let (t, h) = (0.2, 2.0);
    let d = t * h;
    let kink_for = |gap: f64| 2.0 * fmath::asin(0.5 * gap / d);
    let cases = [
        (kink_for(2.5 * zone), 162.58546122192132),
        (kink_for(5.0 * zone), 162.58474350706544),
        (0.05, 162.00372288171894),
        (0.3, 158.8859761665942),
    ];
    for (theta, pin) in cases {
        let (segs, ..) = kinked_d(theta, true);
        let r = region(segs, vec![]);
        for corner in [Corner::Tangent, Corner::Round] {
            let (body, f) = cornered_built(&r, h, t, corner);
            assert_eq!(body.faces().len(), 5, "{theta} {corner:?}");
            assert!(f.corners.is_empty());
            // the pin's ruled walls: within 3e-8 of its volume (2.2e-8 the worst here)
            close(volume(&body, Point3::new(-1.0, 0.0, h / 2.0)), pin, REL);
        }
    }
}

/// The tight box of a smooth loop of four cubics (a circle of radius 10 to the cubics' fit)
/// drafted in by 5° over 10 is its bottom loop's box, and it takes a few cells (PF1689; on
/// main about four thousand): each wall is proved monotone up its height where its turning
/// normal has no enclosure across the cell (its `S_v` is kept), and a wall whose side the box
/// so far already holds stops at its first cell (the pin's pass over the faces).
#[test]
fn a_drafted_loop_of_cubics_is_boxed_in_a_few_cells() {
    let k = 10.0 * 0.552_284_749_830_793_6;
    let loop_of = |r: f64| {
        vec![
            Segment::cubic(p(r, 0.0), p(r, k), p(k, r), p(0.0, r)),
            Segment::cubic(p(0.0, r), p(-k, r), p(-r, k), p(-r, 0.0)),
            Segment::cubic(p(-r, 0.0), p(-r, -k), p(-k, -r), p(0.0, -r)),
            Segment::cubic(p(0.0, -r), p(k, -r), p(r, -k), p(r, 0.0)),
        ]
    };
    let r = region(loop_of(10.0), Vec::new());
    let (b, _) = built(&r, &plain(), [0.0, 10.0], fmath::tan(5f64.to_radians()));
    let doc = doc();
    let settings = Settings::new().with_budget(1 << 8);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let e = scx_bodyq::tight_body_box(&b, &mut cx).unwrap();
    let got = [
        e.min().x,
        e.min().y,
        e.min().z,
        e.max().x,
        e.max().y,
        e.max().z,
    ];
    for (i, (g, t)) in got
        .iter()
        .zip([-10.0, -10.0, 0.0, 10.0, 10.0, 10.0])
        .enumerate()
    {
        // outside the truth, by no more than the box's pad and the walls' bound
        let out = if i < 3 { t - g } else { g - t };
        assert!(
            (0.0..=2e-5).contains(&out),
            "{i}: {g} against {t} ({got:?})"
        );
    }
}

/// The L-step G1 profile of PF2037: a line, a cubic tangent to it and to the next line at
/// its ends, and two lines, at `z = 0`.
fn l_step() -> (Vec<Segment>, [Point2; 4]) {
    let (bulge, s) = (2.0, f64::sqrt(241.0));
    let q = [
        p(5.0, -8.0),
        p(5.0 + bulge, -8.0),
        p(5.0 + bulge * 15.0 / s, 8.0 - bulge * 4.0 / s),
        p(5.0, 8.0),
    ];
    let outer = vec![
        Segment::line(p(-10.0, -8.0), q[0]),
        Segment::cubic(q[0], q[1], q[2], q[3]),
        Segment::line(q[3], p(-10.0, 12.0)),
        Segment::line(p(-10.0, 12.0), p(-10.0, -8.0)),
    ];
    (outer, q)
}

/// At angle 0 (either sign of zero) the taper is the straight extrusion, as the pin routes
/// an undrafted `extrude` to its linear sweep (PF2037): the same faces as
/// `scx_make::extrude`, one end cap, no corners, and the volume `A h` with `A` the
/// profile's area (the lines' shoelace terms and the cubic's exact Gauss-Legendre term).
#[test]
fn at_angle_zero_the_taper_is_the_straight_extrusion() {
    let (outer, q) = l_step();
    let r = region(outer, vec![]);
    let h = 12.0;
    let lines = [
        (p(-10.0, -8.0), q[0]),
        (q[3], p(-10.0, 12.0)),
        (p(-10.0, 12.0), p(-10.0, -8.0)),
    ];
    let area = lines
        .iter()
        .map(|(a, b)| (a.x * b.y - a.y * b.x) / 2.0)
        .sum::<f64>()
        + cubic_area_length(q).0;
    let doc = doc();
    let straight = scx_make::extrude(
        &r,
        &plain(),
        Span::new(Length::ZERO, Length::from_mm(h)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    for angle in [0.0, -0.0] {
        for corner in [Corner::Extend, Corner::Tangent, Corner::Round] {
            let m = extrude(
                &r,
                &plain(),
                Span::new(Length::ZERO, Length::from_mm(h)),
                Taper::new(angle, corner),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap();
            assert_eq!(m.faces.ends.len(), 1);
            assert!(m.faces.corners.is_empty());
            let one: Vec<Vec<FaceId>> = m.faces.walls.iter().map(|l| l.concat()).collect();
            assert_eq!(one, straight.faces.walls);
            assert_eq!(m.body.faces().len(), straight.body.faces().len());
            for f in m.body.faces() {
                assert!(
                    !matches!(f.surface(), scx_surface::Surface::Procedural(w)
                        if matches!(w.definition(), scx_surface::Definition::DraftWall(_))),
                    "{:?}",
                    f.id()
                );
            }
            close(
                volume(&m.body, Point3::new(-2.0, 2.0, h / 2.0)),
                area * h,
                REL,
            );
        }
    }
    // the closed solid check, once
    let _ = built(&r, &plain(), [0.0, h], 0.0);
}

/// PF2371: four cubics drafted 5 degrees over 10. A drafted wall's rims are its net's rows,
/// up to the net's bound off its definition, so each wall's rim uses carry a bound at least
/// the gap measured there, and the volume integral closes the faces onto the rims: its
/// volume about any reference, and a volume alone about the body's, is the offset integral
/// within the error it states. Before, the rims were recorded exact while the top ones
/// stood 4.4e-6 mm off, and the volume about the origin and about `z = 10` parted by 4.1e-5
/// (the top plane's 4.1e-6 mm² short of the walls' rim, times the height), each stating
/// errors near 1e-9.
#[test]
fn a_drafted_round_has_one_volume_whatever_the_reference() {
    let k = 10.0 * 0.552_284_749_8;
    let quarters = [
        [p(10.0, 0.0), p(10.0, k), p(k, 10.0), p(0.0, 10.0)],
        [p(0.0, 10.0), p(-k, 10.0), p(-10.0, k), p(-10.0, 0.0)],
        [p(-10.0, 0.0), p(-10.0, -k), p(-k, -10.0), p(0.0, -10.0)],
        [p(0.0, -10.0), p(k, -10.0), p(10.0, -k), p(10.0, 0.0)],
    ];
    let segs = quarters
        .iter()
        .map(|q| Segment::cubic(q[0], q[1], q[2], q[3]))
        .collect();
    let r = region(segs, vec![]);
    let len: f64 = quarters.iter().map(|q| cubic_length(*q)).sum();
    let (t, h) = (fmath::tan(5f64.to_radians()), 10.0);
    let (body, _) = built(&r, &plain(), [0.0, h], t);
    let want = offset_volume(r.area(), len, PI, t, h);
    // every use's image within its recorded bound of its edge's curve (none: rounding)
    let mut bounded = 0;
    for f in body.faces() {
        let s = f.surface();
        for u in f.loops().flat_map(scx_brep::Loop::uses) {
            let (
                EdgeShape::Curve { curve, .. },
                UseGeom::Pcurve {
                    curve: pc,
                    interval,
                },
            ) = (u.edge().shape(), u.geom())
            else {
                continue;
            };
            let gap = (0..=200)
                .map(|i| {
                    let x = interval.min() + interval.length() * f64::from(i) / 200.0;
                    s.point(pc.point(x)).distance(curve.point(x))
                })
                .fold(0.0, f64::max);
            let allowed = u.bound().map_or(1e-12, |b| b.acc.length().mm());
            assert!(
                gap <= allowed,
                "{:?} {:?}: {gap:e} past {allowed:e}",
                f.id(),
                u.edge().id()
            );
            bounded += usize::from(u.bound().is_some());
        }
    }
    assert_eq!(bounded, 8, "each wall's two rims");
    let acc = RelAccuracy::new(1e-9).unwrap();
    for about in [
        Point3::ORIGIN,
        Point3::new(0.0, 0.0, 10.0),
        Point3::new(0.0, 0.0, -100.0),
        Point3::new(100.0, 50.0, 0.0),
    ] {
        let spec = MassSpec::new(acc).with_about(about);
        let m = mass(
            &body,
            &spec,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let miss = (m.volume - want).abs();
        assert!(
            miss <= m.error.volume && m.error.volume <= 1e-9 * want,
            "about {about:?}: {} misses {want} by {miss:e}, error {:e}",
            m.volume,
            m.error.volume
        );
    }
    let v = scx_mass::volume(
        &body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let miss = (v.value - want).abs();
    assert!(
        miss <= v.error && v.error <= 1e-9 * want,
        "volume alone: {} misses {want} by {miss:e}, error {:e}",
        v.value,
        v.error
    );
}

// ---- PF2845: a cubic whose offset folds at its smooth joints (the pin's trimmed offsets) ----

/// The drafted spline wall of the blend tests (`step_by_drafted_spline`, bulge 2): a line,
/// a cubic leaving it tangent with a least radius of curvature about 0.39 at each end, and
/// two lines, every joint smooth or two lines.
fn folding_spline() -> Vec<Segment> {
    let (b, s) = (2.0, 241f64.sqrt());
    vec![
        Segment::line(p(-10.0, -8.0), p(5.0, -8.0)),
        Segment::Cubic {
            start: p(5.0, -8.0),
            c1: p(5.0 + b, -8.0),
            c2: p(5.0 + b * 15.0 / s, 8.0 - b * 4.0 / s),
            end: p(5.0, 8.0),
        },
        Segment::line(p(5.0, 8.0), p(-10.0, 12.0)),
        Segment::line(p(-10.0, 12.0), p(-10.0, -8.0)),
    ]
}

/// Row `PF2845`: drafted in by 0.05 and 0.087 rad over 12, the cubic's offset passes its
/// radius of curvature at both ends, where it leaves the lines tangent: its drafted wall
/// folds. The pin offsets the profile and trims the offsets where they cross
/// (`create_trimmed_offsets`), so each joint's swallowtail is cut away where the cubic's
/// moved curve crosses the line's, and rules the cubic's wall from the cubic to what is
/// left. scx does the same: a closed solid of 4 walls and 2 caps, no `Full` finding, the
/// cubic's wall ruled and Sampled (`Owed::RuledCorner`), its volume within 1e-10 of the
/// pin's (22ba5d37ce: 3227.406538401 and 3057.723878379). Under the extension rule the
/// fold is refused, as the pin's `CurveExtension` refuses a curve that is not a line or arc.
#[test]
fn a_cubics_wall_folding_at_its_smooth_joints_is_cut_where_the_moved_curves_cross() {
    let r = region(folding_spline(), vec![]);
    for (draft, pin) in [(0.05_f64, 3_227.406_538_401), (0.087, 3_057.723_878_379)] {
        let t = fmath::tan(draft);
        let (b, _) = cornered_built(&r, 12.0, t, Corner::Tangent);
        assert_eq!(b.faces().count(), 6, "{draft}");
        let v = volume(&b, Point3::ORIGIN);
        close(v, pin, 1e-10);
        let doc = doc();
        let f = scx_check::check(&b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(f.list.is_empty(), "{draft}: {:?}", f.list);
        let owed = scx_brep::op::sampled_warnings(&b)
            .into_iter()
            .filter_map(|w| match w.kind {
                scx_brep::op::WarningKind::Sampled { owed } => Some(owed),
                _ => None,
            })
            .min();
        assert_eq!(owed, Some(scx_num::cert::Owed::RuledCorner), "{draft}");
        let e = cornered_taper(&r, 12.0, t, Corner::Extend).unwrap_err();
        assert_eq!(e.name(), "Folds", "{draft}: {e}");
    }
}

/// An arc of the ellipse 1 by 0.02 over more than a half turn, one end 2.5e-7 off the line it
/// meets, and four lines round to its start; `turned`, all of it the other way. The region holds
/// the arc as two pieces, cut at the ellipse's left tip, where its radius of curvature is least.
fn cut_at_the_tip(turned: bool) -> Vec<Segment> {
    let (a, b, from) = (1.0, 0.02, 0.6);
    let sweep = 1.5 * (PI - from);
    let at = |t: f64, off: f64| {
        let (sin, cos) = fmath::sin_cos(t);
        let normal = Vec2::new(b * cos, a * sin).normalized().unwrap();
        p(a * cos, b * sin) + *normal * off
    };
    let (start, end) = (at(from, 0.0), at(from + sweep, 0.0));
    let major = Vec2::new(a, 0.0);
    let arc = Segment::ellipse(p(0.0, 0.0), major, b / a, [start, end], Sense::Forward);
    let (leave, back) = if turned {
        (end, at(from, 2.5e-7))
    } else {
        (at(from + sweep, 2.5e-7), start)
    };
    let corners = [leave, p(1.0, -5.0), p(12.0, -5.0), p(12.0, 6.0), back];
    let mut out = vec![arc];
    out.extend(corners.windows(2).map(|w| Segment::line(w[0], w[1])));
    if turned {
        out = out.iter().rev().map(Segment::reversed).collect();
    }
    out
}

/// The least radius of curvature of `s` on its left, read at 4001 points and both ends.
fn least_radius(s: &Segment) -> f64 {
    let kappa = |t: f64| {
        let v = s.derivatives(t, 2).unwrap();
        let speed = v[0].length();
        v[0].cross(v[1]) / (speed * speed * speed)
    };
    let most = (0..=4000).map(|k| kappa(f64::from(k) / 4000.0));
    1.0 / most.fold(f64::MIN, f64::max)
}

/// A segment held as two pieces keeps a place of its own, so the lines after it keep theirs
/// (PF6690). Each piece's wall is a face of the arc's, first to last as it was given. The volume
/// is the offset integral, its coefficient `tan(θ/2)` over the corners and half the rest of the
/// turning. The pieces' curvatures differ where they meet, at the tightest point: a taper that
/// passes the one's least radius and not the other's is refused as a fold of the arc, as is one
/// past both.
#[test]
fn a_split_arcs_walls_are_its_own_and_its_fold_is_found_on_each_side_of_the_cut() {
    for turned in [false, true] {
        let given = cut_at_the_tip(turned);
        let arc = if turned { 4 } else { 0 };
        let r = region(given.clone(), vec![]);
        let stored = r.outer().segments();
        assert_eq!(stored.len(), 6);
        let n = stored.len();
        let (mut c, mut sharp) = (0.0, 0.0);
        for (k, s) in stored.iter().enumerate() {
            let (u, v) = (s.derivative_at(1.0), stored[(k + 1) % n].derivative_at(0.0));
            let turn = fmath::atan2(u.cross(v), u.dot(v));
            c += fmath::tan(0.5 * turn);
            sharp += turn;
        }
        c += 0.5 * (2.0 * PI - sharp);
        let (area, len) = area_length(stored);
        let radii: Vec<f64> = (0..n)
            .filter(|&k| r.outer().sources().given_index(k) == Some(arc))
            .map(|k| least_radius(&stored[k]))
            .collect();
        let [one, two] = radii[..] else {
            panic!("{radii:?}")
        };
        let (low, high) = (one.min(two), one.max(two));
        assert!((low - 4e-4).abs() < 1e-8 && high > low, "{radii:?}");

        let h = 0.1;
        {
            let t = 0.9 * low / h;
            let (body, f) = cornered_built(&r, h, t, Corner::Tangent);
            // the arc and the line at each of its ends part: two planes a gap, each named for
            // the segment it continues
            assert_eq!(body.faces().len(), 8 + 4);
            assert_eq!(f.corners.len(), 4);
            for (g, planes) in [(arc, 2), ((arc + 1) % 5, 1), ((arc + 4) % 5, 1)] {
                let of = f.corners.iter().filter(|(at, _)| at.segment == g);
                assert_eq!(of.count(), planes, "{g}");
            }
            let walls = &f.walls[0];
            assert_eq!(walls.len(), 5);
            for (g, (faces, s)) in walls.iter().zip(&given).enumerate() {
                assert_eq!(faces.len(), if g == arc { 2 } else { 1 });
                // the middle of the segment's foot lies on its own wall
                let q = s.point_at(0.4);
                let near = scx_bodyq::closest_to_point(
                    &body,
                    faces,
                    &[],
                    Point3::new(q.x, q.y, 0.0),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                let off = near.unwrap().unwrap().distance.mm();
                assert!(off <= 2e-6, "{g}: {off}");
            }
            let about = Point3::new(6.0, 0.0, 0.5 * h);
            close(volume(&body, about), offset_volume(area, len, c, t, h), REL);
        }
        for d in [0.5 * (low + high), 1.05 * high] {
            let e = cornered_taper(&r, h, d / h, Corner::Tangent).unwrap_err();
            let TaperError::Refused(TaperRefusal::Folds { segment, .. }) = e else {
                panic!("{e}");
            };
            assert_eq!(segment.segment, arc);
        }
    }
}

/// `given` with each segment of `cut`, a line, given as its two halves, and the joins that ask for
/// the two as one.
fn halved(given: &[Segment], cut: &[usize]) -> (Vec<Segment>, Vec<Vec<bool>>) {
    let (mut out, mut joins) = (Vec::new(), Vec::new());
    for (k, s) in given.iter().enumerate() {
        if cut.contains(&k) {
            let mid = s.point_at(0.5);
            out.extend([Segment::line(s.start(), mid), Segment::line(mid, s.end())]);
            joins.extend([false, true]);
        } else {
            out.push(*s);
            joins.push(false);
        }
    }
    (out, vec![joins])
}

/// Why `given`, `joins` asked of it, is not tapered by `t` over `h`.
fn joined_refusal(
    given: Vec<Segment>,
    joins: &[Vec<bool>],
    (h, t, corner): (f64, f64, Corner),
) -> TaperError {
    let doc = doc();
    extrude_joined(
        &region(given, vec![]),
        joins,
        &plain(),
        Span::new(Length::from_mm(0.0), Length::from_mm(h)),
        Taper::new(fmath::atan(t), corner),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_err()
}

/// Asked for joins, a refusal still names the segment given (PF6690): past the fold of the arc held
/// as two pieces, with a join that merges nothing (between two lines at a corner) and with ones
/// that make one line of two, and the same under a straight foot.
#[test]
fn a_fold_names_the_arc_given_whatever_is_joined() {
    let h = 0.1;
    for turned in [false, true] {
        let given = cut_at_the_tip(turned);
        let arc = if turned { 4 } else { 0 };
        let r = region(given.clone(), vec![]);
        let stored = r.outer().segments();
        let pieces = r.outer().sources().pieces(arc);
        let high = stored[pieces].iter().map(least_radius).fold(0.0, f64::max);
        let t = 1.05 * high / h;
        // the line before `corner` meets the line at it at an angle
        let corner = if turned { 1 } else { 2 };
        let angled = vec![(0..5).map(|i| i == corner).collect::<Vec<bool>>()];
        let (cut, runs) = halved(&given, if turned { &[0, 2] } else { &[2, 4] });
        let past = if turned { 6 } else { 0 };
        for (given, joins, arc) in [(given, angled, arc), (cut, runs, past)] {
            let e = joined_refusal(given.clone(), &joins, (h, t, Corner::Tangent));
            let TaperError::Refused(TaperRefusal::Folds { segment, .. }) = e else {
                panic!("{e}");
            };
            assert_eq!(segment.segment, arc);
            let doc = doc();
            let e = extrude_footed_joined(
                &region(given, vec![]),
                &joins,
                &plain(),
                Span::new(Length::from_mm(0.0), Length::from_mm(2.0 * h)),
                Taper::new(fmath::atan(0.5 * t), Corner::Tangent),
                Length::from_mm(h),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap_err();
            let FootedError::Slope(TaperError::Refused(TaperRefusal::Folds { segment, .. })) = e
            else {
                panic!("{e:?}");
            };
            assert_eq!(segment.segment, arc);
        }
    }
}

/// A corner's refusal names the two segments given that meet there, the one that ends first: where
/// one is a straight run asked for as one, its member at the corner and not its other one.
#[test]
fn a_corner_s_refusal_names_the_two_segments_that_meet_there() {
    for turned in [false, true] {
        // both lines beside the arc in two
        let (cut, joins) = halved(
            &cut_at_the_tip(turned),
            if turned { &[0, 3] } else { &[1, 4] },
        );
        assert_eq!(cut.len(), 7);
        let arc = if turned { 6 } else { 0 };
        let e = joined_refusal(cut.clone(), &joins, (0.1, 1e-3, Corner::Extend));
        let TaperError::Unsupported(TaperUnsupported::Seam { between }) = e else {
            panic!("{e}");
        };
        let [ends, starts] = between.map(|at| at.segment);
        assert!(ends == arc || starts == arc, "{between:?}");
        // along the region's loop, which runs the turned outline backwards
        let (a, b) = if turned {
            (starts, ends)
        } else {
            (ends, starts)
        };
        assert_eq!((a + 1) % 7, b, "{between:?}");
    }
}

/// A wall that closes names the two beside it as given, whichever way round that was, and by the
/// member of a straight run that is beside it. The cap of a house on half an ellipse is 0.4 long and
/// its roof falls 4 in 3.8, so it closes at about 0.47 in.
#[test]
fn a_closed_wall_names_the_segments_beside_it_as_given() {
    let q = [
        p(4.0, 0.0),
        p(4.0, 2.0),
        p(0.2, 6.0),
        p(-0.2, 6.0),
        p(-4.0, 2.0),
        p(-4.0, 0.0),
    ];
    let bowl = Segment::ellipse(
        p(0.0, 0.0),
        Vec2::new(4.0, 0.0),
        0.75,
        [q[5], q[0]],
        Sense::Forward,
    );
    let mut house = vec![bowl];
    house.extend(q.windows(2).map(|w| Segment::line(w[0], w[1])));
    for runs in [false, true] {
        for turned in [false, true] {
            let mut given = house.clone();
            if turned {
                given = given.iter().rev().map(Segment::reversed).collect();
            }
            let roof: &[usize] = match (runs, turned) {
                (false, _) => &[],
                (true, false) => &[2, 4],
                (true, true) => &[1, 3],
            };
            let (given, joins) = halved(&given, roof);
            let e = joined_refusal(given, &joins, (2.0, 0.5, Corner::Tangent));
            let TaperError::Unsupported(TaperUnsupported::WallsMeet { between, .. }) = e else {
                panic!("{e}");
            };
            let want = match (runs, turned) {
                (false, false) => [2, 4],
                (false, true) => [3, 1],
                (true, false) => [3, 5],
                (true, true) => [4, 2],
            };
            assert_eq!(between.map(|at| at.segment), want, "{runs} {turned}");
        }
    }
}
